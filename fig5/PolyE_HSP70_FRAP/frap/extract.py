"""Per-movie FRAP extraction: cellpose segmentation, aggregate tracking, ROI intensities.

Outputs (FRAP_analysis/):
  traces/<name>.csv   per-frame raw intensities (bg, cell, other cells, aggregate ROI, spot ROI)
  masks/<name>.npz    cellpose masks + tracking shifts
  qc/<name>.png       segmentation / tracking overview
"""
import os, sys, json
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from skimage.segmentation import find_boundaries
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from cache import load, names
from paths import ROOT

OUT = ROOT
N_PRE = 3            # pre-bleach frames
CELL_DIAM = 55       # px, cellpose diameter for yeast cells
AGG_DIAM = 18        # px, cellpose diameter for aggregates
SPOT_R = 4           # px, radius of the point-bleach spot ROI (~0.34 um)
BLOCK = 10           # frames per tracking block

_model = None


def model():
    global _model
    if _model is None:
        from cellpose import models
        _model = models.CellposeModel(gpu=True, pretrained_model='cpsam_v2')
    return _model


def nearest_label(lab, y, x, max_dist=np.inf):
    if lab[y, x]:
        return lab[y, x]
    if lab.max() == 0:
        return 0
    d, (iy, ix) = ndi.distance_transform_edt(lab == 0, return_indices=True)
    return lab[iy[y, x], ix[y, x]] if d[y, x] <= max_dist else 0


def segment(rfp_pre, gfp_pre, sx, sy):
    m = model()
    cells, _, _ = m.eval(np.stack([gfp_pre, rfp_pre], -1), channel_axis=-1, diameter=CELL_DIAM)
    cell_id = nearest_label(cells, sy, sx)
    cell = cells == cell_id
    bg_mask = ~ndi.binary_dilation(cells > 0, iterations=5)
    bg = np.median(rfp_pre[bg_mask])
    # RFP enrichment over the cytoplasmic level of the bleached cell -> aggregates stand out
    sm = ndi.gaussian_filter(rfp_pre, 1) - bg
    cyto = np.median(sm[cell])
    enrich = np.clip(sm / cyto - 1, 0, None) * cell
    ys, xs = np.where(cell)
    y0, y1 = max(ys.min() - 6, 0), min(ys.max() + 7, rfp_pre.shape[0])
    x0, x1 = max(xs.min() - 6, 0), min(xs.max() + 7, rfp_pre.shape[1])
    a, _, _ = m.eval(enrich[y0:y1, x0:x1], diameter=AGG_DIAM, cellprob_threshold=-2, flow_threshold=0.8)
    aggs = np.zeros_like(cells)
    aggs[y0:y1, x0:x1] = a
    aggs[~cell] = 0
    agg_id = nearest_label(aggs, sy, sx, max_dist=4)
    if agg_id:
        aggs = merge_fragments(aggs, agg_id, enrich, cell)
    return cells, cell_id, aggs, agg_id, enrich


def merge_fragments(aggs, agg_id, enrich, cell):
    """Cellpose can split a diffuse aggregate into touching pieces. Merge a touching mask into
    the bleached aggregate when there is no intensity valley between them (the contact zone is
    at least 70 % as enriched as the dimmer piece, and that piece is itself clearly above the
    cytoplasm and >= 60 % as enriched as the bleached aggregate)."""
    aggs = aggs.copy()
    changed = True
    while changed:
        changed = False
        cur = aggs == agg_id
        ring = ndi.binary_dilation(cur, iterations=2) & cell
        for lab in np.unique(aggs[ring]):
            if lab in (0, agg_id):
                continue
            other = aggs == lab
            zone = ring & ndi.binary_dilation(other, iterations=2)
            if zone.sum() < 3:
                continue
            e_cur, e_oth = np.median(enrich[cur]), np.median(enrich[other])
            if e_oth < max(0.35, 0.6 * e_cur):  # dim piece = cytoplasm, not aggregate
                continue
            if np.median(enrich[zone]) >= 0.7 * min(e_cur, e_oth):
                aggs[other] = agg_id
                changed = True
    # close the seams between merged pieces
    sel = ndi.binary_fill_holes(ndi.binary_closing(aggs == agg_id, iterations=2)) & cell
    aggs[sel & (aggs == 0)] = agg_id
    return aggs


def track(rfp, cell, agg_mask):
    """Translation of the aggregate over time (block-wise phase correlation of the
    cytoplasm-subtracted RFP signal inside the cell, chained between consecutive blocks)."""
    T = rfp.shape[0]
    ys, xs = np.where(ndi.binary_dilation(agg_mask, iterations=12) & ndi.binary_dilation(cell, iterations=3))
    sl = (slice(ys.min(), ys.max() + 1), slice(xs.min(), xs.max() + 1))
    cellc = ndi.binary_dilation(cell, iterations=3)[sl]

    def feat(img):
        img = ndi.gaussian_filter(img, 1.0)[sl]
        f = np.clip(img - np.median(img[cellc]), 0, None) * cellc
        return f / (f.mean() + 1e-9)

    starts = [0] + list(range(N_PRE, T, BLOCK))
    ends = [N_PRE] + [min(s + BLOCK, T) for s in starts[1:]]
    feats = [feat(rfp[s:e].mean(0)) for s, e in zip(starts, ends)]
    cum = [np.zeros(2)]
    for i in range(1, len(feats)):
        s, _, _ = phase_cross_correlation(feats[i - 1], feats[i], upsample_factor=10, normalization=None)
        s = -np.asarray(s)  # shift that moves block i-1 onto block i
        if np.hypot(*s) > 4:  # implausible jump between neighbouring blocks
            s = np.zeros(2)
        cum.append(cum[-1] + s)
    cum = np.array(cum)
    # smooth trajectory (running median over 5 blocks), then per-frame interpolation
    smc = np.array([np.median(cum[max(i - 2, 0):i + 3], axis=0) for i in range(len(cum))])
    smc[0] = 0
    centers = np.array([(s + e - 1) / 2 for s, e in zip(starts, ends)])
    per_frame = np.stack([np.interp(np.arange(T), centers, smc[:, k]) for k in range(2)], 1)
    per_frame[:N_PRE] = 0
    return per_frame


def shifted_masks(mask, shifts):
    """Boolean mask moved by per-frame (dy, dx); computed once per unique 0.25-px step."""
    q = np.round(shifts * 4) / 4
    out, cache = [], {}
    for dy, dx in q:
        key = (dy, dx)
        if key not in cache:
            cache[key] = ndi.shift(mask.astype(float), (dy, dx), order=1, mode='constant') > 0.5
        out.append(cache[key])
    return out


def bleach_center(rfp, sx, sy):
    """Nominal stimulation point; reported offset of the bleach-depth maximum for QC only."""
    R = 6
    diff = ndi.gaussian_filter(rfp[:N_PRE].mean(0) - rfp[N_PRE:N_PRE + 10].mean(0), 1.5)
    y0, x0 = max(sy - R, 0), max(sx - R, 0)
    win = diff[y0:sy + R + 1, x0:sx + R + 1]
    iy, ix = np.unravel_index(np.argmax(win), win.shape)
    return (iy + y0 - sy, ix + x0 - sx)


def process(name, make_qc=True):
    d = load(name)
    rfp = d['rfp'].astype(np.float32)
    gfp = d['gfp'].astype(np.float32)
    t_ms = d['t_ms']
    sx, sy = d['stim_xy']
    sy -= d['imaging_roi']['y']
    sx -= d['imaging_roi']['x']
    T, H, W = rfp.shape

    rfp_pre, gfp_pre = rfp[:N_PRE].mean(0), gfp[:N_PRE].mean(0)
    cells, cell_id, aggs, agg_id, enrich = segment(rfp_pre, gfp_pre, sx, sy)
    cell = cells == cell_id
    agg = aggs == agg_id if agg_id else np.zeros_like(cell)
    yy, xx = np.mgrid[:H, :W]
    spot = ((yy - sy) ** 2 + (xx - sx) ** 2 <= SPOT_R ** 2) & cell

    shifts = track(rfp, cell, agg if agg.any() else spot)
    agg_t = shifted_masks(agg, shifts) if agg.any() else None
    spot_t = shifted_masks(spot, shifts)

    bg_mask = ~ndi.binary_dilation(cells > 0, iterations=5)
    others = (cells > 0) & ~cell
    flat = rfp.reshape(T, -1)
    bg = np.median(flat[:, bg_mask.ravel()], axis=1)
    rec = dict(frame=np.arange(1, T + 1), t_s=t_ms / 1000.0, bg=bg,
               cell=flat[:, cell.ravel()].mean(1),
               others=flat[:, others.ravel()].mean(1) if others.any() else np.full(T, np.nan),
               spot=np.array([rfp[i][spot_t[i]].mean() for i in range(T)]),
               spot_fixed=flat[:, spot.ravel()].mean(1),
               agg=np.array([rfp[i][agg_t[i]].mean() for i in range(T)]) if agg_t else np.full(T, np.nan),
               agg_fixed=flat[:, agg.ravel()].mean(1) if agg.any() else np.full(T, np.nan),
               dy=shifts[:, 0], dx=shifts[:, 1])
    df = pd.DataFrame(rec)
    os.makedirs(os.path.join(OUT, 'traces'), exist_ok=True)
    df.to_csv(os.path.join(OUT, 'traces', name + '.csv'), index=False)

    off = bleach_center(rfp, sx, sy)
    info = dict(name=name, group=name.split('_')[0], stim_x=sx, stim_y=sy,
                n_cells=int(cells.max()), cell_id=int(cell_id), cell_area_px=int(cell.sum()),
                n_aggs_in_cell=int(len(np.unique(aggs[cell])) - (0 in aggs[cell])),
                agg_id=int(agg_id), agg_area_px=int(agg.sum()), agg_area_um2=float(agg.sum() * d['pixel_um'] ** 2),
                agg_enrichment=float(rfp_pre[agg].mean() / np.median(rfp_pre[cell & ~agg])) if agg.any() else np.nan,
                stim_in_cell=bool(cells[sy, sx] == cell_id), stim_in_agg=bool(agg[sy, sx]),
                bleach_peak_offset_px=float(np.hypot(*off)),
                max_track_shift_px=float(np.hypot(shifts[:, 0], shifts[:, 1]).max()),
                pixel_um=d['pixel_um'], frame_interval_s=float(np.median(np.diff(t_ms[N_PRE:])) / 1000),
                first_post_s=float(t_ms[N_PRE] / 1000), last_pre_s=float(t_ms[N_PRE - 1] / 1000),
                sti_start_s=d['events'].get('STI_Start', np.nan) / 1000, sti_end_s=d['events'].get('STI_End', np.nan) / 1000)
    os.makedirs(os.path.join(OUT, 'masks'), exist_ok=True)
    np.savez_compressed(os.path.join(OUT, 'masks', name + '.npz'), cells=cells, aggs=aggs, cell_id=cell_id,
                        agg_id=agg_id, spot=spot, shifts=shifts, enrich=enrich)
    if make_qc:
        qc_plot(name, rfp, cells, cell, agg, agg_t, spot_t, df, info)
    return info


def qc_plot(name, rfp, cells, cell, agg, agg_t, spot_t, df, info):
    sx, sy = info['stim_x'], info['stim_y']
    ys, xs = np.where(cell)
    y0, y1 = max(ys.min() - 4, 0), min(ys.max() + 5, rfp.shape[1])
    x0, x1 = max(xs.min() - 4, 0), min(xs.max() + 5, rfp.shape[2])
    sl = (slice(y0, y1), slice(x0, x1))
    pre = rfp[:N_PRE].mean(0)
    vmax = np.percentile(pre[cell], 99.5)
    fr = [(N_PRE, N_PRE + 10), (100, 110), (300, 310), (600, 610), (860, 870)]
    fig = plt.figure(figsize=(16, 7))
    gs = fig.add_gridspec(2, 7, height_ratios=[1, 1.1])
    ax = fig.add_subplot(gs[0, 0])
    ax.imshow(pre, cmap='magma', vmin=0, vmax=np.percentile(pre, 99.8))
    ax.contour(find_boundaries(cells), [0.5], colors='w', linewidths=0.4)
    ax.contour(cell, [0.5], colors='lime', linewidths=0.8)
    ax.plot(sx, sy, 'c+', ms=8)
    ax.set_title(f'{name}: cellpose cells', fontsize=8); ax.axis('off')
    ax = fig.add_subplot(gs[0, 1])
    ax.imshow(pre[sl], cmap='magma', vmin=0, vmax=vmax)
    if agg.any():
        ax.contour(agg[sl], [0.5], colors='c', linewidths=0.8)
    ax.contour(spot_t[0][sl], [0.5], colors='lime', linewidths=0.8)
    ax.set_title('pre (agg: cyan, spot: green)', fontsize=8); ax.axis('off')
    for k, (a, b) in enumerate(fr):
        ax = fig.add_subplot(gs[0, 2 + k])
        ax.imshow(rfp[a:b].mean(0)[sl], cmap='magma', vmin=0, vmax=vmax)
        if agg_t is not None:
            ax.contour(agg_t[a][sl], [0.5], colors='c', linewidths=0.8)
        ax.contour(spot_t[a][sl], [0.5], colors='lime', linewidths=0.8)
        ax.set_title(f'frames {a + 1}-{b}  t={df.t_s[a]:.1f}s', fontsize=8); ax.axis('off')
    ax = fig.add_subplot(gs[1, :4])
    for col, c in [('agg', 'tab:cyan'), ('spot', 'tab:green'), ('cell', 'k'), ('others', 'gray'), ('bg', 'tab:brown')]:
        ax.plot(df.t_s, df[col], color=c, lw=0.8, label=col)
    ax.set_xlabel('time (s)'); ax.set_ylabel('raw RFP intensity'); ax.legend(fontsize=7, ncol=5)
    ax = fig.add_subplot(gs[1, 4:])
    ax.plot(df.t_s, df.dy, label='dy'); ax.plot(df.t_s, df.dx, label='dx')
    ax.set_xlabel('time (s)'); ax.set_ylabel('aggregate shift (px)'); ax.legend(fontsize=7)
    ax.set_title(f"agg area {info['agg_area_um2']:.2f} um2, enrichment {info['agg_enrichment']:.1f}x", fontsize=8)
    fig.tight_layout()
    os.makedirs(os.path.join(OUT, 'qc'), exist_ok=True)
    fig.savefig(os.path.join(OUT, 'qc', name + '.png'), dpi=70)
    plt.close(fig)


if __name__ == '__main__':
    todo = sys.argv[1:] or names()
    infos = []
    for n in todo:
        info = process(n)
        infos.append(info)
        print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in info.items()
                          if k in ('name', 'agg_area_um2', 'agg_enrichment', 'stim_in_agg', 'max_track_shift_px', 'n_aggs_in_cell')}), flush=True)
    if len(todo) == len(names()):
        pd.DataFrame(infos).to_csv(os.path.join(OUT, 'segmentation_summary.csv'), index=False)
