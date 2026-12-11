"""Figures styled after Namba & Moriya, J Cell Sci 2024 (jcs261977), Fig. 4B/C, built at the paper's
print size (Fig. 4B/C is 5.47 in wide; tiles 0.72 in, 0.05-in gutters, Arial 8 pt, hairline frame). A has one more
image column than the paper (0 s), so A + B is 6.24 in wide.

  fig_FRAP_A_paper_style        A: one cell per group (magenta LUT, dotted cell outline, faint dotted circle = bleached
                                spot ROI, Pre- / 0 / +5 / +10 / +30 s)
  fig_FRAP_B_paper_style        B: relative fluorescence (100 % pre, 0 % first post-bleach image), mean ± s.e.m.
                                (A and B side by side = the paper's Fig. 4B/C layout, with one more image column)
  fig_quant_paper_style         bars (mean ± s.e.m., no caps) + dots at Pre-, 0 s and every 5 s (5-30 s) after the
                                first post-bleach image (9.5-34.5 s after the bleach); asterisks BH-adjusted (FDR) across
                                the 6 time points 5-30 s (Pre- = 100 % and 0 s = 0 % by definition: not tested)
  figS_uncorrected_paper_style  B without photobleaching correction
  figS_time_confound            recovery at 30 s vs acquisition time
  figS_bleach_depth             bleach depth of every movie (filled = analysed, open = excluded; bleach_qc.csv)

Each is written as .png (300 dpi, true physical size). Run after paper_norm.py.
Usage: python frap/paper_figures.py [--preview EGFP_0003 PolyE_0012 ...]
(--preview draws candidate cells for panel A side by side in paper_style/_preview_candidates.png)
"""
import os, sys, json
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import measure
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from matplotlib import font_manager

sys.path.insert(0, os.path.dirname(__file__))
from oir_reader import read_oir
from paths import ROOT, RAW

PS = os.path.join(ROOT, 'paper_style')
PANEL_A = os.path.join(ROOT, 'panelA_frames')   # copy of the frames shown in panel A (see movie_rfp)
N_PRE = 3

GROUPS = ['EGFP', 'PolyE']
LINE = {'EGFP': '#808080', 'PolyE': '#ff00ff'}   # curve colours; magenta = mScarlet, as in Namba & Moriya (2024)
BAR = {'EGFP': '#c8c8c8', 'PolyE': '#f27ff2'}    # bar colours: the pale grey of Namba & Moriya (2024) and a magenta tint
FRAME = '#333333'
REPRESENTATIVE = {'EGFP': 'EGFP_0009', 'PolyE': 'PolyE_0002'}  # chosen from the movies.py overview; both recovered more than their group mean (ranks 6/16 and 13/15 by closeness to the mean curve)
IMAGE_TIMES = [('Pre-', None), ('0 s', 0.0), ('+ 5 s', 5.0), ('+ 10 s', 10.0), ('+ 30 s', 30.0)]
# 0 s = the 0 % image: mean of the first AVG_FRAMES post-bleach frames (window clamped to start at the first one)
AVG_FRAMES = 9          # frames averaged per displayed image (0.32 s, close to the paper's 0.3-s frame time)
BIN_FRAMES = 9          # frames per plotted point on the curve (same reason)
SCALE_UM = 2.0
LUT_FLOOR = 0.07        # display floor: dark plum instead of pure black, as in the mScarlet images of Namba & Moriya (2024)
SPOT_R = 4              # px, bleached-spot ROI radius (as extract.py); drawn as a faint dotted circle in A
# time 0 = first post-bleach image (the 0 % image), as in the paper's Fig. 4C; the bleach was 4.48 s earlier

# geometry of the paper's Fig. 4B/C at print size (inches)
S, G = 0.72, 0.05
LM, BM = 0.22, 0.16
GW, GH = len(IMAGE_TIMES) * S + (len(IMAGE_TIMES) - 1) * G, 2 * S + G
PX0 = LM + GW + 0.60
PW, PH = 1.56, 1.16
FW, FH = PX0 + PW + 0.06, BM + GH + 0.26
SPLIT = LM + GW + 0.08          # A | B boundary (A = images, B = curve)
PY0 = BM + 0.19

_installed = {f.name for f in font_manager.fontManager.ttflist}
FONT = next(f for f in ['Arial', 'Liberation Sans', 'DejaVu Sans'] if f in _installed)
plt.rcParams.update({
    'font.family': FONT, 'font.size': 8, 'axes.linewidth': 0.5, 'axes.edgecolor': FRAME,
    'axes.labelsize': 8, 'axes.labelpad': 3, 'axes.grid': False,
    'xtick.major.size': 1.5, 'ytick.major.size': 1.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.color': FRAME, 'ytick.color': FRAME, 'xtick.labelcolor': 'black', 'ytick.labelcolor': 'black',
    'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'xtick.major.pad': 2, 'ytick.major.pad': 2.5,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'legend.frameon': False,
    'savefig.dpi': 300,
})


def save(fig, stem):
    fig.savefig(os.path.join(PS, f'{stem}.png'))
    plt.close(fig)


def magenta(img, hi):
    v = LUT_FLOOR + (1 - LUT_FLOOR) * np.clip(img / hi, 0, 1)
    return np.dstack([v, np.zeros_like(v), v])


def frame_windows(t):
    """Frames averaged for each image in IMAGE_TIMES (t = s after the first post-bleach frame)."""
    out = []
    for _, tt in IMAGE_TIMES:
        if tt is None:
            out.append(slice(0, N_PRE))
        else:
            i = max(int(np.argmin(np.abs(t - tt))), N_PRE + AVG_FRAMES // 2)
            out.append(slice(i - AVG_FRAMES // 2, i + AVG_FRAMES // 2 + 1))
    return out


def movie_rfp(name):
    """mScarlet frames of one movie (only the frames shown in panel A are filled in), time stamps (ms) and pixel size.
    Read from the raw .oir when it is available, and then also saved to panelA_frames/<name>.npz, so that panel A
    can be redrawn from that file without the raw movie."""
    f, keep = os.path.join(RAW, name + '_LSM.oir'), os.path.join(PANEL_A, name + '.npz')
    if os.path.exists(f):
        d = read_oir(f)
        ch = [c for c in d['channels'] if d['dyes'][c].startswith('mSca')][0]
        t_ms, px = d['t_ms'], d['pixel_um']
        idx = np.unique(np.concatenate([np.arange(len(t_ms))[w] for w in frame_windows((t_ms - t_ms[N_PRE]) / 1000)]))
        frames = d['stack'][idx, d['channels'].index(ch)]
        os.makedirs(PANEL_A, exist_ok=True)
        np.savez_compressed(keep, idx=idx, rfp=frames, t_ms=t_ms, pixel_um=px)
    elif os.path.exists(keep):
        z = np.load(keep)
        idx, frames, t_ms, px = z['idx'], z['rfp'], z['t_ms'], float(z['pixel_um'])
    else:
        sys.exit(f'Panel A needs {f} or {keep}')
    rfp = np.full((len(t_ms),) + frames.shape[1:], np.nan)
    rfp[idx] = frames
    return rfp, t_ms, px


def load_cell(name):
    """Crop around the bleached cell. Displayed frames are background-subtracted and corrected for
    photobleaching with the whole-cell intensity (same double normalisation as the curves)."""
    rfp, t_ms, px = movie_rfp(name)
    seg = pd.read_csv(os.path.join(ROOT, 'segmentation_summary.csv')).set_index('name').loc[name]
    z = np.load(os.path.join(ROOT, 'masks', name + '.npz'))
    cell = z['cells'] == z['cell_id']
    t = (t_ms - t_ms[N_PRE]) / 1000
    bgmask = ~ndi.binary_dilation(z['cells'] > 0, iterations=5)
    ys, xs = np.where(cell)
    cy, cx = (ys.min() + ys.max()) / 2, (xs.min() + xs.max()) / 2
    half = int(max(ys.max() - ys.min(), xs.max() - xs.min()) / 2 + 6)
    y0, x0 = int(round(cy)) - half, int(round(cx)) - half
    pad = lambda a: np.pad(a, ((half * 2, half * 2), (half * 2, half * 2)), constant_values=0)
    sl = (slice(y0 + 2 * half, y0 + 4 * half), slice(x0 + 2 * half, x0 + 4 * half))

    def window(frames):
        img = rfp[frames].mean(0)
        img = img - np.median(img[bgmask])
        return img, img[cell].mean()

    pre_img, c_pre = window(slice(0, N_PRE))
    frames, factors, spots = [], [], []
    for (_, tt), w in zip(IMAGE_TIMES, frame_windows(t)):
        if tt is None:
            img, f = pre_img, 1.0
        else:
            img, c = window(w)
            f = c_pre / c
        frames.append(pad(img * f)[sl])
        factors.append(f)
        dy, dx = z['shifts'][w].mean(0)               # spot ROI moved with the aggregate, as measured
        spots.append((seg.stim_y - y0 + dy, seg.stim_x - x0 + dx))
    return dict(frames=frames, cell=pad(cell.astype(float))[sl], px_um=px, factors=factors, spots=spots)


def ax_in(fig, x, y, w, h):
    fw, fh = fig.get_size_inches()
    return fig.add_axes([x / fw, y / fh, w / fw, h / fh])


def draw_images(fig, cells):
    axs = []
    for r, g in enumerate(GROUPS):
        c = cells[g]
        hi = np.percentile(c['frames'][0][c['cell'] > 0.5], 99.7)   # per cell; same for all its time points
        cont = measure.find_contours(ndi.gaussian_filter(c['cell'], 1.5), 0.5)
        row = []
        for k, img in enumerate(c['frames']):
            ax = ax_in(fig, LM + k * (S + G), BM + (1 - r) * (S + G), S, S)
            ax.imshow(magenta(img, hi), interpolation='bilinear')
            for cc in cont:
                ax.plot(cc[:, 1], cc[:, 0], color='white', lw=0.6, ls=(0, (1, 1)), dash_capstyle='butt')
            sy, sx = c['spots'][k]
            ax.add_patch(Circle((sx, sy), SPOT_R + 0.5, fill=False, ec='white', lw=0.35, alpha=0.6,
                                ls=(0, (1.5, 1.5)), capstyle='butt'))
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            if r == 0:
                ax.set_title(IMAGE_TIMES[k][0], fontsize=8, pad=4.5)
            if k == 0:
                ax.set_ylabel(g, fontsize=8, labelpad=4.5)
            row.append(ax)
        axs.append(row)
    c, ax = cells[GROUPS[-1]], axs[-1][-1]
    n = SCALE_UM / c['px_um']
    h, w = c['frames'][-1].shape
    ax.plot([w - 3 - n, w - 3], [h - 3.5, h - 3.5], color='white', lw=1.2, solid_capstyle='butt')
    return axs


def draw_curve(ax, res_names, tr, ylim=(-5, 105)):
    """Paper style (Fig. 4C): the pre-bleach frames sit just before 0 s and the line drops straight to
    the 0 % image at 0 s. The real 9.0-s interval between the last pre-bleach and the first post-bleach
    image (the bleach happened 4.48 s before the latter) is compressed to one frame interval.
    Line weights, ticks and label spacing follow the paper's Fig. 4C measured at print size."""
    t = tr.time_s.to_numpy()
    dt = float(np.median(np.diff(t[N_PRE:])))
    t_pre = -dt * np.arange(N_PRE, 0, -1)            # pre frames placed immediately before 0 s
    first = N_PRE
    rest = np.arange(first + 1, len(t))
    rest = rest[:(len(rest) // BIN_FRAMES) * BIN_FRAMES]
    for g in GROUPS:
        names = [n for n in res_names if n.startswith(g)]
        Y = tr[names].to_numpy().T
        tb = t[rest].reshape(-1, BIN_FRAMES).mean(1)
        Yb = Y[:, rest].reshape(len(names), -1, BIN_FRAMES).mean(2)
        tt = np.r_[t_pre, t[first], tb]
        YY = np.c_[Y[:, :N_PRE], Y[:, first], Yb]
        m, se = YY.mean(0), YY.std(0, ddof=1) / np.sqrt(len(names))
        ax.fill_between(tt, m - se, m + se, facecolor=LINE[g], alpha=0.15, lw=0)
        ax.plot(tt, m, color=LINE[g], lw=0.35)
    ax.set_xlim(-2, 32); ax.set_ylim(*ylim)
    ax.set_xticks([0, 10, 20, 30]); ax.set_yticks(range(0, 101, 20))
    # hairline frame and tiny ticks as in the paper
    for sp in ax.spines.values():
        sp.set_linewidth(0.3); sp.set_edgecolor('#222222')
    ax.tick_params(length=0.6, width=0.3, colors='#222222', labelcolor='black')
    ax.tick_params(axis='y', labelsize=6.2, pad=4.6)
    ax.tick_params(axis='x', labelsize=5.7, pad=1.2)
    ax.set_xlabel('Time (s)', labelpad=6); ax.set_ylabel('Relative fluorescence (%)')


def curve_legend(ax, y):
    handles = [Line2D([0], [0], color=LINE[g], lw=1.2) for g in GROUPS]
    ax.legend(handles, GROUPS, loc='center', bbox_to_anchor=(0.5, y), ncol=2, fontsize=8,
              handlelength=1.4, handletextpad=0.6, columnspacing=1.0, borderaxespad=0)


def fig_frap(cells, res_names, tr):
    """A and B as separate PNGs, without panel letters. They are the left and right parts of the paper's
    Fig. 4B/C layout: placed side by side at the same height they rebuild it (FW x FH)."""
    fig = plt.figure(figsize=(SPLIT, FH))
    draw_images(fig, cells)
    save(fig, 'fig_FRAP_A_paper_style')
    fig = plt.figure(figsize=(round(FW - SPLIT, 6), FH))
    ax = ax_in(fig, round(PX0 - SPLIT, 6), PY0, PW, PH)
    draw_curve(ax, res_names, tr)
    curve_legend(ax, (BM + GH - PY0) / PH)             # legend on the line of the image grid's top edge
    save(fig, 'fig_FRAP_B_paper_style')


def stars(p):
    return '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'n.s.'


def fig_quant(per_cell, summary, tr):
    """Bars at Pre- and 0 s, then every 5 s. Pre- (mean of the 3 pre-bleach frames) and 0 s (first post-bleach
    image) are 100 % and 0 % in every cell by definition of the normalisation, so they are shown but not tested;
    the later time points are tested (Mann-Whitney U, Benjamini-Hochberg across those time points, paper_norm.py)."""
    keys = [(k, k[len('double_R'):-1]) for k in summary.parameter
            if k.startswith('double_R') and k[len('double_R'):-1].isdigit()]     # every time point in paper_norm.TIMEPOINTS
    sm = summary.set_index('parameter')
    t = tr.time_s.to_numpy()
    fixed = {'Pre-': tr[t < 0].mean(), '0': tr[t == 0].iloc[0]}      # per cell, from the plotted traces
    cols = [(None, lab) for lab in fixed] + keys
    W, H = 0.58 + 0.45 * len(cols), 1.9          # 0.45 in per time point
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.48 / W, 0.38 / H, (W - 0.58) / W, 1.254 / H])
    ax.spines[['top', 'right']].set_visible(False)
    width = 0.4
    rng = np.random.default_rng(3)
    lo = min(-5.0, np.floor(per_cell[[k for k, _ in keys]].min().min()) - 3)   # keep every dot inside the axes
    ax.set_ylim(lo, 115)
    pt = (115 - lo) / (1.254 * 72)                                        # data units per point
    for i, (k, lab) in enumerate(cols):
        tops = []
        for j, g in enumerate(GROUPS):
            sel = per_cell.group == g
            v = (fixed[lab][per_cell.name[sel]] if k is None else per_cell.loc[sel, k]).dropna().to_numpy(float)
            x = i + (j - 0.5) * width
            m, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
            ax.bar(x, m, width, color=BAR[g], edgecolor='none', zorder=1)
            if k is not None:
                ax.errorbar(x, m, yerr=se, color='#4d4d4d', lw=0.6, capsize=0, zorder=3)      # s.e.m., no caps
            ax.scatter(x + rng.uniform(-width / 5, width / 5, len(v)), v, s=4, facecolor='#666666',
                       edgecolor='#444444', lw=0.3, alpha=0.75, zorder=2)
            tops.append(max(v.max(), m + se))
        if k is None:
            continue
        top = max(tops) + 5 * pt                    # bracket tips end 3 pt above the highest dot centre or error bar
        s = stars(sm.loc[k, 'bh_p_across_timepoints'])
        ax.plot([i - width / 2, i - width / 2, i + width / 2, i + width / 2], [top - 2 * pt, top, top, top - 2 * pt],
                color='black', lw=0.8)
        ax.text(i, top + (0.2 if s != 'n.s.' else 0.7) * pt, s, ha='center', va='bottom',
                fontsize=11 if s != 'n.s.' else 7, fontweight='bold' if s != 'n.s.' else 'normal')
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([lab for _, lab in cols])
    ax.tick_params(axis='x', length=0, pad=3)
    ax.set_xlim(-0.55, len(cols) - 0.45); ax.set_yticks(range(0, 101, 20))
    ax.axhline(0, color=FRAME, lw=0.5, zorder=0.5)
    ax.set_xlabel('Time (s)'); ax.set_ylabel('Relative fluorescence (%)')
    handles = [plt.Rectangle((0, 0), 1, 1, color=BAR[g]) for g in GROUPS]
    ax.legend(handles, GROUPS, loc='lower center', bbox_to_anchor=(0.5, 0.97), ncol=2, fontsize=8,
              handlelength=1.0, handleheight=1.0, handletextpad=0.4, columnspacing=1.0)
    save(fig, 'fig_quant_paper_style')


def fig_uncorrected(res_names):
    tr = pd.read_csv(os.path.join(PS, 'paper_style_traces_uncorrected.csv'))
    W, H = PW + 0.62, PH + 0.60                     # same plot box as panel B
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.50 / W, 0.36 / H, PW / W, PH / H])
    draw_curve(ax, res_names, tr, ylim=(-15, 105))
    ax.axhline(0, color=FRAME, lw=0.3, ls=(0, (2, 2)))
    curve_legend(ax, 1 + 0.15 / PH)
    save(fig, 'figS_uncorrected_paper_style')


def fig_time(per_cell):
    acq = pd.read_csv(os.path.join(ROOT, 'acquisition_times.csv'))[['name', 'min']]
    d = per_cell.merge(acq, on='name')
    fig = plt.figure(figsize=(2.4, 1.9))
    ax = fig.add_axes([0.2, 0.2, 0.74, 0.64])
    for g in GROUPS:
        x = d[d.group == g]
        ax.scatter(x['min'], x['double_R30s'], s=6, color=LINE[g], lw=0, label=g)
    ax.set_xlabel('Acquisition time (min)'); ax.set_ylabel('Relative fluorescence at 30 s (%)')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=8, handletextpad=0.2,
              columnspacing=1.0, markerscale=1.5)
    save(fig, 'figS_time_confound')


def fig_bleach_depth():
    qc = pd.read_csv(os.path.join(ROOT, 'bleach_qc.csv'))
    from bleach_qc import MIN_DEPTH
    fig = plt.figure(figsize=(1.9, 1.9))
    ax = fig.add_axes([0.3, 0.2, 0.64, 0.64])
    ax.spines[['top', 'right']].set_visible(False)
    rng = np.random.default_rng(5)
    for i, g in enumerate(GROUPS):
        q = qc[qc.group == g]
        x = i + rng.uniform(-0.15, 0.15, len(q))
        inc = q.included.to_numpy()
        ax.scatter(x[inc], 100 * q.bleach_depth[inc], s=7, color=LINE[g], lw=0, zorder=3)
        ax.scatter(x[~inc], 100 * q.bleach_depth[~inc], s=7, facecolor='white', edgecolor=LINE[g], lw=0.6, zorder=3)
    ax.axhline(100 * MIN_DEPTH, color=FRAME, lw=0.5, ls=(0, (2, 2)))
    ax.set_xticks([0, 1]); ax.set_xticklabels(GROUPS); ax.tick_params(axis='x', length=0, pad=3)
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(30, 80)
    ax.set_ylabel('Bleach depth (%)')
    ax.text(1.6, 100 * MIN_DEPTH - 1, 'excluded below', ha='right', va='top', fontsize=6.5, color=FRAME)
    save(fig, 'figS_bleach_depth')


def preview(names):
    fig, axs = plt.subplots(len(names), len(IMAGE_TIMES), figsize=(6.2, 1.3 * len(names)), squeeze=False)
    for r, n in enumerate(names):
        c = load_cell(n)
        hi = np.percentile(c['frames'][0][c['cell'] > 0.5], 99.7)
        for k in range(len(IMAGE_TIMES)):
            axs[r][k].imshow(magenta(c['frames'][k], hi), interpolation='bilinear')
            axs[r][k].axis('off')
        axs[r][0].set_title(n, fontsize=7, loc='left')
    fig.tight_layout()
    os.makedirs(PS, exist_ok=True)
    fig.savefig(os.path.join(PS, '_preview_candidates.png'), dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    if '--preview' in sys.argv:
        preview(sys.argv[sys.argv.index('--preview') + 1:])
        sys.exit()
    per_cell = pd.read_csv(os.path.join(PS, 'paper_style_per_cell.csv'))
    summary = pd.read_csv(os.path.join(PS, 'paper_style_summary.csv'))
    tr = pd.read_csv(os.path.join(PS, 'paper_style_traces_double.csv'))
    cells = {g: load_cell(REPRESENTATIVE[g]) for g in GROUPS}
    fig_frap(cells, list(per_cell.name), tr)
    fig_quant(per_cell, summary, tr)
    fig_uncorrected(list(per_cell.name))
    fig_time(per_cell)
    fig_bleach_depth()
    with open(os.path.join(PS, 'representative_cells.json'), 'w') as fh:
        json.dump({g: dict(cell=REPRESENTATIVE[g], image_bleach_correction_factors=[round(f, 3) for f in cells[g]['factors']])
                   for g in GROUPS}, fh, indent=1)
    print('figure size (in):', round(FW, 2), round(FH, 2))
    print({g: [round(f, 3) for f in cells[g]['factors']] for g in GROUPS})
