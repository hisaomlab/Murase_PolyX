"""Fluorescence density of the bleached Hsp70 focus before the bleach, EGFP vs PolyE.

Density = mean Hsp70-mScarlet intensity per pixel inside the focus (background subtracted), in the mean of the 3
pre-bleach frames. All movies were acquired with the same detector, laser and scan settings (checked at run time
from agg_density/imaging_settings.csv), so the intensities can be compared directly between cells.

Per cell (FRAP_analysis/agg_density/agg_density_per_cell.csv):
  density          mean intensity in the focus mask - background                      (primary measure)
  core_density     mean intensity in a disc of r = 4 px (0.34 um) around the brightest point (Gaussian-smoothed,
                   sigma 1 px) within 4 px of the focus mask - background; largely independent of where the mask
                   edge lies (core_outside_mask = share of the disc outside the mask)
  p90_density      90th percentile of the focus pixels - background
  area_um2         focus area
  integrated       sum of (intensity - background) over the focus x pixel area: total Hsp70-mScarlet in the focus
  cyto_level       cytosolic level: 75th percentile of the cell pixels outside all foci (foci dilated by 2 px)
                   - background. The vacuole is dark and takes up a variable part of each cell section; the 75th
                   percentile is much less affected by it than the mean, but not entirely
  cyto_mean_level, cyto_median_level   mean / median of the same pixels - background (sensitivity analyses)
  enrichment       density / cyto_level: how much denser the focus is than the surrounding cytosol
  enrichment_meancyto, enrichment_mediancyto   density / cyto_mean_level, density / cyto_median_level
  frac_in_focus    share of the cell's background-subtracted mScarlet signal that lies in the focus
  cell_level       mean mScarlet intensity in the whole cell - background
  focus_to_cell    density / cell_level: focus density relative to the mean of the whole cell (the cell mean
                   includes the focus itself)
  gfp_level        mean EGFP / EGFP-PolyE intensity in the cell - GFP background (expression level)
  others_rfp, others_gfp   mean mScarlet / GFP intensity of the other (not bleached, not selected) cells in the
                   field - background: shows whether a difference is specific to the selected cells
  focus_pre_loss   1 - (focus signal in pre-bleach frame 3 / frame 1): bleaching by the pre-bleach imaging itself
  sat_px           focus pixels at the detector maximum (1023, 10-bit) in any pre-bleach frame
  near_sat_frac    share of focus pixels >= 900 in any pre-bleach frame (each frame is the integral of 5 scans,
                   so a pixel below 1023 can still contain saturated scans)
Masks: the cell and focus masks of extract.py (masks/*.npz; the focus is the one that was bleached).
Background: median of the pixels more than 5 px away from any cell, per frame (as in extract.py).

Statistics: EGFP vs PolyE, two-sided Mann-Whitney U. Main set = the cells of the FRAP analysis (bleach_qc.csv).
density is the primary measure (unadjusted P); the measures in SECONDARY are BH-adjusted across that family; the
measures in EXTRA are sensitivity or context measures (unadjusted P). Effect size = ratio of medians (PolyE / EGFP)
with a bootstrap 95 % CI (cells resampled within group, 10,000 times) and the rank-biserial correlation (positive:
EGFP higher). Adjusted comparison (agg_density_adjusted.csv): least squares log(density) ~ group + log(covariate)
with the cytosolic or whole-cell level as covariate; exp(group coefficient) = PolyE / EGFP density at the same
covariate level.
Sensitivity analyses (agg_density_sensitivity.csv): all cells; without the movies flagged in paper_norm.py; without
cells with saturated or near-saturated foci; EGFP limited to the time after the first movie of its slide covered by
the PolyE slide; EGFP movies acquired >= 30 min (closest in clock time to the PolyE block, as in paper_norm.py); cells
whose cytosolic level lies in the range shared by both groups.

Design caveat: each strain was imaged on its own slide (EGFP first, then PolyE), so the cell-level P values compare
two slides; a difference between them cannot be separated from a difference between cultures or slides.

Inputs : agg_density/prebleach_frames/*.npz and imaging_settings.csv (prebleach.py), masks/*.npz,
         traces/*.csv, bleach_qc.csv, acquisition_times.csv, paper_style/paper_style_per_cell.csv
Outputs: FRAP_analysis/agg_density/
"""
import os, sys, glob
import numpy as np
import pandas as pd
from scipy import ndimage as ndi, stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from skimage.segmentation import find_boundaries

sys.path.insert(0, os.path.dirname(__file__))
from paths import ROOT
from paper_norm import FLAGGED
from paper_figures import GROUPS, LINE, BAR, FRAME, FONT, stars   # also applies the figure style (Arial 8 pt)

OUT = os.path.join(ROOT, 'agg_density')
N_PRE = 3
CORE_R = 4             # px, radius of the core disc (= bleach spot ROI of extract.py)
CYTO_GAP = 2           # px, foci are dilated by this much before taking the cytoplasm
SAT = 1023             # detector maximum (10-bit)
NEAR_SAT = 900         # near-saturation level for the sensitivity analysis
N_BOOT = 10000
PRIMARY = 'density'
SECONDARY = ['core_density', 'area_um2', 'integrated', 'cyto_level', 'enrichment', 'frac_in_focus', 'gfp_level']
EXTRA = ['p90_density', 'cyto_mean_level', 'cyto_median_level', 'enrichment_meancyto', 'enrichment_mediancyto',
         'cell_level', 'focus_to_cell', 'others_rfp', 'others_gfp', 'focus_pre_loss']
SENS_MEASURES = ['density', 'core_density', 'enrichment', 'enrichment_meancyto', 'cell_level', 'focus_to_cell']
LABELS = {
    'density': 'Focus density (a.u.)',
    'core_density': 'Focus core density (a.u.)',
    'p90_density': 'Focus 90th percentile (a.u.)',
    'area_um2': 'Focus area (µm²)',
    'integrated': 'Total in focus (a.u. × µm²)',
    'cyto_level': 'Cytosol (a.u.)',
    'enrichment': 'Focus / cytosol',
    'frac_in_focus': 'Fraction of cell signal in focus',
    'cyto_mean_level': 'Cytoplasm incl. vacuole (a.u.)',
    'enrichment_meancyto': 'Focus / cytoplasm incl. vacuole',
    'gfp_level': 'GFP in cell (a.u.)',
    'cell_level': 'Whole cell (a.u.)',
    'focus_to_cell': 'Focus / whole cell',
    'others_rfp': 'Other cells, mScarlet (a.u.)',
    'others_gfp': 'Other cells, GFP (a.u.)',
}
SETTINGS_FIXED = ['rfp_detector', 'rfp_voltage', 'rfp_offset', 'rfp_gain', 'gfp_detector', 'gfp_voltage', 'gfp_offset',
                  'gfp_gain', 'laser488_power', 'laser488_transmissivity', 'laser561_power', 'laser561_transmissivity',
                  'zoom', 'bit_depth', 'scanner', 'integration', 'pinhole_um', 'pixel_um']


def check_settings():
    s = pd.read_csv(os.path.join(OUT, 'imaging_settings.csv'))
    varying = [c for c in SETTINGS_FIXED if s[c].nunique(dropna=False) != 1]   # a missing value also counts
    if varying:
        raise RuntimeError(f'imaging settings differ between movies ({varying}); intensities are not comparable')


def measure(name):
    fr = np.load(os.path.join(OUT, 'prebleach_frames', name + '.npz'))
    m = np.load(os.path.join(ROOT, 'masks', name + '.npz'))
    rfp, gfp = fr['rfp'].astype(float), fr['gfp'].astype(float)
    px = float(fr['pixel_um'])
    cells, cell_id, aggs, agg_id = m['cells'], int(m['cell_id']), m['aggs'], int(m['agg_id'])
    cell = cells == cell_id
    focus = aggs == agg_id
    if not agg_id or not focus.any():
        raise RuntimeError(f'{name}: no bleached focus in the mask file')
    all_foci = (aggs > 0) & cell
    cyto = cell & ~ndi.binary_dilation(all_foci, iterations=CYTO_GAP)
    others = (cells > 0) & ~cell
    bg_mask = ~ndi.binary_dilation(cells > 0, iterations=5)
    bg_f = np.array([np.median(f[bg_mask]) for f in rfp])
    gbg = np.mean([np.median(f[bg_mask]) for f in gfp])
    bg = bg_f.mean()
    P, G = rfp.mean(0), gfp.mean(0)

    sm = ndi.gaussian_filter(P, 1)
    search = ndi.binary_dilation(focus, iterations=CORE_R) & cell
    py, px_ = np.unravel_index(np.argmax(np.where(search, sm, -np.inf)), P.shape)
    yy, xx = np.mgrid[:P.shape[0], :P.shape[1]]
    core = ((yy - py) ** 2 + (xx - px_) ** 2 <= CORE_R ** 2) & cell

    f_sig = P[focus] - bg
    fmax = rfp.max(0)[focus]
    row = dict(
        name=name, group=name.split('_')[0],
        density=f_sig.mean(),
        core_density=P[core].mean() - bg,
        p90_density=np.percentile(P[focus], 90) - bg,
        area_um2=focus.sum() * px ** 2,
        integrated=f_sig.sum() * px ** 2,
        cyto_level=np.percentile(P[cyto], 75) - bg,
        cyto_mean_level=P[cyto].mean() - bg,
        cyto_median_level=np.median(P[cyto]) - bg,
        frac_in_focus=f_sig.sum() / (P[cell] - bg).sum(),
        cell_level=P[cell].mean() - bg,
        gfp_level=G[cell].mean() - gbg,
        others_rfp=P[others].mean() - bg if others.any() else np.nan,
        others_gfp=G[others].mean() - gbg if others.any() else np.nan,
        n_other_cells=int(len(np.unique(cells[others]))),
        focus_pre_loss=1 - (rfp[N_PRE - 1][focus].mean() - bg_f[N_PRE - 1]) / (rfp[0][focus].mean() - bg_f[0]),
        bg=bg, sat_px=int((fmax >= SAT).sum()), near_sat_frac=float((fmax >= NEAR_SAT).mean()),
        focus_px=int(focus.sum()), n_foci_in_cell=int(len(np.unique(aggs[all_foci]))), cyto_px=int(cyto.sum()),
        core_y=int(py), core_x=int(px_), core_outside_mask=float((core & ~focus).sum() / core.sum()),
    )
    row['enrichment'] = row['density'] / row['cyto_level']
    row['enrichment_meancyto'] = row['density'] / row['cyto_mean_level']
    row['enrichment_mediancyto'] = row['density'] / row['cyto_median_level']
    row['focus_to_cell'] = row['density'] / row['cell_level']
    # the focus mean must equal the pre-bleach part of the trace written by extract.py (same mask, same frames)
    tr = pd.read_csv(os.path.join(ROOT, 'traces', name + '.csv'))
    row['trace_check'] = (tr.agg_fixed[:N_PRE] - tr.bg[:N_PRE]).mean() - row['density']
    return row, dict(P=P, cell=cell, focus=focus, cyto=cyto, core=core)


def bh(p):
    return stats.false_discovery_control(np.asarray(p, float), method='bh')


def compare(d, col, seed=0):
    x = d.loc[d.group == 'EGFP', col].dropna().to_numpy(float)
    y = d.loc[d.group == 'PolyE', col].dropna().to_numpy(float)
    u = stats.mannwhitneyu(x, y, alternative='two-sided')
    rng = np.random.default_rng(seed)
    boot = np.median(rng.choice(y, (N_BOOT, len(y))), 1) / np.median(rng.choice(x, (N_BOOT, len(x))), 1)
    return dict(measure=col, n_EGFP=len(x), n_PolyE=len(y),
                EGFP_median=np.median(x), EGFP_q1=np.percentile(x, 25), EGFP_q3=np.percentile(x, 75),
                PolyE_median=np.median(y), PolyE_q1=np.percentile(y, 25), PolyE_q3=np.percentile(y, 75),
                EGFP_mean=x.mean(), EGFP_sem=x.std(ddof=1) / np.sqrt(len(x)),
                PolyE_mean=y.mean(), PolyE_sem=y.std(ddof=1) / np.sqrt(len(y)),
                ratio_PolyE_to_EGFP=np.median(y) / np.median(x),
                ratio_ci_low=np.percentile(boot, 2.5), ratio_ci_high=np.percentile(boot, 97.5),
                U=u.statistic, p=u.pvalue, rank_biserial=2 * u.statistic / (len(x) * len(y)) - 1)


def adjusted(d, covariate):
    """log(density) ~ 1 + PolyE + log(covariate), ordinary least squares."""
    y = np.log(d.density.to_numpy(float))
    g = (d.group == 'PolyE').to_numpy(float)
    X = np.column_stack([np.ones(len(d)), g, np.log(d[covariate].to_numpy(float))])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    dof = len(y) - X.shape[1]
    s2 = ((y - X @ b) ** 2).sum() / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    tc = stats.t.ppf(0.975, dof)
    p = 2 * stats.t.sf(abs(b[1] / se[1]), dof)
    return dict(covariate=covariate, n=len(y), PolyE_factor=np.exp(b[1]), ci_low=np.exp(b[1] - tc * se[1]),
                ci_high=np.exp(b[1] + tc * se[1]), p=p, covariate_slope=b[2], covariate_slope_se=se[2],
                intercept=b[0])


def subsets(d):
    slide = d['slide_min']
    window = slide[d.group == 'PolyE'].max()
    shared = (d.cyto_level >= d.groupby('group').cyto_level.transform('min').max()) & \
             (d.cyto_level <= d.groupby('group').cyto_level.transform('max').min())
    egfp = d.group == 'EGFP'
    return {
        'FRAP cells (main)': d.included,
        'all cells': pd.Series(True, index=d.index),
        'FRAP cells, without flagged movies': d.included & ~d.flagged,
        'FRAP cells, without saturated focus pixels': d.included & (d.sat_px == 0),
        f'FRAP cells, without foci with >= 5 % of pixels >= {NEAR_SAT}': d.included & (d.near_sat_frac < 0.05),
        f'FRAP cells, EGFP imaged <= {window:.1f} min after the first movie of its slide (range of PolyE)':
            d.included & (~egfp | (slide <= window)),
        'FRAP cells, EGFP movies acquired >= 30 min (closest in clock time to PolyE)':
            d.included & (~egfp | (d['min'] >= 30)),
        'FRAP cells, cytosolic level in the range shared by both groups': d.included & shared,
    }


def fmt_p(p):
    return f'{p:.2g}' if p < 0.001 or p >= 0.1 else f'{p:.3f}'


def panel(ax, d, col, p, label, rng, adjusted_p, show='stars'):
    width = 0.55
    tops = []
    for j, g in enumerate(GROUPS):
        v = d.loc[d.group == g, col].dropna().to_numpy(float)
        m, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
        ax.bar(j, m, width, color=BAR[g], edgecolor='none', zorder=1)
        ax.errorbar(j, m, yerr=se, color='#4d4d4d', lw=0.6, capsize=0, zorder=3)
        ax.scatter(j + rng.uniform(-width / 4, width / 4, len(v)), v, s=4, facecolor='#666666',
                   edgecolor='#444444', lw=0.3, alpha=0.75, zorder=2)
        tops.append(max(v.max(), m + se))
    hi = max(tops)
    ax.set_ylim(0, hi * 1.28)
    top = hi * 1.08
    ax.plot([0, 0, 1, 1], [top - hi * 0.03, top, top, top - hi * 0.03], color='black', lw=0.8)
    if show == 'p':   # lower-case italic p; 'n.s. (p = ...)' when p >= 0.05
        val = rf'$\mathit{{p}}$ = {fmt_p(p)}'
        ax.text(0.5, top + hi * 0.02, val if p < 0.05 else f'n.s. ({val})', ha='center', va='bottom', fontsize=7)
    else:
        s = stars(p)
        ax.text(0.5, top + hi * (0.0 if s != 'n.s.' else 0.02), s, ha='center', va='bottom',
                fontsize=11 if s != 'n.s.' else 7, fontweight='bold' if s != 'n.s.' else 'normal')
    ax.set_xticks([0, 1]); ax.set_xticklabels(GROUPS); ax.tick_params(axis='x', length=0, pad=3)
    ax.set_xlim(-0.6, 1.6)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_ylabel(label)
    ax.set_title(f'P = {fmt_p(p)}' + (' (BH)' if adjusted_p else ''), fontsize=6.5, pad=8)


def fig_main(d, p):
    W, H = 1.45, 1.9
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.52 / W, 0.30 / H, (W - 0.62) / W, 1.30 / H])
    panel(ax, d, PRIMARY, p, 'Hsp70 focus density (a.u.)', np.random.default_rng(3), False)
    ax.set_title('')
    fig.savefig(os.path.join(OUT, 'fig_focus_density.png'))
    plt.close(fig)


def fig_focus_cell(d, res):
    """Focus density, whole-cell level and their ratio side by side, in the style of fig_focus_density (bars =
    mean +/- s.e.m., dots = cells; above the bracket the two-sided Mann-Whitney U p value, unadjusted, as in
    agg_density_summary.csv, written as 'p = ...' or 'n.s. (p = ...)' with an italic p in the figure font)."""
    cols = [('density', 'Hsp70 focus density (a.u.)'), ('cell_level', 'Hsp70 in whole cell (a.u.)'),
            ('focus_to_cell', 'Focus / whole cell')]
    W, H = 1.45 * len(cols), 1.9
    math = {'mathtext.fontset': 'custom', 'mathtext.it': f'{FONT}:italic', 'mathtext.rm': FONT,
            'mathtext.bf': f'{FONT}:bold', 'mathtext.sf': FONT, 'mathtext.tt': FONT, 'mathtext.cal': FONT}
    with plt.rc_context(math):
        fig = plt.figure(figsize=(W, H))
        for i, (c, lab) in enumerate(cols):
            ax = fig.add_axes([(1.45 * i + 0.52) / W, 0.30 / H, 0.83 / W, 1.30 / H])
            panel(ax, d, c, res.loc[c, 'p'], lab, np.random.default_rng(3), False, show='p')
            ax.set_title('')
        fig.savefig(os.path.join(OUT, 'fig_focus_cell.png'))
        plt.close(fig)


def fig_panels(d, res, cols, stem, ncol, size):
    nrow = int(np.ceil(len(cols) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=size, squeeze=False)
    rng = np.random.default_rng(4)
    for ax in axs.ravel()[len(cols):]:
        ax.axis('off')
    for ax, c in zip(axs.ravel(), cols):
        panel(ax, d, c, res.loc[c, 'p_report'], LABELS[c], rng, c in SECONDARY)
    fig.tight_layout(w_pad=1.2, h_pad=1.0)
    fig.savefig(os.path.join(OUT, stem + '.png'))
    plt.close(fig)


def fig_scatter(d, x, y, xl, yl, stem, size=(2.4, 2.0)):
    fig = plt.figure(figsize=size)
    ax = fig.add_axes([0.22, 0.2, 0.72, 0.62])
    for g in GROUPS:
        s = d[d.group == g].dropna(subset=[x, y])
        r = stats.spearmanr(s[x], s[y])
        ax.scatter(s[x], s[y], s=7, color=LINE[g], lw=0,
                   label=f'{g} (ρ = {r.statistic:.2f}, P = {fmt_p(r.pvalue)})')
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=1, fontsize=6, handletextpad=0.2, markerscale=1.3)
    fig.savefig(os.path.join(OUT, stem + '.png'))
    plt.close(fig)


def fig_density_vs_cytosol(d, a):
    """Log-log scatter with the fitted parallel lines of the adjusted model."""
    fig = plt.figure(figsize=(2.4, 2.1))
    ax = fig.add_axes([0.22, 0.19, 0.72, 0.6])
    for g in GROUPS:
        s = d[d.group == g]
        ax.scatter(s.cyto_level, s.density, s=7, color=LINE[g], lw=0, label=g, zorder=3)
        xs = np.linspace(s.cyto_level.min(), s.cyto_level.max(), 50)
        yl = a['intercept'] + np.log(a['PolyE_factor']) * (g == 'PolyE') + a['covariate_slope'] * np.log(xs)
        ax.plot(xs, np.exp(yl), color=LINE[g], lw=0.8, zorder=2)
    ax.set_xscale('log'); ax.set_yscale('log')
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks([40, 80, 160]); ax.set_yticks([200, 400, 800])
    ax.set_xlabel('Cytosol (a.u.)'); ax.set_ylabel('Focus density (a.u.)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=7, handletextpad=0.2, markerscale=1.3)
    ax.text(0.98, 0.03, f"same cytosol: PolyE × {a['PolyE_factor']:.2f}\n"
                        f"(95 % CI {a['ci_low']:.2f}–{a['ci_high']:.2f}, P = {fmt_p(a['p'])})",
            transform=ax.transAxes, ha='right', va='bottom', fontsize=6)
    fig.savefig(os.path.join(OUT, 'figS_density_vs_cytosol.png'))
    plt.close(fig)


def fig_masks(d, imgs):
    """Every cell at the same display range (0 to the detector maximum): focus (cyan), core disc (green),
    non-focus cell region used for the cytosol level (white outline)."""
    names = list(d.name)
    ncol = 7
    nrow = int(np.ceil(len(names) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(ncol * 1.0, nrow * 1.08))
    for ax in axs.ravel():
        ax.axis('off')
    for ax, n in zip(axs.ravel(), names):
        im = imgs[n]
        ys, xs = np.where(im['cell'])
        sl = (slice(max(ys.min() - 3, 0), ys.max() + 4), slice(max(xs.min() - 3, 0), xs.max() + 4))
        ax.imshow(im['P'][sl], cmap='magma', vmin=0, vmax=SAT, interpolation='nearest')
        ax.contour(find_boundaries(im['cyto'])[sl], [0.5], colors='w', linewidths=0.3)
        ax.contour(im['focus'][sl], [0.5], colors='c', linewidths=0.5)
        ax.contour(im['core'][sl], [0.5], colors='lime', linewidths=0.5)
        r = d.set_index('name').loc[n]
        ax.set_title(f"{n}{'' if r.included else ' (excl.)'}\n{r.density:.0f} a.u.", fontsize=5, pad=1.5,
                     color='black' if r.included else '#888888')
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(OUT, 'figS_focus_masks.png'), dpi=200)
    plt.close(fig)


def main():
    names = sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(OUT, 'prebleach_frames', '*.npz')))
    if not names:
        sys.exit(f'No pre-bleach frames in {OUT}/prebleach_frames; run frap/prebleach.py with the raw movies first.')
    check_settings()
    rows, imgs = [], {}
    for n in names:
        r, im = measure(n)
        rows.append(r); imgs[n] = im
    d = pd.DataFrame(rows)
    worst = d.trace_check.abs().max()
    if worst > 1e-3:
        raise RuntimeError(f'focus density differs from traces/*.csv by up to {worst:.3g}')
    qc = pd.read_csv(os.path.join(ROOT, 'bleach_qc.csv'))[['name', 'included']]
    acq = pd.read_csv(os.path.join(ROOT, 'acquisition_times.csv'))[['name', 'min']]
    d = d.merge(qc, on='name', validate='1:1').merge(acq, on='name', validate='1:1')
    d['slide_min'] = d['min'] - d.groupby('group')['min'].transform('min')   # minutes after the first movie of the slide
    frap = pd.read_csv(os.path.join(ROOT, 'paper_style', 'paper_style_per_cell.csv'))
    d = d.merge(frap[['name', 'double_R30s', 'double_plateau']], on='name', how='left', validate='1:1')
    d['flagged'] = d.name.isin(FLAGGED)
    if len(d) != len(names):
        raise RuntimeError('rows lost or duplicated while merging the tables')
    d.drop(columns='trace_check').to_csv(os.path.join(OUT, 'agg_density_per_cell.csv'), index=False, float_format='%.6g')

    main_set = d[d.included]
    res = pd.DataFrame([compare(main_set, c) for c in [PRIMARY] + SECONDARY + EXTRA]).set_index('measure')
    res['p_bh_secondary'] = np.nan
    res.loc[SECONDARY, 'p_bh_secondary'] = bh(res.loc[SECONDARY, 'p'])
    res['p_report'] = res.p_bh_secondary.fillna(res.p)
    res['role'] = ['primary'] + ['secondary'] * len(SECONDARY) + ['sensitivity/context'] * len(EXTRA)
    res.to_csv(os.path.join(OUT, 'agg_density_summary.csv'), float_format='%.6g')

    adj = pd.DataFrame([adjusted(main_set, c) for c in ['cyto_level', 'cell_level']])
    adj.to_csv(os.path.join(OUT, 'agg_density_adjusted.csv'), index=False, float_format='%.6g')

    sens = []
    for label, sel in subsets(d).items():
        for c in SENS_MEASURES:
            sens.append(dict(subset=label, **compare(d[sel], c)))
    pd.DataFrame(sens).to_csv(os.path.join(OUT, 'agg_density_sensitivity.csv'), index=False, float_format='%.6g')

    cor = []
    for g in GROUPS + ['pooled']:
        s = main_set if g == 'pooled' else main_set[main_set.group == g]
        for x, y in [('density', 'double_R30s'), ('density', 'double_plateau'), ('enrichment', 'double_R30s'),
                     ('density', 'slide_min'), ('enrichment', 'slide_min'), ('density', 'gfp_level'),
                     ('density', 'cyto_level'), ('enrichment', 'cyto_level')]:
            r = stats.spearmanr(s[x], s[y])
            cor.append(dict(group=g, x=x, y=y, n=len(s), spearman_rho=r.statistic, p=r.pvalue))
    pd.DataFrame(cor).to_csv(os.path.join(OUT, 'agg_density_correlations.csv'), index=False, float_format='%.6g')

    fig_main(main_set, res.loc[PRIMARY, 'p'])
    fig_focus_cell(main_set, res)
    fig_panels(main_set, res, [PRIMARY] + SECONDARY, 'figS_focus_measures', 4, (6.4, 3.6))
    fig_panels(main_set, res, ['cell_level', 'others_rfp', 'others_gfp'], 'figS_slide_wide_levels', 3, (4.8, 1.8))
    fig_density_vs_cytosol(main_set, adj.iloc[0])
    fig_scatter(main_set, 'density', 'double_R30s', 'Focus density (a.u.)', 'Relative fluorescence at 30 s (%)',
                'figS_density_vs_recovery')
    fig_scatter(main_set, 'slide_min', 'density', 'Time after first movie of the slide (min)',
                'Focus density (a.u.)', 'figS_density_vs_time')
    fig_masks(d, imgs)

    show = res.loc[:, ['n_EGFP', 'n_PolyE', 'EGFP_median', 'PolyE_median', 'ratio_PolyE_to_EGFP',
                       'ratio_ci_low', 'ratio_ci_high', 'p', 'p_bh_secondary']]
    print(show.to_string(float_format=lambda v: f'{v:.4g}'))
    print(adj.to_string(float_format=lambda v: f'{v:.4g}'))


if __name__ == '__main__':
    main()
