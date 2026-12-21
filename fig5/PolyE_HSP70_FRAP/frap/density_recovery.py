"""How the pre-bleach density of the bleached Hsp70 focus relates to its FRAP recovery (exploratory).

Questions
  Q1  Within each strain, do denser foci recover differently? (primary: Spearman rho between focus density and the
      relative fluorescence at 30 s, R30, in each strain)
  Q2  Does that relation differ between EGFP and PolyE?
  Q3  How much of the lower recovery of PolyE could its lower focus density account for?

Recovery = double-normalised relative fluorescence of the bleached spot (paper_norm.py: 0 % = first post-bleach image,
100 % = pre-bleach), R(t) = mean over 0.5 s centred on t. Density measures from agg_density.py
(agg_density_per_cell.csv). Main set = the cells of the FRAP analysis (bleach_qc.csv): 16 EGFP, 15 PolyE.

Outputs (FRAP_analysis/density_recovery/)
  correlations.csv       Spearman rho (bootstrap 95 % CI: cells resampled with replacement, 20,000 times; permutation
                         P, 20,000 permutations) for every pair of a focus/cell measure and a recovery measure, per
                         strain; BH-adjusted across the grid of each strain (q). density x R30 is the primary pair.
                         t-half exists only for cells with an acceptable single-exponential fit (paper_norm.py), which
                         leaves out the cells that barely recovered, so its correlations are conditional on recovery.
  pooled_correlations.csv  both strains together (n = 31), density x R5, R10, ..., R30 and the plateau: Spearman rho
                         (bootstrap CI with cells resampled within each strain; permutation P), BH-adjusted across the
                         6 time points (q); and the strain-adjusted rho (partial Spearman controlling for strain = ranks
                         centred within each strain; P from permutations within each strain). The pooled rho mixes the
                         difference between the strains (PolyE has both lower density and lower recovery, and the two
                         strains were imaged on different slides at different times) with the relation within strains;
                         the strain-adjusted rho keeps only the latter
  rho_over_time.csv      rho between density and R(t), t = 0.5 ... 30 s, per strain, for three versions of R(t):
                         double-normalised (main), the spot trace alone (no whole-cell normalisation), and normalised to
                         the unbleached other cells in the field instead of the bleached cell; and, for the main version,
                         the pooled and the strain-adjusted rho (group = pooled / strain-adjusted)
  group_difference.csv   rho(EGFP) - rho(PolyE): bootstrap CI and two-sided bootstrap tail P (100,000 resamples per
                         strain, independent seeds), Fisher z with the Spearman variance 1.06 / (n - 3), group-label
                         permutation P, and the same without the two lowest-density PolyE cells
  interaction_model.csv  least squares R30 ~ PolyE + z + PolyE x z, z = standardised log density (HC3 standard errors)
  adjusted_group.csv     PolyE - EGFP difference in mean R30 (percentage points, HC3): unadjusted; adjusted for log
                         density, log core density, log cytosol, enrichment, bleach depth, time on the slide or clock
                         time; from the interaction model at the PolyE and the EGFP median density; the density
                         contribution implied by a slope shared by both strains; and the cells inside the density range
                         shared by both strains (mean difference with HC3 CI, and Mann-Whitney U)
  partial.csv            partial Spearman rho of density x R30 within each strain, controlling for the cytosolic level,
                         the GFP level, the focus area, the bleach depth or the time on the slide (within a strain,
                         clock time and time on the slide differ only by a constant)
  robustness.csv         density x R30 rho per strain under other choices (permutation P unless stated): without
                         flagged movies, without the two lowest-density PolyE cells, all cells (including the 4 with
                         shallow bleaching), spot trace alone, normalised to unbleached cells, core density, plateau of
                         the fit, Kendall tau (scipy P), and leave-one-out / leave-two-out ranges
  figures                figS_dr_scatter (R30, per strain and pooled), figS_dr_scatter_pooled (R5-R30, pooled),
                         figS_dr_rho_time, figS_dr_median_split, figS_dr_heatmap, figS_dr_matched

With n = 15-16 per strain, a two-sided test at 0.05 has 80 % power only for |rho| of about 0.68 or more, so a missing
correlation is not evidence of no correlation. Each strain was imaged on its own slide, one after the other.
"""
import os, sys, itertools
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from paths import ROOT
from paper_norm import per_cell, FLAGGED, WIN
from paper_figures import GROUPS, LINE, FRAME, BIN_FRAMES

OUT = os.path.join(ROOT, 'density_recovery')
N_BOOT = 20000
N_BOOT_DIFF = 100000
N_PERM = 20000
X_MEASURES = ['density', 'core_density', 'enrichment', 'cyto_level', 'area_um2', 'integrated', 'gfp_level',
              'bleach_depth']
Y_MEASURES = ['double_R5s', 'double_R10s', 'double_R15s', 'double_R20s', 'double_R25s', 'double_R30s',
              'double_plateau', 'double_t_half_s']
XLAB = {'density': 'Focus density', 'core_density': 'Focus core density', 'enrichment': 'Focus / cytosol',
        'cyto_level': 'Cytosol', 'area_um2': 'Focus area', 'integrated': 'Total in focus', 'gfp_level': 'GFP in cell',
        'bleach_depth': 'Bleach depth'}
YLAB = {f'double_R{t}s': f'R{t}' for t in (5, 10, 15, 20, 25, 30)} | {'double_plateau': 'Plateau',
                                                                       'double_t_half_s': 't½'}
PRIMARY = ('density', 'double_R30s')
TIMEPOINTS = (5, 10, 15, 20, 25, 30)
POOLED_Y = [f'double_R{t}s' for t in TIMEPOINTS] + ['double_plateau']
LOWEST_POLYE = ['PolyE_0002', 'PolyE_0003']     # the two lowest-density PolyE foci (also the two highest R30)
VERSIONS_T = {'double': 'double-normalised (main)', 'spot': 'spot trace alone', 'others': 'normalised to unbleached cells'}


def load():
    dens = pd.read_csv(os.path.join(ROOT, 'agg_density', 'agg_density_per_cell.csv'))
    frap, curves, t = per_cell(include_all=True)
    dens = dens.drop(columns=[c for c in dens.columns if c in frap.columns and c not in ('name', 'group')])
    oth, oth_curves, _ = per_cell(variant='others_ref', include_all=True)
    oth = oth[['name', 'double_R30s']].rename(columns={'double_R30s': 'others_ref_R30s'})
    qc = pd.read_csv(os.path.join(ROOT, 'bleach_qc.csv'))[['name', 'bleach_depth', 'cell_loss']]
    d = dens.merge(frap.drop(columns='group'), on='name', validate='1:1').merge(qc, on='name', validate='1:1')
    d = d.merge(oth, on='name', how='left', validate='1:1')
    if len(d) != len(dens):
        raise RuntimeError('cells lost while merging the density and FRAP tables')
    traces = {'double': curves['double'], 'spot': curves['uncorrected'], 'others': oth_curves['double']}
    return d, traces, t


# ---------- statistics ----------

def _pearson_rows(a, b):
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))


def boot_rho(x, y, n_boot, seed):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), (n_boot, len(x)))
    r = _pearson_rows(stats.rankdata(x[idx], axis=1), stats.rankdata(y[idx], axis=1))
    return r[np.isfinite(r)]


def perm_p(x, y, seed):
    rng = np.random.default_rng(seed + 7919)
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    obs = abs(rx @ ry)
    perms = np.argsort(rng.random((N_PERM, len(x))), axis=1)
    null = np.abs(ry[perms] @ rx)
    return (1 + (null >= obs - 1e-9).sum()) / (N_PERM + 1)


def spearman(x, y, seed=0, n_boot=N_BOOT):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    boot = boot_rho(x, y, n_boot, seed)
    return dict(n=len(x), rho=stats.spearmanr(x, y).statistic, ci_low=np.percentile(boot, 2.5),
                ci_high=np.percentile(boot, 97.5), p=perm_p(x, y, seed)), boot


def pooled_spearman(x, y, g, seed=0, n_boot=N_BOOT):
    """Both strains together. rho with a bootstrap CI (cells resampled within each strain, so each resample keeps
    16 EGFP and 15 PolyE cells) and a permutation P; and the strain-adjusted rho: the correlation of the ranks after
    centring them within each strain (= partial Spearman controlling for strain), with a P from permutations of y
    within each strain."""
    x, y, g = np.asarray(x, float), np.asarray(y, float), np.asarray(g)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, g = x[ok], y[ok], g[ok]
    rng = np.random.default_rng(seed)
    groups = [np.where(g == k)[0] for k in np.unique(g)]
    idx = np.concatenate([gi[rng.integers(0, len(gi), (n_boot, len(gi)))] for gi in groups], axis=1)
    boot = _pearson_rows(stats.rankdata(x[idx], axis=1), stats.rankdata(y[idx], axis=1))
    boot = boot[np.isfinite(boot)]
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    cx, cy = rx.copy(), ry.copy()
    for gi in groups:
        cx[gi] -= cx[gi].mean(); cy[gi] -= cy[gi].mean()
    adj = (cx @ cy) / np.sqrt((cx @ cx) * (cy @ cy))
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        pc = cy.copy()
        for gi in groups:
            pc[gi] = cy[rng.permutation(gi)]
        null[i] = (cx @ pc) / np.sqrt((cx @ cx) * (pc @ pc))
    adj_boot = []
    for row in idx[:4000]:
        a, b, gg = stats.rankdata(x[row]), stats.rankdata(y[row]), g[row]
        for k in np.unique(gg):
            a[gg == k] -= a[gg == k].mean(); b[gg == k] -= b[gg == k].mean()
        den = np.sqrt((a @ a) * (b @ b))
        if den > 0:
            adj_boot.append((a @ b) / den)
    return dict(n=len(x), rho=stats.spearmanr(x, y).statistic, ci_low=np.percentile(boot, 2.5),
                ci_high=np.percentile(boot, 97.5), p=perm_p(x, y, seed),
                strain_adjusted_rho=adj, adj_ci_low=np.percentile(adj_boot, 2.5),
                adj_ci_high=np.percentile(adj_boot, 97.5),
                adj_p=(1 + (np.abs(null) >= abs(adj) - 1e-9).sum()) / (N_PERM + 1))


def partial_spearman(x, y, z):
    """Spearman correlation of x and y after removing the linear effect of the ranks of z from both ranks."""
    d = pd.DataFrame(dict(x=x, y=y, z=z)).dropna()
    R = d.rank()
    Z = np.column_stack([np.ones(len(R)), R.z])
    res = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    r = stats.pearsonr(res(R.x.to_numpy()), res(R.y.to_numpy())).statistic
    dof = len(d) - 3
    t = r * np.sqrt(dof / (1 - r ** 2))
    return dict(n=len(d), partial_rho=r, p=2 * stats.t.sf(abs(t), dof))


def ols_hc3(y, X, names):
    """Least squares with HC3 standard errors; returns the coefficient table and the HC3 covariance."""
    y, X = np.asarray(y, float), np.asarray(X, float)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ b
    XtXi = np.linalg.inv(X.T @ X)
    h = np.einsum('ij,jk,ik->i', X, XtXi, X)
    cov = XtXi @ ((X * (e / (1 - h))[:, None] ** 2).T @ X) @ XtXi
    se = np.sqrt(np.diag(cov))
    dof = len(y) - X.shape[1]
    tc = stats.t.ppf(0.975, dof)
    tab = pd.DataFrame(dict(term=names, coef=b, se_hc3=se, ci_low=b - tc * se, ci_high=b + tc * se,
                            p=2 * stats.t.sf(np.abs(b / se), dof)))
    return tab, cov, dof


def contrast(b, cov, dof, w):
    w = np.asarray(w, float)
    est, se = w @ b, np.sqrt(w @ cov @ w)
    tc = stats.t.ppf(0.975, dof)
    return est, est - tc * se, est + tc * se, 2 * stats.t.sf(abs(est / se), dof)


# ---------- analyses ----------

def correlations(m):
    rows = []
    for k, g in enumerate(GROUPS):
        s = m[m.group == g]
        for i, x in enumerate(X_MEASURES):
            for j, y in enumerate(Y_MEASURES):
                r, _ = spearman(s[x], s[y], seed=10000 * k + 100 * i + j)
                rows.append(dict(group=g, x=x, y=y, **r))
    c = pd.DataFrame(rows)
    c['q_bh_within_group'] = np.nan
    for g in GROUPS:
        sel = c.group == g
        c.loc[sel, 'q_bh_within_group'] = stats.false_discovery_control(c.loc[sel, 'p'], method='bh')
    c['primary'] = (c.x == PRIMARY[0]) & (c.y == PRIMARY[1])
    c['note'] = np.where(c.y == 'double_t_half_s', 'only cells with an acceptable fit (conditional on recovery)', '')
    return c


def pooled_correlations(m, corr):
    rows = []
    for j, y in enumerate(POOLED_Y):
        r = pooled_spearman(m.density, m[y], m.group, seed=300 + j)
        row = dict(y=y, **r)
        for g in GROUPS:
            row[f'rho_{g}'] = corr.loc[(corr.group == g) & (corr.x == 'density') & (corr.y == y), 'rho'].iloc[0]
        rows.append(row)
    pc = pd.DataFrame(rows)
    tp = pc.y.isin([f'double_R{t}s' for t in TIMEPOINTS])
    pc.loc[tp, 'q_bh_timepoints'] = stats.false_discovery_control(pc.loc[tp, 'p'], method='bh')
    pc.loc[tp, 'adj_q_bh_timepoints'] = stats.false_discovery_control(pc.loc[tp, 'adj_p'], method='bh')
    return pc


def rho_over_time(m, traces, t):
    times = np.round(np.arange(0.5, 30.01, 0.5), 2)
    post = t >= 0
    rows = []
    for v, cur in traces.items():
        for k, g in enumerate(GROUPS):
            s = m[(m.group == g) & m.name.isin(cur.keys())]
            for tt in times:
                w = post & (np.abs(t - tt) <= WIN / 2)
                y = np.array([cur[n][w].mean() for n in s.name])
                r, _ = spearman(s.density, y, seed=int(tt * 10) + 1000 * k, n_boot=4000 if v != 'double' else N_BOOT)
                rows.append(dict(version=v, group=g, time_s=tt, **r))
    cur = traces['double']
    for tt in times:
        w = post & (np.abs(t - tt) <= WIN / 2)
        y = np.array([cur[n][w].mean() for n in m.name])
        on_grid = tt in TIMEPOINTS          # same seed and resamples as pooled_correlations, so the values agree
        r = pooled_spearman(m.density, y, m.group, seed=300 + TIMEPOINTS.index(tt) if on_grid else int(tt * 10) + 5000,
                            n_boot=N_BOOT if on_grid else 4000)
        rows.append(dict(version='double', group='pooled', time_s=tt, n=r['n'], rho=r['rho'], ci_low=r['ci_low'],
                         ci_high=r['ci_high'], p=r['p']))
        rows.append(dict(version='double', group='strain-adjusted', time_s=tt, n=r['n'], rho=r['strain_adjusted_rho'],
                         ci_low=r['adj_ci_low'], ci_high=r['adj_ci_high'], p=r['adj_p']))
    return pd.DataFrame(rows)


def group_difference(m):
    x, y = PRIMARY

    def diff_stats(data, label):
        e, p = data[data.group == 'EGFP'], data[data.group == 'PolyE']
        a, be = spearman(e[x], e[y], seed=11, n_boot=N_BOOT_DIFF)
        b, bp = spearman(p[x], p[y], seed=23, n_boot=N_BOOT_DIFF)
        k = min(len(be), len(bp))
        dboot = be[:k] - bp[:k]
        z = (np.arctanh(a['rho']) - np.arctanh(b['rho'])) / np.sqrt(1.06 / (a['n'] - 3) + 1.06 / (b['n'] - 3))
        # group-label permutation: reassign the strain labels, keep the group sizes
        rng = np.random.default_rng(5)
        xs, ys, gs = data[x].to_numpy(float), data[y].to_numpy(float), (data.group == 'EGFP').to_numpy()
        obs = a['rho'] - b['rho']
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            gp = rng.permutation(gs)
            null[i] = stats.spearmanr(xs[gp], ys[gp]).statistic - stats.spearmanr(xs[~gp], ys[~gp]).statistic
        return dict(data=label, n_EGFP=a['n'], n_PolyE=b['n'], rho_EGFP=a['rho'], rho_PolyE=b['rho'], difference=obs,
                    ci_low=np.percentile(dboot, 2.5), ci_high=np.percentile(dboot, 97.5),
                    p_boot_two_sided=2 * min((dboot <= 0).mean(), (dboot >= 0).mean()),
                    fisher_z=z, p_fisher=2 * stats.norm.sf(abs(z)),
                    p_label_permutation=(1 + (np.abs(null) >= abs(obs) - 1e-9).sum()) / (N_PERM + 1))

    gd = pd.DataFrame([diff_stats(m, 'FRAP cells (main)'),
                       diff_stats(m[~m.name.isin(LOWEST_POLYE)], 'without PolyE_0002 and PolyE_0003')])
    ld = np.log(m.density)
    zd = (ld - ld.mean()) / ld.std(ddof=1)
    g = (m.group == 'PolyE').astype(float)
    X = np.column_stack([np.ones(len(m)), g, zd, g * zd])
    tab, cov, dof = ols_hc3(m[y], X, ['intercept (EGFP, mean log density)', 'PolyE',
                                      'z log density (EGFP slope)', 'PolyE x z log density'])
    return gd, tab, (tab.coef.to_numpy(), cov, dof, ld.mean(), ld.std(ddof=1))


def adjusted_group(m, inter):
    y = m.double_R30s
    g = (m.group == 'PolyE').astype(float)
    covs = {'none': None, 'log density': np.log(m.density), 'log core density': np.log(m.core_density),
            'log cytosol': np.log(m.cyto_level), 'enrichment': m.enrichment, 'bleach depth': m.bleach_depth,
            'minutes after the first movie of the slide': m.slide_min,
            'clock time (min; the strains do not overlap in time)': m['min']}
    rows = []
    for k, c in covs.items():
        X = np.column_stack([np.ones(len(m)), g] + ([] if c is None else [np.asarray(c, float)]))
        tab, _, _ = ols_hc3(y, X, ['intercept', 'PolyE'] + ([] if c is None else [k]))
        r = tab.set_index('term').loc['PolyE']
        rows.append(dict(estimate=f'mean difference, adjusted for {k}' if c is not None else 'mean difference, unadjusted',
                         PolyE_minus_EGFP_R30=r.coef, ci_low=r.ci_low, ci_high=r.ci_high, p=r.p))
    b, cov, dof, mu, sd = inter
    for lab, dens in [('PolyE', m.loc[m.group == 'PolyE', 'density'].median()),
                      ('EGFP', m.loc[m.group == 'EGFP', 'density'].median())]:
        z = (np.log(dens) - mu) / sd
        est, lo, hi, p = contrast(b, cov, dof, [0, 1, 0, z])
        rows.append(dict(estimate=f'interaction model: difference at the {lab} median density ({dens:.0f} a.u.)',
                         PolyE_minus_EGFP_R30=est, ci_low=lo, ci_high=hi, p=p))
    # density contribution implied by one slope shared by both strains
    l2 = np.log2(m.density)
    tab, _, _ = ols_hc3(y, np.column_stack([np.ones(len(m)), g, l2]), ['intercept', 'PolyE', 'log2 density'])
    sl = tab.set_index('term').loc['log2 density']
    dl2 = l2[g == 1].mean() - l2[g == 0].mean()
    lo_, hi_ = sorted([sl.ci_low * dl2, sl.ci_high * dl2])
    rows.append(dict(estimate=f'part of the difference implied by density under a shared slope '
                              f'({sl.coef:.1f} points per doubling x {dl2:.2f} doublings)',
                     PolyE_minus_EGFP_R30=sl.coef * dl2, ci_low=lo_, ci_high=hi_, p=sl.p))
    lo = max(m.loc[m.group == gg, 'density'].min() for gg in GROUPS)
    hi = min(m.loc[m.group == gg, 'density'].max() for gg in GROUPS)
    ov = m[(m.density >= lo) & (m.density <= hi)]
    e, p_ = ov.loc[ov.group == 'EGFP'], ov.loc[ov.group == 'PolyE']
    tab, _, _ = ols_hc3(ov.double_R30s, np.column_stack([np.ones(len(ov)), (ov.group == 'PolyE').astype(float)]),
                        ['intercept', 'PolyE'])
    r = tab.set_index('term').loc['PolyE']
    rows.append(dict(estimate=f'cells with density {lo:.0f}-{hi:.0f} a.u. only (EGFP n = {len(e)}, PolyE n = {len(p_)}; '
                              f'median density {e.density.median():.0f} vs {p_.density.median():.0f})',
                     PolyE_minus_EGFP_R30=r.coef, ci_low=r.ci_low, ci_high=r.ci_high, p=r.p,
                     median_difference=p_.double_R30s.median() - e.double_R30s.median(),
                     p_mannwhitney=stats.mannwhitneyu(e.double_R30s, p_.double_R30s, alternative='two-sided').pvalue))
    return pd.DataFrame(rows), (lo, hi)


def partial(m):
    rows = []
    for g in GROUPS:
        s = m[m.group == g]
        for z in ['cyto_level', 'gfp_level', 'area_um2', 'bleach_depth', 'slide_min']:
            rows.append(dict(group=g, controlling_for=z, **partial_spearman(s.density, s.double_R30s, s[z])))
    return pd.DataFrame(rows)


def robustness(d, m):
    rows = []

    def add(label, data, x='density', y='double_R30s', kendall=False):
        for k, g in enumerate(GROUPS):
            s = data[data.group == g][[x, y]].dropna()
            if kendall:
                r = stats.kendalltau(s[x], s[y])
                rows.append(dict(variant=label + ' (scipy P)', group=g, n=len(s), rho=r.statistic, p=r.pvalue))
            else:
                r, _ = spearman(s[x], s[y], seed=500 + k, n_boot=2000)
                rows.append(dict(variant=label, group=g, n=len(s), rho=r['rho'], p=r['p']))

    add('main (FRAP cells)', m)
    add('without flagged movies', m[~m.name.isin(FLAGGED)])
    add('without PolyE_0002 and PolyE_0003 (the two lowest-density PolyE foci)', m[~m.name.isin(LOWEST_POLYE)])
    add('all cells (incl. 4 with bleach depth < 50 %)', d)
    add('spot trace alone, no whole-cell normalisation (uncorrected R30)', m, y='uncorrected_R30s')
    add('normalised to the unbleached other cells instead of the bleached cell', m, y='others_ref_R30s')
    add('core density instead of density', m, x='core_density')
    add('plateau of the single-exponential fit instead of R30', m, y='double_plateau')
    add('Kendall tau instead of Spearman rho', m, kendall=True)
    for g in GROUPS:
        s = m[m.group == g].reset_index(drop=True)
        full = stats.spearmanr(s.density, s.double_R30s).statistic
        loo = np.array([stats.spearmanr(s.density.drop(i), s.double_R30s.drop(i)).statistic for i in s.index])
        worst = s.name.iloc[int(np.argmax(np.abs(loo - full)))]
        rows.append(dict(variant=f'leave one cell out: rho range (most influential: {worst})', group=g,
                         n=len(s) - 1, rho_min=loo.min(), rho_max=loo.max()))
        l2 = [stats.spearmanr(s.density.drop(list(c)), s.double_R30s.drop(list(c)))
              for c in itertools.combinations(s.index, 2)]
        r2 = np.array([r.statistic for r in l2])
        rows.append(dict(variant='leave two cells out: rho range and share of pairs with P < 0.05 (scipy P)',
                         group=g, n=len(s) - 2, rho_min=r2.min(), rho_max=r2.max(),
                         share_p_below_005=np.mean([r.pvalue < 0.05 for r in l2])))
    return pd.DataFrame(rows)


# ---------- figures ----------

def fmt_p(p):
    return f'{p:.2g}' if p < 0.001 else f'{p:.3f}' if p < 0.1 else f'{p:.2f}'


def log_x(ax, ticks):
    ax.set_xscale('log')
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xticks(ticks)


def fig_scatter(m, corr, pc):
    fig = plt.figure(figsize=(2.7, 2.6))
    ax = fig.add_axes([0.2, 0.16, 0.74, 0.52])
    for g in GROUPS:
        s = m[m.group == g]
        r = corr[(corr.group == g) & corr.primary].iloc[0]
        ax.scatter(s.density, s.double_R30s, s=8, color=LINE[g], lw=0, zorder=3,
                   label=f'{g}: ρ = {r.rho:.2f} [{r.ci_low:.2f}, {r.ci_high:.2f}], P = {fmt_p(r.p)}')
        ts = stats.theilslopes(s.double_R30s, np.log(s.density))
        xs = np.linspace(s.density.min(), s.density.max(), 50)
        ax.plot(xs, ts.intercept + ts.slope * np.log(xs), color=LINE[g], lw=0.8, zorder=2)
    r = pc.set_index('y').loc['double_R30s']
    ts = stats.theilslopes(m.double_R30s, np.log(m.density))
    xs = np.linspace(m.density.min(), m.density.max(), 50)
    ax.plot(xs, ts.intercept + ts.slope * np.log(xs), color='black', lw=0.8, ls=(0, (3, 1.5)), zorder=2,
            label=f'All: ρ = {r.rho:.2f} [{r.ci_low:.2f}, {r.ci_high:.2f}], P = {fmt_p(r.p)}\n'
                  f'strain-adjusted ρ = {r.strain_adjusted_rho:.2f}, P = {fmt_p(r.adj_p)}')
    log_x(ax, [200, 300, 400, 600])
    ax.set_xlabel('Focus density (a.u., log scale)'); ax.set_ylabel('Relative fluorescence at 30 s (%)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), fontsize=5.0, handletextpad=0.3, markerscale=1.2,
              handlelength=1.6)
    fig.savefig(os.path.join(OUT, 'figS_dr_scatter.png'))
    plt.close(fig)


def fig_scatter_pooled(m, pc):
    """Density vs R(t) at 5-30 s in one row with a common y axis, both strains together; black line = Theil-Sen fit
    to all cells (no per-strain lines). Title: time and the all-cell Spearman rho with its permutation P (the CI, the
    BH q and the strain-adjusted rho are in pooled_correlations.csv)."""
    fig, axs = plt.subplots(1, len(TIMEPOINTS), figsize=(8.4, 2.05), sharey=True)
    sm = pc.set_index('y')
    for k, (ax, tt) in enumerate(zip(axs, TIMEPOINTS)):
        y = f'double_R{tt}s'
        r = sm.loc[y]
        for g in GROUPS:
            s = m[m.group == g]
            ax.scatter(s.density, s[y], s=7, color=LINE[g], lw=0, zorder=3, label=g)
        ts = stats.theilslopes(m[y], np.log(m.density))
        xs = np.linspace(m.density.min(), m.density.max(), 50)
        ax.plot(xs, ts.intercept + ts.slope * np.log(xs), color='black', lw=0.8, zorder=2)
        log_x(ax, [200, 400, 600])
        ax.set_title(f'{tt} s\nρ = {r.rho:.2f}, P = {fmt_p(r.p)}', fontsize=6.5, pad=3, linespacing=1.3)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=6)
        if k == 0:
            ax.set_ylabel('Relative fluorescence (%)')
            ax.legend(loc='upper left', fontsize=6, handletextpad=0.1, markerscale=1.3, borderaxespad=0.2)
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=0.4)
    x0, x1 = axs[0].get_position().x0, axs[-1].get_position().x1
    fig.text((x0 + x1) / 2, 0.025, 'Focus density (a.u., log scale)', ha='center', va='bottom', fontsize=8)
    fig.savefig(os.path.join(OUT, 'figS_dr_scatter_pooled.png'))
    plt.close(fig)


def fig_rho_time(rt):
    fig, axs = plt.subplots(1, 3, figsize=(6.6, 2.0), sharey=True)
    styles = {'double': dict(lw=1.1, ls='-'), 'spot': dict(lw=0.8, ls=(0, (3, 1.5))),
              'others': dict(lw=0.8, ls=(0, (1, 1)))}
    ax = axs[2]
    for g, col, ls in [('pooled', 'black', '-'), ('strain-adjusted', '#777777', (0, (3, 1.5)))]:
        s = rt[(rt.group == g) & (rt.version == 'double')]
        if g == 'pooled':
            ax.fill_between(s.time_s, s.ci_low, s.ci_high, color=col, alpha=0.12, lw=0)
        else:
            ax.plot(s.time_s, s.ci_low, color=col, lw=0.4, ls=(0, (1, 1)))
            ax.plot(s.time_s, s.ci_high, color=col, lw=0.4, ls=(0, (1, 1)))
        ax.plot(s.time_s, s.rho, color=col, lw=1.0, ls=ls,
                label='all cells (shading: 95 % CI)' if g == 'pooled' else 'strain-adjusted (dotted: 95 % CI)')
    ax.axhline(0, color=FRAME, lw=0.5, ls=(0, (2, 2)))
    ax.set_xlim(0, 30.5); ax.set_title('Both strains (n = 31)', fontsize=7, pad=2); ax.set_xlabel('Time (s)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='upper right', fontsize=5, handlelength=2.2)
    for ax, g in zip(axs[:2], GROUPS):
        for v, st in styles.items():
            s = rt[(rt.group == g) & (rt.version == v)]
            if v == 'double':
                ax.fill_between(s.time_s, s.ci_low, s.ci_high, color=LINE[g], alpha=0.18, lw=0)
            ax.plot(s.time_s, s.rho, color=LINE[g] if v == 'double' else '#333333', label=VERSIONS_T[v], **st)
        ax.axhline(0, color=FRAME, lw=0.5, ls=(0, (2, 2)))
        ax.set_ylim(-1, 1); ax.set_xlim(0, 30.5)
        ax.set_title(g, fontsize=7, pad=2)
        ax.set_xlabel('Time (s)')
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].set_ylabel('ρ (focus density vs recovery)')
    axs[1].legend(loc='upper right', fontsize=5, handlelength=2.2)
    axs[0].set_ylim(-1, 1)
    fig.tight_layout(w_pad=0.6)
    fig.savefig(os.path.join(OUT, 'figS_dr_rho_time.png'))
    plt.close(fig)


def fig_median_split(m, traces, t):
    fig, axs = plt.subplots(1, 2, figsize=(4.4, 1.9), sharey=True)
    post = np.where(t >= 0)[0]
    nb = len(post) // BIN_FRAMES
    tb = t[post[:nb * BIN_FRAMES]].reshape(nb, BIN_FRAMES).mean(1)
    for ax, g in zip(axs, GROUPS):
        s = m[m.group == g].sort_values('density')
        half = len(s) // 2
        parts = {f'lower half (n = {half}, ≤ {s.density.iloc[half - 1]:.0f})': s.iloc[:half],
                 f'upper half (n = {len(s) - half}, ≥ {s.density.iloc[half]:.0f})': s.iloc[half:]}
        for (lab, part), col in zip(parts.items(), ['#bbbbbb' if g == 'EGFP' else '#f6a6f6', LINE[g]]):
            Y = np.array([traces['double'][n][post[:nb * BIN_FRAMES]].reshape(nb, BIN_FRAMES).mean(1)
                          for n in part.name])
            mu, se = Y.mean(0), Y.std(0, ddof=1) / np.sqrt(len(Y))
            ax.fill_between(tb, mu - se, mu + se, color=col, alpha=0.25, lw=0)
            ax.plot(tb, mu, color=col, lw=1, label=lab)
        ax.set_title(f'{g}: focus density', fontsize=7, pad=2)
        ax.set_xlabel('Time (s)')
        ax.spines[['top', 'right']].set_visible(False)
        ax.legend(loc='lower right', fontsize=5.5, handlelength=1.0)
        ax.set_ylim(-5, 50)
    axs[0].set_ylabel('Relative fluorescence (%)')
    fig.tight_layout(w_pad=0.8)
    fig.savefig(os.path.join(OUT, 'figS_dr_median_split.png'))
    plt.close(fig)


def fig_heatmap(corr):
    fig, axs = plt.subplots(1, 2, figsize=(6.2, 2.6), sharey=True)
    for k, (ax, g) in enumerate(zip(axs, GROUPS)):
        c = corr[corr.group == g]
        M = c.pivot(index='x', columns='y', values='rho').loc[X_MEASURES, Y_MEASURES]
        Q = c.pivot(index='x', columns='y', values='q_bh_within_group').loc[X_MEASURES, Y_MEASURES]
        P = c.pivot(index='x', columns='y', values='p').loc[X_MEASURES, Y_MEASURES]
        im = ax.imshow(M.to_numpy(float), cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                conditional = Y_MEASURES[j] == 'double_t_half_s'
                mark = '' if conditional else ('**' if Q.iat[i, j] < 0.05 else ('*' if P.iat[i, j] < 0.05 else ''))
                ax.text(j, i, f'{M.iat[i, j]:.2f}{mark}', ha='center', va='center', fontsize=5,
                        color='white' if abs(M.iat[i, j]) > 0.6 else 'black', style='italic' if conditional else 'normal')
        ax.set_xticks(range(len(Y_MEASURES))); ax.set_xticklabels([YLAB[y] for y in Y_MEASURES], fontsize=6)
        ax.set_yticks(range(len(X_MEASURES)))
        if k == 0:
            ax.set_yticklabels([XLAB[x] for x in X_MEASURES], fontsize=6)
        nt = int(c.loc[c.y == 'double_t_half_s', 'n'].min())
        ax.set_title(f'{g} (n = {int(c.n.max())}; t½: n = {nt})', fontsize=7, pad=3)
        ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=axs, fraction=0.025, pad=0.02)
    cb.set_label('Spearman ρ', fontsize=6); cb.ax.tick_params(labelsize=5.5)
    fig.text(0.01, -0.02, '* P < 0.05 (permutation, unadjusted)   ** q < 0.05 (BH within strain)   '
                          't½ (italic): only cells with an acceptable fit, which leaves out the poorly recovering cells; '
                          'not marked', fontsize=5.5)
    fig.savefig(os.path.join(OUT, 'figS_dr_heatmap.png'), bbox_inches='tight')
    plt.close(fig)


def fig_matched(m, lo, hi):
    fig = plt.figure(figsize=(2.6, 2.3))
    ax = fig.add_axes([0.2, 0.18, 0.74, 0.58])
    ax.axvspan(lo, hi, color='#eeeeee', zorder=0, lw=0)
    for g in GROUPS:
        s = m[m.group == g]
        inside = (s.density >= lo) & (s.density <= hi)
        ax.scatter(s.density[inside], s.double_R30s[inside], s=9, color=LINE[g], lw=0, zorder=3,
                   label=f'{g}, inside')
        ax.scatter(s.density[~inside], s.double_R30s[~inside], s=9, facecolor='white', edgecolor=LINE[g], lw=0.6,
                   zorder=3, label=f'{g}, outside')
    ax.set_xlabel('Focus density (a.u.)'); ax.set_ylabel('Relative fluorescence at 30 s (%)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=5.5, handletextpad=0.2,
              columnspacing=0.8, markerscale=1.2,
              title=f'shaded: density range of both strains ({lo:.0f}–{hi:.0f} a.u.)', title_fontsize=5.5)
    fig.savefig(os.path.join(OUT, 'figS_dr_matched.png'))
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    d, traces, t = load()
    m = d[d.included].copy()
    corr = correlations(m)
    corr.to_csv(os.path.join(OUT, 'correlations.csv'), index=False, float_format='%.5g')
    pc = pooled_correlations(m, corr)
    pc.to_csv(os.path.join(OUT, 'pooled_correlations.csv'), index=False, float_format='%.5g')
    rt = rho_over_time(m, traces, t)
    rt.to_csv(os.path.join(OUT, 'rho_over_time.csv'), index=False, float_format='%.5g')
    gd, inter_tab, inter = group_difference(m)
    gd.to_csv(os.path.join(OUT, 'group_difference.csv'), index=False, float_format='%.5g')
    inter_tab.to_csv(os.path.join(OUT, 'interaction_model.csv'), index=False, float_format='%.5g')
    adj, (lo, hi) = adjusted_group(m, inter)
    adj.to_csv(os.path.join(OUT, 'adjusted_group.csv'), index=False, float_format='%.5g')
    pa = partial(m)
    pa.to_csv(os.path.join(OUT, 'partial.csv'), index=False, float_format='%.5g')
    rb = robustness(d, m)
    rb.to_csv(os.path.join(OUT, 'robustness.csv'), index=False, float_format='%.5g')

    fig_scatter(m, corr, pc)
    fig_scatter_pooled(m, pc)
    fig_rho_time(rt)
    fig_median_split(m, traces, t)
    fig_heatmap(corr)
    fig_matched(m, lo, hi)

    pd.set_option('display.width', 250)
    pd.set_option('display.max_colwidth', 120)
    f = lambda v: f'{v:.4g}'
    print(corr[corr.primary].drop(columns=['note']).to_string(index=False, float_format=f))
    print(pc.to_string(index=False, float_format=f))
    print(gd.to_string(index=False, float_format=f))
    print(inter_tab.to_string(index=False, float_format=f))
    print(adj.to_string(index=False, float_format=f))
    print(pa.to_string(index=False, float_format=f))
    print(rb.to_string(index=False, float_format=f))


if __name__ == '__main__':
    main()
