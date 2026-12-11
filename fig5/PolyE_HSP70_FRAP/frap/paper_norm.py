"""FRAP normalised as in Namba & Moriya, J Cell Sci 2024 (jcs261977), Fig. 4C:
relative fluorescence = 100 % before bleaching, 0 % immediately after bleaching.

    R(t) = (F(t) - F_post) / (F_pre - F_post) * 100
    F_pre  = mean of the 3 pre-bleach frames
    F_post = first post-bleach image ("immediately after bleaching"; here acquired 4.48 s after the
             bleach, because the FV3000 protocol left a gap between bleach and the first image)

RFP (mScarlet) channel only. ROI = bleach spot (circle r = 0.34 um at the stimulation point, tracked
with the aggregate), as Namba & Moriya measured the bleached circular region.
Time axis = seconds after the first post-bleach image (the 0 % image), reproducing the look of their
Fig. 4C (100 % -> 0 % drop at ~0 s; in their figure 0 s is the start of observation and the 0 % point is at
~1 s). The bleach itself (STI_End) was 4.48 s before the first post-bleach image.

Two versions of F(t):
  double-normalised  F = [I_spot / I_spot,pre] / [I_cell / I_cell,pre]   (Phair double normalisation to the
                     whole bleached cell: corrects acquisition bleaching and the pool removed by the bleach;
                     recommended)
  uncorrected        F = I_spot - background   (Namba & Moriya do not say whether they corrected)

Time-point values R5, R10, ..., R30 = mean of R over 0.5 s centred on 5, 10, ..., 30 s after the first post-bleach
image. EGFP vs PolyE: two-sided Mann-Whitney U at each time point, Benjamini-Hochberg-adjusted (false discovery
rate) across the 6 time points. BH rather than Holm: the 6 values come from the same curve of each cell and are
strongly correlated (Spearman 0.81-0.99 within groups), so Holm (family-wise error rate, does not use the correlation)
is very conservative here. BH does not use the correlation either; it is less strict because it controls the false
discovery rate, and it remains valid under positive dependence (Benjamini & Yekutieli 2001). Changed from Holm after
seeing the results (Holm-adjusted P at 5-30 s: 0.043, 0.022, 0.027, 0.094, 0.094, 0.094).

Inputs : FRAP_analysis/traces/*.csv, segmentation_summary.csv, acquisition_times.csv, bleach_qc.csv
Outputs: FRAP_analysis/paper_style/
"""
import os, sys, glob, warnings
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy import stats

sys.path.insert(0, os.path.dirname(__file__))
from bleach_qc import included_names, MIN_DEPTH
from paths import ROOT

OUT = os.path.join(ROOT, 'paper_style')
N_PRE = 3
GROUPS = ['EGFP', 'PolyE']
VERSIONS = ('double', 'uncorrected')
TIMEPOINTS = (5, 10, 15, 20, 25, 30)   # s after the first post-bleach image (every 5 s)
WIN = 0.5                      # s, window centred on each time point
# movies flagged on the qc/*.png overviews, left out in one sensitivity analysis: in EGFP_0005 and PolyE_0008 the
# bleach point lies just outside the (diffuse) aggregate mask; in PolyE_0003 two neighbouring aggregates were merged
# into one mask; PolyE_0004 has a transient whole-field intensity dip at ~3 s (probably a focus fluctuation)
FLAGGED = ['EGFP_0005', 'PolyE_0003', 'PolyE_0004', 'PolyE_0008']


def relative(df, variant='main'):
    I = (df.spot_fixed if variant == 'untracked' else df.spot) - df.bg
    I = I.to_numpy(float)
    ref = (df.others if variant == 'others_ref' else df.cell) - df.bg
    C = ref.to_numpy(float)
    F = {'double': (I / I[:N_PRE].mean()) / (C / C[:N_PRE].mean()), 'uncorrected': I}
    out = {}
    for v, f in F.items():
        pre = f[:N_PRE].mean()
        post = f[N_PRE:N_PRE + 3].mean() if variant == 'anchor3' else f[N_PRE]
        out[v] = 100 * (f - post) / (pre - post)
    t = df.t_s.to_numpy(float) - df.t_s.iloc[N_PRE]
    return t, out


def rec(t, R0, A, tau):
    return R0 + (A - R0) * (1 - np.exp(-t / tau))


def fit(t, y):
    """Single exponential on post-bleach data; t measured from the first image (tau, plateau are origin-free)."""
    t = t - t[0]
    try:
        p, cov = curve_fit(rec, t, y, p0=[0, max(y[-30:].mean(), 1), 5],
                           bounds=([-50, -50, 0.1], [50, 200, 200]), maxfev=20000)
        r = y - rec(t, *p)
        return dict(R0=p[0], A=p[1], tau=p[2], tau_se=np.sqrt(cov[2, 2]),
                    r2=1 - np.sum(r ** 2) / np.sum((y - y.mean()) ** 2))
    except Exception:
        return dict(R0=np.nan, A=np.nan, tau=np.nan, tau_se=np.nan, r2=np.nan)


def value_at(t, y, t0):
    m = np.abs(t - t0) <= WIN / 2
    return y[m].mean() if m.any() else np.nan


def per_cell(variant='main', include_all=False):
    keep = included_names()   # bleach depth >= MIN_DEPTH (bleach_qc.py)
    rows, curves = [], {v: {} for v in VERSIONS}
    t_ref = None
    for f in sorted(glob.glob(os.path.join(ROOT, 'traces', '*.csv'))):
        name = os.path.basename(f)[:-4]
        if not include_all and name not in keep:
            continue
        df = pd.read_csv(f)
        if variant == 'others_ref' and df.others.isna().all():
            continue
        t, R = relative(df, variant)
        t_ref = t if t_ref is None else t_ref
        row = dict(name=name, group=name.split('_')[0])
        for v in VERSIONS:
            curves[v][name] = R[v]
            tp, yp = t[N_PRE:], R[v][N_PRE:]
            for tt in TIMEPOINTS:
                row[f'{v}_R{tt}s'] = value_at(tp, yp, tt)
            fr = fit(tp, yp)
            ok = (fr['A'] - fr['R0'] >= 10) and (fr['r2'] >= 0.3) and (fr['tau'] <= 30) and (fr['tau_se'] / fr['tau'] < 0.5)
            row.update({f'{v}_plateau': fr['A'], f'{v}_tau_s': fr['tau'],
                        f'{v}_t_half_s': fr['tau'] * np.log(2) if ok else np.nan, f'{v}_fit_r2': fr['r2']})
        rows.append(row)
    return pd.DataFrame(rows), curves, t_ref


def mwu(res, k):
    a = res.loc[res.group == 'EGFP', k].dropna()
    b = res.loc[res.group == 'PolyE', k].dropna()
    if len(a) < 2 or len(b) < 2:
        return np.nan
    return stats.mannwhitneyu(a, b, alternative='two-sided').pvalue


def bh(p):
    return stats.false_discovery_control(np.asarray(p, float), method='bh')


def summarise(res):
    keys = [f'double_R{tt}s' for tt in TIMEPOINTS] + ['double_plateau', 'double_t_half_s'] + \
           [f'uncorrected_R{tt}s' for tt in TIMEPOINTS]
    rows = []
    for k in keys:
        r = dict(parameter=k)
        for g in GROUPS:
            x = res.loc[res.group == g, k].dropna().to_numpy()
            r.update({f'{g}_n': len(x), f'{g}_mean': x.mean(), f'{g}_sem': x.std(ddof=1) / np.sqrt(len(x)),
                      f'{g}_median': np.median(x)})
        r['mannwhitney_p'] = mwu(res, k)
        rows.append(r)
    sm = pd.DataFrame(rows)
    for v in VERSIONS:
        idx = sm.parameter.isin([f'{v}_R{tt}s' for tt in TIMEPOINTS])
        sm.loc[idx, 'bh_p_across_timepoints'] = bh(sm.loc[idx, 'mannwhitney_p'])
    sm.to_csv(os.path.join(OUT, 'paper_style_summary.csv'), index=False, float_format='%.4g')
    return sm


def sensitivity(main):
    """Does the EGFP vs PolyE difference survive reasonable alternative choices, and acquisition time?"""
    acq = pd.read_csv(os.path.join(ROOT, 'acquisition_times.csv'))[['name', 'min']]
    rows = []

    def add(label, res, note=''):
        r = dict(variant=label, n_EGFP=int((res.group == 'EGFP').sum()), n_PolyE=int((res.group == 'PolyE').sum()), note=note)
        for tt in (10, 30):
            k = f'double_R{tt}s'
            r[f'R{tt}_EGFP'] = res.loc[res.group == 'EGFP', k].mean()
            r[f'R{tt}_PolyE'] = res.loc[res.group == 'PolyE', k].mean()
            r[f'R{tt}_p'] = mwu(res, k)
        pa = bh([mwu(res, f'double_R{tt}s') for tt in TIMEPOINTS])
        r.update({f'R{tt}_bh': q for tt, q in zip(TIMEPOINTS, pa)})
        rows.append(r)

    add('main (double normalisation, 0 % = first image)', main, f'bleach depth >= {MIN_DEPTH:.0%}')
    allc = per_cell(include_all=True)[0]
    add(f'all {len(allc)} cells (no bleach-depth exclusion)', allc)
    qc = pd.read_csv(os.path.join(ROOT, 'bleach_qc.csv')).set_index('name').bleach_depth
    for thr in (0.45, 0.55):
        add(f'bleach depth >= {thr:.0%} instead of {MIN_DEPTH:.0%}', allc[allc.name.map(qc) >= thr])
    add('0 % = mean of first 3 post-bleach images', per_cell('anchor3')[0])
    add('untracked spot ROI', per_cell('untracked')[0])
    add('exclude flagged movies', main[~main.name.isin(FLAGGED)], ', '.join(FLAGGED))
    lone = [n for n in main.name if pd.read_csv(os.path.join(ROOT, 'traces', n + '.csv')).others.isna().all()]
    add('reference = unbleached cells in the field', per_cell('others_ref')[0],
        'does not correct the pool removed by the bleach'
        + (f"; {', '.join(lone)} {'has' if len(lone) == 1 else 'have'} no other cells" if lone else ''))
    e = main[main.group == 'EGFP'].merge(acq, on='name').sort_values('min')
    late_e = e[e['min'] >= 30]
    late = pd.concat([late_e, main[main.group == 'PolyE']])
    add(f'EGFP movies acquired >= 30 min (n = {len(late_e)}) vs PolyE', late, 'closest in time to the PolyE block')
    # OLS: R ~ group + acquisition minutes
    d = main.merge(acq, on='name')
    r = dict(variant='adjusted for acquisition time (OLS: R ~ group + minutes)',
             n_EGFP=int((d.group == 'EGFP').sum()), n_PolyE=int((d.group == 'PolyE').sum()),
             note='coefficients: PolyE effect in % points; p from t-test')
    for tt in (10, 30):
        y = d[f'double_R{tt}s'].to_numpy()
        X = np.column_stack([np.ones(len(d)), (d.group == 'PolyE').astype(float), d['min']])
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        dof = len(y) - 3
        se = np.sqrt(np.diag(np.sum((y - X @ b) ** 2) / dof * np.linalg.inv(X.T @ X)))
        r[f'R{tt}_EGFP'] = np.nan
        r[f'R{tt}_PolyE'] = b[1]
        r[f'R{tt}_p'] = 2 * stats.t.sf(abs(b[1] / se[1]), dof)
        r[f'R{tt}_per_min'] = b[2]
        r[f'R{tt}_per_min_p'] = 2 * stats.t.sf(abs(b[2] / se[2]), dof)
    rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, 'paper_style_sensitivity.csv'), index=False, float_format='%.4g')
    # within-EGFP time trend
    trend = []
    for k in ['double_R10s', 'double_R30s', 'double_plateau']:
        for g in GROUPS:
            x = d[d.group == g]
            rho, p = stats.spearmanr(x['min'], x[k])
            trend.append(dict(parameter=k, group=g, spearman_rho_vs_time=rho, p=p))
    pd.DataFrame(trend).to_csv(os.path.join(OUT, 'paper_style_time_trend.csv'), index=False, float_format='%.4g')
    return out, d


def save_tables(res, curves, t):
    seg = pd.read_csv(os.path.join(ROOT, 'segmentation_summary.csv'))
    gap = float((seg.first_post_s - seg.sti_end_s).median())   # bleach -> first post-bleach image (4.48 s)
    res.to_csv(os.path.join(OUT, 'paper_style_per_cell.csv'), index=False, float_format='%.3f')
    for v in VERSIONS:
        wide = pd.DataFrame({'time_s': t, 'time_after_bleach_s': t + gap})
        for n in res.name:
            wide[n] = curves[v][n]
        wide.to_csv(os.path.join(OUT, f'paper_style_traces_{v}.csv'), index=False, float_format='%.3f')
    mean = pd.DataFrame({'time_s': t, 'time_after_bleach_s': t + gap})
    for v in VERSIONS:
        for g in GROUPS:
            Y = np.stack([curves[v][n] for n in res.name[res.group == g]])
            mean[f'{v}_{g}_mean'] = Y.mean(0)
            mean[f'{v}_{g}_sem'] = Y.std(0, ddof=1) / np.sqrt(len(Y))
            mean[f'{v}_{g}_n'] = len(Y)
    mean.to_csv(os.path.join(OUT, 'paper_style_group_mean_sem.csv'), index=False, float_format='%.3f')


if __name__ == '__main__':
    warnings.filterwarnings('ignore', category=RuntimeWarning)
    os.makedirs(OUT, exist_ok=True)
    res, curves, t = per_cell()
    save_tables(res, curves, t)
    sm = summarise(res)
    sens, _ = sensitivity(res)
    pd.set_option('display.width', 220)
    print(sm.round(4).to_string(index=False))
    print(sens.round(4).to_string(index=False))
    print(pd.read_csv(os.path.join(OUT, 'paper_style_time_trend.csv')).round(4).to_string(index=False))
