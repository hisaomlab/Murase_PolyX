"""Bleach-depth QC: exclude movies whose bleach spot was not bleached well enough.

bleach depth = 1 - I_spot(first post-bleach image) / I_spot(pre-bleach mean), background-subtracted.
Movies with depth < MIN_DEPTH are excluded from the main analyses (paper_norm.py,
paper_figures.py, movies.py); the sensitivity table in paper_norm.py also reports results without this exclusion. cell_loss (fraction of the whole cell's fluorescence destroyed by the bleach) is
reported as a check: it does not change with redistribution, so a low value means a weak bleach rather
than fast recovery before the first post-bleach image.

Writes FRAP_analysis/bleach_qc.csv.
"""
import os, sys, glob
import pandas as pd

from paths import ROOT

N_PRE = 3
MIN_DEPTH = 0.50


def compute():
    files = sorted(glob.glob(os.path.join(ROOT, 'traces', '*.csv')))
    if not files:
        sys.exit(f'No traces found in {os.path.join(ROOT, "traces")}\nRun frap/extract.py first (README, step 2).')
    rows = []
    for f in files:
        name = os.path.basename(f)[:-4]
        d = pd.read_csv(f)
        I = (d.spot - d.bg).to_numpy(float)
        C = (d.cell - d.bg).to_numpy(float)
        depth = 1 - I[N_PRE] / I[:N_PRE].mean()
        rows.append(dict(name=name, group=name.split('_')[0], bleach_depth=depth,
                         cell_loss=1 - C[N_PRE:N_PRE + 3].mean() / C[:N_PRE].mean(),
                         included=bool(depth >= MIN_DEPTH)))
    qc = pd.DataFrame(rows)
    qc.to_csv(os.path.join(ROOT, 'bleach_qc.csv'), index=False, float_format='%.4f')
    return qc


def included_names():
    f = os.path.join(ROOT, 'bleach_qc.csv')
    qc = pd.read_csv(f) if os.path.exists(f) else compute()
    return set(qc.name[qc.included])


if __name__ == '__main__':
    qc = compute()
    print(qc.sort_values('bleach_depth').round(3).to_string(index=False))
    print('excluded:', qc.name[~qc.included].tolist())
