"""Start time and focus position of every movie, read from the .oir headers.

min = minutes after the first movie. Used to check whether recovery depends on acquisition time
(paper_norm.py sensitivity analysis, paper_figures.py figS_time_confound); z shows which movies came
from the same sample.

Writes FRAP_analysis/acquisition_times.csv.
"""
import os, re
import numpy as np
import pandas as pd

from paths import ROOT, raw_movies


def main():
    rows = []
    for f in raw_movies():
        with open(f, 'rb') as fh:
            head = fh.read(2_500_000)          # the file-level metadata sits at the start of the file
        created = re.search(rb'<base:creationDateTime>([^<]+)<', head)
        z = re.search(rb'<lsmframe:zPosition>([^<]+)<', head)
        rows.append(dict(name=os.path.basename(f)[:-8], created=created.group(1).decode(),
                         z=float(z.group(1)) if z else np.nan))
    meta = pd.DataFrame(rows)
    meta['t'] = pd.to_datetime(meta.created)
    meta['min'] = (meta.t - meta.t.min()).dt.total_seconds() / 60
    os.makedirs(ROOT, exist_ok=True)
    meta.to_csv(os.path.join(ROOT, 'acquisition_times.csv'), index=False)
    return meta


if __name__ == '__main__':
    print(main()[['name', 'created', 'z', 'min']].to_string(index=False))
