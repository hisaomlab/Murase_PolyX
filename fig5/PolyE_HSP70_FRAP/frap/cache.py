"""Cache the .oir image stacks and metadata as uncompressed .npz (~290 MB per movie) for fast reuse."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from oir_reader import read_oir
from paths import RAW, ROOT, raw_movies

OUT = os.path.join(ROOT, 'cache')


def load(name):
    f = os.path.join(OUT, name + '.npz')
    if not os.path.exists(f):
        os.makedirs(OUT, exist_ok=True)
        d = read_oir(os.path.join(RAW, name + '_LSM.oir'))
        idx = {d['dyes'][c]: i for i, c in enumerate(d['channels'])}
        meta = dict(name=name, pixel_um=d['pixel_um'], imaging_roi=d['imaging_roi'], stim_xy=d['stim_xy'],
                    events=d['events'], dyes=list(idx))
        np.savez(f, rfp=d['stack'][:, idx['mScaretI3']], gfp=d['stack'][:, idx['EGFP']],
                 td=d['stack'][:, idx['CH3_TD']], t_ms=d['t_ms'], ref_rfp=d['ref']['mScaretI3'],
                 ref_gfp=d['ref']['EGFP'], meta=json.dumps(meta))
    z = np.load(f)
    out = {k: z[k] for k in z.files if k != 'meta'}
    out.update(json.loads(str(z['meta'])))
    return out


def names():
    return [os.path.basename(p)[:-8] for p in raw_movies()]


if __name__ == '__main__':
    for n in names():
        load(n)
        print(n, flush=True)
