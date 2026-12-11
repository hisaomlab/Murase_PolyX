#!/usr/bin/env python
"""Independent verification of the 2026-10-06 dog re-tuning on HELD-OUT fields (tuning used fields 1/5/9 only).

Stages (run: python v1_heldout.py {counts|render} [--workers 2]):
  counts : per-cell n_foci on held-out frames with
             n_prod  = production 04 table (made with what is now foci.dog_previous)
             n_prev  = foci.detect(cfg.foci.dog_previous)   -> must equal n_prod
             n_new   = foci.detect(cfg.foci.dog)            -> the new primary set, exactly as 04 calls it
             n_indep = an independent re-implementation of the selection rule (written from the report's
                       parameter list, not from foci.select) on foci.candidates of the new response
           plus a direct check that foci.response(dog) equals a hand-made mask-normalised DoG (sigma 1 / 4 px).
           Frames: agg-prone wells (6 GFP + 6 RFP) fields 3 and 7, 5 frames each (TP fractions as 06b);
                   FP-only controls B18/C18 and Vector B20/C20, fields 2,3,4,6,7,8, every 4th in-window frame.
           -> verify/heldout_cells.parquet
  render : visual sample (not in hidden/cell_key.parquet): 120 call-eligible cells from agg-prone wells
           (10 per well, simple random), 60 from FP controls (30 per dataset), + 18 FP-control cells with a
           new-only focus (enriched, for failure-mode typing). Panels: fl_low | fl_mid | fl_low+current(cyan) |
           fl_low+new(magenta).  -> verify/pages/*.png, verify/visual_sample.csv
"""
import os
import sys
import argparse
import importlib.util

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, "..", "..", "..", "scripts"))  # repository scripts/
sys.path.insert(0, SCRIPTS)
import common  # noqa: E402
import foci  # noqa: E402
import analysis_common as ac  # noqa: E402

spec = importlib.util.spec_from_file_location("s06b", os.path.join(HERE, "..", "06b_foci_sensitivity.py"))
S = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S)

CFG = common.load_config()
BASE = os.path.join(CFG["output_dir"], "05_aggregation", "sensitivity_2026-10")
OUT = os.path.join(BASE, "verify")
os.makedirs(OUT, exist_ok=True)
P_NEW = dict(CFG["foci"]["dog"])
P_PREV = dict(CFG["foci"]["dog_previous"])
AGG = {"GFP": ["B15", "B9", "B19", "B21", "B12", "B14"], "RFP": ["C21", "C9", "C19", "C15", "C12", "C14"]}
FPW = {"GFP": "B18", "RFP": "C18"}
VEC = {"GFP": "B20", "RFP": "C20"}
AGG_FIELDS = [3, 7]
CTRL_FIELDS = [2, 3, 4, 6, 7, 8]
SEED = 777


def indep_keep(props, prep, cell):
    """Selection written from the report (chosen set e2615), not from foci.select."""
    sig = np.asarray(prep.sigma_all["noise"], float)  # sigma_mode noise
    ref = np.asarray(prep.ref_c, float)
    cyto = np.asarray(prep.cyto_c, float)
    cyto = np.where(np.isfinite(cyto), np.maximum(cyto, 0), np.inf)
    pr, a = props["peak_r"], props["area"]
    sig_ok = pr > np.maximum(5.0 * sig[cell], 0.5 * ref[cell])
    size_ok = (a <= 40) | ((a <= 80) & (pr > 3.0 * ref[cell]))
    k = (sig_ok & (a >= 3) & size_ok & (props["elong"] <= 3.0) & (props["peak_dist"] >= 2)
         & (props["peak_js"] >= 1.6 * cyto[cell]))
    k[0] = False
    return k


def hand_dog(prep, s1, s2):
    m = prep.inside.astype(np.float64)
    J = np.where(prep.inside, prep.J, 0).astype(np.float64)

    def nc(s):
        num = ndi.gaussian_filter(J * m, s, mode="nearest", truncate=3.5)
        den = ndi.gaussian_filter(m, s, mode="nearest", truncate=3.5)
        return np.where(den > 1e-3, num / np.maximum(den, 1e-3), 0)
    return nc(s1) - nc(s2)


def per_cell(fl, L, labels):
    """number of distinct focus labels per cell label"""
    m = fl > 0
    if not m.any():
        return np.zeros(len(labels), int)
    pairs = np.unique(np.stack([L[m].astype(np.int64), fl[m].astype(np.int64)]), axis=1)
    cnt = np.bincount(pairs[0], minlength=int(L.max()) + 1)
    return cnt[labels]


def frame_job(job):
    ds, well, field, tp, kind, check_resp = job
    feats = pd.read_parquet(os.path.join(CFG["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet"),
                            columns=["timepoint", "label", "bg_used", "mid__bg_used", "n_foci"])
    ft = feats[feats.timepoint == tp]
    L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(CFG, ds, well, field, tp, ft)
    pr = foci.prepare(Q, L, bg_lo, P_NEW)
    assert pr.key == foci._prep_key(P_PREV)
    fl_prev = foci.detect(Q, L, bg_lo, "dog", P_PREV, prep=pr)
    fl_new = foci.detect(Q, L, bg_lo, "dog", P_NEW, prep=pr)
    R = foci.response("dog", pr, P_NEW)
    comp, props = foci.candidates("dog", R, pr, P_NEW)
    keep = indep_keep(props, pr, props["cell"].astype(np.int64))
    fl_ind = foci.relabel(comp, keep)
    resp_err = np.nan
    if check_resp:
        Rh = hand_dog(pr, 1.0, 4.0)
        ins = pr.inside
        resp_err = float(np.max(np.abs(Rh[ins] - R[ins])) / max(np.percentile(np.abs(R[ins]), 99), 1e-6))
    d = pd.DataFrame({"label": labels, "n_prev": per_cell(fl_prev, L, labels), "n_new": per_cell(fl_new, L, labels),
                      "n_indep": per_cell(fl_ind, L, labels)})
    d = d.merge(ft[["label", "n_foci"]].rename(columns={"n_foci": "n_prod"}), on="label", how="left")
    d.insert(0, "timepoint", tp)
    d.insert(0, "field", field)
    d.insert(0, "well", well)
    d.insert(0, "dataset", ds)
    d["kind"] = kind
    d["resp_rel_err"] = resp_err
    return d


def frames():
    jobs = []
    for ds in ("GFP", "RFP"):
        for w in AGG[ds]:
            for f in AGG_FIELDS:
                calls = S.read_calls(CFG, ds, w, f)
                tps = S.window_tps(CFG, ds, w, f, calls)
                sel = sorted({tps[int(round(q * (len(tps) - 1)))] for q in S.TP_FRACS}) if tps else []
                jobs += [(ds, w, f, t, "agg_prone", i == 0) for i, t in enumerate(sel)]
        for kind, w in (("fp_control", FPW[ds]), ("vector", VEC[ds])):
            for f in CTRL_FIELDS:
                calls = S.read_calls(CFG, ds, w, f)
                tps = [t for t in S.window_tps(CFG, ds, w, f, calls) if t % 4 == 0]
                jobs += [(ds, w, f, t, kind, False) for t in tps]
    return jobs


def stage_counts(workers):
    jobs = frames()
    print(f"{len(jobs)} frames", flush=True)
    from multiprocessing import Pool
    with Pool(workers, maxtasksperchild=40) as pool:
        res = []
        for i, d in enumerate(pool.imap_unordered(frame_job, jobs, chunksize=2)):
            res.append(d)
            if i % 50 == 0:
                print(i, flush=True)
    d = pd.concat(res, ignore_index=True)
    # attach calls columns
    out = []
    for (ds, w, f), g in d.groupby(["dataset", "well", "field"]):
        c = S.read_calls(CFG, ds, w, f)[["timepoint", "label", "call_eligible", "log10_mean_bc", "track_id",
                                         "sample_role", "in_window", "n_foci"]]
        c = c.rename(columns={"n_foci": "n_calls"})
        c2 = pd.read_parquet(os.path.join(CFG["output_dir"], "05_aggregation", "calls", ds, f"{w}_f{f:02d}.parquet"),
                             columns=["timepoint", "label", "analysis_grade", "is_expressing"])
        out.append(g.merge(c, on=["timepoint", "label"], how="left").merge(c2, on=["timepoint", "label"], how="left"))
    d = pd.concat(out, ignore_index=True)
    d.to_parquet(os.path.join(OUT, "heldout_cells.parquet"), index=False)
    print("saved", len(d))


# ----------------------------------------------------------------------------- render
CROP2 = 48


def tile4(Q, M, L, lab, fl_cur, fl_new, cy, cx):
    h = CROP2 // 2
    cq = S._crop(Q, cy, cx, h)
    cm_ = S._crop(M, cy, cx, h)
    m = S._crop((L == lab).astype(np.float32), cy, cx, h) > 0.5
    base = S._tile(cq, m)
    mid = S._tile(cm_, m)
    out = [base, mid]
    for fl, col in ((fl_cur, (0.0, 0.9, 1.0)), (fl_new, (1.0, 0.2, 0.9))):
        rgb = base.copy()
        fc = np.nan_to_num(S._crop(np.where(L == lab, fl, 0).astype(np.float32), cy, cx, h), nan=0).astype(np.int32)
        up = np.repeat(np.repeat(fc, S.UPS, 0), S.UPS, 1)
        for v in np.unique(up[up > 0]):
            mm = up == v
            rgb[ndi.binary_dilation(mm) & ~mm] = col
        out.append(rgb)
    sep = np.ones((base.shape[0], 4, 3))
    return np.concatenate([out[0], sep, out[1], sep, out[2], sep, out[3]], 1)


def stage_render():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = pd.read_parquet(os.path.join(OUT, "heldout_cells.parquet"))
    key = pd.read_parquet(os.path.join(BASE, "hidden", "cell_key.parquet"))
    used = set(zip(key.dataset, key.well, key.field, key.timepoint, key.label))
    used_tr = set(key.track_id.astype(str))
    el = d[d.call_eligible.fillna(False).astype(bool)].copy()
    el["in_key"] = [k in used for k in zip(el.dataset, el.well, el.field, el.timepoint, el.label)]
    el["track_in_key"] = el.track_id.astype(str).isin(used_tr)
    assert not el.in_key.any()
    el = el[~el.track_in_key]
    rng = np.random.default_rng(SEED)
    picks = []
    for ds in ("GFP", "RFP"):
        for w in AGG[ds]:
            p = el[(el.dataset == ds) & (el.well == w) & (el.kind == "agg_prone")]
            picks.append(p.iloc[rng.choice(len(p), 10, replace=False)].assign(set="agg"))
        p = el[(el.dataset == ds) & (el.kind == "fp_control")]
        picks.append(p.iloc[rng.choice(len(p), 30, replace=False)].assign(set="fp_random"))
    for ds in ("GFP", "RFP"):
        p = el[(el.dataset == ds) & (el.kind == "fp_control") & (el.n_new > 0) & (el.n_prev == 0)]
        picks.append(p.iloc[rng.choice(len(p), min(9, len(p)), replace=False)].assign(set="fp_newonly"))
    s = pd.concat(picks, ignore_index=True)
    s = s.drop_duplicates(["dataset", "well", "field", "timepoint", "label"])
    s["vid"] = [f"{'A' if t == 'agg' else ('F' if t == 'fp_random' else 'N')}{i:03d}" for i, t in
                zip(range(len(s)), s.set)]
    tiles = {}
    for (ds, w, f, tp), g in s.groupby(["dataset", "well", "field", "timepoint"]):
        feats = pd.read_parquet(os.path.join(CFG["output_dir"], "04_single_cell_features", ds, f"{w}_f{f:02d}.parquet"),
                                columns=["timepoint", "label", "bg_used", "mid__bg_used"])
        L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(CFG, ds, w, int(f), int(tp), feats[feats.timepoint == tp])
        pr = foci.prepare(Q, L, bg_lo, P_NEW)
        fl_cur = foci.detect(Q, L, bg_lo, "dog", P_PREV, prep=pr)
        fl_new = foci.detect(Q, L, bg_lo, "dog", P_NEW, prep=pr)
        cms = ndi.center_of_mass(np.ones_like(L), L, g.label.to_numpy())
        for (_, r), (cy, cx) in zip(g.iterrows(), cms):
            tiles[r.vid] = tile4(Q, M, L, int(r.label), fl_cur, fl_new, int(round(cy)), int(round(cx)))
    s.to_csv(os.path.join(OUT, "visual_sample.csv"), index=False)
    PER, COLS = 18, 3
    for st in ("agg", "fp_random", "fp_newonly"):
        ss = s[s.set == st].sort_values("vid")
        pages = [ss.iloc[i:i + PER] for i in range(0, len(ss), PER)]
        for pi, pg in enumerate(pages, 1):
            rows = int(np.ceil(len(pg) / COLS))
            fig, axs = plt.subplots(rows, COLS, figsize=(COLS * 5.6, rows * 1.6 + 0.4), dpi=100, squeeze=False)
            for ax in axs.ravel():
                ax.axis("off")
            for ax, (_, r) in zip(axs.ravel(), pg.iterrows()):
                ax.imshow(tiles[r.vid], interpolation="nearest")
                ax.set_title(f"{r.vid} {r.dataset} {r.well} f{r.field} t{r.timepoint} #{r.label} "
                             f"lg{r.log10_mean_bc:.2f}  {r.n_prev}->{r.n_new}", fontsize=8)
            fig.suptitle(f"{st} p{pi}: fl_low | fl_mid | fl_low+current(cyan) | fl_low+new(magenta)", fontsize=9)
            fig.tight_layout(rect=(0, 0, 1, 0.98))
            fig.savefig(os.path.join(OUT, "pages", f"{st}_{pi:02d}.png"))
            plt.close(fig)
    print(s.groupby("set").size(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["counts", "render"])
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    os.makedirs(os.path.join(OUT, "pages"), exist_ok=True)
    if a.stage == "counts":
        stage_counts(a.workers)
    else:
        stage_render()
