"""Held-out FP-control / agg-prone rates for the chosen set and its nearest feasible neighbours (trade-off table):
all share sigma2 4 / rpf 0.5 / k 5 / L80, so one response + candidate set per frame serves all of them."""
import os
import sys
import importlib.util
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v1", os.path.join(HERE, "v1_heldout.py"))
v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)
foci, S, CFG = v1.foci, v1.S, v1.CFG
V = v1.OUT  # <output_dir>/05_aggregation/sensitivity_2026-10/verify
ALTS = {"e2615": (0.5, 1.6), "e2631": (0.5, 1.8), "e2775": (0.75, 1.6), "e2855": (1.0, 1.6), "e2791": (0.75, 1.8)}


def job(j):
    ds, well, field, tp, kind, _ = j
    feats = pd.read_parquet(os.path.join(CFG["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet"),
                            columns=["timepoint", "label", "bg_used", "mid__bg_used"])
    L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(CFG, ds, well, field, tp, feats[feats.timepoint == tp])
    pr = foci.prepare(Q, L, bg_lo, v1.P_NEW)
    R = foci.response("dog", pr, v1.P_NEW)
    comp, props = foci.candidates("dog", R, pr, v1.P_NEW)
    d = pd.DataFrame({"dataset": ds, "well": well, "field": field, "timepoint": tp, "kind": kind, "label": labels})
    cell = props["cell"].astype(np.int64)
    for uid, (mc, pc) in ALTS.items():
        p = dict(v1.P_NEW, min_contrast=mc, min_peak_over_cyto=pc)
        keep = foci.select("dog", props, pr, p)
        d[uid] = np.bincount(cell[keep], minlength=int(L.max()) + 1)[labels]
    return d


if __name__ == "__main__":
    jobs = [j for j in v1.frames() if j[4] in ("fp_control", "agg_prone")]
    from multiprocessing import Pool
    with Pool(2, maxtasksperchild=40) as pool:
        d = pd.concat(list(pool.imap_unordered(job, jobs, chunksize=2)), ignore_index=True)
    h = pd.read_parquet(os.path.join(V, "heldout_cells.parquet"))
    d = d.merge(h[["dataset", "well", "field", "timepoint", "label", "n_new", "n_prev", "call_eligible", "log10_mean_bc"]],
                on=["dataset", "well", "field", "timepoint", "label"])
    assert (d.e2615 == d.n_new).all()
    d.to_parquet(os.path.join(V, "heldout_alts.parquet"), index=False)
    import analysis_common as ac
    edges = ac.expression_bins(CFG)
    d = d[d.call_eligible.fillna(False).astype(bool)]
    d["bin"] = edges[np.clip(np.digitize(d.log10_mean_bc, edges) - 1, 0, len(edges) - 2)]
    rows = []
    for uid in ["n_prev"] + list(ALTS):
        r = {"set": uid}
        for ds in ("GFP", "RFP"):
            f = d[(d.dataset == ds) & (d.kind == "fp_control")]
            r[f"fp_{ds}"] = (f[uid] > 0).mean()
            b = f.groupby("bin")[uid].agg(n="size", rate=lambda x: (x > 0).mean())
            b = b[b.n >= 100]
            r[f"worst_{ds}"], r[f"worst_bin_{ds}"] = b.rate.max(), b.rate.idxmax()
            r[f"n_bins_gt8_{ds}"] = int((b.rate > 0.08).sum())
            a = d[(d.dataset == ds) & (d.kind == "agg_prone")]
            r[f"agg_{ds}"] = (a[uid] > 0).mean()
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(V, "heldout_alts_summary.csv"), index=False)
    print(out.round(4).to_string())
