"""Held-out FP-control per-bin rates (+ agg-prone detection rate) for every fl_low parameter set of the
trade-off table that was feasible on the tuning fields (06c rule). Exact foci.select on foci.candidates
(one response/candidate set per sigma2 x region_peak_fraction variant). -> verify/heldout_grid.csv"""
import os
import importlib.util
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v1", os.path.join(HERE, "v1_heldout.py"))
v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)
foci, S, CFG = v1.foci, v1.S, v1.CFG
V = v1.OUT  # <output_dir>/05_aggregation/sensitivity_2026-10/verify
SEL = os.path.join(os.path.dirname(V), "selection")
import analysis_common as ac  # noqa: E402  (scripts dir on sys.path via v1)
EDGES = ac.expression_bins(CFG)
NB = len(EDGES) - 1


def load_sets():
    t = pd.read_csv(os.path.join(SEL, "tradeoff_all_sets.csv"))
    t = t[(t.channel == "low") & t.feasible.astype(bool)].copy()
    cur = pd.read_csv(os.path.join(SEL, "tradeoff_all_sets.csv"))
    cur = cur[cur.uid == "a91"]
    return pd.concat([cur, t], ignore_index=True).drop_duplicates("uid").reset_index(drop=True)


SETS = load_sets()
H = None


def params(r):
    p = dict(v1.P_NEW)
    p.update(sigma2_px=float(r.sigma2_px), region_peak_fraction=float(r.region_peak_fraction), k_sigma=float(r.k_sigma),
             min_contrast=float(r.min_contrast), min_peak_over_cyto=float(r.min_peak_over_cyto),
             max_area_px=float(r.max_area_px), min_edge_dist_px=float(r.min_edge_dist_px), min_area_px=float(r.min_area_px))
    lm = float(r.large_max_area_px) if np.isfinite(r.large_max_area_px) else 0.0
    p["large_max_area_px"] = lm if lm > p["max_area_px"] else 0
    p["large_min_contrast"] = float(r.large_min_contrast) if p["large_max_area_px"] else None
    return p


def job(j):
    global H
    if H is None:
        H = pd.read_parquet(os.path.join(V, "heldout_cells.parquet"),
                            columns=["dataset", "well", "field", "timepoint", "label", "call_eligible", "log10_mean_bc",
                                     "n_prev"])
    ds, well, field, tp, kind, _ = j
    feats = pd.read_parquet(os.path.join(CFG["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet"),
                            columns=["timepoint", "label", "bg_used", "mid__bg_used"])
    L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(CFG, ds, well, field, tp, feats[feats.timepoint == tp])
    h = H[(H.dataset == ds) & (H.well == well) & (H.field == field) & (H.timepoint == tp)].set_index("label")
    el = h.call_eligible.reindex(labels).fillna(False).astype(bool).to_numpy()
    b = np.clip(np.digitize(h.log10_mean_bc.reindex(labels).to_numpy(float), EDGES) - 1, 0, NB - 1)
    pr = foci.prepare(Q, L, bg_lo, v1.P_NEW)
    cache = {}
    tot = np.bincount(b[el], minlength=NB)
    pos = np.zeros((len(SETS), NB), np.int64)
    nl = int(L.max()) + 1
    for i, r in SETS.iterrows():
        p = params(r)
        key = (p["sigma2_px"], p["region_peak_fraction"])
        if key not in cache:
            R = foci.response("dog", pr, p)
            cache[key] = foci.candidates("dog", R, pr, p)
        comp, props = cache[key]
        keep = foci.select("dog", props, pr, p)
        has = np.bincount(props["cell"].astype(np.int64)[keep], minlength=nl)[labels] > 0
        if r.uid == "a91":
            assert (has == (h.n_prev.reindex(labels).to_numpy() > 0)).all()
        pos[i] = np.bincount(b[el & has], minlength=NB)
    return ds, kind, tot, pos


if __name__ == "__main__":
    jobs = [j for j in v1.frames() if j[4] in ("fp_control", "agg_prone")]
    print(len(SETS), "sets,", len(jobs), "frames", flush=True)
    acc = {}
    from multiprocessing import Pool
    with Pool(2, maxtasksperchild=60) as pool:
        for ds, kind, tot, pos in pool.imap_unordered(job, jobs, chunksize=2):
            t, p = acc.get((ds, kind), (0, 0))
            acc[(ds, kind)] = (t + tot, p + pos)
    out = SETS[["uid", "sigma2_px", "region_peak_fraction", "k_sigma", "min_contrast", "min_peak_over_cyto", "max_area_px",
                "min_edge_dist_px", "large_max_area_px", "large_min_contrast", "vis_recall_ww", "vis_recall_u",
                "vis_fp_ww", "fp_worst_bin_rate_GFP", "fp_worst_bin_rate_RFP", "spike1"]].copy()
    for ds in ("GFP", "RFP"):
        t, p = acc[(ds, "fp_control")]
        rates = p / np.maximum(t, 1)
        ok = t >= 100
        out[f"ho_fp_{ds}"] = p.sum(1) / t.sum()
        out[f"ho_worst_{ds}"] = np.where(ok, rates, 0).max(1)
        out[f"ho_worst_bin_{ds}"] = EDGES[np.argmax(np.where(ok, rates, 0), 1)]
        ta, pa = acc[(ds, "agg_prone")]
        out[f"ho_agg_{ds}"] = pa.sum(1) / ta.sum()
    out["ho_feasible"] = ((out.ho_fp_GFP <= 0.05) & (out.ho_fp_RFP <= 0.05) & (out.ho_worst_GFP <= 0.08)
                          & (out.ho_worst_RFP <= 0.08))
    out.to_csv(os.path.join(V, "heldout_grid.csv"), index=False)
    print(out.ho_feasible.sum(), "of", len(out), "tuning-feasible fl_low sets also pass held-out FP-control limits")
    cols = ["uid", "sigma2_px", "region_peak_fraction", "k_sigma", "min_contrast", "min_peak_over_cyto", "max_area_px",
            "large_max_area_px", "large_min_contrast", "vis_recall_ww", "vis_fp_ww", "ho_worst_GFP", "ho_worst_RFP",
            "ho_fp_GFP", "ho_fp_RFP", "ho_agg_GFP", "ho_agg_RFP", "spike1"]
    print(out[out.uid.isin(["a91", "e2615"])][cols].round(4).to_string())
    print(out[out.ho_feasible].sort_values("vis_recall_ww", ascending=False)[cols].head(25).round(4).to_string())
