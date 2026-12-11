#!/usr/bin/env python
"""06c_select.py — choose a more sensitive dog focus detector from the 06b extraction + blind labels.

Run (analysis env, ~3-5 min, < 1.5 GB):
  python 06c_select.py [--skip-sweep]

Inputs (05_aggregation/sensitivity_2026-10/):
  labels_annotator_A.csv, labels_annotator_B.csv   blind labels (0 diffuse / 1 punctum / 2 unsure)
  hidden/cell_key.parquet                          anon id -> cell, stratum, design weight
  hidden/extract/*                                 06b candidate regions (all variants, LOOSE prefilter)
  hidden/sweep_*.parquet                           06b default grid (1152 sets)
Outputs (selection/):
  labels_merged.csv          per-cell A/B labels, consensus truth, current detection
  agreement.txt              A vs B agreement, Cohen kappa
  sweep2_*.parquet           extended grid (06b engine; min_peak_over_cyto up to 1.8, min_contrast 0.6,
                             k_sigma 5 and an optional "large bright focus" exception to max_area_px)
  tradeoff_all_sets.csv      every set of both grids with visual / FP-control / spike-in metrics + feasibility
  tradeoff_table.csv         compact table (current, chosen, best per family, one-parameter changes)
  tradeoff_recall_vs_fp.png  visual recall vs FP-control worst-bin rate / visual FP rate
  chosen_set.json            the selected set + current set metrics + bootstrap CIs
  spike_classes_current_vs_chosen.csv

Visual metrics.  The 480 annotated cells are a stratified sample (stratum = well x current detection x
expression tertile, 2/3 from currently zero-focus cells), so plain rates are biased.  Three estimators:
  ww (PRIMARY, "well-balanced"): design weight normalised to mean 1 within each well -> corrects the
     within-well over-sampling of zero-focus / bright cells; each well counts by its annotated cells.
  dw (design-weighted, weight = stratum pool / n sampled): unbiased for all call-eligible cells of the
     sampled frames, but between-well pool sizes make it unstable here: Kish n_eff of the 100 positives = 30,
     and the 6 positives of one well (RFP C3, 16 sampled cells, weights 400-870) carry 25 % of the weight.
  u  (unweighted): plain share of the annotated cells (over-represents currently detected positives).
  visual recall  = share of consensus positives (A = B = 1) with >= 1 focus
  visual FP rate = share of consensus negatives (A = B = 0) with >= 1 focus
The rule is applied with ww; dw and u results are reported (chosen_set.json, tradeoff_table.csv).

Large bright focus exception (new optional filter, foci.py keys large_max_area_px / large_min_contrast):
  a region with max_area_px < area <= large_max_area_px is kept only if its response peak exceeds
  large_min_contrast x the cell median (in addition to all other tests).  Motivation: 7/31 current misses
  are compact bright blobs whose half-max core is 45-100 px (contrast 1-10x), whereas nucleus- or
  vacuole-sized regions of diffuse cells have low contrast.

SELECTION RULE (written to chosen_set.json and the report):
  feasible = FP-control rate <= 5 % overall (GFP and RFP separately) AND <= 8 % in every FP-control
             expression bin with >= 100 cells (GFP and RFP) AND visual FP rate <= 5 % AND visual FP rate
             <= current + 3 points (visual metrics: well-balanced estimator ww);
  among feasible sets maximise visual recall; sets within 2 points of the best are tied ->
  keep those within 2 points of the best spike-in recall at amplitude 1x (mean of GFP and RFP) ->
  simplest: fl_low before hybrid_mid, no large-focus exception before exception, fewer parameters changed
  from the current set -> then (recall and spike-in are tied by construction) lower FP-control worst-bin
  rate -> lower visual FP rate -> higher visual recall.
"""
import os
import sys
import json
import argparse
import importlib.util
import itertools

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, "..", "..", "scripts"))  # repository scripts/
sys.path.insert(0, SCRIPTS)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402

spec = importlib.util.spec_from_file_location("s06b", os.path.join(HERE, "06b_foci_sensitivity.py"))
S = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S)

CFG = common.load_config()
BASE = S.base_dir(CFG)
OUT = os.path.join(BASE, "selection")
os.makedirs(OUT, exist_ok=True)
CUR_ID_OLD = 91          # current set in the 06b default grid (verified: is_current)

# extended grid (all values inside the 06b LOOSE prefilter, so the stored regions are sufficient)
EXT_GRID = {"k_sigma": [3.0, 4.0, 5.0], "min_contrast": [0.5, 0.6, 0.75, 1.0],
            "min_peak_over_cyto": [1.0, 1.2, 1.4, 1.6, 1.8], "max_area_px": [40, 80],
            "min_edge_dist_px": [1, 2], "min_area_px": [3]}
LARGE_OPTS = [(0, np.nan), (80, 2.0), (80, 3.0), (160, 2.0), (160, 3.0)]   # (large_max_area_px, large_min_contrast)
PARAM_COLS = ["channel", "sigma2_px", "region_peak_fraction", "k_sigma", "min_contrast", "min_peak_over_cyto",
              "max_area_px", "min_edge_dist_px", "min_area_px", "large_max_area_px", "large_min_contrast"]
CURRENT = {"channel": "low", "sigma2_px": 3.0, "region_peak_fraction": 0.5, "k_sigma": 3.0, "min_contrast": 1.0,
           "min_peak_over_cyto": 1.0, "max_area_px": 40, "min_edge_dist_px": 2, "min_area_px": 3,
           "large_max_area_px": 0, "large_min_contrast": np.nan}


def pkey(df):
    """Canonical string of the parameter tuple (numeric columns formatted with %g, NaN -> nan)."""
    parts = [df["channel"].astype(str)]
    for c in PARAM_COLS[1:]:
        parts.append(df[c].astype(float).map(lambda v: "nan" if not np.isfinite(v) else f"{v:g}"))
    out = parts[0]
    for p_ in parts[1:]:
        out = out + "|" + p_
    return out


def match(allr, params):
    """Rows of allr whose parameters equal `params` (dict over PARAM_COLS)."""
    return allr.param_key == pkey(pd.DataFrame([params])).iloc[0]


# ----------------------------------------------------------------------------- engine extension
def posthoc_keep_ext(peak_r, sig, ref, peak_js, cyto, area, elong, peak_dist, f, max_elong):
    """06b.posthoc_keep (= foci.select, dog, sigma_mode noise) + optional large bright focus exception."""
    thr = np.fmax(float(f["k_sigma"]) * sig, float(f["min_contrast"]) * ref)
    base = ((peak_r > thr) & (area >= float(f["min_area_px"])) & (elong <= float(max_elong))
            & (peak_dist >= float(f["min_edge_dist_px"])) & (peak_js >= float(f["min_peak_over_cyto"]) * cyto))
    size_ok = area <= float(f["max_area_px"])
    lmax = float(f.get("large_max_area_px", 0) or 0)
    if lmax > float(f["max_area_px"]):
        size_ok = size_ok | ((area <= lmax) & (peak_r > float(f["large_min_contrast"]) * ref))
    return base & size_ok


def build_sets_ext(grid):
    rows = []
    keys = list(EXT_GRID)
    for ch, s2, rpf in itertools.product(S.CHANNELS, S.SIGMA2, S.RPF):
        for vals in itertools.product(*[grid[k] for k in keys]):
            d = dict(zip(keys, vals))
            for lm, lc in LARGE_OPTS:
                if lm and lm <= d["max_area_px"]:
                    continue
                rows.append(dict(channel=ch, sigma2_px=s2, region_peak_fraction=rpf, **d,
                                 large_max_area_px=lm, large_min_contrast=lc))
    s = pd.DataFrame(rows)
    s.insert(0, "set_id", np.arange(len(s), dtype=np.int32))
    return s


def run_ext_sweep():
    S.posthoc_keep = posthoc_keep_ext
    S.build_sets = build_sets_ext
    S.FILTER_KEYS = list(EXT_GRID) + ["large_max_area_px", "large_min_contrast"]
    P = S.dog_params(CFG)
    cells, regs, spk, sregs, tim = S.load_extract(CFG)
    key = pd.read_parquet(S.hid(CFG, "cell_key.parquet"))
    edges = ac.expression_bins(CFG)
    res, sc, fpb, wr, scl = S.sweep(cells, regs, spk, sregs, EXT_GRID, float(P["max_elongation"]), edges,
                                    min_bin_cells=int(CFG["foci"]["study"].get("min_cells_per_bin", 100)),
                                    timing=tim, key=key)
    for nm, df in [("results", res), ("cells", sc), ("fp_bins", fpb), ("well_rates", wr), ("spike_classes", scl)]:
        df.to_parquet(os.path.join(OUT, f"sweep2_{nm}.parquet"), index=False)
    print(f"extended sweep: {len(res)} sets in {res.t_sweep_total_s.iloc[0]:.0f}s")


# ----------------------------------------------------------------------------- labels
def cohen_kappa(x, y):
    cats = sorted(set(x) | set(y))
    t = pd.crosstab(pd.Categorical(x, cats), pd.Categorical(y, cats)).to_numpy(float)
    n = t.sum()
    po = np.trace(t) / n
    pe = (t.sum(0) * t.sum(1)).sum() / n ** 2
    return (po - pe) / (1 - pe), po


def load_labels():
    a = pd.read_csv(os.path.join(BASE, "labels_annotator_A.csv"))
    b = pd.read_csv(os.path.join(BASE, "labels_annotator_B.csv"))
    m = a.merge(b, on="id", suffixes=("_A", "_B"), validate="one_to_one")
    key = pd.read_parquet(S.hid(CFG, "cell_key.parquet"))
    m = m.merge(key, left_on="id", right_on="anon_id", validate="one_to_one")
    assert len(m) == 480
    # well-balanced weight: design weight normalised to mean 1 within each well (corrects the within-well
    # stratification by current detection x expression tertile; each well counts by its annotated cells)
    m["w_well"] = m.design_weight / m.groupby(["dataset", "well"]).design_weight.transform("mean")
    m["truth"] = np.where((m.label_A == 1) & (m.label_B == 1), 1,
                          np.where((m.label_A == 0) & (m.label_B == 0), 0, -1))
    k3, po3 = cohen_kappa(m.label_A.to_numpy(), m.label_B.to_numpy())
    both = m[m.label_A.isin([0, 1]) & m.label_B.isin([0, 1])]
    k2, po2 = cohen_kappa(both.label_A.to_numpy(), both.label_B.to_numpy())
    # unsure merged with 0 / with 1
    kz, poz = cohen_kappa(np.where(m.label_A == 1, 1, 0), np.where(m.label_B == 1, 1, 0))
    ko, poo = cohen_kappa(np.where(m.label_A == 0, 0, 1), np.where(m.label_B == 0, 0, 1))
    ct = pd.crosstab(m.label_A, m.label_B)
    txt = ["Annotator agreement (480 cells; labels 0 diffuse, 1 punctum, 2 unsure)", "",
           "rows = A, columns = B", ct.to_string(), "",
           f"3-class (0/1/2): agreement {po3:.3f}, Cohen kappa {k3:.3f}",
           f"binary on cells both scored 0/1 (n={len(both)}): agreement {po2:.3f}, Cohen kappa {k2:.3f}",
           f"binary, unsure -> 0: agreement {poz:.3f}, kappa {kz:.3f}; unsure -> 1: agreement {poo:.3f}, kappa {ko:.3f}",
           f"consensus: positive (A=B=1) {int((m.truth == 1).sum())}, negative (A=B=0) {int((m.truth == 0).sum())}, "
           f"ambiguous {int((m.truth == -1).sum())}",
           "", "consensus by dataset x group:", pd.crosstab([m.dataset, m.group], m.truth).to_string()]
    with open(os.path.join(OUT, "agreement.txt"), "w") as fh:
        fh.write("\n".join(txt) + "\n")
    print("\n".join(txt[-12:-3]))
    m.to_csv(os.path.join(OUT, "labels_merged.csv"), index=False)
    return m, dict(kappa3=k3, agree3=po3, kappa_bin=k2, agree_bin=po2, n_bin=len(both))


# ----------------------------------------------------------------------------- metrics
EST = {"ww": "w_well", "dw": "design_weight", "u": "one"}   # estimator suffix -> weight column


def visual_metrics(sc, lab):
    """Per set: visual recall / FP rate under the three estimators (ww primary), per dataset, per annotator."""
    x = sc.merge(lab[["anon_id", "truth", "w_well", "design_weight", "dataset", "label_A", "label_B"]], on="anon_id")
    x["one"] = 1.0
    out = {}
    subsets = [("vis_recall", x.truth == 1), ("vis_fp", x.truth == 0), ("recallA", x.label_A == 1),
               ("recallB", x.label_B == 1), ("fpA", x.label_A == 0), ("fpB", x.label_B == 0),
               ("recall_GFP", (x.truth == 1) & (x.dataset == "GFP")), ("recall_RFP", (x.truth == 1) & (x.dataset == "RFP")),
               ("fp_GFP", (x.truth == 0) & (x.dataset == "GFP")), ("fp_RFP", (x.truth == 0) & (x.dataset == "RFP"))]
    for e, wc in EST.items():
        x["hw"] = x.has_focus * x[wc]
        for nm, sel in subsets:
            g = x[sel].groupby("set_id").agg(hw=("hw", "sum"), w=(wc, "sum"))
            out[f"{nm}_{e}"] = g.hw / g.w
    return pd.DataFrame(out)


def assemble(lab):
    old = pd.read_parquet(S.hid(CFG, "sweep_results.parquet"))
    old["large_max_area_px"], old["large_min_contrast"] = 0, np.nan
    old_sc = pd.read_parquet(S.hid(CFG, "sweep_cells.parquet"))
    new = pd.read_parquet(os.path.join(OUT, "sweep2_results.parquet"))
    new_sc = pd.read_parquet(os.path.join(OUT, "sweep2_cells.parquet"))
    old = old.join(visual_metrics(old_sc, lab), on="set_id")
    new = new.join(visual_metrics(new_sc, lab), on="set_id")
    old["grid"], new["grid"] = "06b", "ext"
    old["uid"] = "a" + old.set_id.astype(str)
    new["uid"] = "e" + new.set_id.astype(str)
    common_cols = [c for c in old.columns if c in new.columns]
    allr = pd.concat([old[common_cols], new[common_cols]], ignore_index=True)
    # the two grids overlap: keep one row per parameter tuple (identical engine -> identical metrics)
    allr["param_key"] = pkey(allr)
    dup = allr.duplicated("param_key", keep="first")
    chk = allr[allr.param_key.isin(allr.param_key[dup])].groupby("param_key")[
        ["vis_recall_ww", "vis_fp_ww", "fp_worst_bin_rate", "spike_recall"]].nunique()
    assert (chk <= 1).all().all(), "overlapping sets disagree between the two sweeps"
    allr = allr[~dup].reset_index(drop=True)
    allr["spike1"] = (allr.spike_recall_GFP_amp1 + allr.spike_recall_RFP_amp1) / 2
    allr["spike05"] = (allr["spike_recall_GFP_amp0.5"] + allr["spike_recall_RFP_amp0.5"]) / 2
    allr["spike2"] = (allr.spike_recall_GFP_amp2 + allr.spike_recall_RFP_amp2) / 2
    allr["fp_rate_max"] = allr[["fp_rate_GFP", "fp_rate_RFP"]].max(axis=1)
    allr["n_changed"] = (allr.channel != CURRENT["channel"]).astype(int) + sum(
        (~np.isclose(allr[c].astype(float), float(CURRENT[c]))).astype(int)
        for c in PARAM_COLS[1:] if c != "large_min_contrast")
    allr["large_rule"] = allr.large_max_area_px.astype(float) > 0
    return allr


def apply_rule(allr, e, tag):
    """Feasibility + selection with visual estimator e (ww / dw / u). Adds feas columns with suffix tag."""
    cur = allr[allr.param_key == pkey(pd.DataFrame([CURRENT])).iloc[0]]
    assert len(cur) == 1, len(cur)
    cur_vfp = float(cur[f"vis_fp_{e}"].iloc[0])
    fo = (allr.fp_rate_GFP <= 0.05) & (allr.fp_rate_RFP <= 0.05)
    fb = allr.fp_worst_bin_rate <= 0.08
    fv = (allr[f"vis_fp_{e}"] <= 0.05 + 1e-12) & (allr[f"vis_fp_{e}"] <= cur_vfp + 0.03 + 1e-12)
    allr[f"feas_fp_overall"], allr[f"feas_fp_bins"] = fo, fb
    allr[f"feas_vis_fp{tag}"], allr[f"feasible{tag}"] = fv, fo & fb & fv
    f = allr[allr[f"feasible{tag}"]].copy()
    rc = f"vis_recall_{e}"
    best = f[rc].max()
    t = f[f[rc] >= best - 0.02 - 1e-12]
    t = t[t.spike1 >= t.spike1.max() - 0.02 - 1e-12].copy()
    t["ch_rank"] = (t.channel != "low").astype(int)
    t = t.sort_values(["ch_rank", "large_rule", "n_changed", "fp_worst_bin_rate", f"vis_fp_{e}", rc],
                      ascending=[True, True, True, True, True, False])
    return t.iloc[0], t, best


def bootstrap(lab, hc_map, hn_map, n=4000, seed=1):
    """Paired bootstrap over annotated cells (resampled within dataset x group; weights fixed per cell)."""
    rng = np.random.default_rng(seed)
    x = lab[lab.truth >= 0].reset_index(drop=True)
    hc = x.anon_id.map(hc_map).to_numpy(float)
    hn = x.anon_id.map(hn_map).to_numpy(float)
    t = x.truth.to_numpy()
    W = {e: (np.ones(len(x)) if wc == "one" else x[wc].to_numpy(float)) for e, wc in EST.items()}
    strata = [np.flatnonzero(m) for _, m in x.groupby(["dataset", "group"]).indices.items()] \
        if False else [ix for ix in x.groupby(["dataset", "group"]).indices.values()]
    res = {f"{w}_{k}_{e}": [] for w in ("current", "chosen", "diff") for k in ("recall", "fp") for e in EST}
    for _ in range(n):
        idx = np.concatenate([rng.choice(g, len(g)) for g in strata])
        tt = t[idx]
        p, q = tt == 1, tt == 0
        for e in EST:
            ww = W[e][idx]
            vals = {}
            for nm, h in (("current", hc[idx]), ("chosen", hn[idx])):
                vals[nm] = ((ww[p] * h[p]).sum() / ww[p].sum(), (ww[q] * h[q]).sum() / ww[q].sum())
                res[f"{nm}_recall_{e}"].append(vals[nm][0])
                res[f"{nm}_fp_{e}"].append(vals[nm][1])
            res[f"diff_recall_{e}"].append(vals["chosen"][0] - vals["current"][0])
            res[f"diff_fp_{e}"].append(vals["chosen"][1] - vals["current"][1])
    return {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in res.items()}


def plot(allr, cur, ch, ch_dw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.4), dpi=120)
    fam = allr.channel + np.where(allr.large_rule, " + large-focus rule", "")
    cols = {"low": "#1f77b4", "hybrid_mid": "#ff7f0e", "low + large-focus rule": "#2ca02c",
            "hybrid_mid + large-focus rule": "#d62728"}
    panels = [(axs[0], "fp_worst_bin_rate", "vis_recall_ww", "FP-control rate, worst expression bin (>=100 cells) (%)", 8),
              (axs[1], "vis_fp_ww", "vis_recall_ww", "visual FP rate, consensus negatives, well-balanced (%)", 5),
              (axs[2], "fp_worst_bin_rate", "vis_recall_u", "FP-control rate, worst expression bin (>=100 cells) (%)", 8)]
    for ax, xc, yc, xl, lim in panels:
        for nm, c in cols.items():
            s = allr[(fam == nm)]
            ax.scatter(s[xc] * 100, s[yc] * 100, s=5, c=c, alpha=0.18, lw=0, label=nm)
        fs = allr[allr.feasible]
        ax.scatter(fs[xc] * 100, fs[yc] * 100, s=9, facecolors="none", edgecolors="k", lw=0.35,
                   alpha=0.45, label="feasible (all constraints, well-balanced)")
        ax.scatter(cur[xc] * 100, cur[yc] * 100, s=90, marker="X", c="k", label="current (2026-10-01)", zorder=5)
        ax.scatter(ch_dw[xc] * 100, ch_dw[yc] * 100, s=70, marker="D", c="violet", edgecolors="k", lw=0.6,
                   label="rule with design-weighted recall (not used)", zorder=5)
        ax.scatter(ch[xc] * 100, ch[yc] * 100, s=170, marker="*", c="gold", edgecolors="k", lw=0.8,
                   label="chosen (2026-10-06)", zorder=6)
        ax.axvline(lim, color="grey", ls="--", lw=0.8)
        ax.set_xlabel(xl)
        ax.set_ylabel(("visual recall, consensus positives, " +
                       ("well-balanced" if yc.endswith("ww") else "unweighted") + " (%)"))
        ax.set_xlim(0, 30)
        ax.set_ylim(0, 101)
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=7, loc="lower right", markerscale=2)
    axs[0].set_title("primary: recall vs FP-control worst bin (limit 8 %)", fontsize=10)
    axs[1].set_title("primary: recall vs visual FP rate (limit 5 %)", fontsize=10)
    axs[2].set_title("check: unweighted recall on the 100 annotated positives", fontsize=10)
    fig.suptitle(f"dog detector parameter sets (n={len(allr)}): consensus positives n=100, negatives n=263", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "tradeoff_recall_vs_fp.png"))
    plt.close(fig)


SHOW = ["uid", "grid"] + PARAM_COLS + [f"{m}_{e}" for m in ("vis_recall", "vis_fp") for e in EST] + \
    ["recallA_ww", "recallB_ww", "fpA_ww", "fpB_ww", "recall_GFP_ww", "recall_RFP_ww", "fp_GFP_ww", "fp_RFP_ww",
     "fp_rate_GFP", "fp_rate_RFP", "fp_worst_bin_rate_GFP", "fp_worst_bin_GFP", "fp_worst_bin_rate_RFP",
     "fp_worst_bin_RFP", "spike05", "spike1", "spike2", "spike_recall", "spike_recall_puncta", "spike_recall_large",
     "elig_rate_GFP_agg_prone", "elig_rate_RFP_agg_prone", "elig_rate_GFP_intermediate", "elig_rate_RFP_intermediate",
     "elig_rate_GFP_diffuse_H", "elig_rate_RFP_diffuse_H", "elig_rate_GFP_fp_control", "elig_rate_RFP_fp_control",
     "elig_mean_agg_GFP_agg_prone", "elig_mean_agg_RFP_agg_prone", "t_detect_frame_s_median", "n_changed",
     "feasible", "feas_fp_overall", "feas_fp_bins", "feas_vis_fp", "feasible_dw", "feasible_u"]


def _clean(d):
    return {k: (v.item() if hasattr(v, "item") else v) for k, v in d.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-sweep", action="store_true")
    args = ap.parse_args()
    lab, agree = load_labels()
    if not args.skip_sweep or not os.path.exists(os.path.join(OUT, "sweep2_results.parquet")):
        run_ext_sweep()
    allr = assemble(lab)
    ch, tied, best = apply_rule(allr, "ww", "")          # primary
    ch_dw, tied_dw, best_dw = apply_rule(allr, "dw", "_dw")
    ch_u, tied_u, best_u = apply_rule(allr, "u", "_u")
    cur = allr[allr.param_key == pkey(pd.DataFrame([CURRENT])).iloc[0]].iloc[0]
    allr["is_current"] = allr.uid == cur.uid
    allr["is_chosen"] = allr.uid == ch.uid
    ch = allr[allr.is_chosen].iloc[0]
    ch_dw = allr[allr.uid == ch_dw.uid].iloc[0]
    ch_u = allr[allr.uid == ch_u.uid].iloc[0]
    allr.to_csv(os.path.join(OUT, "tradeoff_all_sets.csv"), index=False)
    sc = pd.concat([pd.read_parquet(S.hid(CFG, "sweep_cells.parquet")).assign(uid=lambda d: "a" + d.set_id.astype(str)),
                    pd.read_parquet(os.path.join(OUT, "sweep2_cells.parquet")).assign(uid=lambda d: "e" + d.set_id.astype(str))])
    keep_uids = [cur.uid, ch.uid, ch_dw.uid, ch_u.uid]
    scs = sc[sc.uid.isin(keep_uids)]
    scs.to_parquet(os.path.join(OUT, "cells_current_vs_chosen.parquet"), index=False)
    hm = {u: g.set_index("anon_id").has_focus for u, g in scs.groupby("uid")}
    bs = bootstrap(lab, hm[cur.uid], hm[ch.uid])
    rows = [("current", cur), ("CHOSEN (rule, well-balanced visual metrics)", ch),
            ("rule with design-weighted visual metrics (not used)", ch_dw),
            ("rule with unweighted visual metrics (not used)", ch_u)]
    f = allr[allr.feasible]
    for nm, sel in [("best feasible hybrid_mid", f.channel == "hybrid_mid"),
                    ("best feasible low, no large-focus rule", (f.channel == "low") & ~f.large_rule),
                    ("best feasible low, s2=3, rpf=0.5, no large-focus rule",
                     (f.channel == "low") & ~f.large_rule & (f.sigma2_px == 3) & (f.region_peak_fraction == 0.5)),
                    ("best feasible within the 06b default grid", f.grid == "06b")]:
        s_ = f[sel]
        if len(s_):
            rows.append((nm, s_.sort_values(["vis_recall_ww", "spike1"], ascending=False).iloc[0]))
    for c, vals in [("k_sigma", [4.0, 5.0]), ("min_contrast", [0.75, 0.6, 0.5]), ("min_peak_over_cyto", [1.6]),
                    ("max_area_px", [80, 160]), ("min_edge_dist_px", [1]), ("sigma2_px", [4.0]),
                    ("region_peak_fraction", [0.3]), ("channel", ["hybrid_mid"])]:
        for v in vals:
            m = match(allr, dict(CURRENT, **{c: v}))
            if m.sum():
                rows.append((f"current with {c}={v}", allr[m].iloc[0]))
    for lm, lc in [(80, 3.0), (160, 3.0)]:
        m = match(allr, dict(CURRENT, large_max_area_px=lm, large_min_contrast=lc))
        if m.sum():
            rows.append((f"current + large-focus rule {lm}px/{lc:g}x", allr[m].iloc[0]))
    # chosen with one parameter reverted to the current value (which change matters)
    for c in PARAM_COLS:
        if c in ("large_min_contrast", "min_area_px"):
            continue
        if c == "large_max_area_px":
            d = dict(ch[PARAM_COLS].to_dict(), large_max_area_px=0, large_min_contrast=np.nan)
        else:
            d = dict(ch[PARAM_COLS].to_dict(), **{c: CURRENT[c]})
        m = match(allr, d)
        if m.sum() and not allr[m].iloc[0].uid == ch.uid:
            rows.append((f"chosen with {c} reverted to current", allr[m].iloc[0]))
    tab = pd.DataFrame([dict(row=nm, **r[SHOW].to_dict()) for nm, r in rows])
    tab.to_csv(os.path.join(OUT, "tradeoff_table.csv"), index=False)
    scl = pd.concat([pd.read_parquet(S.hid(CFG, "sweep_spike_classes.parquet")).assign(uid=lambda d: "a" + d.set_id.astype(str)),
                     pd.read_parquet(os.path.join(OUT, "sweep2_spike_classes.parquet")).assign(uid=lambda d: "e" + d.set_id.astype(str))])
    scl = scl[scl.uid.isin([cur.uid, ch.uid])].copy()
    scl["which"] = np.where(scl.uid == cur.uid, "current", "chosen")
    scl.pivot_table(index=["dataset", "sigma_px", "amp_rel"], columns="which", values="recall").join(
        scl[scl.which == "current"].set_index(["dataset", "sigma_px", "amp_rel"]).n_spikes)[
        ["n_spikes", "current", "chosen"]].to_csv(os.path.join(OUT, "spike_classes_current_vs_chosen.csv"))
    fpb = pd.concat([pd.read_parquet(S.hid(CFG, "sweep_fp_bins.parquet")).assign(uid=lambda d: "a" + d.set_id.astype(str)),
                     pd.read_parquet(os.path.join(OUT, "sweep2_fp_bins.parquet")).assign(uid=lambda d: "e" + d.set_id.astype(str))])
    fpb = fpb[fpb.uid.isin([cur.uid, ch.uid])].copy()
    fpb["which"] = np.where(fpb.uid == cur.uid, "current", "chosen")
    fpb.pivot_table(index=["dataset", "bin_log10_lo", "n_cells"], columns="which", values="fp_rate")[
        ["current", "chosen"]].to_csv(os.path.join(OUT, "fp_bins_current_vs_chosen.csv"))
    wr = pd.concat([pd.read_parquet(S.hid(CFG, "sweep_well_rates.parquet")).assign(uid=lambda d: "a" + d.set_id.astype(str)),
                    pd.read_parquet(os.path.join(OUT, "sweep2_well_rates.parquet")).assign(uid=lambda d: "e" + d.set_id.astype(str))])
    wr = wr[wr.uid.isin([cur.uid, ch.uid])].copy()
    wr["which"] = np.where(wr.uid == cur.uid, "current", "chosen")
    wr.pivot_table(index=["dataset_well", "n_cells"], columns="which", values="has_focus_rate")[
        ["current", "chosen"]].to_csv(os.path.join(OUT, "well_rates_current_vs_chosen.csv"))
    plot(allr, cur, ch, ch_dw)
    js = {"selection_rule": __doc__.split("SELECTION RULE (written to chosen_set.json and the report):")[1].strip(),
          "agreement": agree, "n_sets": int(len(allr)), "n_feasible": int(allr.feasible.sum()),
          "best_feasible_vis_recall_ww": float(best), "n_tied_after_spike": int(len(tied)),
          "tied_sets": tied[["uid"] + PARAM_COLS + ["vis_recall_ww", "vis_fp_ww", "fp_worst_bin_rate", "spike1"]]
          .to_dict("records"),
          "current": _clean(cur[SHOW].to_dict()), "chosen": _clean(ch[SHOW].to_dict()),
          "chosen_if_design_weighted": _clean(ch_dw[SHOW].to_dict()),
          "chosen_if_unweighted": _clean(ch_u[SHOW].to_dict()),
          "bootstrap_95ci_current_vs_chosen": bs}
    with open(os.path.join(OUT, "chosen_set.json"), "w") as fh:
        json.dump(js, fh, indent=1, default=str)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    print(f"{len(allr)} sets, {int(allr.feasible.sum())} feasible (ww); best feasible ww recall {best:.3f}; "
          f"{len(tied)} tied after spike tie-break")
    print(tab[["row"] + PARAM_COLS + ["vis_recall_ww", "vis_recall_dw", "vis_recall_u", "vis_fp_ww", "vis_fp_dw",
                                     "fp_rate_GFP", "fp_rate_RFP", "fp_worst_bin_rate_GFP", "fp_worst_bin_rate_RFP",
                                     "spike1", "feasible"]].round(3).to_string())
    print(json.dumps({k: [round(v[0], 3), round(v[1], 3)] for k, v in bs.items()}))
    print(tied[PARAM_COLS + ["vis_recall_ww", "vis_fp_ww", "fp_worst_bin_rate", "spike1", "n_changed"]]
          .head(15).round(3).to_string())


if __name__ == "__main__":
    main()
