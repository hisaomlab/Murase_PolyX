#!/usr/bin/env python
"""06f_polyY_quant.py -- quantitative profile of Poly10Y (GFP B16 / RFP C16).

Why: Y was rarely puncta-positive (07_summary/sample_summary.csv: puncta obs/FP-expected GFP 1.11, RFP 1.43).
Is that a "mostly diffuse" phenotype, or does Y carry inhomogeneity the focus detector does not count?
Fluorescence cannot prove physical aggregation -> puncta / foci / aggregation-like only.
One well per condition (n = 1 biological replicate). CIs = field-cluster bootstrap (the 9 fields of one well
resampled with replacement; technical/spatial variability only); cells are never replicates.
GFP and RFP are analysed separately; absolute GFP vs RFP intensities are never compared.

READ-ONLY on every existing output (07_summary, 05 calls, 04 features, 02 masks, raw images); writes ONLY
05_aggregation/polyY_check_2026-10/quant/.

Stages (default: all, in this order)
  tables : Q1-Q6 from 07_summary / 05 call files / 04 per-cell features (no images)
  images : primary detector (foci.py dog, current cfg foci.dog) re-run on sampled frames (every 3rd in-window
           timepoint <= common window, all 9 fields) of Y / FP / H / W / F -> per-cell candidate-region scores
           (threshold relaxation, sole-blocking filter, threshold regime). Exactness check: kept regions per
           cell == stored 05 n_foci.
  isum   : summaries of the image stage
Run: python 06f_polyY_quant.py [--stage tables|images|isum|all] [--workers 3]

Definitions used throughout
  cells        : call-eligible cells of the 05 call files (analysis-grade = seg-ok, unsaturated, inside the latched
                 reliable window; AND expressing = mean_bc > Vector p99 of the same time bin)
  common window: 0 .. min(window_end_h of Y, window_end_h of FP) per dataset (sample_summary.csv), so Y and the
                 FP reference cover the same period (GFP FP ends at 15.1 h, RFP Y at 17.1 h). Periods inside it:
                 0-5 h, 5-10 h, 10 h-end. "all" = every in-window frame of each well (= 05 definition).
  expr bins    : analysis_common.expression_bins (0.25 log10 mean_bc); a bin is "matched" when the reference has
                 >= analysis.min_cells_per_bin (50) cells in it.
  standardised : obs / expected, expected = sum over the sample's cells of the reference rate in their bin
                 (indirect standardisation, as 05 puncta_obs_over_fp_expected; ratio NaN if expected < 5 events);
                 difference = obs rate - expected rate (pt, standardised to the sample's expression distribution).
                 Joint bootstrap: sample fields and reference fields resampled independently.
  AUC          : expression-stratified P(X_sample > X_ref) (+0.5 ties), per bin with >= 50 cells in both, bins
                 weighted by the sample's cell count. 0.5 = no difference at matched expression.
"""
import os
import sys
import time
import argparse
import glob
import json

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))  # repository scripts/
import common  # noqa: E402
import analysis_common as ac  # noqa: E402
import foci  # noqa: E402

SAMPLES = ["Y", "FP", "H", "W", "F"]
REF = "FP"
DATASETS = ["GFP", "RFP"]
FIELDS = list(range(1, 10))
IMG_TP_STEP = 3
HIST_K = 500
CALL_COLS = ["field", "timepoint", "label", "track_id", "time_h", "call_eligible", "mean_bc", "log10_mean_bc",
             "n_foci", "puncta_positive", "aggregation_index", "aggregation_like", "tophat__n_foci",
             "local_ratio__n_foci", "mid__n_foci", "mid__sat_frac", "cv", "top5_fraction", "gini",
             "inv_entropy_norm", "p99_over_median", "area_um2", "bg_source"]
FEAT_COLS = ["timepoint", "label", "fraction_of_cell_area_in_foci", "focus_to_cytoplasm_ratio", "mean_focus_area_px",
             "max_focus_area_px", "total_focus_area_px", "brightest_focus_fraction", "mad_over_median",
             "p95_over_median", "aspect_ratio", "circularity"]
HET_METRICS = ["cv", "top5_fraction", "gini", "inv_entropy_norm", "p99_over_median", "mad_over_median",
               "p95_over_median"]
CONTEXT_METRICS = ["area_um2", "aspect_ratio"]


# ----------------------------------------------------------------------------- utilities
def outdir(cfg, *parts):
    p = os.path.join(cfg["output_dir"], "05_aggregation", "polyY_check_2026-10", "quant", *parts)
    os.makedirs(os.path.dirname(p) if os.path.splitext(p)[1] else p, exist_ok=True)
    return p


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def wcsv(df, cfg, name):
    p = outdir(cfg, name)
    tmp = p + ".tmp"
    df.to_csv(tmp, index=False, float_format="%.6g")
    os.replace(tmp, p)
    log(f"wrote {name} ({len(df)} rows)")


def read_csv(p):
    return pd.read_csv(p, keep_default_na=False, na_values=[""])


def wells_of(cfg):
    s = common.load_samples(cfg)
    return {(r.dataset, r.sample): r.well for r in s.itertuples()}


def common_window(cfg):
    ss = read_csv(os.path.join(cfg["output_dir"], "07_summary", "sample_summary.csv"))
    out = {}
    for ds in DATASETS:
        e = ss[(ss.dataset == ds) & ss["sample"].isin(["Y", REF])].set_index("sample")["window_end_h"]
        out[ds] = float(e.min())
    return out


def periods(tc):
    return [("common", 0.0, tc), ("0-5h", 0.0, 5.0), ("5-10h", 5.0, 10.0), (f"10h-{tc:.1f}h", 10.0, tc)]


def ebin(cfg, x):
    edges = ac.expression_bins(cfg)
    return np.clip(np.digitize(np.asarray(x, float), edges) - 1, 0, len(edges) - 2).astype(np.int64)


def boot_weights(n_fields, n_boot, rng):
    """Multiplicity of each field in each bootstrap replicate (fields drawn with replacement)."""
    picks = rng.integers(0, n_fields, size=(n_boot, n_fields))
    W = np.zeros((n_boot, n_fields))
    np.add.at(W, (np.repeat(np.arange(n_boot), n_fields), picks.ravel()), 1.0)
    return W


def q(a, p):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    return float(np.quantile(a, p)) if len(a) else np.nan


def ci(b):
    b = np.asarray(b, float)
    b = b[np.isfinite(b)]
    return (float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))) if len(b) > 10 else (np.nan, np.nan)


# ----------------------------------------------------------------------------- data
def load_cells(cfg, ds, well):
    parts = []
    for f in FIELDS:
        pc = os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{f:02d}.parquet")
        pf = os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{f:02d}.parquet")
        if not os.path.exists(pc):
            continue
        c = pd.read_parquet(pc, columns=CALL_COLS)
        c = c[c.call_eligible.astype(bool)]
        ft = pd.read_parquet(pf, columns=FEAT_COLS)
        c = c.merge(ft, on=["timepoint", "label"], how="left", validate="one_to_one")
        parts.append(c)
    d = pd.concat(parts, ignore_index=True)
    for c in d.columns:
        if d[c].dtype == np.float64 and c != "time_h":
            d[c] = d[c].astype(np.float32)
    d["dataset"], d["well"] = ds, well
    d["ebin"] = ebin(cfg, d.log10_mean_bc)
    d["fi"] = d.field.astype(int) - 1
    return d


class SampleData:
    """Cells of one (dataset, sample) + its fixed bootstrap weight matrix (shared by all statistics)."""

    def __init__(self, d, W):
        self.d, self.W = d, W


def fb(d, mask, val=None, nb=20, col="ebin"):
    """field x stratum sums (counts, or sums of val) for the rows in mask; stratum = expression bin by default."""
    fi = d.fi.to_numpy()[mask]
    bi = d[col].to_numpy()[mask]
    w = None if val is None else np.asarray(val, float)[mask]
    return np.bincount(fi * nb + bi, weights=w, minlength=9 * nb).reshape(9, nb)


# ----------------------------------------------------------------------------- statistics
def standardised(nS, kS, nR, kR, WS, WR, min_ref, min_exp=5.0):
    """Indirect standardisation of a binary endpoint to the reference's per-bin rate (+ joint bootstrap)."""
    nRb, kRb = nR.sum(0), kR.sum(0)
    valid = nRb >= min_ref
    with np.errstate(invalid="ignore", divide="ignore"):
        rR = np.where(valid, kRb / np.maximum(nRb, 1), np.nan)
    nSb, kSb = nS.sum(0), kS.sum(0)
    n = nSb[valid].sum()
    obs = kSb[valid].sum()
    exp = (nSb * np.nan_to_num(rR))[valid].sum()
    r = dict(n_cells=int(nSb.sum()), n_matched=int(n), coverage=float(n / nSb.sum()) if nSb.sum() else np.nan,
             obs_rate=float(obs / n) if n else np.nan, exp_rate=float(exp / n) if n else np.nan,
             n_ref_cells=int(nRb.sum()), ref_rate_raw=float(kRb.sum() / nRb.sum()) if nRb.sum() else np.nan,
             obs_events=float(obs), exp_events=float(exp))
    r["ratio"] = float(obs / exp) if exp >= min_exp else np.nan
    r["diff_pt"] = 100 * (r["obs_rate"] - r["exp_rate"])
    NS, KS, NR, KR = WS @ nS, WS @ kS, WR @ nR, WR @ kR
    V = valid[None, :] & (NR > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        RR = np.where(V, KR / np.maximum(NR, 1), 0.0)
        O = (KS * V).sum(1)
        N = (NS * V).sum(1)
        E = (NS * RR).sum(1)
        ratio_b = np.where(E >= min_exp, O / E, np.nan)
        diff_b = 100 * (O / N - E / N)
    r["ratio_ci_lo"], r["ratio_ci_hi"] = ci(ratio_b)
    r["diff_pt_ci_lo"], r["diff_pt_ci_hi"] = ci(diff_b)
    return r


def bin_rates(nS, kS, WS):
    """Per-bin rate with own-field bootstrap CI."""
    nb, kb = nS.sum(0), kS.sum(0)
    NS, KS = WS @ nS, WS @ kS
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = kb / nb
        RB = KS / NS
    lo = np.array([ci(RB[:, j])[0] for j in range(nS.shape[1])])
    hi = np.array([ci(RB[:, j])[1] for j in range(nS.shape[1])])
    return nb, rate, lo, hi, RB


def auc_exact(xs, xr):
    """P(xs > xr) + 0.5 P(tie), exact via ranks."""
    from scipy.stats import rankdata
    n1, n2 = len(xs), len(xr)
    rk = rankdata(np.concatenate([xs, xr]))
    return float((rk[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2))


def strat_auc(dS, dR, col, mS, mR, WS, WR, cfg, rng_sub, max_cells=20000, scol="ebin", nb=None):
    """Expression-stratified AUC (sample vs reference) for metric col, rows mS / mR; bootstrap from per-field
    histograms on a per-bin quantile grid (HIST_K levels) of the pooled values."""
    a = ac.acfg(cfg)
    min_n = int(a["min_cells_per_bin"])
    xs_all, bs_all, fs_all = dS[col].to_numpy(float)[mS], dS[scol].to_numpy()[mS], dS.fi.to_numpy()[mS]
    xr_all, br_all, fr_all = dR[col].to_numpy(float)[mR], dR[scol].to_numpy()[mR], dR.fi.to_numpy()[mR]
    oks, okr = np.isfinite(xs_all), np.isfinite(xr_all)
    xs_all, bs_all, fs_all = xs_all[oks], bs_all[oks], fs_all[oks]
    xr_all, br_all, fr_all = xr_all[okr], br_all[okr], fr_all[okr]
    nb = nb or len(ac.expression_bins(cfg)) - 1
    aucs, wts, boot_num = [], [], np.zeros(WS.shape[0])
    boot_den = np.zeros(WS.shape[0])
    for b in range(nb):
        s, r = bs_all == b, br_all == b
        if s.sum() < min_n or r.sum() < min_n:
            continue
        xs, xr = xs_all[s], xr_all[r]
        # exact point estimate (random subsample cap only for speed of ranking; seeded)
        xs_e = xs if len(xs) <= max_cells else rng_sub.choice(xs, max_cells, replace=False)
        xr_e = xr if len(xr) <= max_cells else rng_sub.choice(xr, max_cells, replace=False)
        aucs.append(auc_exact(xs_e, xr_e))
        wts.append(s.sum())
        edges = np.unique(np.quantile(np.concatenate([xs, xr]), np.linspace(0, 1, HIST_K + 1)[1:-1]))
        ks = np.searchsorted(edges, xs, side="right")
        kr = np.searchsorted(edges, xr, side="right")
        K = len(edges) + 1
        HS = np.bincount(fs_all[s] * K + ks, minlength=9 * K).reshape(9, K)
        HR = np.bincount(fr_all[r] * K + kr, minlength=9 * K).reshape(9, K)
        BS, BR = WS @ HS, WR @ HR
        nS, nR = BS.sum(1), BR.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            pS = BS / nS[:, None]
            pR = BR / nR[:, None]
            below = np.cumsum(pR, axis=1) - pR
            ab = (pS * (below + 0.5 * pR)).sum(1)
        ok = (nS > 0) & (nR > 0)
        boot_num += np.where(ok, ab * nS, 0.0)
        boot_den += np.where(ok, nS, 0.0)
    if not wts:
        return dict(auc=np.nan, auc_ci_lo=np.nan, auc_ci_hi=np.nan, n_bins=0, n_cells_matched=0)
    est = float(np.average(aucs, weights=wts))
    with np.errstate(invalid="ignore", divide="ignore"):
        bt = boot_num / boot_den
    lo, hi = ci(bt)
    return dict(auc=est, auc_ci_lo=lo, auc_ci_hi=hi, n_bins=len(wts), n_cells_matched=int(np.sum(wts)),
                coverage=float(np.sum(wts) / len(xs_all)) if len(xs_all) else np.nan)


def exceed_ref_quantile(dS, dR, col, mS, mR, WS, cfg, qq=0.95, scol="ebin", nb=None):
    """Fraction of sample cells above the reference's per-bin quantile qq (expected 1-qq); threshold fixed,
    CI = sample-field bootstrap."""
    a = ac.acfg(cfg)
    min_n = int(a["min_cells_per_bin"])
    nb = nb or len(ac.expression_bins(cfg)) - 1
    xr, br = dR[col].to_numpy(float)[mR], dR[scol].to_numpy()[mR]
    thr = np.full(nb, np.nan)
    for b in range(nb):
        v = xr[(br == b) & np.isfinite(xr)]
        if len(v) >= min_n:
            thr[b] = np.quantile(v, qq)
    xs, bs = dS[col].to_numpy(float), dS[scol].to_numpy()
    t = thr[bs]
    m = mS & np.isfinite(xs) & np.isfinite(t)
    above = np.zeros(len(xs))
    above[m] = (xs[m] > t[m]).astype(float)
    n = fb(dS, m, nb=nb, col=scol)
    k = fb(dS, m, above, nb=nb, col=scol)
    N, Kk = WS @ n.sum(1), WS @ k.sum(1)
    est = k.sum() / n.sum() if n.sum() else np.nan
    with np.errstate(invalid="ignore", divide="ignore"):
        lo, hi = ci(Kk / N)
    return dict(frac_above_ref_p95=float(est), frac_above_ci_lo=lo, frac_above_ci_hi=hi)


def wmedian(x, w):
    x, w = np.asarray(x, float), np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x, w = x[ok], w[ok]
    if not len(x):
        return np.nan
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    return float(x[o][np.searchsorted(cw, 0.5 * cw[-1])])


# ----------------------------------------------------------------------------- stage tables
def q1_time_course(cfg):
    t = read_csv(os.path.join(cfg["output_dir"], "07_summary", "sample_time_summary.csv"))
    t = t[(t.subset == "primary") & t["sample"].isin(SAMPLES)]
    keep = ["dataset", "sample", "well", "time_bin_h", "n_fields", "n_cell_frames_fluor", "low_n_fluor",
            "frac_expressing", "mean_bc_median", "mean_bc_median_ci_lo", "mean_bc_median_ci_hi",
            "frac_puncta_positive", "frac_puncta_positive_ci_lo", "frac_puncta_positive_ci_hi",
            "frac_aggregation_like", "aggregation_index_median", "aggregation_index_mean", "cv_median",
            "top5_fraction_median", "area_um2_median"]
    t = t[keep].copy()
    fp = t[t["sample"] == REF].set_index(["dataset", "time_bin_h"])
    for c in ["frac_puncta_positive", "mean_bc_median", "cv_median", "top5_fraction_median", "aggregation_index_mean"]:
        t[c + "_rel_fp"] = t[c].to_numpy() / fp[c].reindex(pd.MultiIndex.from_frame(t[["dataset", "time_bin_h"]])).to_numpy()
    t = t.sort_values(["dataset", "sample", "time_bin_h"])
    wcsv(t, cfg, "q1_time_course.csv")
    return t


def expression_rank(cfg, tc):
    rows = []
    for ds in DATASETS:
        for p in sorted(glob.glob(os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, "*_f*.parquet"))):
            d = pd.read_parquet(p, columns=["sample", "call_eligible", "log10_mean_bc", "time_h"])
            d = d[d.call_eligible.astype(bool)]
            d["dataset"] = ds
            rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    out = []
    for ds in DATASETS:
        dd = d[(d.dataset == ds) & ~d["sample"].isin(["Vector", "None"])]
        for win, sub in (("common", dd[dd.time_h <= tc[ds]]), ("all", dd)):
            g = sub.groupby("sample").log10_mean_bc
            s = pd.DataFrame({"n_cells": g.size(), "p10": g.quantile(0.1), "p25": g.quantile(0.25),
                              "median": g.median(), "p75": g.quantile(0.75), "p90": g.quantile(0.9)}).reset_index()
            s["rank_median_desc"] = s["median"].rank(ascending=False).astype(int)
            s["rank_p90_desc"] = s["p90"].rank(ascending=False).astype(int)
            s["n_samples_ranked"] = len(s)
            s.insert(0, "window", win)
            s.insert(0, "dataset", ds)
            out.append(s)
    r = pd.concat(out, ignore_index=True).sort_values(["dataset", "window", "rank_median_desc"])
    wcsv(r, cfg, "q2_expression_rank_all_samples.csv")
    return r


def endpoints():
    """name -> (positive(d) -> bool array, eligible(d) -> bool array)."""
    one = lambda d: np.ones(len(d), bool)  # noqa: E731
    midok = lambda d: d.mid__sat_frac.to_numpy(float) == 0  # noqa: E731
    return {
        "dog_puncta_positive": (lambda d: d.n_foci.to_numpy(float) >= 1, one),
        "dog_n_foci_ge2": (lambda d: d.n_foci.to_numpy(float) >= 2, one),
        "aggregation_like": (lambda d: d.aggregation_like.to_numpy(bool), one),
        "tophat_n_foci_gt0": (lambda d: d.tophat__n_foci.to_numpy(float) > 0, one),
        "local_ratio_n_foci_gt0": (lambda d: d.local_ratio__n_foci.to_numpy(float) > 0, one),
        "mid_n_foci_gt0__mid_unsat": (lambda d: d.mid__n_foci.to_numpy(float) > 0, midok),
        "dog_puncta_positive__mid_unsat": (lambda d: d.n_foci.to_numpy(float) >= 1, midok),
    }


def stage_tables(cfg, args):
    a = ac.acfg(cfg)
    min_ref = int(a["min_cells_per_bin"])
    n_boot = int(a["n_boot"])
    rng = np.random.default_rng(int(a["bootstrap_seed"]))
    tc = common_window(cfg)
    log(f"common windows: {tc}")
    json.dump({"common_window_h": tc, "n_boot": n_boot, "seed": int(a["bootstrap_seed"]),
               "min_cells_per_bin": min_ref}, open(outdir(cfg, "run_params.json"), "w"), indent=1)
    q1_time_course(cfg)
    expression_rank(cfg, tc)
    W = wells_of(cfg)
    edges = ac.expression_bins(cfg)
    nb = len(edges) - 1
    data = {}
    for ds in DATASETS:
        for s in SAMPLES:
            d = load_cells(cfg, ds, W[(ds, s)])
            t = d.time_h.to_numpy(float)
            d["pbin"] = np.where(t < 5, 0, np.where(t < 10, 1, 2))
            d["pe_bin"] = d.pbin * nb + d.ebin   # time period (0-5 / 5-10 / >= 10 h) x expression bin
            data[(ds, s)] = SampleData(d, boot_weights(9, n_boot, rng))
            log(f"{ds} {s} {W[(ds, s)]}: {len(d):,} call-eligible cell-frames")

    TX = ("common_time_x_expr", 0.0, None)   # common window, strata = period x expression bin

    def pmask(d, ds, per):
        name, t0, t1 = per
        if name == TX[0]:
            t1 = tc[ds]
        if name == "all":
            return np.ones(len(d), bool)
        t = d.time_h.to_numpy(float)
        return (t >= t0) & (t <= t1) if t1 == tc[ds] else (t >= t0) & (t < t1)

    # ---------------------------------------------------------------- Q2/Q3: standardised endpoints
    std_rows, bin_rows = [], []
    eps = endpoints()
    for ds in DATASETS:
        pers = periods(tc[ds]) + [("all", 0.0, np.inf), TX]
        R = data[(ds, REF)]
        for per in pers:
            mR0 = pmask(R.d, ds, per)
            for ep, (pos, elig) in eps.items():
                mR = mR0 & elig(R.d)
                sc, sn = ("pe_bin", 3 * nb) if per[0] == TX[0] else ("ebin", nb)
                nR, kR = fb(R.d, mR, nb=sn, col=sc), fb(R.d, mR, pos(R.d).astype(float), nb=sn, col=sc)
                for s in SAMPLES:
                    S = data[(ds, s)]
                    mS = pmask(S.d, ds, per) & elig(S.d)
                    nS, kS = fb(S.d, mS, nb=sn, col=sc), fb(S.d, mS, pos(S.d).astype(float), nb=sn, col=sc)
                    if s != REF:
                        r = standardised(nS, kS, nR, kR, S.W, R.W, min_ref)
                        std_rows.append(dict(dataset=ds, sample=s, reference=REF, endpoint=ep, period=per[0], **r))
                        # Y against H as a second (non-aggregating PolyX) reference
                    if per[0] == "common":
                        nb_, rate, lo, hi, RB = bin_rates(nS, kS, S.W)
                        NRb, RRb = R.W @ nR, None
                        with np.errstate(invalid="ignore", divide="ignore"):
                            RRb = (R.W @ kR) / NRb
                            diffb = 100 * (RB - RRb)
                            fprate = kR.sum(0) / nR.sum(0)
                        for b in range(nb):
                            if nb_[b] == 0:
                                continue
                            dl, dh = ci(diffb[:, b]) if s != REF else (np.nan, np.nan)
                            bin_rows.append(dict(dataset=ds, sample=s, endpoint=ep, period=per[0], bin_lo=edges[b],
                                                 bin_hi=edges[b + 1], n_cells=int(nb_[b]), rate=rate[b], rate_ci_lo=lo[b],
                                                 rate_ci_hi=hi[b], fp_n_cells=int(nR.sum(0)[b]), fp_rate=fprate[b],
                                                 diff_vs_fp_pt=100 * (rate[b] - fprate[b]) if s != REF else np.nan,
                                                 diff_ci_lo=dl, diff_ci_hi=dh,
                                                 fp_matched=bool(nR.sum(0)[b] >= min_ref)))
            # Y vs H (H as reference) for the main endpoints
            H = data[(ds, "H")]
            mH0 = pmask(H.d, ds, per)
            S = data[(ds, "Y")]
            mS0 = pmask(S.d, ds, per)
            for ep in ["dog_puncta_positive", "tophat_n_foci_gt0", "local_ratio_n_foci_gt0", "mid_n_foci_gt0__mid_unsat",
                       "aggregation_like"]:
                pos, elig = eps[ep]
                mH, mS = mH0 & elig(H.d), mS0 & elig(S.d)
                sc, sn = ("pe_bin", 3 * nb) if per[0] == TX[0] else ("ebin", nb)
                r = standardised(fb(S.d, mS, nb=sn, col=sc), fb(S.d, mS, pos(S.d).astype(float), nb=sn, col=sc),
                                 fb(H.d, mH, nb=sn, col=sc), fb(H.d, mH, pos(H.d).astype(float), nb=sn, col=sc),
                                 S.W, H.W, min_ref)
                std_rows.append(dict(dataset=ds, sample="Y", reference="H", endpoint=ep, period=per[0], **r))
        log(f"{ds}: standardised endpoints done")
    # after the common window (GFP: FP ends at 15.1 h) only H can serve as reference: Y vs H, tc .. end
    for ds in DATASETS:
        S, H = data[(ds, "Y")], data[(ds, "H")]
        mS0, mH0 = S.d.time_h.to_numpy(float) > tc[ds], H.d.time_h.to_numpy(float) > tc[ds]
        if mS0.sum() < 1000 or mH0.sum() < 1000:
            continue
        for ep in ["dog_puncta_positive", "dog_n_foci_ge2", "tophat_n_foci_gt0", "local_ratio_n_foci_gt0",
                   "mid_n_foci_gt0__mid_unsat", "aggregation_like"]:
            pos, elig = eps[ep]
            mS, mH = mS0 & elig(S.d), mH0 & elig(H.d)
            r = standardised(fb(S.d, mS), fb(S.d, mS, pos(S.d).astype(float)), fb(H.d, mH),
                             fb(H.d, mH, pos(H.d).astype(float)), S.W, H.W, min_ref)
            std_rows.append(dict(dataset=ds, sample="Y", reference="H", endpoint=ep,
                                 period=f"after_common_{tc[ds]:.1f}h-end", **r))
    std = pd.DataFrame(std_rows)
    wcsv(std, cfg, "q2q3_standardised_endpoints.csv")
    bins = pd.DataFrame(bin_rows)
    wcsv(bins[bins.endpoint == "dog_puncta_positive"], cfg, "q2_puncta_by_expr_bin.csv")
    wcsv(bins[bins.endpoint != "dog_puncta_positive"], cfg, "q3_alt_detectors_by_expr_bin.csv")

    # ---------------------------------------------------------------- Q4: heterogeneity at matched expression
    rng_sub = np.random.default_rng(int(a["bootstrap_seed"]) + 1)
    het_rows, hbin_rows = [], []
    for ds in DATASETS:
        pers = periods(tc[ds]) + [TX]
        for per in pers:
            sc, sn = ("pe_bin", 3 * nb) if per[0] == TX[0] else ("ebin", nb)
            for s in ["Y", "H", "W", "F", REF]:
                S = data[(ds, s)]
                mS = pmask(S.d, ds, per)
                for refname in ([REF, "H"] if s == "Y" else [REF]):
                    if s == refname:
                        continue
                    Rr = data[(ds, refname)]
                    mR = pmask(Rr.d, ds, per)
                    for col in HET_METRICS + CONTEXT_METRICS:
                        r = strat_auc(S.d, Rr.d, col, mS, mR, S.W, Rr.W, cfg, rng_sub, scol=sc, nb=sn)
                        r.update(exceed_ref_quantile(S.d, Rr.d, col, mS, mR, S.W, cfg, scol=sc, nb=sn))
                        het_rows.append(dict(dataset=ds, sample=s, reference=refname, metric=col, period=per[0], **r))
                if per[0] == "common":
                    for col in HET_METRICS + CONTEXT_METRICS:
                        x = S.d[col].to_numpy(float)
                        for b in range(nb):
                            m = mS & (S.d.ebin.to_numpy() == b) & np.isfinite(x)
                            if m.sum() < 20:
                                continue
                            hbin_rows.append(dict(dataset=ds, sample=s, metric=col, bin_lo=edges[b], bin_hi=edges[b + 1],
                                                  n_cells=int(m.sum()), median=q(x[m], 0.5), q25=q(x[m], 0.25),
                                                  q75=q(x[m], 0.75), q90=q(x[m], 0.9)))
            log(f"{ds} {per[0]}: heterogeneity done")
    wcsv(pd.DataFrame(het_rows), cfg, "q4_heterogeneity_auc.csv")
    wcsv(pd.DataFrame(hbin_rows), cfg, "q4_heterogeneity_by_expr_bin.csv")

    # ---------------------------------------------------------------- Q5: properties of detected foci
    props = ["log10_mean_bc", "aggregation_index", "n_foci", "fraction_of_cell_area_in_foci",
             "focus_to_cytoplasm_ratio", "mean_focus_area_px", "max_focus_area_px", "brightest_focus_fraction"]
    p_rows = []
    for ds in DATASETS:
        Y = data[(ds, "Y")].d
        my = (Y.time_h.to_numpy(float) <= tc[ds]) & (Y.n_foci.to_numpy(float) >= 1)
        ywb = np.bincount(Y.ebin.to_numpy()[my], minlength=nb) / max(my.sum(), 1)
        for s in SAMPLES:
            S = data[(ds, s)]
            m = (S.d.time_h.to_numpy(float) <= tc[ds]) & (S.d.n_foci.to_numpy(float) >= 1)
            d = S.d[m]
            row = dict(dataset=ds, sample=s, period="common", n_puncta_pos_cells=len(d),
                       n_tracks=int(d.track_id.nunique()))
            per_field = {f: d[d.fi == f] for f in range(9)}
            sbw = np.bincount(d.ebin.to_numpy(), minlength=nb) / max(len(d), 1)
            w = np.where(sbw[d.ebin.to_numpy()] > 0, ywb[d.ebin.to_numpy()] / sbw[d.ebin.to_numpy()], 0)
            for c in props + ["n_foci_ge2"]:
                if c == "n_foci_ge2":
                    stat = lambda x: float(np.mean(x >= 2)) if len(x) else np.nan  # noqa: E731
                    col = "n_foci"
                elif c == "n_foci":
                    stat = lambda x: float(np.mean(x)) if len(x) else np.nan  # noqa: E731
                    col = c
                else:
                    stat = lambda x: float(np.median(x[np.isfinite(x)])) if np.isfinite(x).any() else np.nan  # noqa: E731
                    col = c
                x = d[col].to_numpy(float)
                row[c] = stat(x)
                bt = []
                for wv in S.W:
                    xx = np.concatenate([np.repeat(per_field[f][col].to_numpy(float), int(wv[f])) for f in range(9)])
                    bt.append(stat(xx))
                row[c + "_ci_lo"], row[c + "_ci_hi"] = ci(bt)
                if c not in ("log10_mean_bc",):
                    if c == "n_foci_ge2":
                        row[c + "_Ymatched"] = float(np.average(x >= 2, weights=w)) if w.sum() else np.nan
                    elif c == "n_foci":
                        row[c + "_Ymatched"] = float(np.average(x, weights=w)) if w.sum() else np.nan
                    else:
                        row[c + "_Ymatched"] = wmedian(x, w)
            row["frac_matched_weight_covered"] = float(ywb[sbw > 0].sum())
            p_rows.append(row)
    wcsv(pd.DataFrame(p_rows), cfg, "q5_foci_properties_puncta_pos.csv")

    # ---------------------------------------------------------------- Q6: old vs new detector, growth / morphology
    ba = read_csv(os.path.join(cfg["output_dir"], "05_aggregation", "sensitivity_2026-10", "before_after_sample_metrics.csv"))
    wcsv(ba[ba["sample"].isin(SAMPLES)], cfg, "q6_old_vs_new_detector.csv")
    ss = read_csv(os.path.join(cfg["output_dir"], "07_summary", "sample_summary.csv"))
    cols = ["dataset", "sample", "well", "window_end_h", "growth_rate_common_window_log2_per_h",
            "growth_rate_common_window_rel_vector", "growth_rate_log2_per_h", "growth_rate_rel_vector",
            "doubling_time_h", "late_window_vs_vector_h", "late_frac_elongated", "late_frac_elongated_rel_vector",
            "late_frac_elongated_rel_vector_ci_lo", "late_frac_elongated_rel_vector_ci_hi", "late_median_circularity",
            "late_median_circularity_rel_vector", "candidate_events_per_cell_hour", "frac_long_tracks_with_event"]
    g = ss[ss["sample"].isin(SAMPLES + ["Vector"])][cols].copy()
    ar = []
    for ds in DATASETS:
        for s in SAMPLES:
            d = data[(ds, s)].d
            t = d.time_h.to_numpy(float)
            ar.append(dict(dataset=ds, sample=s, area_um2_median_callelig_0_6h=q(d.area_um2[t <= 6], 0.5),
                           area_um2_median_callelig_common=q(d.area_um2[t <= tc[ds]], 0.5),
                           aspect_ratio_median_callelig_common=q(d.aspect_ratio[t <= tc[ds]], 0.5)))
    g = g.merge(pd.DataFrame(ar), on=["dataset", "sample"], how="left")
    wcsv(g, cfg, "q6_growth_morphology_context.csv")


# ----------------------------------------------------------------------------- stage images
IMG_CALL_COLS = ["timepoint", "label", "call_eligible", "in_window", "time_h", "log10_mean_bc", "n_foci", "area_um2"]


def image_job(job):
    ds, well, sample, field, tps, out = job
    if os.path.exists(out):
        return f"{ds} {well} f{field}: cached"
    cfg = common.load_config()
    P = dict(cfg["foci"]["dog"])
    assert cfg["foci"]["primary_method"] == "dog"
    k_sig, mc, mpoc = float(P["k_sigma"]), float(P["min_contrast"]), float(P["min_peak_over_cyto"])
    amin, amax = float(P["min_area_px"]), float(P["max_area_px"])
    lmax, lmc = float(P.get("large_max_area_px") or 0), float(P.get("large_min_contrast") or np.inf)
    emax, edmin = float(P["max_elongation"]), float(P["min_edge_dist_px"])
    calls = pd.read_parquet(os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{field:02d}.parquet"),
                            columns=IMG_CALL_COLS)
    feats = pd.read_parquet(os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet"),
                            columns=["timepoint", "label", "bg_used"])
    rows = []
    n_mis = 0
    n_sel_mis = 0
    t0 = time.time()
    for tp in tps:
        ct = calls[calls.timepoint == tp]
        el = ct[ct.call_eligible.astype(bool)]
        if not len(el):
            continue
        L = common.read_mask(cfg, ds, well, field, tp)
        if L.dtype != np.uint16:
            L = L.astype(np.uint16)
        Q = common.read_channel(cfg, ds, well, field, "fl_low", tp).astype(np.float32)
        # per-label background exactly as 04 / 06b frame_inputs (bg_used, NaN -> frame median of bg_used)
        nlab = int(L.max()) + 1
        counts = np.bincount(L.ravel(), minlength=nlab)
        labels = np.flatnonzero(counts)
        labels = labels[labels > 0]
        ft = feats[feats.timepoint == tp].set_index("label")
        bg = ft["bg_used"].reindex(labels).to_numpy(np.float64)
        fill = np.nanmedian(bg) if np.isfinite(bg).any() else float(np.median(Q[L == 0]))
        bga = np.zeros(nlab, np.float64)
        bga[labels] = np.where(np.isfinite(bg), bg, fill)
        prep = foci.prepare(Q, L, bga, P)
        R = foci.response("dog", prep, P)
        comp, pr = foci.candidates("dog", R, prep, P)
        keep_ref = foci.select("dog", pr, prep, P)
        cell = pr["cell"].astype(np.int64)
        ref = prep.ref_c
        sig = prep.sigma_c
        cy = prep.cyto_c
        cyto = np.where(np.isfinite(cy), np.maximum(cy, 0), np.inf)
        rc, sc, cc = ref[cell], sig[cell], cyto[cell]
        peak_r, peak_js, area = pr["peak_r"], pr["peak_js"], pr["area"]
        par = pr["parent_area"]
        ks_ok = peak_r > k_sig * sc
        with np.errstate(invalid="ignore", divide="ignore"):
            contr = np.where(rc > 0, peak_r / rc, np.inf)
            prom = np.where(np.isfinite(cc) & (cc > 0), peak_js / cc, 0.0)
        mc_ok = peak_r > mc * rc
        mp_ok = peak_js >= mpoc * cc
        alt_ok = area >= amin
        big_ok = (area <= amax) & (par <= amax)
        if lmax > amax:
            big_ok |= (area <= lmax) & (par <= lmax) & (peak_r > lmc * rc)
        el_ok = pr["elong"] <= emax
        ed_ok = pr["peak_dist"] >= edmin
        shape_ok = alt_ok & big_ok & el_ok & ed_ok
        keep = ks_ok & mc_ok & mp_ok & shape_ok
        keep[0] = False
        n_sel_mis += int((keep != keep_ref).sum())
        valid = np.zeros(len(cell), bool)
        valid[1:] = True
        nk = np.bincount(cell[keep], minlength=nlab)

        def cmax(val, m):
            out = np.zeros(nlab)
            mm = m & valid
            np.maximum.at(out, cell[mm], val[mm])
            return out

        def cany(m):
            return np.bincount(cell[m & valid], minlength=nlab) > 0
        best_prom_mc05 = cmax(prom, ks_ok & mc_ok & shape_ok)
        best_prom_mc025 = cmax(prom, ks_ok & (peak_r > 0.25 * rc) & shape_ok)
        best_prom_shape = cmax(prom, shape_ok)
        best_contr = cmax(np.where(np.isfinite(contr), contr, 0), ks_ok & mp_ok & shape_ok)
        flt = {"signif": ks_ok & mc_ok, "mpoc": mp_ok, "area_lt": alt_ok, "area_gt": big_ok, "elong": el_ok,
               "edge": ed_ok}
        sole = {}
        for k in flt:
            others = np.ones(len(cell), bool)
            for k2, v2 in flt.items():
                if k2 != k:
                    others &= v2
            sole[k] = cany(~flt[k] & others)
            if k == "area_gt":
                big_m = ~flt[k] & others & valid   # significant, prominent, compact-shape regions rejected for size only
        # large bright regions rejected only by the size rule: per cell count / largest area / summed area / contrast
        n_big = np.bincount(cell[big_m], minlength=nlab)
        big_amax = cmax(area, big_m)
        big_asum = np.bincount(cell[big_m], weights=area[big_m], minlength=nlab)
        big_cmax = cmax(np.where(np.isfinite(contr), contr, 0), big_m)
        big_pmax = cmax(prom, big_m)
        cell_px = np.bincount(prep.lab_in, minlength=nlab)
        ncand = np.bincount(cell[valid], minlength=nlab)
        ncand_shape = np.bincount(cell[valid & shape_ok], minlength=nlab)
        lab = el.label.to_numpy(np.int64)
        n04 = el.n_foci.to_numpy(float)
        n_mis += int((nk[lab] != n04).sum())
        noise_thr = k_sig * sig[lab]
        con_thr = mc * ref[lab]
        with np.errstate(invalid="ignore", divide="ignore"):
            rows.append(pd.DataFrame({
                "dataset": ds, "well": well, "sample": sample, "field": field, "timepoint": tp, "label": lab,
                "time_h": el.time_h.to_numpy(float), "log10_mean_bc": el.log10_mean_bc.to_numpy(float),
                "n_foci_05": n04, "n_kept": nk[lab], "ref": ref[lab], "cyto": cy[lab], "sig_noise": sig[lab],
                "noise_dominates": noise_thr > con_thr,
                "thr_over_ref": np.fmax(noise_thr, con_thr) / ref[lab], "cyto_over_ref": cy[lab] / ref[lab],
                "n_cand": ncand[lab], "n_cand_shape_ok": ncand_shape[lab],
                "best_prom_mc05": best_prom_mc05[lab], "best_prom_mc025": best_prom_mc025[lab],
                "best_prom_shape_only": best_prom_shape[lab], "best_contrast": best_contr[lab],
                **{f"sole_{k}": v[lab] for k, v in sole.items()},
                "area_um2": el.area_um2.to_numpy(float), "cell_px": cell_px[lab],
                "n_big_sizeonly": n_big[lab], "big_max_area_px": big_amax[lab], "big_sum_area_px": big_asum[lab],
                "big_max_contrast": big_cmax[lab], "big_max_prom": big_pmax[lab]}))
    d = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    tmp = out + ".tmp.parquet"
    d.to_parquet(tmp, index=False)
    os.replace(tmp, out)
    return (f"{ds} {well} f{field}: {len(tps)} frames, {len(d)} cells, n_foci mismatches {n_mis}, "
            f"select mismatches {n_sel_mis}, {time.time() - t0:.0f}s")


def stage_images(cfg, args):
    tc = common_window(cfg)
    W = wells_of(cfg)
    jobs = []
    for ds in DATASETS:
        for s in SAMPLES:
            well = W[(ds, s)]
            for f in FIELDS:
                c = pd.read_parquet(os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{f:02d}.parquet"),
                                    columns=["timepoint", "in_window", "time_h", "call_eligible"])
                c = c[c.in_window.astype(bool) & c.call_eligible.astype(bool) & (c.time_h <= tc[ds])]
                tps = sorted(int(t) for t in c.timepoint.unique() if int(t) % IMG_TP_STEP == 0)
                tps = [t for t in tps if os.path.exists(common.mask_path(cfg, ds, well, f, t))]
                jobs.append((ds, well, s, f, tps, outdir(cfg, "image_extract", f"{ds}_{well}_f{f:02d}.parquet")))
    log(f"images: {len(jobs)} well-fields, {sum(len(j[4]) for j in jobs)} frames")
    t0 = time.time()
    if args.workers <= 1:
        for j in jobs:
            log(image_job(j))
    else:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=6) as pool:
            for msg in pool.imap_unordered(image_job, jobs):
                log(msg)
    log(f"images done in {time.time() - t0:.0f}s")


# ----------------------------------------------------------------------------- stage isum
def stage_isum(cfg, args):
    a = ac.acfg(cfg)
    min_ref = int(a["min_cells_per_bin"])
    n_boot = int(a["n_boot"])
    rng = np.random.default_rng(int(a["bootstrap_seed"]) + 7)
    rng_sub = np.random.default_rng(int(a["bootstrap_seed"]) + 8)
    files = sorted(glob.glob(outdir(cfg, "image_extract", "*.parquet")))
    d = pd.concat([pd.read_parquet(p) for p in files], ignore_index=True)
    d["ebin"] = ebin(cfg, d.log10_mean_bc)
    d["fi"] = d.field.astype(int) - 1
    edges = ac.expression_bins(cfg)
    nb = len(edges) - 1
    ver = d.groupby(["dataset", "sample"]).apply(
        lambda g: pd.Series({"n_cells": len(g), "n_frames": g[["field", "timepoint"]].drop_duplicates().shape[0],
                             "frac_n_kept_eq_05_n_foci": float((g.n_kept == g.n_foci_05).mean()),
                             "rate_puncta_pos_sampled": float((g.n_foci_05 >= 1).mean())}), include_groups=False).reset_index()
    wcsv(ver, cfg, "q2b_image_sample_verification.csv")
    # threshold relaxation: called(cell) under alternative filter values, all other filters current
    settings = [("min_peak_over_cyto", x, 0.5, "best_prom_mc05", ">=") for x in [1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.5]]
    settings += [("min_peak_over_cyto@min_contrast0.25", x, 0.25, "best_prom_mc025", ">=") for x in [1.2, 1.4, 1.6]]
    settings += [("min_contrast", x, x, "best_contrast", ">") for x in [0.25, 0.5, 1.0, 2.0, 3.0]]
    settings += [("shape_only_prominence", x, np.nan, "best_prom_shape_only", ">=") for x in [1.2, 1.4, 1.6, 2.0]]
    tc = common_window(cfg)
    # FP-cell area tertiles per dataset (stratifier for the area-matched variant)
    for ds in DATASETS:
        fpa = d.loc[(d.dataset == ds) & (d["sample"] == REF), "area_um2"].to_numpy(float)
        qa = np.quantile(fpa[np.isfinite(fpa)], [1 / 3, 2 / 3])
        m = d.dataset == ds
        d.loc[m, "abin"] = np.digitize(d.loc[m, "area_um2"].to_numpy(float), qa)
    d["ea_bin"] = d.ebin.astype(int) * 3 + d.abin.astype(int)
    t = d.time_h.to_numpy(float)
    d["pe_bin"] = np.where(t < 5, 0, np.where(t < 10, 1, 2)) * nb + d.ebin.astype(int)
    data = {k: (g.reset_index(drop=True), boot_weights(9, n_boot, rng)) for k, g in d.groupby(["dataset", "sample"])}

    def permask(g, ds, per):
        t = g.time_h.to_numpy(float)
        if per[0] == "common_time_x_expr":
            return t <= tc[ds]
        return (t >= per[1]) & ((t <= per[2]) if per[2] == tc[ds] else (t < per[2]))

    def strata(per):
        return ("pe_bin", 3 * nb) if per[0] == "common_time_x_expr" else ("ebin", nb)
    TXI = ("common_time_x_expr", 0.0, None)

    rows = []
    for ds in DATASETS:
        Rd, RW = data[(ds, REF)]
        for per in periods(tc[ds]) + [TXI]:
            mR = permask(Rd, ds, per)
            sc, sn = strata(per)
            for name, x, _mcv, col, op in settings:
                posR = (Rd[col].to_numpy(float) >= x) if op == ">=" else (Rd[col].to_numpy(float) > x)
                nR, kR = fb(Rd, mR, nb=sn, col=sc), fb(Rd, mR, posR.astype(float), nb=sn, col=sc)
                for s in SAMPLES:
                    if s == REF:
                        continue
                    Sd, SW = data[(ds, s)]
                    posS = (Sd[col].to_numpy(float) >= x) if op == ">=" else (Sd[col].to_numpy(float) > x)
                    mS = permask(Sd, ds, per)
                    r = standardised(fb(Sd, mS, nb=sn, col=sc), fb(Sd, mS, posS.astype(float), nb=sn, col=sc),
                                     nR, kR, SW, RW, min_ref)
                    rows.append(dict(dataset=ds, sample=s, period=per[0], setting=name, value=x, is_current=bool(
                        (name == "min_peak_over_cyto" and x == 1.6) or (name == "min_contrast" and x == 0.5)), **r))
    wcsv(pd.DataFrame(rows), cfg, "q2b_threshold_relaxation_standardised.csv")
    # sole blocking filter (cell has >= 1 candidate region failing exactly this one filter), standardised to FP;
    # strata = expression bin, or expression bin x FP cell-area tertile ("expr_x_area")
    rows = []
    for ds in DATASETS:
        Rd, RW = data[(ds, REF)]
        for per in periods(tc[ds]) + [TXI]:
            mR = permask(Rd, ds, per)
            for strat, col_s, nbs in (("expr", "ebin", nb), ("expr_x_area", "ea_bin", nb * 3), ("time_x_expr", "pe_bin", nb * 3)):
                if strat == "expr_x_area" and per[0] != "common":
                    continue
                if (strat == "time_x_expr") != (per[0] == TXI[0]):
                    continue
                for k in ["signif", "mpoc", "area_lt", "area_gt", "elong", "edge"]:
                    col = f"sole_{k}"
                    nR = fb(Rd, mR, nb=nbs, col=col_s)
                    kR = fb(Rd, mR, Rd[col].to_numpy(float), nb=nbs, col=col_s)
                    for s in SAMPLES:
                        if s == REF:
                            continue
                        Sd, SW = data[(ds, s)]
                        mS = permask(Sd, ds, per)
                        r = standardised(fb(Sd, mS, nb=nbs, col=col_s), fb(Sd, mS, Sd[col].to_numpy(float), nb=nbs, col=col_s),
                                         nR, kR, SW, RW, min_ref)
                        rows.append(dict(dataset=ds, sample=s, period=per[0], strata=strat, sole_blocking_filter=k, **r))
    wcsv(pd.DataFrame(rows), cfg, "q2b_sole_blocking_filter_standardised.csv")
    # large bright regions rejected ONLY by the size rule (> max_area_px 40 px without peak > 3 x cell median, or
    # > 80 px): descriptors among cells that have >= 1 such region (common window, field-bootstrap CI of the median)
    px_um2 = float(cfg["pixel_size_um"]) ** 2
    rows = []
    for (ds, s), (g, Wg) in data.items():
        h = g[(g.n_big_sizeonly >= 1) & permask(g, ds, periods(tc[ds])[0])]
        row = dict(dataset=ds, sample=s, n_cells_with_large_region=len(h),
                   frac_cells_with_large_region=float(len(h) / permask(g, ds, periods(tc[ds])[0]).sum()))
        vals = {"largest_region_area_um2": h.big_max_area_px.to_numpy(float) * px_um2,
                "largest_region_contrast_over_cell_median": h.big_max_contrast.to_numpy(float),
                "largest_region_peak_over_cyto_p75": h.big_max_prom.to_numpy(float),
                "large_regions_frac_of_cell_area": (h.big_sum_area_px / h.cell_px).to_numpy(float),
                "log10_mean_bc": h.log10_mean_bc.to_numpy(float), "cell_area_um2": h.area_um2.to_numpy(float)}
        fi = h.fi.to_numpy()
        for name, v in vals.items():
            row[name + "_median"] = q(v, 0.5)
            bt = [np.median(np.concatenate([np.repeat(v[fi == f], int(w[f])) for f in range(9)])) for w in Wg[:300]]
            row[name + "_ci_lo"], row[name + "_ci_hi"] = ci(bt)
        rows.append(row)
    wcsv(pd.DataFrame(rows), cfg, "q2b_large_region_descriptors.csv")
    # threshold regime per bin + prominence AUC vs FP
    rows = []
    for (ds, s), (g, _w) in data.items():
        for b in range(nb):
            m = g.ebin.to_numpy() == b
            if m.sum() < 20:
                continue
            h = g[m]
            rows.append(dict(dataset=ds, sample=s, bin_lo=edges[b], bin_hi=edges[b + 1], n_cells=int(m.sum()),
                             frac_noise_term_dominates=float(h.noise_dominates.mean()),
                             thr_over_ref_median=q(h.thr_over_ref, 0.5), cyto_over_ref_median=q(h.cyto_over_ref, 0.5),
                             best_prom_mc05_median=q(h.best_prom_mc05, 0.5), best_prom_mc05_q90=q(h.best_prom_mc05, 0.9),
                             frac_best_prom_1p3_to_1p6=float(((h.best_prom_mc05 >= 1.3) & (h.best_prom_mc05 < 1.6)).mean()),
                             rate_called=float((h.n_kept >= 1).mean())))
    wcsv(pd.DataFrame(rows), cfg, "q2b_threshold_regime_by_expr_bin.csv")
    rows = []
    for ds in DATASETS:
        Rd, RW = data[(ds, REF)]
        for s in SAMPLES:
            if s == REF:
                continue
            Sd, SW = data[(ds, s)]
            for col in ["best_prom_mc05", "best_prom_shape_only", "best_contrast", "thr_over_ref", "cyto_over_ref",
                        "n_cand_shape_ok"]:
                r = strat_auc(Sd, Rd, col, np.ones(len(Sd), bool), np.ones(len(Rd), bool), SW, RW, cfg, rng_sub)
                rows.append(dict(dataset=ds, sample=s, reference=REF, metric=col, **r))
    wcsv(pd.DataFrame(rows), cfg, "q2b_candidate_score_auc.csv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="all", choices=["all", "tables", "images", "isum"])
    ap.add_argument("--workers", type=int, default=3, help="image worker processes (<= 3)")
    args = ap.parse_args()
    args.workers = min(int(args.workers), 3)
    cfg = common.load_config()
    stages = ["tables", "images", "isum"] if args.stage == "all" else [args.stage]
    for st in stages:
        t0 = time.time()
        globals()[f"stage_{st}"](cfg, args)
        log(f"stage {st} done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
