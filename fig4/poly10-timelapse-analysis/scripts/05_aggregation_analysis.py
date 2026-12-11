#!/usr/bin/env python
"""05_aggregation_analysis.py -- aggregation-like phenotype, onsets and expression dependence (spec §5.1).

Stages (all definitions from analysis_common.py / config `analysis:`; module parameters in
config `aggregation_analysis:`):
  A  control thresholds (per dataset, from ALL used fields of the Vector / FP control wells, irrespective
     of --wells): expressing_thresholds.csv (Vector p99 per time bin), fp_thresholds.csv (long: FP-control
     quantiles of every proxy per log10(mean_bc) bin at the control_quantiles).
  B  per well-field call files calls/{DS}/{well}_f{FF}.parquet: every cell-frame with ids, track, time,
     expression, flags, `call_eligible` (= analysis_grade & is_expressing), puncta_positive (n_foci >= 1),
     aggregation_like (aggregation_index > FP-matched p99) and the continuous indices.  The two calls are
     computed for every row; they are defined ONLY where call_eligible is True.
  C  per well (per_well/{DS}/{well}.*.parquet, cached by signature): well summary, proxy metrics
     (stratified AUC vs FP, low-vs-mid Spearman, within-track lag-1 autocorrelation, ICC(1), flag
     sensitivity), per-track onsets, KM with delayed entry, expression dependence, sensitivity subsets.
  D  consolidation over all per-well results with the current threshold signature:
     well_summary.csv, proxy_metrics_per_well.csv, proxy_robustness.csv/.md, track_onsets.parquet,
     km_onset.csv, km_onset_summary.csv, expression_dependence.csv, expression_dependence_bins.csv,
     sensitivity.csv, field_inventory.csv, aggregation_report.md.

Statistics: one well per sample per dataset (n_biological = 1); fields are technical sub-samples; cells are
observations. All CIs are field-cluster bootstrap (technical/spatial variability only). No cell-level p-values.
Wording: puncta / foci / aggregation-like (fluorescence alone does not prove physical aggregation).

Usage:
  python 05_aggregation_analysis.py --pilot [--include-incomplete] [--overwrite]
  python 05_aggregation_analysis.py --datasets GFP --wells B1 B18 B20
  python 05_aggregation_analysis.py              # all wells / fields with complete features
"""
import argparse
import glob
import hashlib
import json
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402

SCRIPT_VERSION = "1.1"
NAME = "05_aggregation_analysis"
PILOT = {"GFP": ["B1", "B7", "B17", "B18", "B20", "B22"],
         "RFP": ["C1", "C7", "C17", "C18", "C20", "C22"]}
PILOT_FIELDS = [1, 5]
ENDPOINTS = {"puncta": "puncta_positive", "aggregation_like": "aggregation_like"}
DERIVED = {"inv_entropy_norm": ("entropy_norm", lambda s: 1.0 - s)}
MID_EXTRA = ["mid__mean_bc", "mid__cv", "mid__top5_fraction", "mid__fraction_of_total_fluorescence_in_foci",
             "mid__n_foci", "mid__sat_frac"]
FLAG_COLS = ["segmentation_qc", "edge_cell", "saturated", "low_snr", "bg_unreliable", "bg_source",
             "confluent_frame", "frame_unseg_fluor_frac"]
warnings.filterwarnings("ignore", category=RuntimeWarning)


# ============================================================================ small utilities
def gcfg(cfg):
    return cfg["aggregation_analysis"]


def out_dir(cfg, *parts):
    p = os.path.join(cfg["output_dir"], "05_aggregation", *parts)
    os.makedirs(p, exist_ok=True)
    return p


def atomic_parquet(df, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    df.to_parquet(tmp, engine="pyarrow", compression="zstd", index=False)
    os.replace(tmp, path)


def atomic_csv(df, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def atomic_text(text, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def atomic_json(obj, path):
    atomic_text(json.dumps(obj, indent=1, default=str), path)


def sha(obj):
    return hashlib.sha1(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:12]


def df_hash(df, cols=None):
    if df is None or not len(df):
        return "empty"
    d = df[cols] if cols else df
    return hashlib.sha1(pd.util.hash_pandas_object(d.round(8) if hasattr(d, "round") else d,
                                                   index=False).values.tobytes()).hexdigest()[:12]


def file_sig(path):
    if not path or not os.path.exists(path):
        return None
    st = os.stat(path)
    return [int(st.st_mtime), int(st.st_size)]


def md_table(df, floatfmt=3):
    if df is None or not len(df):
        return "_(no rows)_\n"
    cols = list(df.columns)

    def fmt(v):
        if isinstance(v, (float, np.floating)):
            if not np.isfinite(v):
                return "NA"
            return f"{v:.{floatfmt}g}" if abs(v) >= 1e4 or (abs(v) < 1e-3 and v != 0) else f"{v:.{floatfmt}f}"
        return str(v)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(fmt(r[c]) for c in cols) + " |")
    return "\n".join(lines) + "\n"


def n_block(df, track_col="track_id"):
    """Standard n columns (n_tracks counted over unique track ids; ids are globally unique)."""
    if df is None or not len(df):
        return dict(n_cell_frames=0, n_tracks=0, n_fields=0, n_wells=0, n_biological_replicates=1)
    return dict(n_cell_frames=int(len(df)),
                n_tracks=int(df[track_col].nunique()) if track_col in df else 0,
                n_fields=int(df.groupby(["dataset", "well"])["field"].nunique().sum()),
                n_wells=int(df.groupby(["dataset", "well"]).ngroups), n_biological_replicates=1)


# ============================================================================ field discovery
def select_wells(cfg, args):
    smp = common.load_samples(cfg)
    out = {}
    for ds in args.datasets:
        wells = list(smp[smp.dataset == ds].sort_values("col")["well"])
        if args.pilot:
            wells = [w for w in PILOT[ds] if w in wells]
        if args.wells:
            wells = [w for w in wells if w in set(args.wells)]
        out[ds] = wells
    return out


def field_inventory(cfg, args, datasets):
    """All feature files of the datasets (field filter applied) with completeness / primary-method status."""
    g = gcfg(cfg)
    fields = args.fields or (PILOT_FIELDS if args.pilot else None)
    prim_cfg = cfg.get("foci", {}).get("primary_method")
    rows = []
    for ds, well, f, p in ac.feature_files(cfg, datasets, None, fields):
        side = p[:-8] + ".json"
        complete, primary, restricted = False, None, None
        if os.path.exists(side):
            try:
                j = json.load(open(side))
                complete = bool(j.get("complete"))
                primary = (j.get("signature") or {}).get("primary")
                restricted = j.get("restricted_run")
            except Exception:  # noqa: BLE001  (sidecar being rewritten)
                pass
        reason = "ok"
        if not complete:
            reason = "incomplete"
        elif prim_cfg and primary and primary != prim_cfg:
            reason = f"stale_primary({primary}!={prim_cfg})"
        use = reason == "ok" or (args.include_incomplete or not bool(g["require_complete_fields"]))
        rows.append(dict(dataset=ds, well=well, field=f, path=p, complete=complete, restricted_run=restricted,
                         primary_method=primary, status=reason, used=bool(use)))
    return pd.DataFrame(rows)


# ============================================================================ proxies / columns
def proxy_list(cfg, have):
    out = []
    for p in gcfg(cfg)["proxies"]:
        src = DERIVED[p][0] if p in DERIVED else p
        if src in have:
            out.append(p)
    return out


def raw_columns(cfg, have):
    cols = set(["n_foci", "aggregation_index", "entropy_norm", "integrated_bc"] + FLAG_COLS + MID_EXTRA)
    for p in gcfg(cfg)["proxies"]:
        cols.add(DERIVED[p][0] if p in DERIVED else p)
        if "__fraction_of_total_fluorescence_in_foci" in p:
            cols.add(p.replace("fraction_of_total_fluorescence_in_foci", "n_foci"))
    cols.update(gcfg(cfg)["mid_pairs"].values())
    return [c for c in sorted(cols) if c in have]


def add_derived(df):
    for name, (src, fn) in DERIVED.items():
        if src in df:
            df[name] = fn(df[src].astype(float))
    return df


def schema_names(path):
    import pyarrow.parquet as pq
    return pq.ParquetFile(path).schema_arrow.names


# ============================================================================ Stage A: control thresholds
def control_thresholds(cfg, inv, ds, lg):
    a = ac.acfg(cfg)
    g = gcfg(cfg)
    smp = common.load_samples(cfg)
    roles = smp[smp.dataset == ds].set_index("well")["sample_role"]
    use = inv[(inv.dataset == ds) & inv.used]
    vec = use[use.well.map(roles).eq("no_fp_control")]
    fpw = use[use.well.map(roles).eq("fp_only_control")]
    if not len(vec) or not len(fpw):
        lg.warning(f"{ds}: control wells missing among used fields (Vector {len(vec)}, FP {len(fpw)} fields)")
        return None
    vparts = [ac.read_field(cfg, ds, r.well, r.field, columns=["mean_bc"], path=r.path) for r in vec.itertuples()]
    v = pd.concat(vparts, ignore_index=True)
    expr = ac.expressing_thresholds(cfg, cells=v)
    have = schema_names(fpw.path.iloc[0])
    cols = raw_columns(cfg, have)
    fparts = []
    for r in fpw.itertuples():
        d = ac.read_field(cfg, ds, r.well, r.field, columns=cols, path=r.path)
        fparts.append(add_derived(d))
    fp = pd.concat(fparts, ignore_index=True)
    fp = ac.add_expressing(cfg, fp, expr)
    fp_ref = fp[fp.analysis_grade & fp.is_expressing].copy()
    proxies = proxy_list(cfg, set(fp_ref.columns))
    rows = []
    qs = sorted(set([float(q) for q in g["control_quantiles"]] + [float(a["aggregation_like_quantile"])]))
    for p in proxies:
        for q in qs:
            t = ac.fp_matched_thresholds(cfg, fp_ref, p, q)
            if not len(t):
                continue
            t.insert(1, "proxy", p)
            t.insert(2, "quantile", q)
            t["n_fp_total"] = int(np.isfinite(fp_ref[p].to_numpy(float)).sum())
            rows.append(t)
    fpt = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    # FP-control reference stats: dependence on expression, puncta false-positive rate per bin
    edges = ac.expression_bins(cfg)
    fp_ref["expr_bin"] = np.clip(np.digitize(fp_ref.log10_mean_bc.to_numpy(), edges) - 1, 0, len(edges) - 2)
    fp_ref["puncta_positive"] = fp_ref["n_foci"].to_numpy(float) >= float(g["puncta_min_foci"])
    lg.info(f"{ds}: Vector {len(v):,} cell-frames ({v.analysis_grade.sum():,} analysis-grade, {len(vec)} fields); "
            f"FP {len(fp):,} ({len(fp_ref):,} expressing analysis-grade, {len(fpw)} fields); proxies {proxies}")
    keep = ["dataset", "well", "field", "track_id", "timepoint", "log10_mean_bc", "expr_bin", "puncta_positive"] + \
        [p for p in proxies if p in fp_ref]
    keep += [c for c in gcfg(cfg)["mid_pairs"].values() if c in fp_ref and c not in keep] + \
        [c for c in ["mid__sat_frac"] if c in fp_ref]
    return dict(expr=expr, fpt=fpt, fp_ref=fp_ref[keep].reset_index(drop=True), proxies=proxies,
                n_vector=len(v), n_vector_grade=int(v.analysis_grade.sum()), n_fp=len(fp),
                n_vector_fields=len(vec), n_fp_fields=len(fpw))


def fp_reference_stats(cfg, ds, ctl):
    from scipy.stats import spearmanr
    fp = ctl["fp_ref"]
    rows = []
    for p in ctl["proxies"]:
        x, y = fp.log10_mean_bc.to_numpy(float), fp[p].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        rho = float(spearmanr(x[ok], y[ok]).statistic) if ok.sum() > 10 and np.ptp(y[ok]) > 0 else np.nan
        # track-median version (one value per track, limits within-track dependence)
        tm = fp[ok].groupby("track_id")[["log10_mean_bc", p]].median()
        rho_t = float(spearmanr(tm.iloc[:, 0], tm.iloc[:, 1]).statistic) if len(tm) > 10 and np.ptp(tm.iloc[:, 1]) > 0 else np.nan
        rows.append(dict(dataset=ds, proxy=p, fp_spearman_vs_log10expr=rho, fp_spearman_vs_log10expr_track=rho_t,
                         fp_n_cell_frames=int(ok.sum()), fp_n_tracks=int(len(tm))))
    return pd.DataFrame(rows)


# ============================================================================ Stage B: calls per field
CALL_ID = ["dataset", "well", "field", "timepoint", "label", "sample", "sample_role", "track_id", "parent_track_id",
           "link_type", "time_min", "time_h", "time_bin"]


def thr_signature(cfg, ds, ctl):
    agg_q = float(ac.acfg(cfg)["aggregation_like_quantile"])
    t = ctl["fpt"]
    return sha(dict(v=SCRIPT_VERSION, analysis=ac.acfg(cfg), agg=gcfg(cfg), foci_primary=cfg.get("foci", {}).get("primary_method"),
                    # shared definitions (analysis_common.py, edited by other modules' fixes) and this script's code:
                    # a code change must invalidate cached calls / per-well results
                    code=[file_sig(os.path.abspath(ac.__file__)), file_sig(os.path.abspath(__file__))],
                    expr=df_hash(ctl["expr"], ["time_bin", "expr_threshold"]),
                    fpt=df_hash(t[(t.proxy == "aggregation_index") & (t["quantile"] == agg_q)], ["bin", "threshold"])))


def compute_calls(cfg, ds, well, field, path, ctl):
    g = gcfg(cfg)
    a = ac.acfg(cfg)
    have = schema_names(path)
    d = ac.read_field(cfg, ds, well, field, columns=raw_columns(cfg, have), path=path)
    for c in ("track_id", "parent_track_id", "link_type"):  # no tracks file (tracking missing/failed) -> untracked
        if c not in d:                                     # rows (cell-frame calls still valid; no onsets/persistence)
            d[c] = pd.Series(None, index=d.index, dtype=object)
    d = add_derived(d)
    d = ac.add_expressing(cfg, d, ctl["expr"])
    d["call_eligible"] = d["analysis_grade"].astype(bool) & d["is_expressing"].astype(bool)
    d["puncta_positive"] = d["n_foci"].to_numpy(float) >= float(g["puncta_min_foci"])
    agg_q = float(a["aggregation_like_quantile"])
    t = ctl["fpt"]
    thr = t[(t.proxy == "aggregation_index") & (t["quantile"] == agg_q)]
    d = ac.apply_matched_threshold(cfg, d, thr, "aggregation_index", "aggregation_like")
    d["seg_qc_not_ok"] = ~d["segmentation_qc"].astype(str).eq("ok")
    d["bg_fallback"] = ~d["bg_source"].astype(str).eq("local")
    cut = float(a["max_unseg_fluor_frac_sensitivity"])
    d["unseg_high"] = d["frame_unseg_fluor_frac"].to_numpy(float) >= cut if "frame_unseg_fluor_frac" in d else False
    lead = [c for c in CALL_ID if c in d] + ["in_window", "analysis_grade", "is_expressing", "call_eligible",
                                            "mean_bc", "log10_mean_bc", "expr_threshold", "n_foci", "puncta_positive",
                                            "aggregation_index", "aggregation_like", "aggregation_like_threshold",
                                            "aggregation_like_extrapolated"]
    rest = [c for c in d.columns if c not in lead and c not in ("time_bin_h", "in_reliable_window")]
    d = d[lead + rest]
    for c in d.columns:
        if d[c].dtype == np.float64 and c not in ("time_min", "time_h"):
            d[c] = d[c].astype(np.float32)
    return d


def calls_path(cfg, ds, well, field):
    return os.path.join(out_dir(cfg, "calls", ds), f"{well}_f{field:02d}.parquet")


def field_calls(cfg, r, ctl, tsig, overwrite, lg):
    """Returns (calls DataFrame, signature). Cached by signature (features, tracks, reliability rows, thresholds)."""
    ds, well, field = r.dataset, r.well, int(r.field)
    out = calls_path(cfg, ds, well, field)
    trk = os.path.join(cfg["output_dir"], "03_tracking", ds, f"{well}_f{field:02d}_tracks.parquet")
    rel = ac._REL.get(ds)
    if ds not in ac._REL:
        rel = ac._REL[ds] = ac._reliability(cfg, ds)
    relh = df_hash(rel[(rel.well == well) & (rel.field == field)][["timepoint", "in_reliable_window"]]) if rel is not None else None
    sig = sha(dict(thr=tsig, feat=file_sig(r.path), trk=file_sig(trk), rel=relh))
    side = out[:-8] + ".json"
    if not overwrite and os.path.exists(out) and os.path.exists(side):
        try:
            if json.load(open(side)).get("signature") == sig:
                return pd.read_parquet(out), sig, False
        except Exception:  # noqa: BLE001
            pass
    d = compute_calls(cfg, ds, well, field, r.path, ctl)
    atomic_parquet(d, out)
    atomic_json(dict(dataset=ds, well=well, field=field, signature=sig, thr_signature=tsig, script_version=SCRIPT_VERSION,
                     features=r.path, feature_status=r.status, primary_foci_method=r.primary_method,
                     n_rows=len(d), n_call_eligible=int(d.call_eligible.sum()),
                     note="puncta_positive / aggregation_like are computed for every row but DEFINED only where "
                          "call_eligible (analysis_grade & is_expressing) is True."), side)
    return d, sig, True


def well_columns(cfg, ctl):
    """Columns the per-well stage needs (memory: a full well is ~450k cell-frames)."""
    g = gcfg(cfg)
    return list(dict.fromkeys(CALL_ID + ["in_window", "analysis_grade", "is_expressing", "call_eligible", "mean_bc",
                                         "log10_mean_bc", "n_foci", "puncta_positive", "aggregation_index",
                                         "aggregation_like", "aggregation_like_extrapolated", "mid__sat_frac"]
                              + FLAG_COLS + list(g["seg_flags"]) + list(ctl["proxies"]) + list(g["mid_pairs"].values())))


# ============================================================================ Stage C helpers
def _rank_auc(a, b):
    from scipy.stats import rankdata
    na, nb = len(a), len(b)
    r = rankdata(np.concatenate([a, b]))
    return (r[:na].sum() - na * (na + 1) / 2.0) / (na * nb)


def strat_auc(x_pos, s_pos, x_neg, s_neg, cfg, rng):
    """Expression-stratified AUC P(X_pos > X_neg) (ties 1/2): per stratum with >= auc_min_cells_per_bin in both
    groups (random subsample cap per group), weighted by the stratum's pos count. Returns (auc, n_pos_used)."""
    g = gcfg(cfg)
    mn, mx = int(g["auc_min_cells_per_bin"]), int(g["auc_max_cells_per_group"])
    x_pos, s_pos = np.asarray(x_pos, float), np.asarray(s_pos)
    x_neg, s_neg = np.asarray(x_neg, float), np.asarray(s_neg)
    okp, okn = np.isfinite(x_pos), np.isfinite(x_neg)
    x_pos, s_pos, x_neg, s_neg = x_pos[okp], s_pos[okp], x_neg[okn], s_neg[okn]
    num = den = 0.0
    for s in np.intersect1d(np.unique(s_pos), np.unique(s_neg)):
        a, b = x_pos[s_pos == s], x_neg[s_neg == s]
        if len(a) < mn or len(b) < mn:
            continue
        w = len(a)
        if len(a) > mx:
            a = rng.choice(a, mx, replace=False)
        if len(b) > mx:
            b = rng.choice(b, mx, replace=False)
        num += w * _rank_auc(a, b)
        den += w
    if den < int(g["auc_min_total_cells"]):
        return np.nan, int(den)
    return float(num / den), int(den)


def persistence_metrics(tr, col, min_frames):
    """Within-track lag-1 autocorrelation (values centred on the track mean, strictly consecutive frames) and
    one-way ICC(1) (between-track share of variance) on tracks with >= min_frames eligible frames."""
    d = tr[["track_id", "timepoint", col]].dropna()
    cnt = d.groupby("track_id")[col].transform("size")
    d = d[cnt >= min_frames].sort_values(["track_id", "timepoint"])
    if d.track_id.nunique() < 5:
        return np.nan, np.nan, int(d.track_id.nunique())
    x = d[col].to_numpy(float)
    m = d.groupby("track_id")[col].transform("mean").to_numpy(float)
    c = x - m
    same = (d.track_id.to_numpy()[1:] == d.track_id.to_numpy()[:-1]) & (np.diff(d.timepoint.to_numpy()) == 1)
    c0, c1 = c[:-1][same], c[1:][same]
    den = np.sqrt((c0 ** 2).sum() * (c1 ** 2).sum())
    lag1 = float((c0 * c1).sum() / den) if den > 0 else np.nan
    grp = d.groupby("track_id")[col]
    ni = grp.size().to_numpy(float)
    mi = grp.mean().to_numpy(float)
    N, k = ni.sum(), len(ni)
    M = x.mean()
    msb = (ni * (mi - M) ** 2).sum() / (k - 1)
    msw = (c ** 2).sum() / (N - k)
    n0 = (N - (ni ** 2).sum() / N) / (k - 1)
    icc = float((msb - msw) / (msb + (n0 - 1) * msw)) if (msb + (n0 - 1) * msw) > 0 else np.nan
    return lag1, icc, int(k)


def logit_fit(x, y, max_iter=100):
    x, y = np.asarray(x, float), np.asarray(y, float)
    X = np.column_stack([np.ones_like(x), x])
    b = np.array([np.log((y.mean() + 1e-9) / (1 - y.mean() + 1e-9)), 0.0])
    conv = False
    for _ in range(max_iter):
        eta = np.clip(X @ b, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        W = np.clip(p * (1 - p), 1e-9, None)
        z = eta + (y - p) / W
        try:
            bn = np.linalg.solve((X * W[:, None]).T @ X, X.T @ (W * z))
        except np.linalg.LinAlgError:
            break
        if np.max(np.abs(bn - b)) < 1e-8:
            b, conv = bn, True
            break
        b = bn
    p = np.clip(1 / (1 + np.exp(-np.clip(X @ b, -30, 30))), 1e-12, 1 - 1e-12)
    ll = float((y * np.log(p) + (1 - y) * np.log(1 - p)).sum())
    return b, ll, conv and abs(b[1]) < 50


def bern_ll(y, p):
    p = np.clip(p, 1e-12, 1 - 1e-12)
    return float((y * np.log(p) + (1 - y) * np.log(1 - p)).sum())


def gauss_ll(rss, n):
    s2 = max(rss / n, 1e-300)
    return float(-0.5 * n * (np.log(2 * np.pi * s2) + 1))


def ic(ll, k, n):
    return -2 * ll + 2 * k, -2 * ll + k * np.log(n)


def x50_stat(g):
    y = g["track_puncta_positive"].to_numpy(float)
    if y.min() == y.max():
        return np.nan
    b, _, ok = logit_fit(g["x"].to_numpy(float), y)
    return float(-b[0] / b[1]) if ok and b[1] > 0 else np.nan


def spearman_stat(g):
    from scipy.stats import spearmanr
    if len(g) < 5 or np.ptp(g["y"]) == 0:
        return np.nan
    return float(spearmanr(g["x"], g["y"]).statistic)


def km_end_stat_factory(t_end):
    def f(g):
        g = g[g.status != "left_censored"]
        if not len(g):
            return np.nan
        km = ac.km_delayed_entry(g.entry_time, g.exit_time, (g.status == "event").astype(int), grid=[t_end])
        return float(km.cum_incidence.iloc[-1])
    return f


def km_median_stat(g):
    g = g[g.status != "left_censored"]
    if not len(g):
        return np.nan
    return ac.km_median(ac.km_delayed_entry(g.entry_time, g.exit_time, (g.status == "event").astype(int)))


# ============================================================================ Stage C: per well
def well_analysis(cfg, ds, well, calls, ctl, lg):
    a = ac.acfg(cfg)
    g = gcfg(cfg)
    rng = np.random.default_rng(int(a["bootstrap_seed"]))
    edges = ac.expression_bins(cfg)
    if len(calls):
        sample, role = calls["sample"].iloc[0], calls["sample_role"].iloc[0]
    else:  # well whose used fields have 0 cell rows (e.g. empty 'None' wells): n = 0 rows instead of a crash
        smp = common.load_samples(cfg)
        s = smp[(smp.dataset == ds) & (smp.well == well)]
        sample = s["sample"].iloc[0] if len(s) else None
        role = s["sample_role"].iloc[0] if len(s) else None
    base = dict(dataset=ds, well=well, sample=sample, sample_role=role)
    calls["expr_bin"] = np.clip(np.digitize(calls.log10_mean_bc.to_numpy(), edges) - 1, 0, len(edges) - 2)
    el = calls[calls.call_eligible.astype(bool)]
    res = {}

    # ---------------------------------------------------------------- well summary (fractions: field bootstrap)
    grade = calls[calls.analysis_grade.astype(bool)]
    perf = el.groupby("field").agg(n=("puncta_positive", "size"), pp=("puncta_positive", "sum"),
                                   al=("aggregation_like", "sum"), ex=("aggregation_like_extrapolated", "sum")).reset_index()
    perf = perf.assign(dataset=ds, sample=sample, well=well)
    row = dict(base)
    row.update({f"grade_{k}": v for k, v in n_block(grade).items() if k in ("n_cell_frames", "n_tracks")})
    row.update(n_block(el))
    row["frac_expressing_of_grade"] = float(len(el) / len(grade)) if len(grade) else np.nan
    for key, col in (("frac_puncta_positive", "pp"), ("frac_aggregation_like", "al")):
        if len(perf):
            bt = ac.field_bootstrap(perf, lambda h, c=col: h[c].sum() / h["n"].sum() if h["n"].sum() else np.nan, cfg)
            row[key], row[key + "_ci_lo"], row[key + "_ci_hi"] = bt.estimate.iloc[0], bt.ci_lo.iloc[0], bt.ci_hi.iloc[0]
        else:
            row[key] = row[key + "_ci_lo"] = row[key + "_ci_hi"] = np.nan
    row["frac_threshold_extrapolated"] = float(perf.ex.sum() / perf.n.sum()) if len(perf) and perf.n.sum() else np.nan
    # expression-standardised puncta rate: the puncta call has no expression matching, and its FP-control
    # (false-positive) rate depends on expression (pilot: 0-6 % across log10 bins) -> expected = FP-control rate in
    # each cell's log10 bin (bins with >= min_cells_per_bin FP cells), observed / expected over the matched cells
    fpb = ctl["fp_ref"].groupby("expr_bin").puncta_positive.agg(["mean", "size"])
    fpb = fpb[fpb["size"] >= int(a["min_cells_per_bin"])]["mean"]
    ex_rate = el.expr_bin.map(fpb).to_numpy(float)
    mt = np.isfinite(ex_rate)
    row["frac_cells_fp_bin_matched"] = float(mt.mean()) if len(el) else np.nan
    if mt.any():
        pm = pd.DataFrame(dict(field=el.field.to_numpy()[mt], obs=el.puncta_positive.to_numpy(bool)[mt], exp=ex_rate[mt]))
        pm = pm.groupby("field").agg(n=("exp", "size"), obs=("obs", "sum"), exp=("exp", "sum")).reset_index()
        pm = pm.assign(dataset=ds, sample=sample, well=well)
        row["frac_puncta_positive_matched"] = float(pm.obs.sum() / pm.n.sum())
        row["frac_puncta_positive_fp_expected"] = float(pm.exp.sum() / pm.n.sum())
        row["puncta_fp_expected_cell_frames"] = float(pm.exp.sum())
        me = float(g.get("std_min_expected_events", 5))
        bt = ac.field_bootstrap(pm, lambda h: h.obs.sum() / h.exp.sum() if h.exp.sum() >= me else np.nan, cfg)
        row["puncta_obs_over_fp_expected"] = bt.estimate.iloc[0]
        row["puncta_obs_over_fp_expected_ci_lo"], row["puncta_obs_over_fp_expected_ci_hi"] = bt.ci_lo.iloc[0], bt.ci_hi.iloc[0]
    for c in ["aggregation_index", "top5_fraction", "cv", "log10_mean_bc"]:
        row[f"median_{c}"] = float(el[c].median()) if len(el) and c in el else np.nan
    row["ci_type"] = "field-cluster bootstrap 95% CI (technical/spatial, fields within one well)"
    res["well_summary"] = pd.DataFrame([row])

    # ---------------------------------------------------------------- sensitivity subsets
    cut = float(a["max_unseg_fluor_frac_sensitivity"])
    subsets = {
        "primary": calls.call_eligible.astype(bool),
        "bg_local_only": calls.call_eligible.astype(bool) & calls.bg_source.astype(str).eq("local"),
        "unseg_below_cut": calls.call_eligible.astype(bool) & (calls.frame_unseg_fluor_frac.astype(float) < cut),
        "excl_low_snr": calls.call_eligible.astype(bool) & ~calls.low_snr.astype(bool),
        "incl_outside_window": calls.segmentation_qc.astype(str).eq("ok") & ~calls.saturated.astype(bool)
        & calls.is_expressing.astype(bool),
    }
    srows = []
    for sname, m in subsets.items():
        s = calls[m.to_numpy()]
        r = dict(base, subset=sname)
        r.update(n_block(s))
        r["frac_of_primary_cell_frames"] = float(len(s) / len(el)) if len(el) else np.nan
        r["frac_puncta_positive"] = float(s.puncta_positive.mean()) if len(s) else np.nan
        r["frac_aggregation_like"] = float(s.aggregation_like.mean()) if len(s) else np.nan
        r["median_aggregation_index"] = float(s.aggregation_index.median()) if len(s) else np.nan
        r["median_top5_fraction"] = float(s.top5_fraction.median()) if len(s) else np.nan
        r["median_log10_mean_bc"] = float(s.log10_mean_bc.median()) if len(s) else np.nan
        srows.append(r)
    res["sensitivity"] = pd.DataFrame(srows)

    if role not in ("polyX", "fp_only_control") or len(el) == 0:
        return res

    # ---------------------------------------------------------------- proxy metrics
    from scipy.stats import spearmanr
    proxies = [p for p in ctl["proxies"] if p in el]
    fp = ctl["fp_ref"]
    msf = float(g["mid_max_sat_frac"])
    pmin = int(g["persistence_min_track_frames"])
    base_obj = calls[calls.in_window.astype(bool) & ~calls.saturated.astype(bool) & calls.is_expressing.astype(bool)]
    prow = []
    for p in proxies:
        r = dict(base, proxy=p)
        x, y = el.log10_mean_bc.to_numpy(float), el[p].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        r["spearman_vs_log10expr"] = float(spearmanr(x[ok], y[ok]).statistic) if ok.sum() > 10 and np.ptp(y[ok]) > 0 else np.nan
        if role == "polyX" and p in fp:
            r["auc_vs_fp"], r["auc_n_matched"] = strat_auc(el[p], el.expr_bin, fp[p], fp.expr_bin, cfg, rng)
        else:
            r["auc_vs_fp"], r["auc_n_matched"] = np.nan, 0
        mp = g["mid_pairs"].get(p)
        if mp and mp in el:
            mm = el[(el["mid__sat_frac"].astype(float) <= msf)] if "mid__sat_frac" in el else el
            u, v = mm[p].to_numpy(float), mm[mp].to_numpy(float)
            okm = np.isfinite(u) & np.isfinite(v)
            r["lowmid_spearman"] = float(spearmanr(u[okm], v[okm]).statistic) if okm.sum() > 10 and np.ptp(u[okm]) > 0 and np.ptp(v[okm]) > 0 else np.nan
            r["lowmid_n"] = int(okm.sum())
        else:
            r["lowmid_spearman"], r["lowmid_n"] = np.nan, 0
        r["lag1_autocorr_within_track"], r["icc1_tracks"], r["persistence_n_tracks"] = persistence_metrics(el, p, pmin)
        for fl in g["seg_flags"]:
            src = base_obj if fl in ("edge_cell", "seg_qc_not_ok") else el
            if fl not in src:
                r[f"flag_auc_{fl}"], r[f"flag_n_{fl}"] = np.nan, 0
                continue
            f = src[fl].astype(bool).to_numpy()
            r[f"flag_auc_{fl}"], r[f"flag_n_{fl}"] = strat_auc(src[p].to_numpy(float)[f], src.expr_bin.to_numpy()[f],
                                                               src[p].to_numpy(float)[~f], src.expr_bin.to_numpy()[~f], cfg, rng)
        r.update(n_block(el))
        prow.append(r)
    res["proxy_well"] = pd.DataFrame(prow)

    # ---------------------------------------------------------------- per-track onsets
    gr = calls[calls.analysis_grade.astype(bool)].sort_values(["track_id", "timepoint"])
    gr = gr[gr.track_id.notna()]
    nmin = int(a["min_track_frames"])
    orows = []
    for tid, t in gr.groupby("track_id", sort=False):
        if len(t) < nmin:
            continue
        th = t.time_h.to_numpy(float)
        # persistence rule on the FRAME GRID (spec: >= k of w CONSECUTIVE frames): timepoints missing from the
        # track's analysis-grade series (seg-QC drop, saturation, unusable frame, tracking gap) count as
        # not positive, so observations hours apart are never treated as consecutive. Only observed frames can
        # be onset / entry / exit (grid times at gaps are interpolated and never returned).
        pos = t.timepoint.to_numpy(int) - int(t.timepoint.iloc[0])
        tg = np.interp(np.arange(int(pos[-1]) + 1), pos, th)

        def on_grid(v):
            f = np.zeros(len(tg), bool)
            f[pos] = v
            return f
        ex = t.is_expressing.to_numpy(bool)
        pe = ac.persistent_onset(on_grid(ex), cfg=cfg)
        if bool(g["onset_require_persistent_expression"]) and pe < 0:
            continue
        r = dict(base, field=int(t.field.iloc[0]), track_id=tid, parent_track_id=t.parent_track_id.iloc[0],
                 first_link_type=t.link_type.iloc[0], n_frames=len(t), t_first_h=th[0], t_last_h=th[-1],
                 frac_expressing=float(ex.mean()), expression_onset_h=tg[pe] if pe >= 0 else np.nan,
                 median_log10_mean_bc=float(t.log10_mean_bc.median()))
        # at-risk period: from the persistent expression onset (default). Before it the calls are undefined
        # (no event can be observed), and keeping that time at risk for tracks SELECTED because they express later
        # would add guaranteed event-free (immortal) time and bias the cumulative incidence low.
        s0 = pe if (pe >= 0 and str(g.get("onset_entry", "expression_onset")) == "expression_onset") else 0
        r["at_risk_from_h"] = tg[s0]
        for ep, col in ENDPOINTS.items():
            fl = (t[col].to_numpy(bool) & ex)
            o = ac.onset_record(tg[s0:], on_grid(fl)[s0:], cfg)
            r[f"{ep}_status"] = o["status"]
            r[f"{ep}_onset_h"] = o["onset_time"]
            r[f"{ep}_entry_h"] = o["entry_time"]
            r[f"{ep}_exit_h"] = o["exit_time"]
            if o["status"] != "right_censored":
                i = int(np.searchsorted(th, o["onset_time"]))
                r[f"{ep}_mean_bc_at_onset"] = float(t.mean_bc.iloc[i])
                r[f"{ep}_log10_mean_bc_at_onset"] = float(t.log10_mean_bc.iloc[i])
            else:
                r[f"{ep}_mean_bc_at_onset"] = r[f"{ep}_log10_mean_bc_at_onset"] = np.nan
            r[f"{ep}_frac_frames_positive"] = float(fl.mean())
        orows.append(r)
    ons = pd.DataFrame(orows)
    res["onsets"] = ons

    # ---------------------------------------------------------------- KM with delayed entry (absolute time)
    krows, ksum = [], []
    for ep in ENDPOINTS:
        r = dict(base, endpoint=ep)
        if not len(ons):
            r.update(n_tracks_eligible=0, status="no_eligible_tracks")
            ksum.append(r)
            continue
        st = ons[f"{ep}_status"]
        sub = pd.DataFrame(dict(field=ons.field, status=st, entry_time=ons[f"{ep}_entry_h"],
                                exit_time=ons[f"{ep}_exit_h"], dataset=ds, sample=sample, well=well))
        inc = sub[sub.status != "left_censored"]
        r.update(n_tracks_eligible=len(sub), n_cell_frames=int(ons.n_frames.sum()), n_event=int((st == "event").sum()),
                 n_left_censored=int((st == "left_censored").sum()), n_right_censored=int((st == "right_censored").sum()),
                 frac_left_censored=float((st == "left_censored").mean()),
                 n_fields=int(sub.field.nunique()), n_wells=1, n_biological_replicates=1,
                 median_log10_mean_bc_at_onset=float(ons.loc[st == "event", f"{ep}_log10_mean_bc_at_onset"].median())
                 if (st == "event").any() else np.nan)
        if not len(inc):
            r["status"] = "all_left_censored"
            ksum.append(r)
            continue
        km = ac.km_delayed_entry(inc.entry_time, inc.exit_time, (inc.status == "event").astype(int))
        t_end = float(inc.exit_time.max())
        r["t_end_h"] = t_end
        r["km_median_onset_h"] = ac.km_median(km) if len(km) else np.nan
        r["cum_incidence_end"] = float(km.cum_incidence.iloc[-1]) if len(km) else 0.0
        nb = int(g["fit_n_boot"])
        bt = ac.field_bootstrap(sub, km_end_stat_factory(t_end), cfg, n_boot=nb)
        r["cum_incidence_end_ci_lo"], r["cum_incidence_end_ci_hi"] = bt.ci_lo.iloc[0], bt.ci_hi.iloc[0]
        bm = ac.field_bootstrap(sub, km_median_stat, cfg, n_boot=nb)
        r["km_median_ci_lo"], r["km_median_ci_hi"] = bm.ci_lo.iloc[0], bm.ci_hi.iloc[0]
        # cumulative incidence at COMMON times (t_end differs between wells with the reliable window, so
        # cum_incidence_end is not comparable across wells); NaN beyond this well's t_end
        for L in g.get("km_report_times_h") or []:
            L = float(L)
            key = f"cum_incidence_at_{L:g}h"
            if L > t_end:
                r[key] = r[key + "_ci_lo"] = r[key + "_ci_hi"] = np.nan
                r[f"n_at_risk_at_{L:g}h"] = 0
                continue
            r[key] = float(km_end_stat_factory(L)(sub))
            r[f"n_at_risk_at_{L:g}h"] = int(((inc.entry_time < L) & (inc.exit_time >= L)).sum())
            bl = ac.field_bootstrap(sub, km_end_stat_factory(L), cfg, n_boot=nb)
            r[key + "_ci_lo"], r[key + "_ci_hi"] = bl.ci_lo.iloc[0], bl.ci_hi.iloc[0]
        r["status"] = "ok" if len(km) else "no_events"
        r["ci_type"] = "field-cluster bootstrap (technical)"
        ksum.append(r)
        if len(km):
            km = km.assign(**base, endpoint=ep)
            krows.append(km)
    res["km_summary"] = pd.DataFrame(ksum)
    res["km"] = pd.concat(krows, ignore_index=True) if krows else pd.DataFrame()

    # ---------------------------------------------------------------- expression dependence (one value per track)
    res.update(expression_dependence(cfg, ds, well, base, el, edges))
    return res


def expression_dependence(cfg, ds, well, base, el, edges):
    from scipy.stats import spearmanr, pearsonr
    a = ac.acfg(cfg)
    g = gcfg(cfg)
    d = el[el.track_id.notna()]
    win = g.get("dependence_window_h")
    if win:
        d = d[(d.time_h >= float(win[0])) & (d.time_h <= float(win[1]))]
    tt = d.groupby("track_id").agg(field=("field", "first"), n=("time_h", "size"), x=("log10_mean_bc", "median"),
                                   y=("aggregation_index", "median"), ymean=("aggregation_index", "mean"),
                                   fpos=("puncta_positive", "mean")).reset_index()
    tt = tt[tt.n >= int(g["dependence_min_track_frames"])].copy()
    tt["track_puncta_positive"] = (tt.fpos >= float(g["track_positive_min_frac"])).astype(int)
    tt = tt.assign(dataset=ds, sample=base["sample"], well=well)
    r = dict(base, n_tracks=len(tt), n_cell_frames=int(tt.n.sum()), n_fields=int(tt.field.nunique()) if len(tt) else 0,
             n_wells=1, n_biological_replicates=1,
             window=("reliable window" if not win else f"{win[0]}-{win[1]} h"),
             track_value="median over analysis-grade expressing in-window frames",
             x50_log10=np.nan, x50_mean_bc=np.nan, x50_ci_lo=np.nan, x50_ci_hi=np.nan, logit_slope_per_log10=np.nan,
             puncta_fit_status=None, index_fit_status=None, best_puncta_model_aic=None, best_index_model_aic=None,
             seg_breakpoint_log10=np.nan)  # stable schema for 07/08
    # binned P(puncta_positive | log10 expression)
    brow = []
    if len(tt):
        b = np.clip(np.digitize(tt.x.to_numpy(), edges) - 1, 0, len(edges) - 2)
        for bi in np.unique(b):
            h = tt[b == bi]
            brow.append(dict(base, bin=int(bi), bin_lo=edges[bi], bin_hi=edges[bi + 1], n_tracks=len(h),
                             n_puncta_positive=int(h.track_puncta_positive.sum()),
                             p_puncta_positive=float(h.track_puncta_positive.mean()),
                             median_aggregation_index=float(h.y.median()),
                             low_n=bool(len(h) < int(g["dep_bin_min_tracks"]))))
    bins = pd.DataFrame(brow)
    if len(tt) >= 5:
        r["spearman_log10expr_vs_aggregation_index"] = float(spearmanr(tt.x, tt.y).statistic) if np.ptp(tt.y) > 0 else np.nan
        r["pearson_log10expr_vs_aggregation_index"] = float(pearsonr(tt.x, tt.y).statistic) if np.ptp(tt.y) > 0 else np.nan
        # track MEAN (not median) of the zero-inflated index: sensitive to intermittent foci (supplementary)
        r["spearman_log10expr_vs_aggregation_index_trackmean"] = (float(spearmanr(tt.x, tt.ymean).statistic)
                                                                  if np.ptp(tt.ymean) > 0 else np.nan)
    q0, q1 = g["fit_x_span_quantiles"]
    span = float(tt.x.quantile(q1) - tt.x.quantile(q0)) if len(tt) else 0.0
    r["log10_span"] = span
    r["frac_tracks_puncta_positive"] = float(tt.track_puncta_positive.mean()) if len(tt) else np.nan
    ok_fit = len(tt) >= int(a["fit_min_cells"]) and span >= float(a["fit_min_log10_span"])
    if not ok_fit:
        r["fit_status"] = f"insufficient (n_tracks {len(tt)} < {a['fit_min_cells']} or span {span:.2f} < {a['fit_min_log10_span']})"
        return dict(dependence=pd.DataFrame([r]), dep_bins=bins)
    r["fit_status"] = "fit attempted (see puncta_fit_status / index_fit_status)"
    nb = int(g["fit_n_boot"])
    bt = ac.field_bootstrap(tt, spearman_stat, cfg, n_boot=nb)
    r["spearman_ci_lo"], r["spearman_ci_hi"] = bt.ci_lo.iloc[0], bt.ci_hi.iloc[0]
    x, y, n = tt.x.to_numpy(float), tt.track_puncta_positive.to_numpy(float), len(tt)
    # --- logistic vs constant vs linear-probability (Bernoulli likelihoods)
    mcls = int(g.get("fit_min_class_tracks", 1))
    if min(y.sum(), n - y.sum()) >= max(mcls, 1):
        bcoef, ll_log, conv = logit_fit(x, y)
        ll_c = bern_ll(y, np.full(n, y.mean()))
        c1 = np.polyfit(x, y, 1)
        ll_lin = bern_ll(y, np.polyval(c1, x))
        # x50 is defined only for a converged, INCREASING logistic (P rises with expression)
        r.update(logit_intercept=bcoef[0], logit_slope_per_log10=bcoef[1], logit_converged=bool(conv),
                 x50_log10=float(-bcoef[0] / bcoef[1]) if conv and bcoef[1] > 0 else np.nan)
        r["x50_in_data_range"] = bool(np.isfinite(r["x50_log10"]) and x.min() <= r["x50_log10"] <= x.max())
        # an x50 outside the observed track expression range is an extrapolation of the fitted curve (P never
        # reaches 0.5 in the data): keep it only as x50_log10_extrapolated, never as the reported x50
        r["x50_log10_extrapolated"] = r["x50_log10"] if not r["x50_in_data_range"] else np.nan
        if not r["x50_in_data_range"]:
            r["x50_log10"] = np.nan
        r["x50_mean_bc"] = 10 ** r["x50_log10"] if np.isfinite(r["x50_log10"]) else np.nan
        for nm, ll, k in (("logistic", ll_log, 2), ("constant", ll_c, 1), ("linear_prob", ll_lin, 2)):
            r[f"aic_{nm}"], r[f"bic_{nm}"] = ic(ll, k, n)
        cand = {"logistic": r["aic_logistic"] if conv else np.inf, "constant": r["aic_constant"], "linear_prob": r["aic_linear_prob"]}
        r["best_puncta_model_aic"] = min(cand, key=cand.get)
        candb = {"logistic": r["bic_logistic"] if conv else np.inf, "constant": r["bic_constant"], "linear_prob": r["bic_linear_prob"]}
        r["best_puncta_model_bic"] = min(candb, key=candb.get)
        if np.isfinite(r["x50_log10"]):  # CI only for a reported (in-range) x50
            bx = ac.field_bootstrap(tt, x50_stat, cfg, n_boot=nb)
            r["x50_ci_lo"], r["x50_ci_hi"] = bx.ci_lo.iloc[0], bx.ci_hi.iloc[0]
        r["puncta_fit_status"] = "ok" if conv else "logistic not converged / separation"
        if conv and np.isfinite(r["x50_log10_extrapolated"]):
            r["puncta_fit_status"] = "ok; x50 outside observed expression range (extrapolated, not reported)"
        elif conv and bcoef[1] <= 0:
            r["puncta_fit_status"] = "ok; non-increasing logistic (x50 undefined)"
    else:
        r["puncta_fit_status"] = (f"insufficient classes ({int(y.sum())} positive / {int(n - y.sum())} negative tracks; "
                                  f"need >= {mcls} each)")
    # --- segmented (1 breakpoint, continuous hinge) vs linear regression of aggregation_index
    yy = tt.y.to_numpy(float)
    r["index_value_used"] = "track_median"
    if np.ptp(yy) == 0:  # zero-inflated index: most track medians are 0 -> fall back to the track mean (labelled)
        yy = tt.ymean.to_numpy(float)
        r["index_value_used"] = "track_mean (all track medians equal)"
    if np.ptp(yy) == 0:
        r["index_fit_status"] = "no variation in track aggregation_index"
        r["ci_type"] = "field-cluster bootstrap (technical)"
        return dict(dependence=pd.DataFrame([r]), dep_bins=bins)
    r["index_fit_status"] = "ok"
    c1 = np.polyfit(x, yy, 1)
    rss_lin = float(((yy - np.polyval(c1, x)) ** 2).sum())
    lo, hi = np.quantile(x, g["segmented_bp_quantiles"])
    best = (np.inf, np.nan, None)
    for bp in np.linspace(lo, hi, int(g["segmented_bp_grid_n"])):
        X = np.column_stack([np.ones(n), x, np.maximum(0, x - bp)])
        coef, *_ = np.linalg.lstsq(X, yy, rcond=None)
        rss = float(((yy - X @ coef) ** 2).sum())
        if rss < best[0]:
            best = (rss, bp, coef)
    ll_l, ll_s = gauss_ll(rss_lin, n), gauss_ll(best[0], n)
    r["lin_slope_per_log10"] = c1[0]
    r["aic_linear"], r["bic_linear"] = ic(ll_l, 3, n)
    r["aic_segmented"], r["bic_segmented"] = ic(ll_s, 5, n)
    r["seg_breakpoint_log10"] = best[1]
    r["seg_slope_below"] = best[2][1] if best[2] is not None else np.nan
    r["seg_slope_above"] = (best[2][1] + best[2][2]) if best[2] is not None else np.nan
    r["best_index_model_aic"] = "segmented" if r["aic_segmented"] < r["aic_linear"] else "linear"
    r["best_index_model_bic"] = "segmented" if r["bic_segmented"] < r["bic_linear"] else "linear"
    r["ci_type"] = "field-cluster bootstrap (technical)"
    return dict(dependence=pd.DataFrame([r]), dep_bins=bins)


# ============================================================================ Stage D: robustness summary
def robustness(cfg, pw, fpstats):
    g = gcfg(cfg)
    rows = []
    for (ds, p), h in pw.groupby(["dataset", "proxy"]):
        px = h[h.sample_role == "polyX"]
        r = dict(dataset=ds, proxy=p)
        f = fpstats[(fpstats.dataset == ds) & (fpstats.proxy == p)]
        r["fp_spearman_vs_log10expr"] = float(f.fp_spearman_vs_log10expr.iloc[0]) if len(f) else np.nan
        r["fp_spearman_vs_log10expr_track"] = float(f.fp_spearman_vs_log10expr_track.iloc[0]) if len(f) else np.nan
        au = px.auc_vs_fp.dropna()
        r.update(auc_vs_fp_median=au.median() if len(au) else np.nan, auc_vs_fp_min=au.min() if len(au) else np.nan,
                 auc_vs_fp_max=au.max() if len(au) else np.nan, auc_n_polyx_wells=int(len(au)),
                 auc_abs_dev_median=(au - 0.5).abs().median() if len(au) else np.nan,
                 # signed: proxies are oriented higher = more concentrated, so only AUC > 0.5 (PolyX MORE
                 # concentrated than FP at matched expression) is aggregation-direction separation; AUC < 0.5
                 # (PolyX more diffuse, or residual expression confounding) must not be rewarded in the ranking
                 auc_dev_median=(au - 0.5).median() if len(au) else np.nan)
        r["lowmid_spearman_median"] = h.lowmid_spearman.median()
        r["lag1_autocorr_median"] = h.lag1_autocorr_within_track.median()
        r["icc1_median"] = h.icc1_tracks.median()
        fl = [c for c in h.columns if c.startswith("flag_auc_")]
        for c in fl:
            r[c.replace("flag_auc_", "flag_auc_med_")] = h[c].median()
        dev = pd.concat([(h[c] - 0.5).abs() for c in fl], axis=1) if fl else pd.DataFrame()
        r["flag_sensitivity_max_abs_dev"] = float(np.nanmax(dev.median().to_numpy())) if len(fl) and dev.notna().any().any() else np.nan
        r["n_wells_total"] = int(h.well.nunique())
        r["n_cell_frames"] = int(h.n_cell_frames.sum())
        r["n_tracks"] = int(h.n_tracks.sum())
        r["n_fields"] = int(h.n_fields.sum())
        r["n_biological_replicates"] = 1
        rows.append(r)
    rb = pd.DataFrame(rows)
    if not len(rb):
        return rb
    # ranks within dataset (1 = best); criteria missing for a proxy are ignored for that proxy
    crit = {"fp_spearman_vs_log10expr": ("abs", True), "auc_dev_median": ("raw", False),
            "lowmid_spearman_median": ("raw", False), "icc1_median": ("raw", False),
            "flag_sensitivity_max_abs_dev": ("raw", True)}
    # criteria available for only some proxies (low-vs-mid: 3 mid pairs) are rescaled onto the 1..N scale of the
    # dataset's N proxies (1 + (r-1)(N-1)/(n-1)); raw ranks among 3 candidates (1..3) would otherwise favour the
    # proxies that have the criterion when averaged with ranks among N
    n_all = rb.groupby("dataset").proxy.transform("nunique").astype(float)
    for c, (tf, asc) in crit.items():
        v = rb[c].abs() if tf == "abs" else rb[c]
        rk = v.groupby(rb.dataset).rank(ascending=asc, na_option="keep")
        n_av = v.notna().groupby(rb.dataset).transform("sum").astype(float)
        rb[f"rank_{c}"] = np.where(n_av > 1, 1 + (rk - 1) * (n_all - 1) / (n_av - 1).clip(lower=1),
                                   np.where(rk.notna(), (n_all + 1) / 2, np.nan))
    rc = [f"rank_{c}" for c in crit]
    rb["composite_rank_mean"] = rb[rc].mean(axis=1, skipna=True)
    rb["n_criteria"] = rb[rc].notna().sum(axis=1)
    return rb


def recommend(rb):
    if not len(rb):
        return "No proxy metrics available.", None
    s = rb.groupby("proxy").agg(comp=("composite_rank_mean", "mean"), ncrit=("n_criteria", "min"),
                                ndata=("dataset", "nunique")).sort_values("comp")
    s = s[s.ncrit >= 3]
    if not len(s):
        return "Too few criteria available to recommend a proxy.", None
    top = s.index[0]
    txt = [f"Composite (mean of within-dataset ranks over: |FP-control Spearman vs expression|, median (AUC-0.5) "
           f"PolyX vs FP at matched expression (signed: PolyX more concentrated = better), low-vs-mid Spearman, ICC(1) across tracks, max flag sensitivity; "
           f"averaged over datasets): best = **{top}** (mean rank {s.comp.iloc[0]:.2f})"]
    if len(s) > 1:
        gap = s.comp.iloc[1] - s.comp.iloc[0]
        txt.append(f"; runner-up {s.index[1]} ({s.comp.iloc[1]:.2f}, gap {gap:.2f}).")
        if gap < 1.0:
            txt.append(" The gap is < 1 rank unit: **no proxy is clearly better**; treat the choice as provisional "
                       "and keep reporting the top candidates side by side.")
    dep = rb.groupby("proxy").fp_spearman_vs_log10expr.apply(lambda v: v.abs().max())
    dep = sorted(dep[dep > 0.3].index)
    if dep:
        txt.append(f" Strongly expression-dependent in the diffuse FP control (|Spearman| > 0.3): {', '.join(dep)} -> "
                   "usable only with expression-matched thresholds / AUCs, never as raw values across wells.")
    unst = rb.groupby("proxy").icc1_median.max()
    unst = sorted(unst[unst < 0.2].index)
    if unst:
        txt.append(f" Low between-track ICC (< 0.2; frame-to-frame unstable or near-constant): {', '.join(unst)}.")
    n_px = int(rb.auc_n_polyx_wells.max()) if "auc_n_polyx_wells" in rb else 0
    txt.append(f" Based on {n_px} PolyX well(s) per dataset (n_biological = 1 per sample); ranks among few wells are "
               "unstable -- re-evaluate on the full 20-PolyX data.")
    return "".join(txt), top


# ============================================================================ report
def write_report(cfg, paths, inv, ctls, ws, sens, ksum, dep, rb, rec_text, args, lg):
    a, g = ac.acfg(cfg), gcfg(cfg)
    L = ["# 05 Aggregation-like phenotype -- report", "",
         f"Generated by `scripts/05_aggregation_analysis.py` v{SCRIPT_VERSION} on {time.strftime('%Y-%m-%d %H:%M')}. "
         f"Primary foci method (config foci.primary_method) = `{cfg.get('foci', {}).get('primary_method')}`; "
         f"aggregation_index = its fraction of total cell fluorescence in foci.", ""]
    stale = inv[inv.used & (inv.status != "ok")]
    if len(stale):
        L += [f"**WARNING (development run)**: {len(stale)} of {int(inv.used.sum())} used well-fields are NOT final "
              f"features (status: {', '.join(sorted(stale.status.unique()))}; e.g. restricted 8-frame runs or an older "
              "primary foci method). Numbers below are for code testing only and must be regenerated once the "
              "final features exist.", ""]
    L += ["## Statistical design", "",
          "* One well per sample per dataset -> **n_biological_replicates = 1**; fields are technical sub-samples; "
          "cells / cell-frames are observations, not replicates. All between-sample statements are descriptive; "
          "no cell-level p-values. CIs = field-cluster bootstrap 95 % (technical/spatial variability within one well).",
          "* GFP and RFP absolute intensities are never compared (all thresholds are within-dataset).",
          "* Fluorescence alone cannot prove physical aggregation: calls are **puncta/foci** and **aggregation-like**.", "",
          "## Definitions", "",
          f"* analysis-grade cell-frame: segmentation_qc == ok, not saturated, inside the latched segmentation reliable "
          f"window (analysis_common.annotate). low_snr and bg-fallback cells are kept (sensitivity subsets below).",
          f"* expressing: mean_bc > {a['expressing_quantile']} quantile of analysis-grade Vector cells (same dataset, "
          f"{a['time_bin_h']} h time bin; bins with < {a['min_cells_per_bin']} Vector cells use the dataset-wide quantile) "
          "-> `expressing_thresholds.csv`.",
          f"* FP-matched thresholds: quantiles {g['control_quantiles']} of each proxy among expressing analysis-grade FP "
          f"cells per log10(mean_bc) bin (width {a['expr_bin_log10_width']}; bins with < {a['min_cells_per_bin']} FP "
          "cells take the nearest populated bin; beyond the FP range the edge bin is used and flagged `extrapolated`) "
          "-> `fp_thresholds.csv` (long format). inv_entropy_norm = 1 - entropy_norm (lower entropy = more concentrated).",
          f"* **puncta_positive**: n_foci >= {g['puncta_min_foci']} (primary method). **aggregation_like**: "
          f"aggregation_index > FP-matched {a['aggregation_like_quantile']} quantile. Both defined only for "
          "`call_eligible` = analysis-grade & expressing (call files: `calls/{DS}/{well}_f{FF}.parquet`).",
          f"* Onset: first frame where the state holds in >= {a['persistence_k']} of {a['persistence_w']} consecutive "
          f"frames; tracks with >= {a['min_track_frames']} analysis-grade frames"
          + (" and a persistent expressing state" if g["onset_require_persistent_expression"] else "")
          + "; non-expressing frames count as negative. At risk from "
          + ("the track's persistent expression onset (calls are undefined before it)"
             if str(g.get("onset_entry", "expression_onset")) == "expression_onset" else "the track's first frame")
          + ". Positive at the first at-risk frame -> left-censored (excluded from KM, fraction reported); never "
          "positive -> right-censored at the last frame. KM with delayed entry (absolute time) per well. "
          "cum_incidence_end is at each well's own t_end (differs with the reliable window); compare wells with "
          f"cum_incidence_at_<L>h (L = {g.get('km_report_times_h')}).",
          f"* Expression dependence: one value per track (median over analysis-grade expressing frames; >= "
          f"{g['dependence_min_track_frames']} frames); track puncta-positive if >= {g['track_positive_min_frac']} of its "
          f"frames are; fits only with >= {a['fit_min_cells']} tracks spanning >= {a['fit_min_log10_span']} log10 units "
          f"(quantiles {g['fit_x_span_quantiles']}).", ""]
    L += ["## Inputs", "", md_table(inv.groupby(["dataset", "status", "used"]).size().reset_index(name="n_fields")), ""]
    for ds, c in ctls.items():
        if c is None:
            continue
        e = c["expr"]
        L.append(f"* {ds}: Vector {c['n_vector_grade']:,} analysis-grade cell-frames ({c['n_vector_fields']} fields) -> "
                 f"expressing threshold median {e[e.time_bin >= 0].expr_threshold.median():.1f} counts (dataset-wide "
                 f"{e[e.time_bin == -1].expr_threshold.iloc[0]:.1f}); FP control: {len(c['fp_ref']):,} expressing "
                 f"analysis-grade cell-frames ({c['n_fp_fields']} fields); FP puncta_positive rate "
                 f"{c['fp_ref'].puncta_positive.mean():.3f} (false-positive rate of the puncta call on diffuse FP).")
        t = c["fpt"]
        t = t[(t.proxy == "aggregation_index") & (t["quantile"] == float(a["aggregation_like_quantile"])) & ~t.extrapolated]
        if len(t):
            z = float((t.threshold <= 0).mean())
            L.append(f"  - aggregation_index FP-matched p{100 * float(a['aggregation_like_quantile']):.0f} threshold = 0 in "
                     f"{z:.0%} of the populated FP bins (>= 99 % of FP cells there have no focus): in those bins "
                     "aggregation_like reduces to 'any detected focus' (aggregation_index > 0); thresholds from "
                     f">= {a['min_cells_per_bin']} cells are driven by the few brightest FP cells (noisy tail estimate).")
    L += ["", "## Per-well summary (call-eligible cell-frames)", "",
          "CIs: field-cluster bootstrap (technical). n_biological_replicates = 1.", ""]
    if len(ws):
        cols = ["dataset", "well", "sample", "n_cell_frames", "n_tracks", "n_fields", "n_wells", "n_biological_replicates",
                "frac_expressing_of_grade",
                "frac_puncta_positive", "frac_puncta_positive_ci_lo", "frac_puncta_positive_ci_hi",
                "frac_aggregation_like", "frac_aggregation_like_ci_lo", "frac_aggregation_like_ci_hi",
                "frac_threshold_extrapolated", "median_aggregation_index"]
        L.append(md_table(ws[[c for c in cols if c in ws]]))
        L += ["", "Expression-standardised puncta rate (raw frac_puncta_positive is confounded by each well's expression "
              "distribution: the FP-control puncta rate itself varies with log10 expression). expected = FP-control "
              "rate in the cell's log10 bin; ratio 1 = FP-like at matched expression.", ""]
        cols2 = ["dataset", "well", "sample", "frac_cells_fp_bin_matched", "frac_puncta_positive_matched",
                 "frac_puncta_positive_fp_expected", "puncta_obs_over_fp_expected", "puncta_obs_over_fp_expected_ci_lo",
                 "puncta_obs_over_fp_expected_ci_hi"]
        L.append(md_table(ws[[c for c in cols2 if c in ws]]))
    L += ["", "## Onsets (KM with delayed entry, per well)", ""]
    if len(ksum):
        cols = ["dataset", "well", "sample", "endpoint", "n_tracks_eligible", "n_event", "n_left_censored",
                "frac_left_censored", "n_right_censored", "km_median_onset_h", "median_log10_mean_bc_at_onset", "cum_incidence_end",
                "cum_incidence_end_ci_lo", "cum_incidence_end_ci_hi", "t_end_h"] + \
            [c for c in ksum.columns if c.startswith("cum_incidence_at_") and not c.endswith(("_ci_lo", "_ci_hi"))] + \
            ["n_cell_frames", "n_fields", "n_wells", "n_biological_replicates"]
        L.append(md_table(ksum[[c for c in cols if c in ksum]]))
    L += ["", "## Expression dependence (one value per track)", ""]
    if len(dep):
        cols = ["dataset", "well", "sample", "n_tracks", "n_cell_frames", "n_fields", "n_wells", "n_biological_replicates",
                "log10_span", "spearman_log10expr_vs_aggregation_index",
                "spearman_log10expr_vs_aggregation_index_trackmean", "frac_tracks_puncta_positive", "puncta_fit_status",
                "x50_log10", "x50_ci_lo", "x50_ci_hi", "logit_slope_per_log10", "best_puncta_model_aic",
                "index_fit_status", "index_value_used", "best_index_model_aic", "seg_breakpoint_log10"]
        L.append(md_table(dep[[c for c in cols if c in dep]]))
    L += ["", "## Sensitivity analyses (thresholds NOT recomputed; cell subsets only)", "",
          f"bg_local_only: bg_source == local; unseg_below_cut: frame_unseg_fluor_frac < "
          f"{a['max_unseg_fluor_frac_sensitivity']}; excl_low_snr; incl_outside_window: also frames outside the "
          "reliable window (confluent / unreliable segmentation).", ""]
    if len(sens):
        cols = ["dataset", "well", "sample", "subset", "n_cell_frames", "n_tracks", "n_fields", "n_wells",
                "n_biological_replicates", "frac_of_primary_cell_frames",
                "frac_puncta_positive", "frac_aggregation_like", "median_aggregation_index"]
        L.append(md_table(sens[[c for c in cols if c in sens]]))
    L += ["", "## Proxy robustness", "", "See `proxy_robustness.md`.", "", rec_text, "",
          "## Caveats", "",
          "* RFP bright-field contains mScarlet bleed-through -> RFP masks are partly fluorescence-driven (bright "
          "cells may be segmented differently from dim cells).",
          "* In dense regions some out-of-focus / second-layer cells are unmasked even inside the reliable window "
          "(sensitivity subset `unseg_below_cut`).",
          "* Foci detection sensitivity is limited (puncta dimmer than ~1x the cytoplasm are mostly missed): "
          "'no bright puncta' does not mean 'no aggregation'.",
          "* Vector cells above the expressing threshold (by construction ~1 %) carry detected foci more often than "
          "FP cells (pilot ~5-6 %: autofluorescent spots / debris in the dimmest cells) -> puncta calls in cells near "
          "the expressing threshold (log10 mean_bc < ~1) are unreliable; see frac_puncta_positive of the Vector rows.",
          "* Tracks are candidate lineages: split/bud events include segmentation flicker; daughters inheriting "
          "puncta are left-censored.",
          "* aggregation_like above the FP-control expression range uses the top FP bin (flagged "
          "`aggregation_like_extrapolated`).",
          "* n_biological_replicates = 1 for every condition: differences between wells are descriptive.", "",
          "## Output files", ""] + [f"* `{os.path.relpath(p, cfg['output_dir'])}`" for p in paths]
    atomic_text("\n".join(L) + "\n", os.path.join(out_dir(cfg), "aggregation_report.md"))


def write_robustness_md(cfg, rb, rec_text):
    cols = ["dataset", "proxy", "fp_spearman_vs_log10expr", "auc_vs_fp_median", "auc_vs_fp_min", "auc_vs_fp_max",
            "auc_n_polyx_wells", "lowmid_spearman_median", "lag1_autocorr_median", "icc1_median",
            "flag_sensitivity_max_abs_dev", "composite_rank_mean"]
    L = ["# Proxy robustness (05_aggregation_analysis.py)", "",
         "Per proxy and dataset. fp_spearman: FP-control expressing cell-frames, proxy vs log10(mean_bc) (ideal ~0). "
         "AUC: P(PolyX > FP) at matched expression (stratified by log10 bins, weighted), per PolyX well -> median "
         "[min, max] over wells (0.5 = no separation). lowmid: Spearman low (quant) vs mid exposure channel, "
         "unsaturated mid only, median over wells (NA = no mid counterpart). lag1: within-track lag-1 autocorrelation "
         "of track-centred values; ICC(1): between-track share of variance (tracks >= "
         f"{gcfg(cfg)['persistence_min_track_frames']} frames). flag sensitivity: max over flags of the median |AUC-0.5| "
         "flagged vs unflagged cells at matched expression (0 = insensitive). Descriptive; n_biological = 1 per well.", "",
         md_table(rb[[c for c in cols if c in rb]]), "",
         "Per-flag AUCs (median over wells):", "",
         md_table(rb[["dataset", "proxy"] + [c for c in rb.columns if c.startswith("flag_auc_med_")]]), "",
         "## Recommendation", "", rec_text, "",
         "Caveats: pilot evaluations use few PolyX wells; proxies based on detected foci inherit the detector's "
         "limited sensitivity (dim puncta missed) and are near-zero for most cells (many ties -> AUC and Spearman are "
         "driven by the minority of foci-positive cells); intensity-distribution proxies (cv, gini, top5, p99/median) "
         "also respond to non-punctate heterogeneity (vacuole exclusion, nuclear enrichment, cell shape)."]
    atomic_text("\n".join(L) + "\n", os.path.join(out_dir(cfg), "proxy_robustness.md"))


# ============================================================================ main
def merge_by_dataset(path, new, datasets):
    if os.path.exists(path) and len(new):
        old = pd.read_csv(path)
        old = old[~old.dataset.isin(datasets)]
        new = pd.concat([old, new], ignore_index=True)
    return new


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+", default=None)
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--pilot", action="store_true", help="pilot wells, fields 1 and 5")
    ap.add_argument("--include-incomplete", action="store_true",
                    help="also use incomplete / stale-primary feature fields (development only; flagged in outputs)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    lg = common.get_logger(NAME, cfg)
    args.datasets = args.datasets or list(cfg["datasets"])
    t0 = time.time()
    lg.info(f"start {NAME} v{SCRIPT_VERSION}: datasets={args.datasets} wells={args.wells} pilot={args.pilot} "
            f"include_incomplete={args.include_incomplete}")
    O = out_dir(cfg)
    inv = field_inventory(cfg, args, args.datasets)
    targets = select_wells(cfg, args)
    inv["target"] = [w in targets.get(d, []) for d, w in zip(inv.dataset, inv.well)]
    atomic_csv(merge_by_dataset(os.path.join(O, "field_inventory.csv"), inv.drop(columns=["path"]), args.datasets),
               os.path.join(O, "field_inventory.csv"))
    lg.info(f"feature fields: {len(inv)} ({int(inv.used.sum())} usable; status {inv.status.value_counts().to_dict()})")

    ctls, tsigs, exprs, fpts, fpstats = {}, {}, [], [], []
    for ds in args.datasets:
        ctl = control_thresholds(cfg, inv, ds, lg)
        ctls[ds] = ctl
        if ctl is None:
            continue
        tsigs[ds] = thr_signature(cfg, ds, ctl)
        exprs.append(ctl["expr"])
        fpts.append(ctl["fpt"])
        fpstats.append(fp_reference_stats(cfg, ds, ctl))
    done_ds = [d for d in args.datasets if ctls.get(d) is not None]
    if exprs:
        atomic_csv(merge_by_dataset(os.path.join(O, "expressing_thresholds.csv"), pd.concat(exprs), done_ds),
                   os.path.join(O, "expressing_thresholds.csv"))
        atomic_csv(merge_by_dataset(os.path.join(O, "fp_thresholds.csv"), pd.concat(fpts), done_ds),
                   os.path.join(O, "fp_thresholds.csv"))
        atomic_csv(merge_by_dataset(os.path.join(O, "fp_control_reference.csv"), pd.concat(fpstats), done_ds),
                   os.path.join(O, "fp_control_reference.csv"))

    # ------------------------------------------------------------------ per well
    tables = ["well_summary", "sensitivity", "proxy_well", "onsets", "km_summary", "km", "dependence", "dep_bins"]
    current = set()  # (ds, well) whose per-well results were (re)computed or verified up to date in this run
    for ds in done_ds:
        ctl = ctls[ds]
        for well in targets[ds]:
            fl = inv[(inv.dataset == ds) & (inv.well == well) & inv.used].sort_values("field")
            if not len(fl):
                continue
            tw = time.time()
            parts, sigs, n_new = [], [], 0
            for r in fl.itertuples():
                d, s, new = field_calls(cfg, r, ctl, tsigs[ds], args.overwrite, lg)
                parts.append(d[[c for c in well_columns(cfg, ctl) if c in d]])
                del d
                sigs.append(s)
                n_new += int(new)
            wsig = sha(dict(thr=tsigs[ds], fields=sigs, v=SCRIPT_VERSION))
            pwd = out_dir(cfg, "per_well", ds)
            side = os.path.join(pwd, f"{well}.json")
            if not args.overwrite and n_new == 0 and os.path.exists(side):
                try:
                    if json.load(open(side)).get("signature") == wsig:
                        lg.info(f"{ds} {well}: per-well results up to date (skip)")
                        current.add((ds, well))
                        continue
                except Exception:  # noqa: BLE001
                    pass
            calls = pd.concat(parts, ignore_index=True)
            del parts
            res = well_analysis(cfg, ds, well, calls, ctl, lg)
            for tname in tables:
                p = os.path.join(pwd, f"{well}.{tname}.parquet")
                if tname in res and len(res[tname]):
                    atomic_parquet(res[tname], p)
                elif os.path.exists(p):
                    os.remove(p)  # stale table from an earlier run of this well (own output)
            atomic_json(dict(dataset=ds, well=well, signature=wsig, thr_signature=tsigs[ds], fields=list(fl.field),
                             field_status=list(fl.status), tables=[t for t in tables if t in res and len(res[t])]), side)
            current.add((ds, well))
            lg.info(f"{ds} {well}: {len(calls):,} cell-frames, {int(calls.call_eligible.sum()):,} eligible, "
                    f"{len(fl)} fields ({n_new} call files new) in {time.time() - tw:.1f} s")
            del calls, res

    # ------------------------------------------------------------------ consolidation
    cur = {}
    for ds in cfg["datasets"]:
        if ds in tsigs:
            cur[ds] = tsigs[ds]
        else:  # dataset not processed in this invocation: keep its per-well results consistent with its CSV thresholds
            cur[ds] = None
    got = {t: [] for t in tables}
    stale = []
    for side in sorted(glob.glob(os.path.join(O, "per_well", "*", "*.json"))):
        j = json.load(open(side))
        ds = j["dataset"]
        # requested in this run but not (re)validated: dataset without usable controls, or a target well without
        # usable fields now -> an older per-well result (e.g. a --include-incomplete dev run) must not be reported
        if (ds in args.datasets and ds not in tsigs) or \
                (j["well"] in targets.get(ds, []) and (ds, j["well"]) not in current):
            stale.append(f"{ds} {j['well']}")
            continue
        if cur.get(ds) is not None and j.get("thr_signature") != cur[ds]:
            stale.append(f"{ds} {j['well']}")
            continue
        for t in j.get("tables", []):
            p = side[:-5] + f".{t}.parquet"
            if os.path.exists(p):
                got[t].append(pd.read_parquet(p))
    if stale:
        lg.warning(f"per-well results with outdated thresholds / not validated in this run skipped: {stale}")
    cat = {t: (pd.concat(v, ignore_index=True) if v else pd.DataFrame()) for t, v in got.items()}
    paths = []

    def w_csv(df, name):
        p = os.path.join(O, name)
        atomic_csv(df, p)
        paths.append(p)

    w_csv(cat["well_summary"], "well_summary.csv")
    w_csv(cat["sensitivity"], "sensitivity.csv")
    w_csv(cat["proxy_well"], "proxy_metrics_per_well.csv")
    w_csv(cat["km"], "km_onset.csv")
    w_csv(cat["km_summary"], "km_onset_summary.csv")
    w_csv(cat["dependence"], "expression_dependence.csv")
    w_csv(cat["dep_bins"], "expression_dependence_bins.csv")
    p = os.path.join(O, "track_onsets.parquet")
    atomic_parquet(cat["onsets"], p) if len(cat["onsets"]) else None
    paths.append(p)
    fps = pd.read_csv(os.path.join(O, "fp_control_reference.csv")) if os.path.exists(os.path.join(O, "fp_control_reference.csv")) else pd.DataFrame()
    rb = robustness(cfg, cat["proxy_well"], fps) if len(cat["proxy_well"]) else pd.DataFrame()
    rec_text, top = recommend(rb)
    w_csv(rb, "proxy_robustness.csv")
    write_robustness_md(cfg, rb, rec_text) if len(rb) else None
    paths += [os.path.join(O, x) for x in ("proxy_robustness.md", "expressing_thresholds.csv", "fp_thresholds.csv",
                                          "fp_control_reference.csv", "field_inventory.csv", "calls/{DS}/{well}_f{FF}.parquet")]
    inv_all = pd.read_csv(os.path.join(O, "field_inventory.csv"))
    write_report(cfg, paths, inv_all, ctls, cat["well_summary"], cat["sensitivity"], cat["km_summary"],
                 cat["dependence"], rb, rec_text, args, lg)
    lg.info(f"recommendation: {rec_text}")
    lg.info(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
