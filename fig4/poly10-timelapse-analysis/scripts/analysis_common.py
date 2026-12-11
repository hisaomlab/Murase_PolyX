"""Shared definitions for the analysis modules (05_aggregation_analysis, 06_morphology_analysis,
07_time_series_analysis, 08_make_figures, 09_make_movies).  Binding definitions: PIPELINE_SPEC.md §5.

Everything that defines a biological quantity or a QC rule lives here (parameters in config
`analysis:`), so every module uses exactly the same cell filter, expression threshold, time bins,
onset rule, bootstrap and Kaplan-Meier estimator.

Memory: the full single-cell table is ~10^7 cell-frames. Never load all columns of all wells.
Use `iter_fields` / `load_cells(..., columns=[...])` (per well-field parquet files + tracking join)
and aggregate per well.
"""
import os
import sys
import glob

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

ID_COLS = ["dataset", "well", "field", "timepoint", "time_min", "label"]
TRACK_JOIN = ["track_id", "parent_track_id", "link_type", "in_reliable_window"]
QC_COLS = ["segmentation_qc", "saturated", "edge_cell", "low_snr", "bg_unreliable", "bg_source",
           "confluent_frame", "frame_confluency"]


# ----------------------------------------------------------------------------- configuration
def acfg(cfg):
    return cfg["analysis"]


def sample_table(cfg):
    s = common.load_samples(cfg)
    s["label"] = s["dataset"] + " " + s["sample"]
    return s


def polyx_order(cfg):
    """Display order of samples: cfg figures.sample_order when present (user-defined display order: FP, the 20
    PolyX alphabetically, Vector); otherwise (fallback) the 20 PolyX in CSV column order, then FP, Vector.
    None (empty) wells are never part of the order."""
    so = (cfg.get("figures") or {}).get("sample_order")
    if so:
        return [str(x) for x in so if str(x) != "None"]
    s = common.load_samples(cfg)
    s = s[s.dataset == "GFP"]
    px = [x for x in s.sort_values("col")["sample"] if x not in ("FP", "Vector", "None")]
    return px + ["FP", "Vector"]


# ----------------------------------------------------------------------------- IO
def feature_files(cfg, datasets=None, wells=None, fields=None):
    out = []
    for ds in datasets or list(cfg["datasets"]):
        for p in sorted(glob.glob(os.path.join(cfg["output_dir"], "04_single_cell_features", ds, "*_f*.parquet"))):
            base = os.path.basename(p)[:-8]
            well, f = base.rsplit("_f", 1)
            if not f.isdigit():
                continue
            if wells and well not in wells:
                continue
            if fields and int(f) not in fields:
                continue
            out.append((ds, well, int(f), p))
    return out


def _read_tracks(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "03_tracking", ds, f"{well}_f{field:02d}_tracks.parquet")
    if not os.path.exists(p):
        return None
    import pyarrow.parquet as pq
    have = pq.ParquetFile(p).schema_arrow.names
    cols = ["timepoint", "label"] + [c for c in TRACK_JOIN if c in have]
    return pd.read_parquet(p, columns=cols)


def _reliability(cfg, ds):
    p = os.path.join(cfg["output_dir"], "10_qc", "segmentation", f"frame_reliability_{ds}.csv")
    if not os.path.exists(p):
        return None
    r = pd.read_csv(p, usecols=["well", "field", "timepoint", "in_reliable_window"],
                    keep_default_na=False, na_values=[""])
    r["in_reliable_window"] = r["in_reliable_window"].astype(str).str.lower().eq("true")
    return r.drop_duplicates(["well", "field", "timepoint"])


_REL = {}


def read_field(cfg, ds, well, field, columns=None, path=None):
    """One well-field: features (+ requested columns) joined with tracking columns and the
    segmentation reliable-window flag. Adds time_h, sample, sample_role, analysis-grade flags."""
    import pyarrow.parquet as pq
    path = path or os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet")
    have = pq.ParquetFile(path).schema_arrow.names
    want = None
    if columns is not None:
        want = list(dict.fromkeys(ID_COLS + QC_COLS + ["mean_bc", "area_um2"] + list(columns)))
        want = [c for c in want if c in have and c not in TRACK_JOIN]
    df = pd.read_parquet(path, columns=want)
    if "dataset" not in df:
        df["dataset"] = ds
    tr = _read_tracks(cfg, ds, well, field)
    df = df.drop(columns=[c for c in TRACK_JOIN if c in df], errors="ignore")
    if tr is not None:
        df = df.merge(tr, on=["timepoint", "label"], how="left")
    if "in_reliable_window" not in df or df["in_reliable_window"].isna().any():
        # rows without a track-level flag (no 03 tracks, or frames 03 dropped, e.g. a failed-segmentation frame after the
        # window) take the frame-level 10_qc flag; otherwise annotate() would treat them as "unknown -> inside if not
        # confluent" and leak out-of-window frames into analysis-grade
        if ds not in _REL:
            _REL[ds] = _reliability(cfg, ds)
        rel = _REL[ds]
        if rel is not None:
            r = rel[(rel.well == well) & (rel.field == field)][["timepoint", "in_reliable_window"]]
            r = r.rename(columns={"in_reliable_window": "_irw_frame"})
            df = df.merge(r, on="timepoint", how="left")
            if "in_reliable_window" in df:
                df["in_reliable_window"] = df["in_reliable_window"].astype(object).where(
                    df["in_reliable_window"].notna(), df["_irw_frame"])
            else:
                df["in_reliable_window"] = df["_irw_frame"]
            df = df.drop(columns=["_irw_frame"])
        elif "in_reliable_window" not in df:
            df["in_reliable_window"] = np.nan
    return annotate(cfg, df)


def iter_fields(cfg, datasets=None, wells=None, fields=None, columns=None):
    for ds, well, f, p in feature_files(cfg, datasets, wells, fields):
        yield ds, well, f, read_field(cfg, ds, well, f, columns=columns, path=p)


def load_cells(cfg, datasets=None, wells=None, fields=None, columns=None, analysis_grade_only=False,
               sample_roles=None):
    """Concatenate well-fields (column-pruned). Use sample_roles to restrict (e.g. controls)."""
    smp = common.load_samples(cfg)
    parts = []
    for ds, well, f, p in feature_files(cfg, datasets, wells, fields):
        if sample_roles is not None:
            role = smp[(smp.dataset == ds) & (smp.well == well)].sample_role
            if not len(role) or role.iloc[0] not in sample_roles:
                continue
        d = read_field(cfg, ds, well, f, columns=columns, path=p)
        if analysis_grade_only:
            d = d[d.analysis_grade]
        parts.append(d)
    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True)


# ----------------------------------------------------------------------------- flags
_SAMPLES = {}


def annotate(cfg, df):
    a = acfg(cfg)
    key = id(cfg)
    if key not in _SAMPLES:
        _SAMPLES[key] = common.load_samples(cfg)[["dataset", "well", "sample", "sample_role"]]
    df = df.drop(columns=[c for c in ("sample", "sample_role") if c in df], errors="ignore")
    df = df.merge(_SAMPLES[key], on=["dataset", "well"], how="left")
    df["time_h"] = df["time_min"] / 60.0
    df["time_bin"] = np.floor(df["time_h"] / float(a["time_bin_h"])).astype(int)
    df["time_bin_h"] = (df["time_bin"] + 0.5) * float(a["time_bin_h"])
    irw = df["in_reliable_window"] if "in_reliable_window" in df else pd.Series(np.nan, index=df.index)
    irw = irw.map(lambda v: (str(v).lower() == "true") if isinstance(v, str) else v)
    # unknown window (no reliability info) -> treated as inside only if the frame is not confluent
    unknown = irw.isna()
    conf = df["confluent_frame"].fillna(False).astype(bool) if "confluent_frame" in df else False
    df["in_window"] = np.where(unknown, ~conf, irw.fillna(False).astype(bool))
    seg_ok = df["segmentation_qc"].astype(str).eq("ok") if "segmentation_qc" in df else True
    sat = df["saturated"].fillna(False).astype(bool) if "saturated" in df else False
    # analysis-grade = clean object (not edge / tiny / huge / irregular), unsaturated quant channel,
    # inside the latched segmentation reliable window.  bg_unreliable cells are KEPT (fallback
    # background, flagged); `bg_source == "local"` is the sensitivity subset (analysis.bg_local_only_sensitivity).
    df["analysis_grade"] = seg_ok & ~sat & df["in_window"].astype(bool)
    mb = df["mean_bc"].astype(float) if "mean_bc" in df else pd.Series(np.nan, index=df.index)
    df["log10_mean_bc"] = np.log10(mb.clip(lower=float(a["log10_floor_counts"])))
    return df


def expressing_thresholds(cfg, cells=None):
    """Per dataset x time_bin: quantile analysis.expressing_quantile of mean_bc among analysis-grade
    Vector (no-FP) cells = autofluorescence ceiling. Bins with < min_cells_per_bin Vector cells use the
    dataset-wide quantile. Returns DataFrame[dataset, time_bin, expr_threshold, n_vector_cells]."""
    a = acfg(cfg)
    if cells is None:
        cells = load_cells(cfg, columns=["mean_bc"], sample_roles=["no_fp_control"], analysis_grade_only=True)
    v = cells[(cells.sample_role == "no_fp_control") & cells.analysis_grade]
    q = float(a["expressing_quantile"])
    rows = []
    for ds, g in v.groupby("dataset"):
        glob_q = float(g.mean_bc.quantile(q))
        for tb, h in g.groupby("time_bin"):
            n = len(h)
            rows.append(dict(dataset=ds, time_bin=int(tb), n_vector_cells=n,
                             expr_threshold=float(h.mean_bc.quantile(q)) if n >= int(a["min_cells_per_bin"]) else glob_q))
        rows.append(dict(dataset=ds, time_bin=-1, n_vector_cells=len(g), expr_threshold=glob_q))
    return pd.DataFrame(rows)


def add_expressing(cfg, df, thr):
    """Adds expr_threshold and is_expressing (mean_bc > Vector quantile of the same dataset/time bin)."""
    t = thr[thr.time_bin >= 0][["dataset", "time_bin", "expr_threshold"]]
    g = thr[thr.time_bin == -1].set_index("dataset")["expr_threshold"]
    df = df.drop(columns=["expr_threshold", "is_expressing"], errors="ignore").merge(t, on=["dataset", "time_bin"], how="left")
    df["expr_threshold"] = df["expr_threshold"].fillna(df["dataset"].map(g))
    df["is_expressing"] = df["mean_bc"] > df["expr_threshold"]
    return df


def expression_bins(cfg):
    a = acfg(cfg)
    lo, hi, w = float(a["expr_bin_log10_min"]), float(a["expr_bin_log10_max"]), float(a["expr_bin_log10_width"])
    return np.round(np.arange(lo, hi + w / 2, w), 6)


def fp_matched_thresholds(cfg, fp_cells, value_col, quantile):
    """Expression-matched control threshold: per dataset and log10(mean_bc) bin, the `quantile` of
    `value_col` among analysis-grade expressing FP-control cells. Bins with < min_cells_per_bin cells
    are merged into the nearest populated bin; values outside the FP range take the edge bin
    (flag `extrapolated`). Returns DataFrame[dataset, bin_lo, bin_hi, threshold, n_fp, extrapolated]."""
    a = acfg(cfg)
    edges = expression_bins(cfg)
    rows = []
    for ds, g in fp_cells.groupby("dataset"):
        x = g["log10_mean_bc"].to_numpy()
        y = g[value_col].to_numpy(dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        idx = np.clip(np.digitize(x, edges) - 1, 0, len(edges) - 2)
        vals = {}
        for b in range(len(edges) - 1):
            yy = y[idx == b]
            if len(yy) >= int(a["min_cells_per_bin"]):
                vals[b] = (float(np.quantile(yy, quantile)), len(yy))
        if not vals:
            continue
        pop = np.array(sorted(vals))
        for b in range(len(edges) - 1):
            nb = int(pop[np.argmin(np.abs(pop - b))])
            outside = b < pop.min() or b > pop.max()
            rows.append(dict(dataset=ds, bin=b, bin_lo=edges[b], bin_hi=edges[b + 1], threshold=vals[nb][0],
                             n_fp=vals[nb][1] if nb == b else 0, source_bin=nb, extrapolated=bool(outside)))
    return pd.DataFrame(rows)


def apply_matched_threshold(cfg, df, thr, value_col, out_col):
    edges = expression_bins(cfg)
    b = np.clip(np.digitize(df["log10_mean_bc"].to_numpy(), edges) - 1, 0, len(edges) - 2)
    key = pd.DataFrame({"dataset": df["dataset"].to_numpy(), "bin": b})
    m = key.merge(thr[["dataset", "bin", "threshold", "extrapolated"]], on=["dataset", "bin"], how="left")
    df[out_col + "_threshold"] = m["threshold"].to_numpy()
    df[out_col + "_extrapolated"] = m["extrapolated"].fillna(True).to_numpy().astype(bool)
    df[out_col] = df[value_col].to_numpy(dtype=float) > df[out_col + "_threshold"].to_numpy()
    return df


# ----------------------------------------------------------------------------- time series helpers
def persistent_onset(flags, k=None, w=None, cfg=None):
    """Index of the first frame i such that flags[i] is True and >= k of flags[i:i+w] are True
    (the state 'persists'); -1 if never. flags must be time-ordered (one track)."""
    if cfg is not None:
        k, w = int(acfg(cfg)["persistence_k"]), int(acfg(cfg)["persistence_w"])
    k = 2 if k is None else int(k)
    w = 3 if w is None else int(w)
    f = np.asarray(flags, dtype=bool)
    n = len(f)
    if n == 0:
        return -1
    c = np.concatenate([[0], np.cumsum(f)])
    for i in np.nonzero(f)[0]:
        j = min(n, i + w)
        # conservative at the track end: k positive frames are always required (a single positive
        # last frame is not evidence of a persistent state -> the track is right-censored instead)
        if c[j] - c[i] >= k:
            return int(i)
    return -1


def onset_record(times, flags, cfg):
    """Censoring-aware onset of a persistent state along one track.
    Returns dict(onset_time, status) with status in
    'event' (negative at first frame, becomes persistently positive), 'left_censored' (positive at
    first frame -> onset before observation), 'right_censored' (never positive; censored at last time)."""
    t = np.asarray(times, dtype=float)
    f = np.asarray(flags, dtype=bool)
    i = persistent_onset(f, cfg=cfg)
    if i < 0:
        return dict(onset_time=np.nan, status="right_censored", entry_time=t[0] if len(t) else np.nan,
                    exit_time=t[-1] if len(t) else np.nan)
    if i == 0:
        return dict(onset_time=t[0], status="left_censored", entry_time=t[0], exit_time=t[0])
    return dict(onset_time=t[i], status="event", entry_time=t[0], exit_time=t[i])


def km_delayed_entry(entry, exit_, event, grid=None):
    """Kaplan-Meier estimator with delayed entry (left truncation): a subject is at risk on
    [entry, exit]. event=1 if the onset happened at exit, 0 if censored. Returns DataFrame with
    time, n_at_risk, n_events, survival, cum_incidence (= 1 - S). Left-censored subjects must be
    excluded by the caller (their onset precedes entry)."""
    entry = np.asarray(entry, float)
    exit_ = np.asarray(exit_, float)
    event = np.asarray(event, int)
    ok = np.isfinite(entry) & np.isfinite(exit_) & (exit_ >= entry)
    entry, exit_, event = entry[ok], exit_[ok], event[ok]
    times = np.unique(exit_[event == 1])
    s, rows = 1.0, []
    for t in times:
        n_risk = int(((entry < t) & (exit_ >= t)).sum())  # entered strictly before t (event at entry not counted)
        d = int(((exit_ == t) & (event == 1)).sum())
        if n_risk > 0:
            s *= 1.0 - d / n_risk
        rows.append(dict(time=t, n_at_risk=n_risk, n_events=d, survival=s, cum_incidence=1 - s))
    out = pd.DataFrame(rows, columns=["time", "n_at_risk", "n_events", "survival", "cum_incidence"])
    out["time"] = out["time"].astype(float)  # no events -> empty object column; merge_asof needs numeric keys
    if grid is not None:
        g = pd.DataFrame({"time": np.asarray(grid, float)})
        out = pd.merge_asof(g, out.sort_values("time"), on="time", direction="backward")
        out[["survival"]] = out[["survival"]].fillna(1.0)
        out["cum_incidence"] = 1 - out["survival"]
    return out


def km_median(km):
    hit = km[km.survival <= 0.5]
    return float(hit.time.iloc[0]) if len(hit) else np.nan


def slope_per_h(t_h, y):
    t_h, y = np.asarray(t_h, float), np.asarray(y, float)
    ok = np.isfinite(t_h) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(t_h[ok]) == 0:
        return np.nan
    return float(np.polyfit(t_h[ok], y[ok], 1)[0])


def auc_h(t_h, y):
    t_h, y = np.asarray(t_h, float), np.asarray(y, float)
    ok = np.isfinite(t_h) & np.isfinite(y)
    if ok.sum() < 2:
        return np.nan
    return float(np.trapezoid(y[ok], t_h[ok]) if hasattr(np, "trapezoid") else np.trapz(y[ok], t_h[ok]))


# ----------------------------------------------------------------------------- uncertainty
def field_bootstrap(df, stat, cfg, by=("dataset", "sample", "well"), field_col="field", n_boot=None, seed=None):
    """Field-cluster bootstrap within each well: resample the well's fields with replacement,
    recompute stat(sub_df) -> float. Returns DataFrame[by..., estimate, ci_lo, ci_hi, n_fields, n_rows].
    This quantifies spatial/technical variability within ONE well only (not biological replication)."""
    a = acfg(cfg)
    n_boot = int(n_boot or a["n_boot"])
    rng = np.random.default_rng(int(seed if seed is not None else a["bootstrap_seed"]))
    rows = []
    for key, g in df.groupby(list(by), observed=True):
        fields = np.array(sorted(g[field_col].unique()))
        est = stat(g)
        parts = {f: g[g[field_col] == f] for f in fields}
        boots = []
        if len(fields) >= 2:
            for _ in range(n_boot):
                pick = rng.choice(fields, size=len(fields), replace=True)
                boots.append(stat(pd.concat([parts[f] for f in pick], ignore_index=True)))
        boots = np.asarray([b for b in boots if np.isfinite(b)])
        r = dict(zip(by, key if isinstance(key, tuple) else (key,)))
        r.update(estimate=est, ci_lo=float(np.quantile(boots, 0.025)) if len(boots) else np.nan,
                 ci_hi=float(np.quantile(boots, 0.975)) if len(boots) else np.nan,
                 n_fields=len(fields), n_rows=len(g))
        rows.append(r)
    return pd.DataFrame(rows)


def n_annotation(df):
    """Standard n text for figure captions / tables."""
    n_tracks = df["track_id"].nunique() if "track_id" in df else np.nan
    return dict(n_cell_frames=int(len(df)), n_tracks=int(n_tracks) if n_tracks == n_tracks else 0,
                n_fields=int(df.groupby(["dataset", "well"])["field"].nunique().sum()) if len(df) else 0,
                n_wells=int(df.groupby(["dataset", "well"]).ngroups) if len(df) else 0,
                n_biological_replicates=1)


def n_text(df):
    n = n_annotation(df)
    return (f"n = {n['n_cell_frames']:,} cell-frames, {n['n_tracks']:,} tracks, {n['n_fields']} fields, "
            f"{n['n_wells']} well(s); biological replicates per condition = 1")
