#!/usr/bin/env python
"""06_morphology_analysis.py -- morphology, population growth and candidate budding events (PIPELINE_SPEC §5.2).

Outputs (OUTPUT_DIR/06_morphology/):
  morphology_time_course.csv     well x 1-h time bin x subset: median / IQR / field-bootstrap CI of area_um2, circularity,
                                 aspect_ratio, eccentricity, solidity + fraction elongated (aspect_ratio >= analysis.elongated_
                                 aspect_ratio). subset = analysis_grade (primary) | expressing (PolyX/FP, Vector-based threshold)
                                 | unseg_ok, incl_outside_window (sensitivity)
  growth_counts.csv              objects per field-frame (count used, all objects, non-edge), confluency, window, fit_frame
  growth_rates_fields.csv        per field: exponential growth rate (log2 count slope, 1/h) on sub-confluent reliable frames
  growth_rates.csv               per well: median / range / field-bootstrap CI of field rates, doubling time, ratio to the
                                 dataset's Vector well; empty wells -> false-object floor (counts only, no fit)
  growth_rate_vs_time.csv        per well x 2-h sliding window: median / range of field rates (growth slowing)
  track_morphology.parquet       per track (>= analysis.min_track_frames analysis-grade in-window frames): dA/dt, d ln(A)/dt,
                                 d(circularity)/dt, d(eccentricity)/dt, d(aspect_ratio)/dt, expression, candidate events
  track_morphology_summary.csv   per well x subset: median / IQR / field-bootstrap CI of the track slopes
  division_per_track.parquet     per mother track (long or with >= 1 event): candidate bud/split events, intervals
  division_stats.csv             per well: events per cell-hour, inter-event interval, fraction of long tracks with >= 1
                                 event, ratio of the event rate to the population growth rate (consistency check)
  morph_onsets.parquet           per track x criterion (morph_any / area_um2 / aspect_ratio): persistent onset above the
                                 Vector p95 (analysis.morphology_quantile) of the same dataset & time bin (onset_record)
  morph_onset_summary.csv        per well x criterion: status counts, KM (delayed entry) cumulative incidence / median
  expressing_thresholds.csv, morph_thresholds.csv   control thresholds used
  morphology_report.md           definitions, numbers, caveats
  per_well/                      per-well intermediate files + signatures (idempotency; combined into the tables above)

Statistics: one well per sample per dataset (n_biological_replicates = 1). Fields are technical sub-samples; the
bootstrap resamples fields within the well (technical/spatial CI only). Cells are observations, never replicates.

Usage:
  python 06_morphology_analysis.py --pilot [--include-incomplete] [--n-boot 200]
  python 06_morphology_analysis.py [--datasets GFP RFP] [--wells B1 B7] [--fields 1 5] [--overwrite]
  python 06_morphology_analysis.py --combine-only      # rebuild final tables/report from per_well/
"""
import argparse
import glob
import hashlib
import json
import os
import sys
import time
import zlib

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402

SCRIPT = "06_morphology_analysis"
SCRIPT_VERSION = "1.0"
OUT = "06_morphology"
LN2 = float(np.log(2.0))
NCOLS = dict(n_wells=1, n_biological_replicates=1)
CI_NOTE = "field-cluster bootstrap 95% CI (fields resampled within the single well; technical/spatial variability only)"


# ============================================================================ small IO helpers
def _atomic(path, writer):
    tmp = path + ".tmp"
    writer(tmp)
    os.replace(tmp, path)


def write_csv(df, path):
    _atomic(path, lambda t: df.to_csv(t, index=False))


def write_parquet(df, path):
    _atomic(path, lambda t: df.to_parquet(t, index=False))


def write_text(txt, path):
    def w(t):
        with open(t, "w") as f:
            f.write(txt)
    _atomic(path, w)


def mcfg(cfg):
    return cfg["morphology_analysis"]


def outp(cfg, *parts):
    return common.out_path(cfg, OUT, *parts)


def file_sig(p):
    if not os.path.exists(p):
        return None
    st = os.stat(p)
    return [int(st.st_size), int(st.st_mtime)]


def jhash(obj):
    return hashlib.sha1(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:12]


def sidecar_complete(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.json")
    if not os.path.exists(p):
        return False
    try:
        d = json.load(open(p))
    except Exception:
        return False
    return bool(d.get("complete")) and not bool(d.get("restricted_run", False))


def track_paths(cfg, ds, well, field):
    b = os.path.join(cfg["output_dir"], "03_tracking", ds, f"{well}_f{field:02d}")
    return {k: f"{b}_{k}.parquet" for k in ("tracks", "events", "track_summary")}


# ============================================================================ field-cluster bootstrap (vectorised)
class FieldBoot:
    """Same design as analysis_common.field_bootstrap (resample the well's fields with replacement, recompute the
    pooled statistic, 2.5/97.5 percentiles; NaN with < 2 fields) but vectorised for many groups/statistics.
    RNG seeded by (analysis.bootstrap_seed, crc32(key)) -> results do not depend on which wells are run."""

    def __init__(self, cfg, key, n_boot=None):
        a = ac.acfg(cfg)
        self.n = int(n_boot or a["n_boot"])
        self.rng = np.random.default_rng([int(a["bootstrap_seed"]), zlib.crc32(key.encode())])

    def draws(self, k):
        return self.rng.integers(0, k, size=(self.n, k))

    def pooled(self, parts, fn, ncol):
        """parts: list of per-field 2-D arrays; fn(pooled 2-D array) -> 1-D array (ncol). Returns (lo, hi) arrays."""
        k = len(parts)
        if k < 2:
            return np.full(ncol, np.nan), np.full(ncol, np.nan)
        B = np.full((self.n, ncol), np.nan)
        for i, row in enumerate(self.draws(k)):
            P = np.concatenate([parts[j] for j in row])
            if len(P):
                B[i] = fn(P)
        return _ci(B)

    def counts(self, k):
        """(n_boot, k) multiplicity of each field in each resample."""
        D = self.draws(k)
        M = np.zeros((self.n, k))
        np.add.at(M, (np.repeat(np.arange(self.n), k), D.ravel()), 1.0)
        return M

    def median_mean_ci(self, Xmed, Xmean, fv, chunk=128):
        """CI of the pooled median of each Xmed column and pooled mean of each Xmean column. Exactly np.median /
        np.mean of the concatenated resampled fields, computed from field multiplicities (weighted order statistics)."""
        pm = Xmed.shape[1] if Xmed is not None else 0
        pn = Xmean.shape[1] if Xmean is not None else 0
        flds, inv = np.unique(fv, return_inverse=True)
        k = len(flds)
        if k < 2:
            return np.full(pm + pn, np.nan), np.full(pm + pn, np.nan)
        M = self.counts(k)
        nf = np.bincount(inv, minlength=k).astype(float)
        N = M @ nf
        r_lo, r_hi = np.floor((N - 1) / 2), np.floor(N / 2)
        B = np.full((self.n, pm + pn), np.nan)
        n = len(fv)
        n_it = int(np.ceil(np.log2(max(n, 2)))) + 1
        for j in range(pm):
            o = np.argsort(Xmed[:, j], kind="stable")
            v, fi = Xmed[o, j], inv[o]
            Cf = np.zeros((n + 1, k))       # Cf[i] = per-field number of pooled-sorted cells with index < i
            Cf[1:] = np.cumsum(np.eye(k)[fi], axis=0)

            def rank_index(r):
                # smallest sorted index i with (resampled count of cells <= i) > r  (vectorised binary search)
                lo, hi = np.zeros(self.n, int), np.full(self.n, n - 1)
                for _ in range(n_it):
                    mid = (lo + hi) // 2
                    right = (Cf[mid + 1] * M).sum(axis=1) <= r
                    lo, hi = np.where(right, mid + 1, lo), np.where(right, hi, mid)
                return lo
            B[:, j] = 0.5 * (v[rank_index(r_lo)] + v[rank_index(r_hi)])
        for j in range(pn):
            sums = np.bincount(inv, weights=Xmean[:, j], minlength=k)
            with np.errstate(invalid="ignore", divide="ignore"):
                B[:, pm + j] = (M @ sums) / N
        return _ci(B)

    def ratio(self, num, den):
        """Ratio of sums (per-field numerators / denominators)."""
        num, den = np.asarray(num, float), np.asarray(den, float)
        k = len(num)
        if k < 2:
            return np.nan, np.nan
        D = self.draws(k)
        M = np.zeros((self.n, k))
        np.add.at(M, (np.repeat(np.arange(self.n), k), D.ravel()), 1.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = (M @ num) / (M @ den)
        lo, hi = _ci(r[:, None])
        return float(lo[0]), float(hi[0])


def _ci(B):
    B = np.asarray(B, float)
    lo, hi = np.full(B.shape[1], np.nan), np.full(B.shape[1], np.nan)
    for j in range(B.shape[1]):
        b = B[:, j][np.isfinite(B[:, j])]
        if len(b):
            lo[j], hi[j] = np.quantile(b, 0.025), np.quantile(b, 0.975)
    return lo, hi


# ============================================================================ selection
def selection(cfg, args):
    smp = common.load_samples(cfg)
    sel = {}
    for ds in args.datasets or list(cfg["datasets"]):
        wells = list(smp[smp.dataset == ds].well)
        if args.pilot:
            wells = [w for w in cfg["segqc"]["pilot_wells"][ds] if w in wells]
        if args.wells:
            wells = [w for w in wells if w in set(args.wells)]
        sel[ds] = wells
    fields = args.fields or (list(cfg["segqc"]["pilot_fields"]) if args.pilot else None)
    return sel, fields


def feature_fields(cfg, ds, well, fields, include_incomplete, log):
    out, skipped = [], []
    for _ds, _w, f, p in ac.feature_files(cfg, [ds], [well], fields):
        if include_incomplete or not mcfg(cfg)["require_complete_fields"] or sidecar_complete(cfg, ds, well, f):
            out.append((f, p))
        else:
            skipped.append(f)
    if skipped:
        log.info(f"{ds} {well}: skipping incomplete feature fields {skipped} (04 sidecar not complete)")
    return out


# ============================================================================ control thresholds
def vector_bin_quantile(cfg, v, col, q):
    """Per dataset x time_bin quantile of `col` among analysis-grade Vector cells; bins with < analysis.min_cells_per_bin
    cells use the dataset-wide quantile (same rule as analysis_common.expressing_thresholds). time_bin -1 = dataset-wide."""
    a = ac.acfg(cfg)
    rows = []
    for ds, g in v.groupby("dataset"):
        glob_q = float(g[col].quantile(q))
        for tb, h in g.groupby("time_bin"):
            n = len(h)
            ok = n >= int(a["min_cells_per_bin"])
            rows.append(dict(dataset=ds, metric=col, time_bin=int(tb), n_vector_cells=n,
                             threshold=float(h[col].quantile(q)) if ok else glob_q, source="bin" if ok else "dataset_pooled"))
        rows.append(dict(dataset=ds, metric=col, time_bin=-1, n_vector_cells=len(g), threshold=glob_q, source="dataset_pooled"))
    return pd.DataFrame(rows)


def load_vector_cells(cfg, ds, fields, include_incomplete, log):
    smp = common.load_samples(cfg)
    vw = list(smp[(smp.dataset == ds) & (smp.sample_role == "no_fp_control")].well)
    parts = []
    for w in vw:
        for f, p in feature_fields(cfg, ds, w, fields, include_incomplete, log):
            d = ac.read_field(cfg, ds, w, f, columns=list(mcfg(cfg)["onset_metrics"]), path=p)
            parts.append(d[d.analysis_grade][["dataset", "well", "field", "time_bin", "mean_bc", "sample_role", "analysis_grade"]
                                             + list(mcfg(cfg)["onset_metrics"])])
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(), vw


def thresholds(cfg, sel, fields, include_incomplete, log):
    a = ac.acfg(cfg)
    ex, mo, info = [], [], {}
    for ds in sel:
        v, vw = load_vector_cells(cfg, ds, fields, include_incomplete, log)
        if not len(v):
            log.warning(f"{ds}: no analysis-grade Vector cells -> no expressing subset / morphological onsets")
            continue
        ex.append(ac.expressing_thresholds(cfg, v))
        for col in mcfg(cfg)["onset_metrics"]:
            mo.append(vector_bin_quantile(cfg, v, col, float(a["morphology_quantile"])))
        info[ds] = dict(vector_wells=vw, n_vector_cells=int(len(v)), n_vector_fields=int(v.groupby(["well", "field"]).ngroups))
        log.info(f"{ds}: Vector thresholds from {len(v):,} analysis-grade cell-frames ({info[ds]['n_vector_fields']} fields)")
    ex = pd.concat(ex, ignore_index=True) if ex else pd.DataFrame(columns=["dataset", "time_bin", "expr_threshold", "n_vector_cells"])
    mo = pd.concat(mo, ignore_index=True) if mo else pd.DataFrame(columns=["dataset", "metric", "time_bin", "threshold"])
    return ex, mo, info


def add_morph_flags(cfg, df, mo):
    for col in mcfg(cfg)["onset_metrics"]:
        t = mo[mo.metric == col]
        tb = t[t.time_bin >= 0][["dataset", "time_bin", "threshold"]].rename(columns={"threshold": f"thr_{col}"})
        g = t[t.time_bin == -1].set_index("dataset")["threshold"]
        df = df.drop(columns=[f"thr_{col}"], errors="ignore").merge(tb, on=["dataset", "time_bin"], how="left")
        df[f"thr_{col}"] = df[f"thr_{col}"].fillna(df["dataset"].map(g))
        df[f"flag_{col}"] = df[col] > df[f"thr_{col}"]
    fl = [f"flag_{c}" for c in mcfg(cfg)["onset_metrics"]]
    df["flag_morph_any"] = df[fl].any(axis=1)
    # transparency: cell-frames whose time bin has no own Vector threshold (Vector bin < min_cells_per_bin or beyond the
    # Vector well's reliable window, e.g. late bins of slow-growing PolyX wells) use the dataset-pooled Vector quantile
    src = mo[mo.time_bin >= 0]
    if "source" in src:
        src = src[src.source == "bin"]
    okb = set((src.dataset.astype(str) + "_" + src.time_bin.astype(int).astype(str)).unique())
    df["morph_thr_pooled"] = ~(df.dataset.astype(str) + "_" + df.time_bin.astype(int).astype(str)).isin(okb).to_numpy()
    return df


# ============================================================================ population growth
def _frame_qc_field(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "04_single_cell_features", ds, "_frame_qc", f"{well}_f{field:02d}.parquet")
    if not os.path.exists(p):
        return None
    q = pd.read_parquet(p, columns=["timepoint", "n_cells", "n_edge", "status"])
    q = q[q.status.astype(str) == "ok"]
    return pd.DataFrame({"timepoint": q.timepoint, "n_non_edge": (q.n_cells - q.n_edge).astype(float)})


def _log2_fit(t, n):
    t, y = np.asarray(t, float), np.log2(np.asarray(n, float))
    r = ac.slope_per_h(t, y)
    if not np.isfinite(r):
        return np.nan, np.nan
    c = np.polyfit(t, y, 1)
    res = y - np.polyval(c, t)
    ss = np.sum((y - y.mean()) ** 2)
    return r, float(1 - np.sum(res ** 2) / ss) if ss > 0 else np.nan


def _object_counts(cfg, ds, log):
    """Objects per mask frame: 10_qc frame_reliability n_objects (read from the masks; preferred) completed by the 02 seg
    log n_cells for frames not in it (the seg log does not list every mask of re-run pilot fields). -> DataFrame[well, field,
    timepoint, n_cells, confluency, count_origin]."""
    parts = []
    rp = common.out_path(cfg, "10_qc", "segmentation", f"frame_reliability_{ds}.csv", mkdir=False)
    if os.path.exists(rp):
        try:
            r = pd.read_csv(rp, usecols=["well", "field", "timepoint", "n_objects", "confluency", "mask_exists"])
            r = r[r.mask_exists.astype(str).str.lower().eq("true") & r.n_objects.notna()]
            parts.append(pd.DataFrame({"well": r.well, "field": r.field, "timepoint": r.timepoint, "n_cells": r.n_objects,
                                       "confluency": r.confluency, "count_origin": "frame_reliability"}))
        except Exception as e:  # file being rewritten by 10_segmentation_qc
            log.warning(f"{ds}: could not read {rp} ({e}); using seg log only")
    sp = common.out_path(cfg, "02_segmentation", f"seg_log_{ds}.csv", mkdir=False)
    if os.path.exists(sp):
        s = pd.read_csv(sp, usecols=["well", "field", "timepoint", "n_cells", "confluency", "status"])
        s = s[s.status.astype(str) == "ok"].drop(columns="status").assign(count_origin="seg_log")
        parts.append(s)
    if not parts:
        return None
    return pd.concat(parts, ignore_index=True).drop_duplicates(["well", "field", "timepoint"], keep="first")


def growth_dataset(cfg, ds, wells, fields, include_incomplete, log):
    """Counts per field-frame and per-field exponential fits for the selected wells of one dataset."""
    a, m, q = ac.acfg(cfg), mcfg(cfg), cfg["qc"]
    ft = common.load_frame_times(cfg, ds)[["well", "field", "timepoint", "time_min", "frame_usable"]]
    seg = _object_counts(cfg, ds, log)
    if seg is None:
        log.warning(f"{ds}: no frame_reliability / seg log -> no growth analysis")
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    rel = ac._reliability(cfg, ds)
    smp = common.load_samples(cfg)
    role = dict(zip(smp[smp.dataset == ds].well, smp[smp.dataset == ds].sample_role))
    sname = dict(zip(smp[smp.dataset == ds].well, smp[smp.dataset == ds]["sample"]))
    counts, fits, slide = [], [], []
    wh, step, minfrac = float(m["sliding_window_h"]), int(m["sliding_step_frames"]), float(m["sliding_min_frac_frames"])
    for well in wells:
        fl = []
        for field in sorted(ft[ft.well == well].field.unique()):
            if fields and int(field) not in fields:
                continue
            base = ft[(ft.well == well) & (ft.field == field)].sort_values("timepoint")
            base = base[base.frame_usable]
            s = seg[(seg.well == well) & (seg.field == field)]
            if not len(s):
                continue
            complete_seg = s.timepoint.isin(base.timepoint).sum() >= len(base)
            if not complete_seg and not include_incomplete:
                log.info(f"{ds} {well} f{field}: segmentation incomplete ({len(s)}/{len(base)} frames) -> no growth fit")
                continue
            d = base.merge(s[["timepoint", "n_cells", "confluency"]], on="timepoint", how="inner")
            d = d.rename(columns={"n_cells": "n_all_objects"})
            if rel is not None:
                r = rel[(rel.well == well) & (rel.field == field)][["timepoint", "in_reliable_window"]]
                d = d.merge(r, on="timepoint", how="left")
            else:
                d["in_reliable_window"] = np.nan
            wsrc = "10_qc" if d["in_reliable_window"].notna().any() else "confluency_flag_fallback"
            d["in_window"] = np.where(d["in_reliable_window"].isna(), d["confluency"] < float(q["confluency_flag"]),
                                      d["in_reliable_window"].fillna(False).astype(bool))
            fq = _frame_qc_field(cfg, ds, well, int(field))
            d = d.merge(fq, on="timepoint", how="left") if fq is not None else d.assign(n_non_edge=np.nan)
            fl.append((field, d, complete_seg, wsrc))
        # one count definition per well (non-edge only if the 04 frame QC covers every frame of every field)
        use_ne = m["growth_count"] == "non_edge" and len(fl) > 0 and all(x[1]["n_non_edge"].notna().all() for x in fl)
        for field, d, complete_seg, wsrc in fl:
            d["count"] = d["n_non_edge"] if use_ne else d["n_all_objects"].astype(float)
            d["count_source"] = "non_edge" if use_ne else "all_objects"
            d["time_h"] = d["time_min"] / 60.0
            over = np.nonzero(d["confluency"].to_numpy() >= float(a["growth_max_confluency"]))[0]
            pre = np.arange(len(d)) < (over[0] if len(over) else len(d))
            fit = pre & (d["count"].to_numpy() > 0)
            if m["growth_require_reliable_window"]:
                fit &= d["in_window"].to_numpy().astype(bool)
            d["fit_frame"] = fit
            d.insert(0, "dataset", ds)
            d["sample"], d["sample_role"] = sname.get(well), role.get(well)
            counts.append(d[["dataset", "well", "field", "sample", "sample_role", "timepoint", "time_h", "count", "count_source",
                             "n_all_objects", "n_non_edge", "confluency", "in_window", "fit_frame"]])
            fr = d[fit]
            rec = dict(dataset=ds, well=well, field=int(field), sample=sname.get(well), sample_role=role.get(well),
                       count_source=d["count_source"].iloc[0], window_source=wsrc, seg_complete=bool(complete_seg),
                       n_fit_frames=int(len(fr)), fit_t_start_h=fr.time_h.min() if len(fr) else np.nan,
                       fit_t_end_h=fr.time_h.max() if len(fr) else np.nan,
                       count_fit_start=float(fr["count"].iloc[0]) if len(fr) else np.nan,
                       count_fit_end=float(fr["count"].iloc[-1]) if len(fr) else np.nan,
                       median_count_fit=float(fr["count"].median()) if len(fr) else np.nan,
                       count_median_all=float(d["count"].median()), count_max_all=float(d["count"].max()),
                       fit_timepoints=",".join(str(int(t)) for t in fr.timepoint))
            reason = ""
            if role.get(well) == "empty_well":
                reason = "empty_well_false_object_floor"
            elif len(fr) < int(a["growth_min_frames"]):
                reason = f"lt_{int(a['growth_min_frames'])}_subconfluent_reliable_frames"
            elif rec["median_count_fit"] < float(m["growth_min_objects"]):
                reason = "too_few_objects"
            r_, r2 = _log2_fit(fr.time_h, fr["count"]) if not reason else (np.nan, np.nan)
            r_all, _ = _log2_fit(fr.time_h, fr["n_all_objects"]) if not reason else (np.nan, np.nan)
            cw = [float(x) for x in m["growth_common_window_h"]]
            frc = fr[(fr.time_h >= cw[0]) & (fr.time_h <= cw[1])]
            r_c = (_log2_fit(frc.time_h, frc["count"])[0] if not reason and len(frc) >= int(a["growth_min_frames"])
                   else np.nan)
            rec.update(n_common_window_frames=int(len(frc)), growth_rate_common_window_log2_per_h=r_c)
            rec.update(fitted=not reason, not_fitted_reason=reason, growth_rate_log2_per_h=r_, r2=r2,
                       growth_rate_ln_per_h=r_ * LN2 if np.isfinite(r_) else np.nan,
                       doubling_time_h=1.0 / r_ if np.isfinite(r_) and r_ > 0 else np.nan,
                       growth_rate_all_objects_log2_per_h=r_all)
            fits.append(rec)
            # sliding windows (all usable frames; flagged by window / confluency)
            if role.get(well) == "empty_well":
                continue
            dt = float(np.median(np.diff(d.time_h))) if len(d) > 1 else 0.25
            nom = max(int(round(wh / dt)), 2)
            t, c = d.time_h.to_numpy(), d["count"].to_numpy(float)
            tpv = d.timepoint.to_numpy(int)
            inw, conf = d["in_window"].to_numpy().astype(bool), d["confluency"].to_numpy(float)
            # windows on a fixed timepoint grid (0, step, 2*step, ...) -> the same window_start_tp in every field even when
            # a field has unusable (gap) frames; a window = nom consecutive timepoints (gaps count against minfrac)
            for tp0 in range(0, int(tpv.max()) + 1 if len(tpv) else 0, step):
                sel_ = (tpv >= tp0) & (tpv < tp0 + nom) & (c > 0)
                if sel_.sum() < minfrac * nom:
                    continue
                rr, _ = _log2_fit(t[sel_], c[sel_])
                t0 = float(t[tpv == tp0][0]) if (tpv == tp0).any() else float(t[sel_].min())
                slide.append(dict(dataset=ds, well=well, field=int(field), sample=sname.get(well), sample_role=role.get(well),
                                  window_start_tp=int(tp0), window_start_h=t0, window_center_h=t0 + wh / 2, n_frames=int(sel_.sum()),
                                  growth_rate_log2_per_h=rr, all_in_reliable_window=bool(inw[sel_].all()),
                                  max_confluency=float(conf[sel_].max()), count_source=d["count_source"].iloc[0]))
    return (pd.concat(counts, ignore_index=True) if counts else pd.DataFrame(), pd.DataFrame(fits), pd.DataFrame(slide))


def growth_well_summary(cfg, fits, n_boot):
    rows = []
    for (ds, well), g in fits.groupby(["dataset", "well"], sort=False):
        ok = g[g.fitted]
        r = dict(dataset=ds, well=well, sample=g["sample"].iloc[0], sample_role=g.sample_role.iloc[0],
                 n_fields_total=int(len(g)), n_fields_fitted=int(len(ok)), **NCOLS,
                 count_source=",".join(sorted(g.count_source.unique())),
                 count_median_per_field=float(g.count_median_all.median()), count_max_per_field=float(g.count_max_all.max()))
        if g.sample_role.iloc[0] == "empty_well":
            r["note"] = "empty well: objects are debris / false objects -> false-object floor per field (no growth fit)"
        if len(ok):
            v = ok.growth_rate_log2_per_h.to_numpy(float)
            bt = FieldBoot(cfg, f"growth_{ds}_{well}", n_boot)
            lo, hi = bt.pooled([np.array([[x]]) for x in v], lambda P: np.array([np.median(P[:, 0])]), 1)
            med = float(np.median(v))
            r.update(growth_rate_log2_per_h=med, growth_rate_min=float(v.min()), growth_rate_max=float(v.max()),
                     growth_rate_ci_lo=lo[0], growth_rate_ci_hi=hi[0], growth_rate_ln_per_h=med * LN2,
                     doubling_time_h=1.0 / med if med > 0 else np.nan,
                     doubling_time_min_h=1.0 / v.max() if v.max() > 0 else np.nan,
                     doubling_time_max_h=1.0 / v.min() if v.min() > 0 else np.nan,
                     median_r2=float(ok.r2.median()), median_fit_frames=float(ok.n_fit_frames.median()),
                     median_fit_t_end_h=float(ok.fit_t_end_h.median()),
                     growth_rate_all_objects_log2_per_h=float(ok.growth_rate_all_objects_log2_per_h.median()),
                     growth_rate_common_window_log2_per_h=float(ok.growth_rate_common_window_log2_per_h.median()),
                     n_fields_common_window=int(ok.growth_rate_common_window_log2_per_h.notna().sum()))
        rows.append(r)
    out = pd.DataFrame(rows)
    if "growth_rate_log2_per_h" not in out:
        out["growth_rate_log2_per_h"] = np.nan
    vec = out[out.sample_role == "no_fp_control"].groupby("dataset").growth_rate_log2_per_h.first()
    out["vector_growth_rate_log2_per_h"] = out.dataset.map(vec)
    out["growth_rate_rel_vector"] = out.growth_rate_log2_per_h / out.vector_growth_rate_log2_per_h
    if "growth_rate_common_window_log2_per_h" not in out:
        out["growth_rate_common_window_log2_per_h"] = np.nan
    vc = out[out.sample_role == "no_fp_control"].groupby("dataset").growth_rate_common_window_log2_per_h.first()
    out["growth_rate_common_window_rel_vector"] = out.growth_rate_common_window_log2_per_h / out.dataset.map(vc)
    out["ci_note"] = CI_NOTE
    return out


def sliding_well_summary(slide):
    if not len(slide):
        return pd.DataFrame()
    s = slide.copy()
    rows = []
    for (ds, well, tb), g in s.groupby(["dataset", "well", "window_start_tp"]):  # same start frame across fields
        rel = g[g.all_in_reliable_window]
        rows.append(dict(dataset=ds, well=well, sample=g["sample"].iloc[0], sample_role=g.sample_role.iloc[0],
                         window_start_tp=int(tb), window_start_h=float(g.window_start_h.median()), window_center_h=float(g.window_center_h.median()),
                         n_fields=int(len(g)), growth_rate_log2_per_h=float(g.growth_rate_log2_per_h.median()),
                         growth_rate_min=float(g.growth_rate_log2_per_h.min()), growth_rate_max=float(g.growth_rate_log2_per_h.max()),
                         n_fields_reliable=int(len(rel)),
                         growth_rate_reliable_only=float(rel.growth_rate_log2_per_h.median()) if len(rel) else np.nan,
                         max_confluency=float(g.max_confluency.max()), **NCOLS))
    return pd.DataFrame(rows)


# ============================================================================ per-well cell-level analyses
def read_well_cells(cfg, ds, well, ffiles, thr_ex, mo):
    m = mcfg(cfg)
    cols = list(m["metrics"]) + ["frame_unseg_fluor_frac"]
    keep = ["dataset", "well", "field", "timepoint", "time_h", "time_bin", "time_bin_h", "label", "track_id", "sample", "sample_role",
            "analysis_grade", "in_window", "segmentation_qc", "saturated", "mean_bc", "log10_mean_bc"] + cols
    parts = []
    for f, p in ffiles:
        d = ac.read_field(cfg, ds, well, f, columns=cols, path=p)
        d = d[[c for c in keep if c in d]]
        for c in cols + ["mean_bc", "log10_mean_bc"]:
            if c in d:
                d[c] = d[c].astype("float32")
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    for c in ("track_id", "frame_unseg_fluor_frac"):   # missing 03 tracks / older 04 schema -> column of NaN (no crash)
        if c not in d:
            d[c] = np.nan
    d["seg_ok_unsat"] = d["segmentation_qc"].astype(str).eq("ok") & ~d["saturated"].fillna(False).astype(bool)
    d = d.drop(columns=["segmentation_qc", "saturated"])
    if len(thr_ex) and ds in set(thr_ex.dataset):
        d = ac.add_expressing(cfg, d, thr_ex)
    else:
        d["is_expressing"] = False
        d["expr_threshold"] = np.nan
    if len(mo) and ds in set(mo.dataset):
        d = add_morph_flags(cfg, d, mo)
    d["elongated"] = (d["aspect_ratio"] >= float(ac.acfg(cfg)["elongated_aspect_ratio"])).astype("float32")
    return d


def time_course(cfg, d, bt, fields_complete):
    a, m = ac.acfg(cfg), mcfg(cfg)
    met = list(m["metrics"])
    if not len(d):  # well-fields with 0 segmented cells
        return pd.DataFrame()
    role = d.sample_role.iloc[0]
    subsets = {"analysis_grade": d.analysis_grade}
    if role in ("polyX", "fp_only_control"):
        subsets["expressing"] = d.analysis_grade & d.is_expressing
    if m["sensitivity_subsets"]:
        subsets["unseg_ok"] = d.analysis_grade & (d.frame_unseg_fluor_frac <= float(a["max_unseg_fluor_frac_sensitivity"]))
        subsets["incl_outside_window"] = d.seg_ok_unsat
    X_all = d[met + ["elongated"]].to_numpy(float)
    finite = np.isfinite(X_all).all(axis=1)
    rows = []
    stat = lambda P: np.concatenate([np.median(P[:, :-1], axis=0), [P[:, -1].mean()]])  # noqa: E731
    for sname, mask in subsets.items():
        mk = mask.to_numpy().astype(bool) & finite
        g0 = d.loc[mk, ["field", "timepoint", "time_bin", "time_bin_h", "track_id"]]
        X0 = X_all[mk]
        for tb, idx in g0.groupby("time_bin").indices.items():
            g, X = g0.iloc[idx], X0[idx]
            fv = g.field.to_numpy()
            flds = np.unique(fv)
            lo, hi = bt.median_mean_ci(X[:, :-1], X[:, -1:], fv)
            est = stat(X)
            r = dict(dataset=d.dataset.iloc[0], well=d.well.iloc[0], sample=d["sample"].iloc[0], sample_role=role, subset=sname,
                     time_bin=int(tb), time_bin_h=float(g.time_bin_h.iloc[0]), n_cell_frames=int(len(g)),
                     n_tracks=int(g.track_id.nunique()), n_fields=int(len(flds)), **NCOLS,
                     n_field_frames=int(g[["field", "timepoint"]].drop_duplicates().shape[0]))
            r["cells_per_field_frame"] = r["n_cell_frames"] / max(r["n_field_frames"], 1)
            r["low_n"] = r["n_cell_frames"] < int(m["time_course_min_cells"])
            for j, c in enumerate(met):
                q25, q75 = np.quantile(X[:, j], [0.25, 0.75])
                r.update({f"{c}_median": est[j], f"{c}_q25": q25, f"{c}_q75": q75, f"{c}_ci_lo": lo[j], f"{c}_ci_hi": hi[j]})
            r.update(frac_elongated=est[-1], frac_elongated_ci_lo=lo[-1], frac_elongated_ci_hi=hi[-1],
                     fields_complete=fields_complete)
            rows.append(r)
    return pd.DataFrame(rows)


def track_tables(cfg, d, mo_ok):
    """Per-track morphology slopes and morphological onsets (analysis-grade in-window frames of each track)."""
    a, m = ac.acfg(cfg), mcfg(cfg)
    e = d[d.analysis_grade & d.track_id.notna()].sort_values(["track_id", "time_h"])
    tid = e.track_id.to_numpy()
    if not len(tid):
        return pd.DataFrame(), pd.DataFrame()
    starts = np.r_[0, np.nonzero(tid[1:] != tid[:-1])[0] + 1]
    ends = np.r_[starts[1:], len(tid)]
    kmin = int(a["min_track_frames"])
    t_all = e.time_h.to_numpy(float)
    A = e.area_um2.to_numpy(float)
    C, E, R = e.circularity.to_numpy(float), e.eccentricity.to_numpy(float), e.aspect_ratio.to_numpy(float)
    S = e.solidity.to_numpy(float)
    L = e.log10_mean_bc.to_numpy(float)
    X = e.is_expressing.to_numpy(bool)
    fld = e.field.to_numpy()
    crit = ["morph_any"] + list(m["onset_metrics"])
    F = {c: e[f"flag_{c}"].to_numpy(bool) for c in crit} if mo_ok else {}
    PT = e["morph_thr_pooled"].to_numpy(bool) if mo_ok and "morph_thr_pooled" in e else np.zeros(len(e), bool)
    tr, on = [], []
    base = dict(dataset=d.dataset.iloc[0], well=d.well.iloc[0], sample=d["sample"].iloc[0], sample_role=d.sample_role.iloc[0])
    for s, en in zip(starts, ends):
        if en - s < kmin:
            continue
        t = t_all[s:en]
        a_ = A[s:en]
        r = dict(base, field=int(fld[s]), track_id=tid[s], n_frames=int(en - s), t_first_h=t[0], t_last_h=t[-1],
                 duration_h=t[-1] - t[0], area_first=a_[0], area_last=a_[-1], area_median=float(np.median(a_)),
                 aspect_ratio_median=float(np.median(R[s:en])), circularity_median=float(np.median(C[s:en])),
                 frac_elongated=float(np.mean(R[s:en] >= float(a["elongated_aspect_ratio"]))),
                 darea_dt_um2_per_h=ac.slope_per_h(t, a_),
                 rgr_ln_area_per_h=ac.slope_per_h(t, np.log(np.clip(a_, 1e-6, None))),
                 dcircularity_dt_per_h=ac.slope_per_h(t, C[s:en]), deccentricity_dt_per_h=ac.slope_per_h(t, E[s:en]),
                 daspect_ratio_dt_per_h=ac.slope_per_h(t, R[s:en]), dsolidity_dt_per_h=ac.slope_per_h(t, S[s:en]),
                 median_log10_mean_bc=float(np.nanmedian(L[s:en])), frac_expressing=float(np.mean(X[s:en])))
        tr.append(r)
        for c in crit if mo_ok else []:
            o = ac.onset_record(t, F[c][s:en], cfg)
            io = np.nonzero(t == o["onset_time"])[0] if np.isfinite(o["onset_time"]) else []
            on.append(dict(base, field=int(fld[s]), track_id=tid[s], criterion=c, n_frames=int(en - s),
                           t_first_h=t[0], t_last_h=t[-1], onset_time_h=o["onset_time"], status=o["status"],
                           entry_time_h=o["entry_time"], exit_time_h=o["exit_time"], frac_frames_flagged=float(np.mean(F[c][s:en])),
                           frac_expressing=r["frac_expressing"],
                           # threshold provenance: dataset-pooled Vector quantile (no Vector cells in that time bin)
                           frac_frames_pooled_threshold=float(np.mean(PT[s:en])),
                           onset_threshold_pooled=bool(PT[s + io[0]]) if len(io) else None))
    return pd.DataFrame(tr), pd.DataFrame(on)


def track_summary(cfg, tm, bt):
    cols = ["darea_dt_um2_per_h", "rgr_ln_area_per_h", "dcircularity_dt_per_h", "deccentricity_dt_per_h",
            "daspect_ratio_dt_per_h", "dsolidity_dt_per_h", "n_candidate_events_per_h"]
    if not len(tm):
        return pd.DataFrame()
    role = tm.sample_role.iloc[0]
    subsets = {"all_tracks": np.ones(len(tm), bool)}
    if role in ("polyX", "fp_only_control"):
        subsets["expressing_tracks"] = (tm.frac_expressing >= float(mcfg(cfg).get("expressing_track_min_frac", 0.5))).to_numpy()
    subsets["pre_existing_tracks"] = ~tm.born_in_movie.fillna(False).to_numpy(bool)
    rows = []
    for sname, mk in subsets.items():
        g = tm[mk]
        X = g[cols].to_numpy(float)
        ok = np.isfinite(X).all(axis=1)
        g, X = g[ok], X[ok]
        r = dict(dataset=tm.dataset.iloc[0], well=tm.well.iloc[0], sample=tm["sample"].iloc[0], sample_role=role, subset=sname,
                 n_tracks=int(len(g)), n_cell_frames=int(g.n_frames.sum()), n_fields=int(g.field.nunique()), **NCOLS,
                 median_track_duration_h=float(g.duration_h.median()) if len(g) else np.nan)
        if len(g):
            fv = g.field.to_numpy()
            lo, hi = bt.median_mean_ci(X, None, fv)
            for j, c in enumerate(cols):
                q25, q50, q75 = np.quantile(X[:, j], [0.25, 0.5, 0.75])
                r.update({f"{c}_median": q50, f"{c}_q25": q25, f"{c}_q75": q75, f"{c}_ci_lo": lo[j], f"{c}_ci_hi": hi[j]})
        rows.append(r)
    return pd.DataFrame(rows)


# ============================================================================ candidate budding / division events
def division_field(cfg, ds, well, field, times, fit_tps):
    """Per mother-track candidate events of one field + field sums for the rates."""
    tc, m, a = cfg["tracking"], mcfg(cfg), ac.acfg(cfg)
    P = track_paths(cfg, ds, well, field)
    if not all(os.path.exists(p) for p in P.values()):
        return None, None
    ev = pd.read_parquet(P["events"], columns=["track_id", "parent_track_id", "timepoint", "event_type", "parent_confidence",
                                               "in_reliable_window"])
    ts = pd.read_parquet(P["track_summary"], columns=["track_id", "n_obs", "start_type"])
    tr = pd.read_parquet(P["tracks"], columns=["timepoint", "track_id", "in_reliable_window"])
    nobs = dict(zip(ts.track_id, ts.n_obs))
    tmap = times.set_index("timepoint")["time_h"]
    dt_h = float(np.median(np.diff(np.sort(times.time_h.to_numpy())))) if len(times) > 1 else 0.25
    req_w = bool(m["division_require_reliable_window"])
    tr["inw"] = tr.in_reliable_window.map(lambda v: str(v).lower() == "true") if req_w else True
    ev["inw"] = ev.in_reliable_window.map(lambda v: str(v).lower() == "true") if req_w else True
    cand = ev[ev.event_type.isin(list(m["division_event_types"]))].copy()
    n_raw = int(len(cand))
    cand["child_n_obs"] = cand.track_id.map(nobs)
    keep = (cand.parent_track_id.notna() & (cand.parent_confidence.fillna(0) >= float(tc["division_min_parent_confidence"]))
            & (cand.child_n_obs.fillna(0) >= int(tc["division_min_child_track_len"])) & cand.inw)
    cand = cand[keep]
    cand["time_h"] = cand.timepoint.map(tmap)
    tw = tr[tr.inw]
    fit_set = set(fit_tps or [])
    # per mother track (in-window frames)
    g = tw.groupby("track_id").timepoint.agg(["min", "max", "size"])
    g["span_h"] = g["max"].map(tmap) - g["min"].map(tmap)
    ev_by = cand.groupby("parent_track_id")
    n_ev = ev_by.size()
    g["n_events"] = g.index.map(n_ev).fillna(0).astype(int)
    g["n_bud"] = g.index.map(cand[cand.event_type == "bud"].groupby("parent_track_id").size()).fillna(0).astype(int)
    g["n_split"] = g["n_events"] - g["n_bud"]
    ivals = {}
    for pid, h in ev_by:
        tt = np.sort(h.time_h.dropna().unique())
        if len(tt) >= 2:
            ivals[pid] = np.diff(tt)
    long_k = int(m["division_long_track_frames"])
    per = g[(g["size"] >= int(a["min_track_frames"])) | (g.n_events > 0)].reset_index().rename(
        columns={"size": "n_window_frames", "min": "first_tp_window", "max": "last_tp_window"})
    per["events_per_h"] = per.n_events / per.span_h.where(per.span_h > 0)
    per["is_long"] = per.n_window_frames >= long_k
    per["n_intervals"] = per.track_id.map(lambda k: len(ivals.get(k, [])))
    per["median_interval_h"] = per.track_id.map(lambda k: float(np.median(ivals[k])) if k in ivals else np.nan)
    per.insert(0, "field", int(field))
    per.insert(0, "well", well)
    per.insert(0, "dataset", ds)
    # the child of an in-window event must itself be a real object (child len filter above); the mother need not be long
    iv = np.concatenate(list(ivals.values())) if ivals else np.array([])
    sums = dict(field=int(field), n_events_raw=n_raw, n_events=int(len(cand)), n_bud=int((cand.event_type == "bud").sum()),
                n_split=int((cand.event_type == "split").sum()), cell_frames_window=int(len(tw)),
                cell_hours_window=float(len(tw) * dt_h),
                n_events_fit=int(cand.timepoint.isin(fit_set).sum()) if fit_set else np.nan,
                cell_hours_fit=float(tw.timepoint.isin(fit_set).sum() * dt_h) if fit_set else np.nan,
                n_long=int((g["size"] >= long_k).sum()), n_long_with_event=int(((g["size"] >= long_k) & (g.n_events > 0)).sum()),
                n_mothers_ge2=int(len(ivals)), intervals=iv, dt_h=dt_h)
    ts_start = dict(zip(ts.track_id, ts.start_type))
    return per.assign(start_type=per.track_id.map(ts_start)), sums


def division_summary(cfg, ds, well, sample, role, sums, growth_fields, bt):
    m = mcfg(cfg)
    if not sums:
        return pd.DataFrame()
    S = pd.DataFrame([{k: v for k, v in s.items() if k != "intervals"} for s in sums])
    iv_parts = [np.asarray(s["intervals"], float)[:, None] for s in sums]
    iv = np.concatenate([p[:, 0] for p in iv_parts]) if iv_parts else np.array([])
    r = dict(dataset=ds, well=well, sample=sample, sample_role=role, n_fields=int(len(S)), **NCOLS,
             n_events_raw=int(S.n_events_raw.sum()), n_events=int(S.n_events.sum()), n_bud=int(S.n_bud.sum()),
             n_split=int(S.n_split.sum()), cell_frames_window=int(S.cell_frames_window.sum()),
             cell_hours_window=float(S.cell_hours_window.sum()))
    r["events_per_cell_hour"] = r["n_events"] / r["cell_hours_window"] if r["cell_hours_window"] > 0 else np.nan
    r["events_per_cell_hour_ci_lo"], r["events_per_cell_hour_ci_hi"] = bt.ratio(S.n_events, S.cell_hours_window)
    fitok = S.cell_hours_fit.fillna(0) > 0
    r["n_events_fit_window"] = float(S.n_events_fit[fitok].sum())
    r["cell_hours_fit_window"] = float(S.cell_hours_fit[fitok].sum())
    r["events_per_cell_hour_fit_window"] = (r["n_events_fit_window"] / r["cell_hours_fit_window"]
                                            if r["cell_hours_fit_window"] > 0 else np.nan)
    if fitok.sum():
        lo, hi = bt.ratio(S.n_events_fit[fitok], S.cell_hours_fit[fitok])
        r["events_per_cell_hour_fit_ci_lo"], r["events_per_cell_hour_fit_ci_hi"] = lo, hi
    r["n_long_tracks"] = int(S.n_long.sum())
    r["n_long_tracks_with_event"] = int(S.n_long_with_event.sum())
    r["frac_long_tracks_with_event"] = r["n_long_tracks_with_event"] / r["n_long_tracks"] if r["n_long_tracks"] else np.nan
    r["frac_long_ci_lo"], r["frac_long_ci_hi"] = bt.ratio(S.n_long_with_event, S.n_long)
    r["n_mothers_ge2_events"] = int(S.n_mothers_ge2.sum())
    r["n_intervals"] = int(len(iv))
    if len(iv):
        q25, q50, q75 = np.quantile(iv, [0.25, 0.5, 0.75])
        lo, hi = bt.pooled([p for p in iv_parts if len(p)] if sum(len(p) > 0 for p in iv_parts) >= 2 else [],
                           lambda P: np.array([np.median(P[:, 0])]), 1)
        r.update(inter_event_interval_median_h=q50, inter_event_interval_q25_h=q25, inter_event_interval_q75_h=q75,
                 inter_event_interval_ci_lo=lo[0], inter_event_interval_ci_hi=hi[0],
                 frac_intervals_short=float(np.mean(iv < float(m["division_short_interval_h"]))))
    # consistency check vs population growth of the SAME fields (fitted sub-confluent window)
    gf = growth_fields[(growth_fields.dataset == ds) & (growth_fields.well == well) & growth_fields.fitted
                       & growth_fields.field.isin(S.field)] if len(growth_fields) else pd.DataFrame()
    if len(gf):
        k = float(np.median(gf.growth_rate_ln_per_h))
        r.update(growth_rate_ln_per_h_same_fields=k, n_growth_fields=int(len(gf)),
                 event_rate_over_growth_rate=r["events_per_cell_hour_fit_window"] / k if k > 0 else np.nan)
    r["note"] = ("candidate bud/split events (parent assignment is a candidate; includes segmentation flicker after the "
                 "parent_confidence / child-length filters); expected events per cell-hour = ln-growth rate if every new "
                 "cell appears as one detected event")
    r["ci_note"] = CI_NOTE
    return pd.DataFrame([r])


def matched_end_h(cfg, mo):
    """Per dataset: end (h) of the period with own (time-bin) Vector thresholds = first time bin from 0 without
    source == 'bin'. Up to this time PolyX onsets are judged against a time-matched Vector control."""
    out = {}
    if not len(mo) or "source" not in mo:
        return out
    tb = float(ac.acfg(cfg)["time_bin_h"])
    for ds, g in mo[mo.time_bin >= 0].groupby("dataset"):
        okb, b = set(g[g.source == "bin"].time_bin.astype(int)), 0
        while b in okb:
            b += 1
        out[ds] = b * tb
    return out


def onset_summary(on, t_match=None):
    rows = []
    if not len(on):
        return pd.DataFrame()
    for (ds, well, crit), g in on.groupby(["dataset", "well", "criterion"]):
        st = g.status.value_counts()
        e = g[g.status != "left_censored"]
        r = dict(dataset=ds, well=well, sample=g["sample"].iloc[0], sample_role=g.sample_role.iloc[0], criterion=crit,
                 n_tracks=int(len(g)), n_fields=int(g.field.nunique()), **NCOLS,
                 n_event=int(st.get("event", 0)), n_left_censored=int(st.get("left_censored", 0)),
                 n_right_censored=int(st.get("right_censored", 0)))
        if len(e):
            km = ac.km_delayed_entry(e.entry_time_h, e.exit_time_h, (e.status == "event").astype(int))
            r.update(km_cum_incidence_end=float(km.cum_incidence.iloc[-1]) if len(km) else 0.0,
                     km_median_onset_h=ac.km_median(km) if len(km) else np.nan,
                     last_event_time_h=float(km.time.iloc[-1]) if len(km) else np.nan)
            # KM at the end of the Vector-matched period (same follow-up time for every well of the dataset; S(t) uses
            # only data up to t) -> comparable across wells, unlike km_cum_incidence_end (well-specific follow-up)
            te = (t_match or {}).get(ds)
            if te is not None and te > 0:
                kg = ac.km_delayed_entry(e.entry_time_h, e.exit_time_h, (e.status == "event").astype(int), grid=[te])
                r.update(matched_end_h=te, km_cum_incidence_at_matched_end=float(kg.cum_incidence.iloc[0]))
        r["frac_tracks_ever_positive"] = (r["n_event"] + r["n_left_censored"]) / r["n_tracks"]
        if "onset_threshold_pooled" in g and r["n_event"]:   # onsets judged against the dataset-pooled Vector quantile
            r["frac_events_pooled_threshold"] = float(g.loc[g.status == "event", "onset_threshold_pooled"].astype(float).mean())
        rows.append(r)
    return pd.DataFrame(rows)


# ============================================================================ per-well driver
PW_PARTS = ["timecourse", "trackmorph", "tracksumm", "onsets", "divtrack", "division"]


def pw_path(cfg, ds, well, part, ext="parquet"):
    return outp(cfg, "per_well", f"{ds}_{well}_{part}.{ext}")


def process_well(cfg, ds, well, ffiles, fields_complete, thr_ex, mo, growth_fields, n_boot, overwrite, log):
    smp = common.load_samples(cfg)
    srow = smp[(smp.dataset == ds) & (smp.well == well)].iloc[0]
    fit_tps = {}
    if len(growth_fields):
        # only FITTED fields: the event rate in the growth-fit frames is compared with k of the same (fitted) fields
        gg = growth_fields[(growth_fields.dataset == ds) & (growth_fields.well == well) & growth_fields.fitted.astype(bool)]
        fit_tps = {int(r.field): [int(x) for x in str(r.fit_timepoints).split(",") if x not in ("", "nan")]
                   for r in gg.itertuples()}
    sig_inputs = {}
    for f, p in ffiles:
        sig_inputs[f"feat_{f}"] = file_sig(p)
        for k, tp in track_paths(cfg, ds, well, f).items():
            sig_inputs[f"{k}_{f}"] = file_sig(tp)
    sig = dict(version=SCRIPT_VERSION, cfg=jhash([cfg["analysis"], cfg["morphology_analysis"], cfg["qc"],
                                                   {k: cfg["tracking"][k] for k in ("division_min_child_track_len",
                                                                                      "division_min_parent_confidence")}]),
               inputs=sig_inputs, thr=jhash([thr_ex[thr_ex.dataset == ds].to_dict("records") if len(thr_ex) else [],
                                             mo[mo.dataset == ds].to_dict("records") if len(mo) else []]),
               fit_tps=jhash(fit_tps), n_boot=n_boot, fields_complete=fields_complete,
               # code + frame-level reliability (fallback window flag in analysis_common.read_field) -> a code fix or a
               # rewritten 10_qc reliability table invalidates the cached per-well results
               code=[file_sig(os.path.abspath(__file__)), file_sig(os.path.abspath(ac.__file__))],
               reliability=file_sig(common.out_path(cfg, "10_qc", "segmentation", f"frame_reliability_{ds}.csv", mkdir=False)))
    sp = pw_path(cfg, ds, well, "signature", "json")
    if not overwrite and os.path.exists(sp) and all(os.path.exists(pw_path(cfg, ds, well, p)) for p in PW_PARTS):
        try:
            if json.load(open(sp)).get("signature") == sig:
                log.info(f"{ds} {well}: up to date (skip)")
                return
        except Exception:
            pass
    t0 = time.time()
    d = read_well_cells(cfg, ds, well, ffiles, thr_ex, mo)
    mo_ok = "flag_morph_any" in d
    bt = FieldBoot(cfg, f"{ds}_{well}", n_boot)
    tc = time_course(cfg, d, bt, fields_complete)
    tm, on = track_tables(cfg, d, mo_ok)
    ft = common.load_frame_times(cfg, ds)
    ft = ft[(ft.well == well)].groupby("timepoint").time_min.median().reset_index()
    times = pd.DataFrame({"timepoint": ft.timepoint, "time_h": ft.time_min / 60.0})
    del d
    per, sums = [], []
    for f, _p in ffiles:
        pr, s = division_field(cfg, ds, well, f, times, fit_tps.get(int(f)))
        if pr is not None:
            per.append(pr)
            sums.append(s)
    per = pd.concat(per, ignore_index=True) if per else pd.DataFrame()
    per["sample"], per["sample_role"] = srow["sample"], srow.sample_role
    if len(tm):
        ne = per.set_index("track_id")[["n_events", "span_h"]] if len(per) else pd.DataFrame(columns=["n_events", "span_h"])
        tm["n_candidate_events"] = tm.track_id.map(ne["n_events"]).fillna(0).astype(int)
        tm["n_candidate_events_per_h"] = tm.n_candidate_events / tm.duration_h.where(tm.duration_h > 0)
        tsum = []
        for f, _p in ffiles:
            tp = track_paths(cfg, ds, well, f)["track_summary"]
            if os.path.exists(tp):
                tsum.append(pd.read_parquet(tp, columns=["track_id", "start_type", "parent_track_id", "parent_confidence"]))
        if tsum:
            tsum = pd.concat(tsum, ignore_index=True).drop_duplicates("track_id").set_index("track_id")
            tm["start_type"] = tm.track_id.map(tsum.start_type)
            tm["parent_track_id"] = tm.track_id.map(tsum.parent_track_id)
            tm["born_in_movie"] = tm.start_type.isin(["bud", "split"])
        else:
            tm["start_type"], tm["parent_track_id"], tm["born_in_movie"] = None, None, False
        tm["fields_complete"] = fields_complete
    tsm = track_summary(cfg, tm, bt)
    dv = division_summary(cfg, ds, well, srow["sample"], srow.sample_role, sums, growth_fields, bt)
    for part, df in zip(PW_PARTS, [tc, tm, tsm, on, per, dv]):
        write_parquet(df if len(df) else pd.DataFrame({"dataset": pd.Series(dtype=str)}), pw_path(cfg, ds, well, part))
    write_text(json.dumps(dict(signature=sig, created=time.strftime("%Y-%m-%d %H:%M:%S"),
                               fields=[int(f) for f, _ in ffiles]), indent=1), sp)
    log.info(f"{ds} {well}: {len(ffiles)} fields, time-course rows {len(tc)}, tracks {len(tm)}, onsets {len(on)}, "
             f"mother rows {len(per)}  ({time.time() - t0:.0f}s)")


# ============================================================================ combine + report
def _concat(cfg, part):
    fs = sorted(glob.glob(outp(cfg, "per_well", f"*_{part}.parquet")))
    dfs = [pd.read_parquet(f) for f in fs]
    dfs = [x for x in dfs if len(x)]
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def _order(df, cfg):
    if not len(df):
        return df
    order = {s: i for i, s in enumerate(ac.polyx_order(cfg) + ["None"])}
    df = df.copy()
    df["_o"] = df["sample"].map(order).fillna(99)
    return df.sort_values(["dataset", "_o"] + [c for c in ("subset", "criterion", "time_bin", "window_start_h", "field")
                                                if c in df]).drop(columns="_o")


def combine(cfg, log):
    out = {}
    tc = _order(_concat(cfg, "timecourse"), cfg)
    write_csv(tc, outp(cfg, "morphology_time_course.csv"))
    tm = _concat(cfg, "trackmorph")
    write_parquet(tm, outp(cfg, "track_morphology.parquet"))
    tsm = _order(_concat(cfg, "tracksumm"), cfg)
    write_csv(tsm, outp(cfg, "track_morphology_summary.csv"))
    on = _concat(cfg, "onsets")
    write_parquet(on, outp(cfg, "morph_onsets.parquet"))
    mp = outp(cfg, "morph_thresholds.csv")
    osum = _order(onset_summary(on, matched_end_h(cfg, pd.read_csv(mp) if os.path.exists(mp) else pd.DataFrame())), cfg)
    write_csv(osum, outp(cfg, "morph_onset_summary.csv"))
    per = _concat(cfg, "divtrack")
    write_parquet(per, outp(cfg, "division_per_track.parquet"))
    dv = _order(_concat(cfg, "division"), cfg)
    write_csv(dv, outp(cfg, "division_stats.csv"))
    gc = _concat(cfg, "growth_counts")
    gf = _order(_concat(cfg, "growth_fields"), cfg)
    gs = _concat(cfg, "growth_sliding")
    write_csv(gc, outp(cfg, "growth_counts.csv"))
    write_csv(gf, outp(cfg, "growth_rates_fields.csv"))
    gw = _order(growth_well_summary(cfg, gf, None), cfg) if len(gf) else pd.DataFrame()
    write_csv(gw, outp(cfg, "growth_rates.csv"))
    sw = _order(sliding_well_summary(gs), cfg)
    write_csv(sw, outp(cfg, "growth_rate_vs_time.csv"))
    out.update(tc=tc, tm=tm, tsm=tsm, on=on, osum=osum, dv=dv, gf=gf, gw=gw, sw=sw)
    log.info(f"combined: time-course {len(tc)} rows, tracks {len(tm)}, onsets {len(on)}, growth wells {len(gw)}")
    return out


def _md(df, cols, fmt=None):
    fmt = fmt or {}
    if not len(df):
        return "_(no rows)_\n"
    cols = [c for c in cols if c in df]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df[cols].iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                cells.append("" if not np.isfinite(v) else (fmt.get(c, "{:.3g}").format(v)))
            else:
                cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def report(cfg, res, thr_info, args):
    a, m, tcfg = ac.acfg(cfg), mcfg(cfg), cfg["tracking"]
    tc, tsm, osum, dv, gw, sw = res["tc"], res["tsm"], res["osum"], res["dv"], res["gw"], res["sw"]
    L = ["# 06 morphology & growth report\n",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `scripts/06_morphology_analysis.py` v{SCRIPT_VERSION} "
         f"(run: {' '.join(sys.argv[1:]) or 'default'}). Spec §5.2; config `analysis:` + `morphology_analysis:`.\n",
         "## Statistical design\n",
         "* ONE well per sample per dataset -> **n_wells = 1, n_biological_replicates = 1** for every condition. Fields are "
         "technical sub-samples; cells / cell-frames / tracks are observations, never replicates. All comparisons between "
         "samples (incl. the Vector ratio) are **descriptive**; no cell-level p-values.",
         f"* CIs: {CI_NOTE}; n_boot = {args.n_boot or a['n_boot']}, seed = {a['bootstrap_seed']}. With 2 fields (pilot) the "
         "bootstrap has only 3 distinct resamples -> CIs are crude.",
         "* GFP and RFP absolute values are never compared; each dataset is compared with its own Vector/FP wells.\n",
         "## Definitions\n",
         "* **analysis-grade cell-frame** (analysis_common.annotate): segmentation_qc == ok (not edge / too_small / too_large / "
         "low_solidity), quant channel unsaturated, inside the latched 10_qc reliable segmentation window.",
         f"* **time bins**: {a['time_bin_h']} h. **elongated**: aspect_ratio >= {a['elongated_aspect_ratio']} (lab Poly10 manuscript).",
         f"* **expressing**: mean_bc > {a['expressing_quantile']} quantile of analysis-grade Vector cells, same dataset & time bin "
         "(bins with < analysis.min_cells_per_bin Vector cells use the dataset-pooled quantile).",
         "* **time-course subsets**: analysis_grade (primary), expressing (PolyX & FP wells), unseg_ok "
         f"(frame_unseg_fluor_frac <= {a['max_unseg_fluor_frac_sensitivity']}; sensitivity), incl_outside_window "
         "(segmentation ok & unsaturated, reliable window ignored; sensitivity - late confluent frames).",
         f"* **population growth**: objects per field-frame ({m['growth_count']} = 04 frame-QC n_cells - n_edge when it covers the "
         f"field, else all 02 objects; column count_source); fit frames = usable frames before the first frame with confluency >= "
         f"{a['growth_max_confluency']} (latched) and inside the reliable window; >= {a['growth_min_frames']} frames; OLS slope of "
         "log2(count) vs time = rate r (doublings/h); doubling time = 1/r; ln-rate k = r ln2. Per well: median and range over fields. "
         f"Sliding: {m['sliding_window_h']}-h windows every {m['sliding_step_frames']} frames (all usable frames; "
         "growth_rate_reliable_only uses windows fully inside the reliable window).",
         "* **empty (None) wells**: not fitted; their objects per field are the false-object (debris) floor. Nothing is subtracted.",
         f"* **track morphology**: tracks with >= {a['min_track_frames']} analysis-grade in-window frames; OLS slopes per hour of "
         "area_um2 (um^2/h), ln(area) (relative growth rate, 1/h), circularity, eccentricity, aspect_ratio, solidity "
         "(analysis_common.slope_per_h). pre_existing_tracks = tracks not born as bud/split during the movie.",
         f"* **candidate budding/division events**: 03_tracking events of type {m['division_event_types']} with parent_confidence >= "
         f"{tcfg['division_min_parent_confidence']}, child track >= {tcfg['division_min_child_track_len']} frames, inside the reliable "
         "window. events per cell-hour = events / (tracked object-frames in window x frame interval). Long track = "
         f">= {m['division_long_track_frames']} in-window frames. Consistency check: event rate in the growth-fit frames / "
         "population ln-growth rate k of the same fields (1 = every new object is one detected event; < 1: missed buds, cells "
         "entering the field or buds segmented with the mother; > 1: segmentation flicker / over-split events).",
         f"* **morphological onset** (for 07): first persistent frame (>= {a['persistence_k']} of {a['persistence_w']} consecutive "
         f"frames) with area_um2 or aspect_ratio > {a['morphology_quantile']} quantile of analysis-grade Vector cells of the same "
         "dataset & time bin (analysis_common.onset_record; left-censored = positive at first frame; right-censored = never). "
         "KM with delayed entry excludes left-censored tracks. The Vector well itself shows the false-positive baseline.\n"]
    for ds, inf in thr_info.items():
        L.append(f"* {ds} Vector control: wells {inf['vector_wells']}, {inf['n_vector_cells']:,} analysis-grade cell-frames, "
                 f"{inf['n_vector_fields']} fields.")
    L.append("")
    fc = tc.fields_complete.all() if len(tc) and "fields_complete" in tc else True
    if not fc:
        L.append("**WARNING: this run included incomplete (restricted/partial) feature fields (--include-incomplete): "
                 "development numbers only.**\n")
    L.append("## Population growth (growth_rates.csv)\n")
    L.append(_md(gw, ["dataset", "sample", "well", "n_fields_fitted", "count_source", "growth_rate_log2_per_h", "growth_rate_min",
                      "growth_rate_max", "doubling_time_h", "growth_rate_rel_vector", "growth_rate_common_window_log2_per_h",
                      "growth_rate_common_window_rel_vector", "median_fit_frames", "median_fit_t_end_h",
                      "count_median_per_field", "count_max_per_field"]))
    L.append(f"common_window = fit frames within {m['growth_common_window_h']} h only (same period for every well; the full "
             "sub-confluent window differs between wells because slow wells stay sub-confluent longer and growth slows "
             "with time -> use the common-window rate for between-well comparison).\n")
    L.append("Empty-well rows: count_median/max_per_field = false-object floor (debris). n_wells = 1, n_biological_replicates = 1.\n")
    if len(sw):
        L.append("### Growth slowing (growth_rate_vs_time.csv; median over fields, reliable windows only)\n")
        s = sw[sw.window_start_tp % 8 == 0]
        pv = s.pivot_table(index=["dataset", "sample"], columns="window_start_tp", values="growth_rate_reliable_only").reset_index()
        pv.columns = [c if isinstance(c, str) else f"r@t{c}" for c in pv.columns]
        L.append("Columns r@tN = window starting at frame N (15-min frames; t8 = 2 h). Empty = no field fully in the window.\n")
        L.append(_md(pv, list(pv.columns)))
    L.append("## Candidate budding / division events (division_stats.csv)\n")
    L.append(_md(dv, ["dataset", "sample", "well", "n_fields", "n_events_raw", "n_events", "events_per_cell_hour",
                      "events_per_cell_hour_fit_window", "growth_rate_ln_per_h_same_fields", "event_rate_over_growth_rate",
                      "frac_long_tracks_with_event", "n_long_tracks", "inter_event_interval_median_h", "n_intervals",
                      "frac_intervals_short"]))
    L.append("## Morphology time course (morphology_time_course.csv, subset analysis_grade; reliable-window medians)\n")
    if len(tc):
        g = tc[(tc.subset == "analysis_grade") & ~tc.low_n]
        rows = []
        for (ds, s, w), h in g.groupby(["dataset", "sample", "well"]):
            first, last = h.nsmallest(3, "time_bin"), h.nlargest(3, "time_bin")
            rows.append(dict(dataset=ds, sample=s, well=w, n_cell_frames=int(h.n_cell_frames.sum()), n_fields=int(h.n_fields.max()),
                             bins=f"{h.time_bin_h.min():g}-{h.time_bin_h.max():g} h",
                             area_early=first.area_um2_median.median(), area_late=last.area_um2_median.median(),
                             AR_early=first.aspect_ratio_median.median(), AR_late=last.aspect_ratio_median.median(),
                             circ_late=last.circularity_median.median(),
                             elong_early=first.frac_elongated.median(), elong_late=last.frac_elongated.median()))
        L.append("early = first 3 valid 1-h bins, late = last 3 valid bins inside the reliable window (medians of bin medians).\n")
        L.append(_md(_order(pd.DataFrame(rows), cfg), ["dataset", "sample", "well", "n_cell_frames", "n_fields", "bins", "area_early",
                                                      "area_late", "AR_early", "AR_late", "circ_late", "elong_early", "elong_late"]))
    L.append("## Track morphology dynamics (track_morphology_summary.csv, all_tracks)\n")
    if len(tsm):
        L.append(_md(tsm[tsm.subset == "all_tracks"], ["dataset", "sample", "well", "n_tracks", "n_fields", "darea_dt_um2_per_h_median",
                                                       "rgr_ln_area_per_h_median", "dcircularity_dt_per_h_median",
                                                       "deccentricity_dt_per_h_median", "n_candidate_events_per_h_median"]))
    L.append("## Morphological onset (morph_onset_summary.csv, criterion morph_any)\n")
    if len(osum):
        L.append(_md(osum[osum.criterion == "morph_any"], ["dataset", "sample", "well", "n_tracks", "n_event", "n_left_censored",
                                                           "n_right_censored", "km_cum_incidence_end", "km_median_onset_h",
                                                           "frac_tracks_ever_positive", "frac_events_pooled_threshold",
                                                           "matched_end_h", "km_cum_incidence_at_matched_end"]))
    L.append("## Caveats\n")
    L += ["* **Bud / mother segmentation affects area**: an attached bud is sometimes segmented with its mother (area jumps up, "
          "aspect ratio up) and sometimes as its own object (mother area drops at separation). Track d(area)/dt and aspect-ratio "
          "slopes therefore mix cell growth with bud attachment/separation calls; elongation (AR >= 1.5) includes mother+bud "
          "doublets, not only elongated cells.",
          "* **RFP masks are partly fluorescence-driven** (mScarlet bleed-through into RFP bright-field, increasing with "
          "expression/time): RFP PolyX morphology is not measured on the same kind of input as the RFP Vector control; do not "
          "compare GFP vs RFP morphology absolutely, and read RFP PolyX-vs-Vector differences with care.",
          "* analysis-grade excludes low_solidity / too_small / too_large objects: extreme shapes (e.g. strongly irregular or "
          "clumped cells) are removed before summarising solidity and circularity (truncated distributions).",
          "* In dense regions some out-of-focus / second-layer cells are unmasked even inside the reliable window: counts "
          "per field underestimate cell number near confluence (growth fits are restricted to sub-confluent frames; "
          "subset unseg_ok is the sensitivity check for per-cell morphology).",
          "* Candidate bud/split events include segmentation flicker and wrong parent assignments even after the "
          "parent_confidence / child-length filters -> 'candidate events'; short inter-event intervals (< "
          f"{m['division_short_interval_h']} h) are reported separately.",
          "* Counts include cells entering from outside the field and debris (empty-well floor); the growth rate is a "
          "population (field) rate, not a single-cell cycle time.",
          "* Morphological onset uses the Vector well of the same dataset as reference; the Vector well's own morph_* rows are the "
          "false-positive baseline of the threshold + persistence rule. This baseline is NOT small by construction: ~5 % of "
          "Vector cell-frames exceed each p95 (about 10 % for morph_any = OR of two criteria), area is strongly autocorrelated "
          "within a track and mothers enlarge with age, so long Vector tracks often become 'positive'. Read PolyX onset "
          "incidences only relative to the Vector row of the same dataset (descriptive; n_biological_replicates = 1).",
          "* Vector thresholds exist per time bin only while the Vector well is inside its reliable window (fast growth -> "
          "confluent early). Later bins of slower-growing wells are compared with the dataset-pooled Vector quantile "
          "(morph_thresholds.csv source; per onset row onset_threshold_pooled / frac_frames_pooled_threshold; per well "
          "frac_events_pooled_threshold): those onsets are not time-matched to the control. Compare wells with "
          "km_cum_incidence_at_matched_end (KM at matched_end_h, the end of the Vector-matched period, same for all wells of "
          "a dataset), not km_cum_incidence_end (follow-up length differs between wells).",
          "* Fluorescence-based morphology subsets (expressing) depend on the Vector autofluorescence threshold; puncta / "
          "aggregation-like terms are handled in 05; morphology alone says nothing about physical aggregation.\n"]
    write_text("\n".join(L), outp(cfg, "morphology_report.md"))


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+")
    ap.add_argument("--wells", nargs="+")
    ap.add_argument("--fields", nargs="+", type=int)
    ap.add_argument("--pilot", action="store_true", help="segqc.pilot_wells x segqc.pilot_fields")
    ap.add_argument("--include-incomplete", action="store_true", help="also use restricted/partial 04 feature fields (dev only)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--n-boot", type=int, default=None, help="override analysis.n_boot (quick tests)")
    ap.add_argument("--combine-only", action="store_true")
    ap.add_argument("--config")
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger(SCRIPT, cfg)
    outp(cfg, "per_well", "x.parquet")
    t0 = time.time()
    sel, fields = selection(cfg, args)
    thr_info = {}
    if not args.combine_only:
        log.info(f"start: datasets {list(sel)}, wells {sel}, fields {fields or 'all'}, include_incomplete={args.include_incomplete}")
        thr_ex, mo, thr_info = thresholds(cfg, sel, fields, args.include_incomplete, log)
        if len(thr_ex):
            # keep the rows of datasets not selected in this run (--datasets GFP must not drop the RFP thresholds that
            # the RFP per-well results were computed with)
            for df_, name in ((thr_ex, "expressing_thresholds.csv"), (mo, "morph_thresholds.csv")):
                old = pd.read_csv(outp(cfg, name)) if os.path.exists(outp(cfg, name)) else pd.DataFrame()
                old = old[~old.dataset.isin(set(df_.dataset))] if len(old) and "dataset" in old else pd.DataFrame()
                write_csv(pd.concat([old, df_], ignore_index=True) if len(old) else df_, outp(cfg, name))
            ip = outp(cfg, "per_well", "_thresholds_info.json")
            try:
                old_info = json.load(open(ip)) if os.path.exists(ip) else {}
            except Exception:
                old_info = {}
            old_info.update(thr_info)
            thr_info = old_info
            write_text(json.dumps(thr_info, indent=1), ip)
        smp = common.load_samples(cfg)
        for ds, wells in sel.items():
            gc, gf, gs = growth_dataset(cfg, ds, wells, fields, args.include_incomplete, log)
            for w in wells:
                for part, df in (("growth_counts", gc), ("growth_fields", gf), ("growth_sliding", gs)):
                    sub = df[df.well == w] if len(df) else df
                    if len(sub):
                        write_parquet(sub, pw_path(cfg, ds, w, part))
                    elif os.path.exists(pw_path(cfg, ds, w, part)):   # selected well without growth rows now -> drop stale file
                        log.info(f"{ds} {w}: no {part} rows in this run (removing stale per-well file)")
                        os.remove(pw_path(cfg, ds, w, part))
            for w in wells:
                role = smp[(smp.dataset == ds) & (smp.well == w)].sample_role.iloc[0]
                if role == "empty_well":
                    continue
                ff = feature_fields(cfg, ds, w, fields, args.include_incomplete, log)
                if not ff:
                    log.info(f"{ds} {w}: no usable feature fields (removing stale per-well outputs)")
                    for part in PW_PARTS:
                        pp = pw_path(cfg, ds, w, part)
                        if os.path.exists(pp):
                            os.remove(pp)
                    if os.path.exists(pw_path(cfg, ds, w, "signature", "json")):
                        os.remove(pw_path(cfg, ds, w, "signature", "json"))
                    continue
                complete = all(sidecar_complete(cfg, ds, w, f) for f, _ in ff)
                process_well(cfg, ds, w, ff, complete, thr_ex, mo, gf, args.n_boot, args.overwrite, log)
    else:
        p = outp(cfg, "per_well", "_thresholds_info.json")
        thr_info = json.load(open(p)) if os.path.exists(p) else {}
    res = combine(cfg, log)
    report(cfg, res, thr_info, args)
    log.info(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
