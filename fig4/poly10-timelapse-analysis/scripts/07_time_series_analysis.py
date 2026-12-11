#!/usr/bin/env python
"""07_time_series_analysis.py -- time series, event ordering, landmark outcomes and sample summaries (spec §5.3).

Inputs (never recomputed here):
  05_aggregation/calls/{DS}/{well}_f{FF}.parquet  per cell-frame calls (analysis_grade, is_expressing, call_eligible,
                                                 puncta_positive, aggregation_like, proxies, QC flags)
  05_aggregation/fp_thresholds.csv               FP-matched proxy thresholds (heterogeneity: analysis.heterogeneity_quantile)
  05_aggregation/track_onsets.parquet            (cross-check of onset eligibility), km_onset_summary.csv, expression_dependence.csv
  04_single_cell_features/{DS}/{well}_f{FF}.parquet  circularity, aspect_ratio (joined on timepoint, label)
  06_morphology/morph_onsets.parquet, growth_rates.csv, growth_counts.csv, division_stats.csv, track_morphology.parquet
  03_tracking/{DS}/{well}_f{FF}_events.parquet / _track_summary.parquet   candidate bud/split events (06 filter)

Outputs (07_summary/):
  track_summary.csv          one row per track (>= analysis.min_track_frames analysis-grade frames): per-metric initial / max /
                             min / slope_per_h / AUC (unit*h) / change_from_first / change_per_hour / time_to_max, onsets, QC fractions
  event_ordering_tracks.parquet  per onset-eligible track: onset time + status of expression / heterogeneity / puncta /
                             aggregation_like / morphology (absolute time, h; t_first_h / t_last_h given)
  event_ordering.csv         per well x event pair (+ chain rows): n per censoring combination, lag stats, fraction consistent
  lag_xcorr.csv              per well x signal pair x lag: mean within-track Pearson r of first differences (+ CI), peak rows
  landmark_outcomes.csv      per well x landmark L x status endpoint x group: outcomes over the next H h
  heterogeneity.csv          per well x time bin: cell-to-cell spread of expression / aggregation index among expressing cells
  sample_time_summary.csv    dataset x sample x time bin x subset: n, medians / IQR / CI, fractions, cells per field
  sample_summary.csv         dataset x sample: n, growth, KM onset, x50, aggregation & morphological burden, window length
  gfp_rfp_concordance.csv    Spearman across PolyX shared by GFP and RFP (n = number of PolyX)
  timeseries_report.md       definitions, caveats, answers to the 10 biological questions where the data allow
  per_well/                  per-well intermediates + signatures (idempotency)

Statistics: one well per sample per dataset (n_biological_replicates = 1). Fields are technical sub-samples; CIs are
field-cluster bootstrap (technical/spatial only). Cells / tracks are observations, never replicates; no p-values between
samples. Fluorescence cannot prove physical aggregation: "puncta/foci", "aggregation-like".

Usage:
  python 07_time_series_analysis.py --pilot [--n-boot 200]
  python 07_time_series_analysis.py [--datasets GFP RFP] [--wells B1 B7] [--fields 1 5] [--overwrite]
  python 07_time_series_analysis.py --combine-only
"""
import argparse
import glob
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402

SCRIPT = "07_time_series_analysis"
SCRIPT_VERSION = "1.1"   # 1.1 = independent review fixes (onset entry, censoring intervals, time_to_max, streaming)
OUT = "07_summary"
NCOLS = dict(n_wells=1, n_biological_replicates=1)
CI_TYPE = "field-cluster bootstrap 95% CI (fields resampled within the single well; technical/spatial variability only)"


def _load_m06():
    """06 module (FieldBoot vectorised field bootstrap, sidecar check, selection, IO helpers) -- reused, not copied."""
    spec = importlib.util.spec_from_file_location("m06_morphology", os.path.join(HERE, "06_morphology_analysis.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


M06 = _load_m06()
write_csv, write_parquet, write_text, file_sig, jhash = M06.write_csv, M06.write_parquet, M06.write_text, M06.file_sig, M06.jhash
FieldBoot = M06.FieldBoot


def tcfg(cfg):
    return cfg["timeseries_analysis"]


def outp(cfg, *parts):
    return common.out_path(cfg, OUT, *parts)


def pw_path(cfg, ds, well, part, ext="parquet"):
    return outp(cfg, "per_well", f"{ds}_{well}_{part}.{ext}")


CALL_COLS = ["dataset", "well", "field", "timepoint", "label", "track_id", "parent_track_id", "time_h", "time_bin",
             "in_window", "analysis_grade", "is_expressing", "call_eligible", "mean_bc", "log10_mean_bc", "integrated_bc",
             "n_foci", "puncta_positive", "aggregation_index", "aggregation_like", "area_um2", "cv", "top5_fraction",
             "segmentation_qc", "saturated", "edge_cell", "low_snr", "bg_source", "confluent_frame", "frame_unseg_fluor_frac"]
F04_COLS = ["timepoint", "label", "circularity", "aspect_ratio"]
PW_PARTS = ["tracks", "ordering", "orderpairs", "xcorr", "landmark", "hetero", "stime", "bins", "fieldinfo"]


# ============================================================================ inputs
def well_fields(cfg, ds, well, fields, include_incomplete, log):
    out, skipped = [], []
    for _ds, _w, f, p04 in ac.feature_files(cfg, [ds], [well], fields):
        pc = os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{f:02d}.parquet")
        ok = os.path.exists(pc) and (include_incomplete or not tcfg(cfg)["require_complete_fields"]
                                     or M06.sidecar_complete(cfg, ds, well, f))
        (out if ok else skipped).append((f, p04, pc) if ok else f)
    if skipped:
        log.info(f"{ds} {well}: skipping fields {skipped} (04 sidecar incomplete or no 05 call file)")
    return out


def het_thresholds(cfg):
    p = os.path.join(cfg["output_dir"], "05_aggregation", "fp_thresholds.csv")
    t = pd.read_csv(p)
    q = float(ac.acfg(cfg)["heterogeneity_quantile"])
    t = t[np.isclose(t["quantile"], q)]
    return {px: t[t.proxy == px][["dataset", "bin", "threshold", "extrapolated"]].reset_index(drop=True)
            for px in tcfg(cfg)["heterogeneity_proxies"]}


def candidate_events(cfg, ds, well, field, tmap):
    """Candidate bud/split events with EXACTLY the 06 filter (division_field): event type in
    morphology_analysis.division_event_types, parent present, parent_confidence >= tracking.division_min_parent_confidence,
    child track n_obs >= tracking.division_min_child_track_len, inside the reliable window (if required)."""
    tc, m = cfg["tracking"], cfg["morphology_analysis"]
    P = M06.track_paths(cfg, ds, well, field)
    if not (os.path.exists(P["events"]) and os.path.exists(P["track_summary"])):
        return pd.DataFrame(columns=["parent_track_id", "time_h", "event_type"])
    ev = pd.read_parquet(P["events"], columns=["track_id", "parent_track_id", "timepoint", "event_type", "parent_confidence",
                                               "in_reliable_window"])
    ts = pd.read_parquet(P["track_summary"], columns=["track_id", "n_obs"])
    nobs = dict(zip(ts.track_id, ts.n_obs))
    inw = ev.in_reliable_window.map(lambda v: str(v).lower() == "true") if bool(m["division_require_reliable_window"]) else True
    keep = (ev.event_type.isin(list(m["division_event_types"])) & ev.parent_track_id.notna()
            & (ev.parent_confidence.fillna(0) >= float(tc["division_min_parent_confidence"]))
            & (ev.track_id.map(nobs).fillna(0) >= int(tc["division_min_child_track_len"])) & inw)
    ev = ev[keep].copy()
    ev["time_h"] = ev.timepoint.map(tmap)
    return ev[["parent_track_id", "time_h", "event_type"]]


def read_well(cfg, ds, well, ff, hthr, log):
    parts, evs = [], []
    ft = common.load_frame_times(cfg, ds)
    ft = ft[ft.well == well]
    unseg_max = float(ac.acfg(cfg)["max_unseg_fluor_frac_sensitivity"])
    for f, p04, pc in ff:
        have = pq.ParquetFile(pc).schema_arrow.names
        d = pd.read_parquet(pc, columns=[c for c in CALL_COLS if c in have])
        g = pd.read_parquet(p04, columns=F04_COLS)
        d = d.merge(g, on=["timepoint", "label"], how="left")
        d["field"] = int(f)
        # memory (full data ~10^5-10^6 rows per well): constant / string columns -> booleans, dropped
        d["seg_not_ok"] = ~d["segmentation_qc"].astype(str).eq("ok")
        d["bg_fallback"] = ~d["bg_source"].astype(str).eq("local")
        d = d.drop(columns=["segmentation_qc", "bg_source", "dataset", "well", "label"], errors="ignore")
        parts.append(d)
        tmap = ft[ft.field == f].set_index("timepoint")["time_min"] / 60.0
        evs.append(candidate_events(cfg, ds, well, f, tmap))
    df = pd.concat(parts, ignore_index=True)
    df["dataset"] = ds   # needed by analysis_common.apply_matched_threshold
    for c in ("analysis_grade", "is_expressing", "call_eligible", "puncta_positive", "aggregation_like", "in_window",
              "saturated", "edge_cell", "low_snr", "confluent_frame"):
        if c in df:
            df[c] = df[c].fillna(False).astype(bool)
    df["time_bin_h"] = (df["time_bin"] + 0.5) * float(ac.acfg(cfg)["time_bin_h"])
    df["elongated"] = df["aspect_ratio"] >= float(ac.acfg(cfg)["elongated_aspect_ratio"])
    df["unseg_ok"] = ~(df["frame_unseg_fluor_frac"].astype(float) > unseg_max)   # unknown (NaN) -> not flagged
    # heterogeneity state: cv OR top5_fraction above the FP-control quantile at matched expression (expressing cells only)
    het = np.zeros(len(df), bool)
    for px, thr in hthr.items():
        if px in df and len(thr):
            df = ac.apply_matched_threshold(cfg, df, thr, px, f"het_{px}")
            het |= df[f"het_{px}"].to_numpy(bool)
    df["heterogeneity_flag"] = het & df["call_eligible"].to_numpy(bool)
    ev = pd.concat(evs, ignore_index=True) if evs else pd.DataFrame(columns=["parent_track_id", "time_h", "event_type"])
    return df, ev


# ============================================================================ per-track summary (vectorised)
def metric_stats(g, metric, t_first):
    """Per track: initial / max / min / slope_per_h / AUC / change_from_first / change_per_hour / time_to_max of `metric`
    over the frames in g (sorted by track_id, time_h). Same formulas as analysis_common.slope_per_h (OLS; >= 3 finite
    points, non-zero time span) and auc_h (trapezoid over finite points, >= 2) -- vectorised; equality checked in selftest."""
    s = g[["track_id", "time_h", metric]].copy()
    s = s[np.isfinite(s[metric].astype(float))]
    if not len(s):
        return pd.DataFrame()
    s[metric] = s[metric].astype(float)
    grp = s.groupby("track_id", sort=False)
    n = grp.size()
    first, last = grp[metric].first(), grp[metric].last()
    t0, t1 = grp.time_h.first(), grp.time_h.last()
    imax = grp[metric].idxmax()
    tmax = pd.Series(s.loc[imax.to_numpy(), "time_h"].to_numpy(), index=imax.index)
    tc = s.time_h - s.track_id.map(t0)
    y = s[metric]
    S = pd.DataFrame({"t": tc, "y": y, "tt": tc * tc, "ty": tc * y, "track_id": s.track_id}).groupby("track_id", sort=False).sum()
    den = n * S.tt - S.t ** 2
    slope = (n * S.ty - S.t * S.y) / den.where(den > 1e-12)
    slope = slope.where(n >= 3)
    same = s.track_id.eq(s.track_id.shift())
    contrib = (s.time_h.diff() * 0.5 * (y + y.shift())).where(same, 0.0)
    auc = contrib.groupby(s.track_id, sort=False).sum().where(n >= 2)
    span = (t1 - t0)
    vmax, vmin = grp[metric].max(), grp[metric].min()
    # [review fix] time_to_max undefined for a constant series (e.g. aggregation_index / n_foci = 0 in every frame, ~80 % of
    # pilot tracks): idxmax would return the first frame and fake a "maximum at track start"
    ttm = (tmax - t_first.reindex(tmax.index)).where(vmax > vmin)
    out = pd.DataFrame({f"{metric}_initial": first, f"{metric}_max": vmax, f"{metric}_min": vmin,
                        f"{metric}_slope_per_h": slope, f"{metric}_auc_h": auc, f"{metric}_change_from_first": last - first,
                        f"{metric}_change_per_hour": (last - first) / span.where(span > 0),
                        f"{metric}_time_to_max_h": ttm, f"{metric}_n_frames": n})
    return out


def grid_onsets(t, cfg):
    """Censoring-aware persistent onsets (analysis_common.onset_record) on the FRAME GRID of one track's analysis-grade
    frames (as 05: missing timepoints count as not positive), measured from the track's first analysis-grade frame.
    Fluorescence states are defined only in expressing cells (flag & is_expressing)."""
    th = t.time_h.to_numpy(float)
    pos = t.timepoint.to_numpy(int) - int(t.timepoint.iloc[0])
    tg = np.interp(np.arange(int(pos[-1]) + 1), pos, th)

    def on_grid(v):
        f = np.zeros(len(tg), bool)
        f[pos] = v
        return f
    ex = t.is_expressing.to_numpy(bool)
    res = {"expression": ac.onset_record(tg, on_grid(ex), cfg)}
    pe = ac.persistent_onset(on_grid(ex), cfg=cfg)
    # [review fix] same at-risk start as 05 (aggregation_analysis.onset_entry): the fluorescence states are observable only
    # from the persistent expression onset; a state already present there is LEFT-censored (onset <= expression onset,
    # e.g. dim puncta before detectable expression), not an observed event timed at the expression onset.
    s0 = pe if (pe >= 0 and str(cfg["aggregation_analysis"].get("onset_entry", "expression_onset")) == "expression_onset") else 0
    for name, col in (("heterogeneity", "heterogeneity_flag"), ("puncta", "puncta_positive"),
                      ("aggregation_like", "aggregation_like")):
        res[name] = ac.onset_record(tg[s0:], on_grid(t[col].to_numpy(bool) & ex)[s0:], cfg)
    return res, pe >= 0


def track_xcorr(tp, x, y, K, min_pairs):
    tp = np.asarray(tp, int)
    n = int(tp[-1] - tp[0] + 1)
    X, Y = np.full(n, np.nan), np.full(n, np.nan)
    X[tp - tp[0]], Y[tp - tp[0]] = x, y
    dx, dy = np.diff(X), np.diff(Y)
    r = np.full(2 * K + 1, np.nan)
    m = len(dx)
    for j, k in enumerate(range(-K, K + 1)):
        if abs(k) >= m:
            continue
        a, b = (dx[:m - k], dy[k:]) if k >= 0 else (dx[-k:], dy[:m + k])
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < min_pairs:
            continue
        aa, bb = a[ok] - a[ok].mean(), b[ok] - b[ok].mean()
        den = np.sqrt((aa * aa).sum() * (bb * bb).sum())
        if den > 0:
            r[j] = float((aa * bb).sum() / den)
    return r


# ============================================================================ per well
def process_well(cfg, ds, well, ff, hthr, mon, n_boot, overwrite, log):
    a, T = ac.acfg(cfg), tcfg(cfg)
    smp = common.load_samples(cfg)
    srow = smp[(smp.dataset == ds) & (smp.well == well)].iloc[0]
    sample, role = srow["sample"], srow["sample_role"]
    sigp = pw_path(cfg, ds, well, "sig", "json")
    glob_in = [os.path.join(cfg["output_dir"], x) for x in ("05_aggregation/fp_thresholds.csv", "05_aggregation/track_onsets.parquet",
                                                            "06_morphology/morph_onsets.parquet")]
    sig = dict(v=SCRIPT_VERSION, cfg=jhash([a, T, {k: cfg["tracking"][k] for k in ("division_min_child_track_len",
                                                                                       "division_min_parent_confidence")},
                                            {k: cfg["morphology_analysis"][k] for k in ("division_event_types",
                                                                                         "division_require_reliable_window")}]),
               n_boot=n_boot, fields=[f for f, _, _ in ff],
               inputs=[[file_sig(p04), file_sig(pc), file_sig(M06.track_paths(cfg, ds, well, f)["events"])] for f, p04, pc in ff],
               glob=[file_sig(p) for p in glob_in])
    if not overwrite and os.path.exists(sigp) and all(os.path.exists(pw_path(cfg, ds, well, p)) for p in PW_PARTS):
        try:
            if json.load(open(sigp)) == json.loads(json.dumps(sig)):
                log.info(f"{ds} {well}: up to date (skip)")
                return
        except Exception:
            pass
    t_start = time.time()
    df, ev = read_well(cfg, ds, well, ff, hthr, log)
    base = dict(dataset=ds, sample=sample, sample_role=role, well=well)
    res = {}
    nmin = int(a["min_track_frames"])
    K, xmin = int(a["xcorr_max_lag_frames"]), int(T["xcorr_min_pairs"])

    # ---------------- field windows
    fi = []
    for f, h in df.groupby("field"):
        w = h[h.in_window & h.analysis_grade]
        r = dict(base, field=int(f), window_start_h=float(w.time_h.min()) if len(w) else np.nan,
                 window_end_h=float(w.time_h.max()) if len(w) else np.nan, n_rows=len(h), n_analysis_grade=len(w),
                 n_tracks_analysis_grade=int(w.track_id.nunique()))   # all tracks with >= 1 grade frame (track ids are per field)
        e = h[h.call_eligible]
        r["frac_heterogeneity_flag"] = float(e.heterogeneity_flag.mean()) if len(e) else np.nan
        for px in T["heterogeneity_proxies"]:   # FP-matched threshold actually applied to this field's expressing cells
            c = f"het_{px}_threshold"
            r[f"median_{c}"] = float(e[c].median()) if (c in e and len(e)) else np.nan
            r[f"median_{px}"] = float(e[px].median()) if (px in e and len(e)) else np.nan
        fi.append(r)
    res["fieldinfo"] = pd.DataFrame(fi)
    wend = res["fieldinfo"].set_index("field")["window_end_h"].to_dict()

    # ---------------- per-track summary
    gcols = list(dict.fromkeys(["track_id", "timepoint", "time_h", "field", "parent_track_id", "is_expressing", "call_eligible",
                                "puncta_positive", "aggregation_like", "heterogeneity_flag", "log10_mean_bc", "area_um2", "aspect_ratio"]
                               + list(T["track_metrics"]) + [c for p_ in T["xcorr_pairs"] for c in p_]))
    gr = df.loc[df.track_id.notna() & df.analysis_grade, gcols].sort_values(["track_id", "timepoint"])
    ng = gr.groupby("track_id").size()
    keep_ids = ng.index[ng >= nmin]
    gr = gr[gr.track_id.isin(keep_ids)]
    tg = gr.groupby("track_id", sort=False)
    ts = pd.DataFrame({"field": tg.field.first(), "parent_track_id": tg.parent_track_id.first(),
                       "first_time_h": tg.time_h.first(), "last_time_h": tg.time_h.last(), "n_frames": tg.size()})
    ts["duration_h"] = ts.last_time_h - ts.first_time_h
    ec = gr[gr.call_eligible]
    for mtr in T["track_metrics"]:
        src = ec if mtr in T["expressing_only_metrics"] else gr
        st = metric_stats(src, mtr, ts.first_time_h)
        ts = ts.join(st, how="left")
    # QC fractions over ALL frames of the track (incl. non-analysis-grade)
    q = df.loc[df.track_id.isin(keep_ids), ["track_id", "analysis_grade", "edge_cell", "saturated", "seg_not_ok", "low_snr",
                                            "bg_fallback", "unseg_ok", "in_window"]]
    qg = q.assign(unseg_high=~q.unseg_ok, outside_window=~q.in_window).groupby("track_id")
    for c, src in (("frac_analysis_grade", "analysis_grade"), ("frac_edge", "edge_cell"), ("frac_saturated", "saturated"),
                   ("frac_seg_not_ok", "seg_not_ok"), ("frac_low_snr", "low_snr"), ("frac_bg_fallback", "bg_fallback"),
                   ("frac_unseg_high", "unseg_high"), ("frac_outside_window", "outside_window")):
        ts[c] = qg[src].mean().reindex(ts.index)
    ts["n_frames_all"] = qg.size().reindex(ts.index)
    ts["frac_expressing"] = tg.is_expressing.mean()
    ts["frac_call_eligible"] = tg.call_eligible.mean()
    ts["frac_puncta_positive"] = ec.groupby("track_id").puncta_positive.mean().reindex(ts.index)
    ts["frac_aggregation_like"] = ec.groupby("track_id").aggregation_like.mean().reindex(ts.index)
    fp = ec[ec.puncta_positive].groupby("track_id").time_h.first()
    ts["time_to_first_punctum_h"] = (fp.reindex(ts.index) - ts.first_time_h)
    ts["first_punctum_status"] = np.where(ts.time_to_first_punctum_h.isna(), "never_observed",
                                          np.where(ts.time_to_first_punctum_h <= 1e-9, "at_first_frame", "observed"))
    evc = ev.groupby("parent_track_id").size()
    ts["n_bud_events_candidate"] = ts.index.map(evc).fillna(0).astype(int)
    ts["candidate_events_per_h"] = ts.n_bud_events_candidate / ts.duration_h.where(ts.duration_h > 0)

    # ---------------- onsets (per track), cross-correlation, landmark data
    mo = mon[(mon.dataset == ds) & (mon.well == well) & (mon.criterion == T["morph_onset_criterion"])].set_index("track_id")
    orow, xrows = [], []
    pairs = [tuple(p) for p in T["xcorr_pairs"]]
    for tid, t in tg:
        o, elig = grid_onsets(t, cfg)
        r = dict(track_id=tid, field=int(t.field.iloc[0]), onset_eligible=bool(elig), t_first_h=float(t.time_h.iloc[0]),
                 t_last_h=float(t.time_h.iloc[-1]), n_frames=len(t))
        for k, v in o.items():
            r[f"{k}_status"] = v["status"]
            r[f"{k}_onset_h"] = v["onset_time"]
        if tid in mo.index:
            m = mo.loc[tid]
            r["morphology_status"], r["morphology_onset_h"] = m["status"], m["onset_time_h"]
        else:
            r["morphology_status"], r["morphology_onset_h"] = "not_available", np.nan
        orow.append(r)
        e = t[t.call_eligible]
        if len(e) >= int(a["xcorr_min_frames"]):
            for xa, yb in pairs:
                rr = track_xcorr(e.timepoint.to_numpy(), e[xa].to_numpy(float), e[yb].to_numpy(float), K, xmin)
                if np.isfinite(rr).any():
                    xrows.append((tid, int(t.field.iloc[0]), f"d_{xa}__d_{yb}", rr))
    on = pd.DataFrame(orow)
    if len(on):
        on = on.set_index("track_id")
        for k in ["expression", "heterogeneity", "puncta", "aggregation_like"]:
            ts[f"{k}_onset_status"] = on[f"{k}_status"].where(on.onset_eligible, "not_onset_eligible")
            ts[f"time_to_{k}_onset_h"] = (on[f"{k}_onset_h"] - on.t_first_h).where(on.onset_eligible)
        ts["morphology_onset_status"] = on.morphology_status
        ts["time_to_morphology_onset_h"] = on.morphology_onset_h - on.t_first_h
        ts = ts.rename(columns={"aggregation_like_onset_status": "aggregation_onset_status",
                                "time_to_aggregation_like_onset_h": "time_to_aggregation_onset_h"})
    ts = ts.reset_index()
    for k in reversed(list(base)):
        ts.insert(0, k, base[k])
    for k, v in NCOLS.items():
        ts[k] = v
    res["tracks"] = ts

    ordt = on[on.onset_eligible].reset_index() if len(on) else pd.DataFrame()
    if len(ordt):
        for k in reversed(list(base)):
            ordt.insert(0, k, base[k])
    res["ordering"] = ordt
    res["orderpairs"] = ordering_stats(cfg, ordt, base, n_boot, f"{ds}|{well}")
    res["xcorr"] = xcorr_stats(cfg, xrows, base, n_boot, f"{ds}|{well}")
    res["landmark"] = landmark_stats(cfg, gr, ordt, ev, wend, base, n_boot, f"{ds}|{well}")

    # ---------------- per time bin: heterogeneity, sample-time summary, burden counts
    res["hetero"] = heterogeneity_table(cfg, df, base, f"{ds}|{well}")
    res["stime"] = sample_time_table(cfg, df, base, role, n_boot, f"{ds}|{well}")
    res["bins"] = bin_counts(cfg, df, base)
    # well-level n context for tables whose own n columns are tracks / pairs (spec 5.0: every table states n)
    wn = dict(well_n_cell_frames=int(df.analysis_grade.sum()), well_n_tracks=int(len(ts)), well_n_fields=int(df.field.nunique()))
    for p in ("orderpairs", "xcorr", "landmark"):
        if res[p] is not None and len(res[p]):
            for k, v in wn.items():
                res[p][k] = v
    for p in PW_PARTS:
        write_parquet(res[p] if res[p] is not None else pd.DataFrame(), pw_path(cfg, ds, well, p))
    write_text(json.dumps(sig), sigp)
    import resource
    log.info(f"{ds} {well} ({sample}): {len(ts)} tracks, {len(ordt)} onset-eligible, {len(xrows)} xcorr series, "
             f"{len(df):,} rows, {time.time() - t_start:.1f} s, peak RSS so far "
             f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.0f} MB")


# ============================================================================ event ordering
ORDER_STATUSES = ("event", "left_censored", "right_censored")


def _bounds(s, t, t_last):
    """Onset interval implied by the status: event -> [t, t]; left_censored -> (-inf, entry] (onset_time = entry = the
    track's first frame for expression / morphology, the expression onset for the fluorescence states);
    right_censored -> (t_last, inf); anything else (not_available) -> NaN (undeterminable)."""
    lo = np.where(s == "event", t, np.where(s == "right_censored", t_last, -np.inf))
    hi = np.where(s == "event", t, np.where(s == "left_censored", t, np.inf))
    ok = np.isin(s, ORDER_STATUSES)
    return np.where(ok, lo, np.nan), np.where(ok, hi, np.nan)


def _pair_class(sa, ta, sb, tb, t_last):
    """Ordering of onset a vs b (a expected first). Returns (both_event, lag_h, determinable, consistent).
    [review fix] orders fixed by censoring are derived from the onset intervals, because entry times differ between onset
    types (e.g. puncta left-censored at the expression onset vs a morphology event BEFORE it is undeterminable, not
    'consistent')."""
    both = (sa == "event") & (sb == "event")
    lag = np.where(both, tb - ta, np.nan)
    la, ha = _bounds(sa, ta, t_last)
    lb, hb = _bounds(sb, tb, t_last)
    with np.errstate(invalid="ignore"):
        a_first = ~both & (ha <= lb + 1e-9)        # a <= b certain
        b_first = ~both & (hb < la - 1e-9)         # b < a certain
    det = both | a_first | b_first
    cons = np.where(both, lag >= -1e-9, a_first)
    return both, lag, det, cons


def ordering_stats(cfg, o, base, n_boot, key):
    T = tcfg(cfg)
    if o is None or not len(o):
        return pd.DataFrame()
    chain = list(T["ordering_events"])
    evs = chain + list(T["ordering_extra_events"])
    flds = o.field.to_numpy()
    uf = np.unique(flds)
    fb = FieldBoot(cfg, key + "|ordering", n_boot)
    rows = []

    def fsum(v):
        return np.array([np.nansum(v[flds == f]) for f in uf], float)
    for i, ea in enumerate(evs):
        for eb in evs[i + 1:]:
            sa, sb = o[f"{ea}_status"].to_numpy(str), o[f"{eb}_status"].to_numpy(str)
            ta, tb = o[f"{ea}_onset_h"].to_numpy(float), o[f"{eb}_onset_h"].to_numpy(float)
            both, lag, det, cons = _pair_class(sa, ta, sb, tb, o["t_last_h"].to_numpy(float))
            r = dict(base, event_a=ea, event_b=eb, in_chain=(ea in chain and eb in chain), n_tracks_eligible=len(o),
                     n_both_event=int(both.sum()))
            for s1 in ORDER_STATUSES:
                for s2 in ORDER_STATUSES:
                    r[f"n_{s1[:5]}_{s2[:5]}"] = int(((sa == s1) & (sb == s2)).sum())
            lg = lag[both]
            r.update(median_lag_h=float(np.median(lg)) if len(lg) else np.nan,
                     q25_lag_h=float(np.quantile(lg, 0.25)) if len(lg) else np.nan,
                     q75_lag_h=float(np.quantile(lg, 0.75)) if len(lg) else np.nan,
                     mean_lag_h=float(np.mean(lg)) if len(lg) else np.nan,
                     frac_simultaneous=float(np.mean(np.abs(lg) < 1e-9)) if len(lg) else np.nan,
                     frac_consistent=float(np.mean(lg >= -1e-9)) if len(lg) else np.nan)
            r["frac_consistent_ci_lo"], r["frac_consistent_ci_hi"] = fb.ratio(fsum(both & (np.nan_to_num(lag, nan=-1) >= -1e-9)),
                                                                              fsum(both))
            if len(lg) >= 2:
                lo, hi = fb.median_mean_ci(lg[:, None], None, flds[both])
                r["median_lag_ci_lo"], r["median_lag_ci_hi"] = float(lo[0]), float(hi[0])
            else:
                r["median_lag_ci_lo"] = r["median_lag_ci_hi"] = np.nan
            r["n_determinable_incl_censoring"] = int(det.sum())
            r["frac_consistent_incl_censoring"] = float(cons[det].mean()) if det.any() else np.nan
            r["frac_consistent_incl_censoring_ci_lo"], r["frac_consistent_incl_censoring_ci_hi"] = fb.ratio(fsum(cons & det), fsum(det))
            rows.append(r)
    # chain expression <= heterogeneity <= puncta <= morphology
    S = np.stack([o[f"{e}_status"].to_numpy(str) for e in chain], 1)
    Tt = np.stack([o[f"{e}_onset_h"].to_numpy(float) for e in chain], 1)
    isev = S == "event"
    all4 = isev.all(1)
    mono = np.all(np.diff(np.where(isev, Tt, np.nan), axis=1) >= -1e-9, axis=1)
    # observed subset: order among the onsets that are observed events (>= 2 per track)
    sub_ok = np.zeros(len(o), bool)
    for i in range(len(o)):
        tt = Tt[i][isev[i]]
        sub_ok[i] = bool(np.all(np.diff(tt) >= -1e-9))
    ge2 = isev.sum(1) >= 2
    for name, elig, okv in (("chain_all_events", all4, all4 & mono), ("chain_observed_subset", ge2, ge2 & sub_ok)):
        r = dict(base, event_a="chain", event_b=name, in_chain=True, n_tracks_eligible=len(o), n_both_event=int(elig.sum()),
                 frac_consistent=float(okv[elig].mean()) if elig.any() else np.nan)
        r["frac_consistent_ci_lo"], r["frac_consistent_ci_hi"] = fb.ratio(fsum(okv), fsum(elig))
        rows.append(r)
    out = pd.DataFrame(rows)
    out["n_cell_frames"] = int(o.n_frames.sum())
    out["n_tracks"] = len(o)
    out["n_fields"] = len(uf)
    for k, v in NCOLS.items():
        out[k] = v
    out["ci_type"] = CI_TYPE
    return out


# ============================================================================ lagged cross-correlation
def xcorr_stats(cfg, xrows, base, n_boot, key):
    if not xrows:
        return pd.DataFrame()
    K = int(ac.acfg(cfg)["xcorr_max_lag_frames"])
    lags = np.arange(-K, K + 1)
    rows = []
    for pair in sorted({x[2] for x in xrows}):
        R = np.array([x[3] for x in xrows if x[2] == pair])
        F = np.array([x[1] for x in xrows if x[2] == pair])
        uf = np.unique(F)
        fb = FieldBoot(cfg, f"{key}|xcorr|{pair}", n_boot)
        for j, k in enumerate(lags):
            v = R[:, j]
            ok = np.isfinite(v)
            lo, hi = fb.ratio([np.nansum(v[(F == f) & ok]) for f in uf], [np.sum((F == f) & ok) for f in uf])
            rows.append(dict(base, pair=pair, lag_frames=int(k), lag_h=float(k) * float(cfg["time"]["interval_nominal_min"]) / 60.0,
                             mean_r=float(v[ok].mean()) if ok.any() else np.nan,
                             median_r=float(np.median(v[ok])) if ok.any() else np.nan, mean_r_ci_lo=lo, mean_r_ci_hi=hi,
                             n_tracks=int(ok.sum()), n_fields=len(uf)))
    out = pd.DataFrame(rows)
    out["frame_interval_note"] = "lag_h assumes the nominal 15-min interval; positive lag = 2nd signal changes AFTER the 1st"
    for k, v in NCOLS.items():
        out[k] = v
    out["ci_type"] = CI_TYPE
    return out


# ============================================================================ landmark analysis
def landmark_stats(cfg, gr, o, ev, wend, base, n_boot, key):
    a, T = ac.acfg(cfg), tcfg(cfg)
    if o is None or not len(o):
        return pd.DataFrame()
    tol, H = float(T["landmark_tolerance_h"]), float(a["landmark_horizon_h"])
    bw = float(T["landmark_matched_bin_log10"])
    ob = o.set_index("track_id")
    g = gr[gr.track_id.isin(ob.index)]
    evt = ev.groupby("parent_track_id").time_h.apply(np.asarray).to_dict() if len(ev) else {}
    rows = []
    for L in a["landmark_times_h"]:
        L = float(L)
        recs = []
        for tid, t in g.groupby("track_id", sort=False):
            th = t.time_h.to_numpy(float)
            e = t.call_eligible.to_numpy(bool)
            if not e.any():
                continue
            ie = np.nonzero(e)[0]
            j = ie[np.argmin(np.abs(th[ie] - L))]
            if abs(th[j] - L) > tol:
                continue
            r0 = ob.loc[tid]
            if not (r0["expression_status"] in ("event", "left_censored") and r0["expression_onset_h"] <= L + 1e-9):
                continue
            f = int(t.field.iloc[0])
            covered = np.isfinite(wend.get(f, np.nan)) and wend[f] >= L + H - tol
            rec = dict(track_id=tid, field=f, covered=covered, log10_at_L=float(t.log10_mean_bc.iloc[j]))
            for ep in T["landmark_status_endpoints"]:
                rec[ep] = bool(r0[f"{ep}_status"] in ("event", "left_censored") and r0[f"{ep}_onset_h"] <= L + 1e-9)
            last = th[-1]
            rec["continued"] = bool(last >= L + H - tol)
            k = int(np.argmin(np.abs(th - (L + H))))
            if rec["continued"] and abs(th[k] - (L + H)) <= tol:
                rec["d_area_um2"] = float(t.area_um2.iloc[k] - t.area_um2.iloc[j])
                rec["d_aspect_ratio"] = float(t.aspect_ratio.iloc[k] - t.aspect_ratio.iloc[j])
            else:
                rec["d_area_um2"] = rec["d_aspect_ratio"] = np.nan
            et = evt.get(tid, np.array([]))
            rec["n_bud_events"] = int(((et > L) & (et <= L + H)).sum())
            obs_h = max(min(last, L + H) - L, 0.0)
            rec["bud_events_per_h"] = rec["n_bud_events"] / obs_h if obs_h > 0 else np.nan
            recs.append(rec)
        if not recs:
            continue
        R = pd.DataFrame(recs)
        n_uncov = int((~R.covered).sum())
        R = R[R.covered]
        if not len(R):
            rows.append(dict(base, landmark_h=L, horizon_h=H, endpoint="all", group="all", n_tracks=0,
                             n_tracks_window_not_covering=n_uncov))
            continue
        uf = np.unique(R.field)
        fb = FieldBoot(cfg, f"{key}|landmark|{L}", n_boot)
        outs = ["d_area_um2", "d_aspect_ratio", "n_bud_events", "bud_events_per_h"]
        for ep in T["landmark_status_endpoints"]:
            for grp, msk in (("positive", R[ep].to_numpy(bool)), ("negative", ~R[ep].to_numpy(bool))):
                s = R[msk]
                r = dict(base, landmark_h=L, horizon_h=H, endpoint=ep, group=grp, n_tracks=len(s), n_fields=int(s.field.nunique()),
                         n_tracks_window_not_covering=n_uncov,
                         median_log10_mean_bc_at_L=float(s.log10_at_L.median()) if len(s) else np.nan,
                         frac_track_continued=float(s.continued.mean()) if len(s) else np.nan,
                         frac_with_bud_event=float((s.n_bud_events > 0).mean()) if len(s) else np.nan)
                for c in outs:
                    v = s[c].dropna()
                    r[f"n_{c}"] = len(v)
                    r[f"median_{c}"] = float(v.median()) if len(v) else np.nan
                    r[f"mean_{c}"] = float(v.mean()) if len(v) else np.nan
                rows.append(r)
            # descriptive difference positive - negative (means), field-bootstrap CI, and expression-matched version
            pos = R[ep].to_numpy(bool)
            M = fb.counts(len(uf)) if len(uf) >= 2 else None
            for c in outs + ["continued"]:
                v = R[c].astype(float).to_numpy()
                ok = np.isfinite(v)
                def sums(msk):
                    return (np.array([v[(R.field.to_numpy() == f) & msk & ok].sum() for f in uf]),
                            np.array([((R.field.to_numpy() == f) & msk & ok).sum() for f in uf], float))
                sp, npos = sums(pos)
                sn, nneg = sums(~pos)
                d = sp.sum() / npos.sum() - sn.sum() / nneg.sum() if npos.sum() and nneg.sum() else np.nan
                lo = hi = np.nan
                if M is not None and np.isfinite(d):
                    with np.errstate(invalid="ignore", divide="ignore"):
                        B = (M @ sp) / (M @ npos) - (M @ sn) / (M @ nneg)
                    B = B[np.isfinite(B)]
                    if len(B):
                        lo, hi = float(np.quantile(B, 0.025)), float(np.quantile(B, 0.975))
                # expression-matched: negative-group mean re-weighted to the positive group's log10 distribution
                xb = np.floor(R.log10_at_L.to_numpy(float) / bw)
                dm, wsum = 0.0, 0.0
                for b in np.unique(xb[pos & ok]):
                    pb, nb = pos & ok & (xb == b), ~pos & ok & (xb == b)
                    if nb.sum() == 0:
                        continue
                    w = pb.sum()
                    dm += w * (v[pb].mean() - v[nb].mean())
                    wsum += w
                rows.append(dict(base, landmark_h=L, horizon_h=H, endpoint=ep, group="difference_pos_minus_neg", outcome=c,
                                 n_tracks=int(ok.sum()), n_positive=int((pos & ok).sum()), n_negative=int((~pos & ok).sum()),
                                 diff_mean=d, diff_mean_ci_lo=lo, diff_mean_ci_hi=hi,
                                 diff_mean_expression_matched=dm / wsum if wsum else np.nan,
                                 frac_positive_matched=float(wsum / max((pos & ok).sum(), 1)),
                                 n_fields=len(uf), n_tracks_window_not_covering=n_uncov))
    out = pd.DataFrame(rows)
    if len(out):
        for k, v in NCOLS.items():
            out[k] = v
        out["ci_type"] = CI_TYPE
    return out


# ============================================================================ per time bin tables
def heterogeneity_table(cfg, df, base, key):
    T = tcfg(cfg)
    e = df.loc[df.call_eligible, ["time_bin", "time_bin_h", "mean_bc", "log10_mean_bc", "aggregation_index", "track_id", "field",
                                  "puncta_positive", "aggregation_like", "heterogeneity_flag"]]
    nb = int(T["heterogeneity_n_boot"])
    rows = []

    def stats(X):  # X columns: mean_bc, log10_mean_bc, aggregation_index
        mb, lg, ai = X[:, 0], X[:, 1], X[:, 2]
        ai = ai[np.isfinite(ai)]
        q1, q2, q3 = np.quantile(mb, [0.25, 0.5, 0.75])
        return np.array([(q3 - q1) / q2 if q2 > 0 else np.nan, np.std(lg, ddof=1) if len(lg) > 1 else np.nan,
                         np.std(ai, ddof=1) if len(ai) > 1 else np.nan])
    for tb, h in e.groupby("time_bin"):
        X = h[["mean_bc", "log10_mean_bc", "aggregation_index"]].to_numpy(float)
        n = len(h)
        r = dict(base, time_bin=int(tb), time_bin_h=float(h.time_bin_h.iloc[0]), n_cell_frames=n, n_tracks=int(h.track_id.nunique()),
                 n_fields=int(h.field.nunique()), low_n=n < int(T["min_cells_per_time_bin"]))
        lg, ai = h.log10_mean_bc.to_numpy(float), h.aggregation_index.to_numpy(float)
        ai = ai[np.isfinite(ai)]
        st = stats(X) if n >= 2 else np.full(3, np.nan)
        r.update(median_mean_bc=float(h.mean_bc.median()), robust_cv_mean_bc=st[0], sd_log10_mean_bc=st[1],
                 iqr_log10_mean_bc=float(np.subtract(*np.quantile(lg, [0.75, 0.25]))) if n else np.nan,
                 mean_aggregation_index=float(ai.mean()) if len(ai) else np.nan, sd_aggregation_index=st[2],
                 iqr_aggregation_index=float(np.subtract(*np.quantile(ai, [0.75, 0.25]))) if len(ai) else np.nan,
                 p90_aggregation_index=float(np.quantile(ai, 0.9)) if len(ai) else np.nan,
                 frac_puncta_positive=float(h.puncta_positive.mean()), frac_aggregation_like=float(h.aggregation_like.mean()),
                 frac_heterogeneity_flag=float(h.heterogeneity_flag.mean()))
        if nb > 0 and n >= int(T["min_cells_per_time_bin"]):
            parts = [X[h.field.to_numpy() == f] for f in np.unique(h.field)]
            lo, hi = FieldBoot(cfg, f"{key}|het|{tb}", nb).pooled(parts, stats, 3)
        else:
            lo, hi = np.full(3, np.nan), np.full(3, np.nan)
        for i, c in enumerate(["robust_cv_mean_bc", "sd_log10_mean_bc", "sd_aggregation_index"]):
            r[f"{c}_ci_lo"], r[f"{c}_ci_hi"] = lo[i], hi[i]
        rows.append(r)
    out = pd.DataFrame(rows)
    if len(out):
        for k, v in NCOLS.items():
            out[k] = v
        out["population"] = "call-eligible (analysis-grade, expressing) cells"
        out["ci_type"] = CI_TYPE + f"; n_boot = {nb}"
    return out


def sample_time_table(cfg, df, base, role, n_boot, key):
    T = tcfg(cfg)
    subs = list(T.get("sensitivity_subsets") or [])
    grade = df.loc[df.analysis_grade, list(dict.fromkeys(list(T["summary_metrics"]) + subs + [
        "time_bin", "time_bin_h", "track_id", "field", "is_expressing", "call_eligible", "puncta_positive", "aggregation_like",
        "elongated"]))]
    fl_pop = "all analysis-grade (no-FP control)" if role == "no_fp_control" else "call-eligible (expressing)"
    subsets = {"primary": np.ones(len(grade), bool)}
    for s in T.get("sensitivity_subsets") or []:
        subsets[s] = grade[s].to_numpy(bool)
    rows = []
    for sname, smask in subsets.items():
        g = grade[smask]
        fl = g if role == "no_fp_control" else g[g.call_eligible]
        for tb, h in g.groupby("time_bin"):
            hf = fl[fl.time_bin == tb]
            r = dict(base, subset=sname, time_bin=int(tb), time_bin_h=float(h.time_bin_h.iloc[0]), n_cell_frames=len(h),
                     n_tracks=int(h.track_id.nunique()), n_fields=int(h.field.nunique()), n_cell_frames_fluor=len(hf),
                     n_tracks_fluor=int(hf.track_id.nunique()), fluor_population=fl_pop,
                     low_n=len(h) < int(T["min_cells_per_time_bin"]),
                     low_n_fluor=len(hf) < int(T["min_cells_per_time_bin"]),
                     frac_expressing=float(h.is_expressing.mean()))
            fb = FieldBoot(cfg, f"{key}|stime|{sname}|{tb}", n_boot)
            for mtr in T["summary_metrics"]:
                src = hf if mtr in T["fluor_metrics"] else h
                v = src[mtr].to_numpy(float)
                ok = np.isfinite(v)
                v, fv = v[ok], src.field.to_numpy()[ok]
                if len(v):
                    q1, q2, q3 = np.quantile(v, [0.25, 0.5, 0.75])
                    lo, hi = fb.median_mean_ci(v[:, None], None, fv) if len(v) >= 2 else (np.full(1, np.nan), np.full(1, np.nan))
                    r.update({f"{mtr}_median": float(q2), f"{mtr}_q25": float(q1), f"{mtr}_q75": float(q3),
                              f"{mtr}_mean": float(v.mean()), f"{mtr}_median_ci_lo": float(lo[0]), f"{mtr}_median_ci_hi": float(hi[0])})
            for c, src in (("puncta_positive", hf), ("aggregation_like", hf), ("elongated", h)):
                uf = np.unique(src.field)
                num = [src[c][src.field == f].sum() for f in uf]
                den = [(src.field == f).sum() for f in uf]
                r[f"frac_{c}"] = float(src[c].mean()) if len(src) else np.nan
                r[f"frac_{c}_ci_lo"], r[f"frac_{c}_ci_hi"] = fb.ratio(num, den)
            rows.append(r)
    out = pd.DataFrame(rows)
    if len(out):
        for k, v in NCOLS.items():
            out[k] = v
        out["ci_type"] = CI_TYPE
    return out


def bin_counts(cfg, df, base):
    """Per field x time bin sufficient statistics (exact pooled fractions / means + field bootstrap at combine time)."""
    g = df.loc[df.analysis_grade, ["field", "time_bin", "time_bin_h", "elongated", "circularity", "call_eligible", "aggregation_like",
                                   "puncta_positive", "aggregation_index"]]
    rows = []
    for (f, tb), h in g.groupby(["field", "time_bin"]):
        e = h[h.call_eligible]
        rows.append(dict(base, field=int(f), time_bin=int(tb), time_bin_h=float(h.time_bin_h.iloc[0]), n_grade=len(h),
                         n_elongated=int(h.elongated.sum()), sum_circularity=float(h.circularity.sum()), n_call=len(e),
                         n_aggregation_like=int(e.aggregation_like.sum()), n_puncta=int(e.puncta_positive.sum()),
                         sum_aggregation_index=float(e.aggregation_index.fillna(0).sum())))
    return pd.DataFrame(rows)


# ============================================================================ combine
def _concat(cfg, part):
    fs = sorted(glob.glob(outp(cfg, "per_well", f"*_{part}.parquet")))
    dfs = [pd.read_parquet(f) for f in fs]
    dfs = [x for x in dfs if len(x)]
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def _stream_part(cfg, part, csv_path, pq_path, slim_cols, sort_cols=("field", "track_id")):
    """[review fix] memory: on the full data the per-track tables (~4e5 tracks x 112 columns; measured 33 MB of pandas
    objects per 21k pilot tracks -> ~0.7 GB, x2-4 transiently in concat/_order/drop) must not be held in RAM (< 1.5 GB budget).
    Per-well files are streamed one at a time in the _order sequence (dataset, sample order, then sort_cols) into
    atomic .tmp outputs with the unified column set; only `slim_cols` are kept and returned."""
    import pyarrow as pa
    fs = [f for f in sorted(glob.glob(outp(cfg, "per_well", f"*_{part}.parquet"))) if pq.ParquetFile(f).metadata.num_rows > 0]
    if not fs:
        for p in (csv_path, pq_path):
            if p:
                (write_csv if p.endswith(".csv") else write_parquet)(pd.DataFrame(), p)
        return pd.DataFrame(columns=list(slim_cols))
    order = {s: i for i, s in enumerate(ac.polyx_order(cfg) + ["None"])}
    keyed = []
    for f in fs:
        k = pd.read_parquet(f, columns=["dataset", "sample", "well"]).iloc[0]
        keyed.append(((str(k["dataset"]), order.get(k["sample"], 99), str(k["well"])), f))
    fs = [f for _, f in sorted(keyed)]
    schema = pa.unify_schemas([pq.read_schema(f).remove_metadata() for f in fs], promote_options="permissive")
    names = schema.names
    tmp_c, tmp_p = (csv_path + ".tmp") if csv_path else None, (pq_path + ".tmp") if pq_path else None
    writer = pq.ParquetWriter(tmp_p, schema) if tmp_p else None
    slim = []
    try:
        for i, f in enumerate(fs):
            t = pq.read_table(f).replace_schema_metadata(None)
            for fld in schema:
                if fld.name not in t.column_names:
                    t = t.append_column(fld, pa.nulls(t.num_rows, fld.type))
            t = t.select(names).cast(schema).sort_by([(c, "ascending") for c in sort_cols if c in names])
            if writer is not None:
                writer.write_table(t)
            d = t.to_pandas()
            if tmp_c:
                d.to_csv(tmp_c, mode="w" if i == 0 else "a", header=(i == 0), index=False)
            slim.append(d[[c for c in slim_cols if c in d]])
            del t, d
    finally:
        if writer is not None:
            writer.close()
    for tmp, p in ((tmp_c, csv_path), (tmp_p, pq_path)):
        if tmp:
            os.replace(tmp, p)
    return pd.concat(slim, ignore_index=True)


def _order(cfg, df, extra=()):
    if not len(df):
        return df
    order = {s: i for i, s in enumerate(ac.polyx_order(cfg) + ["None"])}
    df = df.copy()
    df["_o"] = df["sample"].map(order).fillna(99)
    return df.sort_values(["dataset", "_o"] + [c for c in extra if c in df]).drop(columns="_o")


def _windowed(bins_w, num, den, uf_col="field"):
    """Exact pooled ratio over a set of bins + per-field sums (for the bootstrap)."""
    s = bins_w.groupby(uf_col)[[num, den]].sum()
    return s[num].to_numpy(float), s[den].to_numpy(float)


def _ratio_ci(cfg, key, ns, ds_, nr=None, dr=None, n_boot=None):
    """CI of (sum ns / sum ds_) [/ (sum nr / sum dr)]: sample and reference fields resampled independently."""
    fs = FieldBoot(cfg, key + "|s", n_boot)
    if len(ns) < 2:
        return np.nan, np.nan
    with np.errstate(invalid="ignore", divide="ignore"):
        Ms = fs.counts(len(ns))
        Bs = (Ms @ ns) / (Ms @ ds_)
        if nr is not None:
            if len(nr) < 2:
                return np.nan, np.nan
            Mr = FieldBoot(cfg, key + "|r", n_boot).counts(len(nr))
            Bs = Bs / ((Mr @ nr) / (Mr @ dr))
    Bs = Bs[np.isfinite(Bs)]
    return (float(np.quantile(Bs, 0.025)), float(np.quantile(Bs, 0.975))) if len(Bs) else (np.nan, np.nan)


def _auc_frac(cfg, b, num, den, t0=None, t1=None, n_boot=None, key=""):
    """AUC (h) over time of the pooled fraction num/den per time bin (bins with >= min cells), trapezoid on bin centres,
    optionally restricted to [t0, t1]; field-bootstrap CI (bins recomputed from resampled fields)."""
    T = tcfg(cfg)
    piv_n = b.pivot_table(index="field", columns="time_bin_h", values=num, aggfunc="sum", fill_value=0)
    piv_d = b.pivot_table(index="field", columns="time_bin_h", values=den, aggfunc="sum", fill_value=0)
    tt = piv_d.columns.to_numpy(float)
    keep = piv_d.sum(0).to_numpy() >= int(T["min_cells_per_time_bin"])
    if t0 is not None:
        keep &= (tt >= t0) & (tt <= t1)
    tt = tt[keep]
    N, D = piv_n.to_numpy(float)[:, keep], piv_d.to_numpy(float)[:, keep]
    if len(tt) < 2:
        return np.nan, np.nan, np.nan, len(tt), (tt[0] if len(tt) else np.nan), (tt[-1] if len(tt) else np.nan)
    est = ac.auc_h(tt, N.sum(0) / D.sum(0))
    lo = hi = np.nan
    if N.shape[0] >= 2:
        M = FieldBoot(cfg, key, n_boot).counts(N.shape[0])
        with np.errstate(invalid="ignore", divide="ignore"):
            F = (M @ N) / (M @ D)
        B = np.array([ac.auc_h(tt, f) for f in F])
        B = B[np.isfinite(B)]
        if len(B):
            lo, hi = float(np.quantile(B, 0.025)), float(np.quantile(B, 0.975))
    return est, lo, hi, len(tt), tt[0], tt[-1]


def sample_summary(cfg, bins, fi, stime, tracks, n_boot, log):
    a, T = ac.acfg(cfg), tcfg(cfg)
    O = cfg["output_dir"]
    late = float(T["late_window_h"])
    fw0, fw1 = [float(x) for x in T["burden_fixed_window_h"]]
    bw = float(a["time_bin_h"])
    smp = common.load_samples(cfg)
    rows = []
    wend = fi.groupby(["dataset", "well"]).window_end_h.median()
    st = stime[stime.subset == "primary"] if len(stime) else stime

    def ref_well(ds, role):
        w = smp[(smp.dataset == ds) & (smp.sample_role == role)].well
        w = [x for x in w if (ds, x) in wend.index]
        return w[0] if w else None
    for (ds, well), b in bins.groupby(["dataset", "well"]):
        srow = smp[(smp.dataset == ds) & (smp.well == well)].iloc[0]
        role = srow.sample_role
        tk = tracks[(tracks.dataset == ds) & (tracks.well == well)] if len(tracks) else tracks
        r = dict(dataset=ds, sample=srow["sample"], sample_role=role, well=well, n_wells=1, n_biological_replicates=1,
                 n_fields=int(b.field.nunique()), n_cell_frames=int(b.n_grade.sum()), n_cell_frames_call_eligible=int(b.n_call.sum()),
                 n_unique_tracks=int(len(tk)), window_end_h=float(wend.get((ds, well), np.nan)),
                 window_end_min_field_h=float(fi[(fi.dataset == ds) & (fi.well == well)].window_end_h.min()))
        # [review fix] n_cell_frames counts ALL analysis-grade cell-frames, n_unique_tracks only tracks >= min_track_frames
        # (track_summary) -> the matching all-track count and the definition are written alongside
        fiw = fi[(fi.dataset == ds) & (fi.well == well)]
        r["n_unique_tracks_any_grade_frame"] = int(fiw.n_tracks_analysis_grade.sum()) if "n_tracks_analysis_grade" in fiw else np.nan
        r["n_unique_tracks_definition"] = f"tracks with >= {int(a['min_track_frames'])} analysis-grade frames (track_summary)"
        r["window_length_h"] = r["window_end_h"] - float(fi[(fi.dataset == ds) & (fi.well == well)].window_start_h.median())
        key = f"07|summary|{ds}|{well}"
        # aggregation burden: AUC of fraction aggregation_like over the own window and over the fixed window
        if role != "no_fp_control":
            e, lo, hi, nb, t0, t1 = _auc_frac(cfg, b, "n_aggregation_like", "n_call", n_boot=n_boot, key=key + "|auc")
            r.update(agg_burden_auc_h=e, agg_burden_auc_ci_lo=lo, agg_burden_auc_ci_hi=hi, agg_burden_n_bins=nb,
                     agg_burden_t0_h=t0, agg_burden_t1_h=t1,
                     agg_burden_mean_frac=e / (t1 - t0) if np.isfinite(e) and t1 > t0 else np.nan)
            e2, lo2, hi2, nb2, s0, s1 = _auc_frac(cfg, b, "n_aggregation_like", "n_call", fw0 + bw / 2, fw1 - bw / 2 + 1e-9,
                                                  n_boot=n_boot, key=key + "|aucfix")
            # [review fix] both ends of the fixed window must be usable bins (a dropped low_n end bin shortened the AUC span)
            covered = bool(np.isfinite(e2) and s0 <= fw0 + bw and s1 >= fw1 - bw / 2 - 1e-6
                           and r["window_end_h"] >= fw1 - bw / 2)
            r.update({"agg_burden_auc_fixed_window_h": e2 if covered else np.nan, "agg_burden_auc_fixed_ci_lo": lo2 if covered else np.nan,
                      "agg_burden_auc_fixed_ci_hi": hi2 if covered else np.nan, "fixed_window_h": f"{fw0}-{fw1}",
                      "fixed_window_covered": bool(covered)})
        # late window relative to a reference control (time-matched): aggregation vs FP, morphology vs Vector
        for refrole, tag in (("fp_only_control", "fp"), ("no_fp_control", "vector")):
            rw = ref_well(ds, refrole)
            if rw is None:
                continue
            tc = min(r["window_end_h"], float(wend.get((ds, rw), np.nan)))
            if not np.isfinite(tc):
                continue
            lo_t = max(0.0, tc - late)
            rb = bins[(bins.dataset == ds) & (bins.well == rw)]
            sel = lambda x: x[(x.time_bin_h >= lo_t) & (x.time_bin_h <= tc + 1e-9)]  # noqa: E731
            bs, br = sel(b), sel(rb)
            r[f"late_window_vs_{tag}_h"] = f"{lo_t:.2f}-{tc:.2f}"
            if tag == "fp" and role not in ("no_fp_control",):
                for num, den, nm in (("n_aggregation_like", "n_call", "frac_aggregation_like"),
                                     ("sum_aggregation_index", "n_call", "mean_aggregation_index"),
                                     ("n_puncta", "n_call", "frac_puncta_positive")):
                    ns, dsum = _windowed(bs, num, den)
                    nr, dr = _windowed(br, num, den)
                    vs = ns.sum() / dsum.sum() if dsum.sum() else np.nan
                    vr = nr.sum() / dr.sum() if dr.sum() else np.nan
                    r[f"late_{nm}"] = vs
                    r[f"late_{nm}_rel_fp"] = vs / vr if vr and np.isfinite(vr) else np.nan
                    r[f"late_{nm}_rel_fp_ci_lo"], r[f"late_{nm}_rel_fp_ci_hi"] = _ratio_ci(cfg, f"{key}|{nm}", ns, dsum, nr, dr, n_boot)
                # spec: late-window median aggregation_index / FP = median of the per-bin medians (stime) in the window
                ms = sel(st[(st.dataset == ds) & (st.well == well)])["aggregation_index_median"].median() if len(st) else np.nan
                mr = sel(st[(st.dataset == ds) & (st.well == rw)])["aggregation_index_median"].median() if len(st) else np.nan
                r["late_median_aggregation_index"] = ms
                r["late_median_aggregation_index_rel_fp"] = ms / mr if mr and np.isfinite(mr) and mr > 0 else np.nan
                r["late_median_ai_note"] = ("FP median = 0 (most cells have no detected focus) -> ratio undefined; use "
                                            "late_mean_aggregation_index_rel_fp") if not (mr and mr > 0) else ""
            if tag == "vector":
                ns, dsum = _windowed(bs, "n_elongated", "n_grade")
                nr, dr = _windowed(br, "n_elongated", "n_grade")
                vs = ns.sum() / dsum.sum() if dsum.sum() else np.nan
                vr = nr.sum() / dr.sum() if dr.sum() else np.nan
                r["late_frac_elongated"], r["late_frac_elongated_rel_vector"] = vs, (vs / vr if vr else np.nan)
                r["late_frac_elongated_rel_vector_ci_lo"], r["late_frac_elongated_rel_vector_ci_hi"] = _ratio_ci(
                    cfg, f"{key}|elong", ns, dsum, nr, dr, n_boot)
                ms = sel(st[(st.dataset == ds) & (st.well == well)])["circularity_median"].median() if len(st) else np.nan
                mr = sel(st[(st.dataset == ds) & (st.well == rw)])["circularity_median"].median() if len(st) else np.nan
                r["late_median_circularity"], r["late_median_circularity_rel_vector"] = ms, (ms / mr if mr else np.nan)
        rows.append(r)
    S = pd.DataFrame(rows)
    if not len(S):
        return S
    # merge 05 / 06 tables
    def rd(p, cols):
        p = os.path.join(O, p)
        if not os.path.exists(p):
            log.warning(f"missing {p}")
            return None
        d = pd.read_csv(p)
        return d[[c for c in cols if c in d]]
    g = rd("06_morphology/growth_rates.csv", ["dataset", "well", "growth_rate_log2_per_h", "growth_rate_ci_lo", "growth_rate_ci_hi",
                                              "doubling_time_h", "growth_rate_rel_vector", "growth_rate_common_window_log2_per_h",
                                              "growth_rate_common_window_rel_vector", "n_fields_fitted"])
    if g is not None:
        S = S.merge(g, on=["dataset", "well"], how="left")
    dv = rd("06_morphology/division_stats.csv", ["dataset", "well", "events_per_cell_hour", "frac_long_tracks_with_event"])
    if dv is not None:
        S = S.merge(dv.rename(columns={"events_per_cell_hour": "candidate_events_per_cell_hour"}), on=["dataset", "well"], how="left")
    km = rd("05_aggregation/km_onset_summary.csv", ["dataset", "well", "endpoint", "n_tracks_eligible", "n_event", "km_median_onset_h",
                                                    "cum_incidence_end", "cum_incidence_end_ci_lo", "cum_incidence_end_ci_hi", "t_end_h",
                                                    "cum_incidence_at_6h", "cum_incidence_at_12h", "cum_incidence_at_18h"])
    if km is not None:
        for ep, h in km.groupby("endpoint"):
            h = h.drop(columns="endpoint").set_index(["dataset", "well"]).add_prefix(f"km_{ep}_").reset_index()
            S = S.merge(h, on=["dataset", "well"], how="left")
    xd = rd("05_aggregation/expression_dependence.csv", ["dataset", "well", "x50_log10", "x50_ci_lo", "x50_ci_hi", "puncta_fit_status",
                                                         "spearman_log10expr_vs_aggregation_index", "x50_in_data_range"])
    if xd is not None:
        S = S.merge(xd, on=["dataset", "well"], how="left")
    ws = rd("05_aggregation/well_summary.csv", ["dataset", "well", "puncta_obs_over_fp_expected", "puncta_obs_over_fp_expected_ci_lo",
                                                "puncta_obs_over_fp_expected_ci_hi"])
    if ws is not None:
        S = S.merge(ws, on=["dataset", "well"], how="left")
    S["ci_type"] = CI_TYPE
    return _order(cfg, S)


def concordance(cfg, S):
    from scipy.stats import spearmanr
    T = tcfg(cfg)
    mets = ["agg_burden_mean_frac", "agg_burden_auc_fixed_window_h", "late_mean_aggregation_index_rel_fp",
            "late_frac_aggregation_like_rel_fp", "puncta_obs_over_fp_expected", "growth_rate_rel_vector",
            "growth_rate_common_window_rel_vector", "late_frac_elongated_rel_vector", "late_median_circularity_rel_vector",
            "km_puncta_cum_incidence_at_6h"]
    P = S[S.sample_role == "polyX"]
    rows = []
    for m in mets:
        if m not in P:
            continue
        g = P[P.dataset == "GFP"].set_index("sample")[m]
        r_ = P[P.dataset == "RFP"].set_index("sample")[m]
        shared = sorted(set(g.dropna().index) & set(r_.dropna().index))
        row = dict(metric=m, n_polyx=len(shared), polyx=",".join(shared), n_biological_replicates_per_condition=1)
        if len(shared) >= 3:
            res = spearmanr(g[shared], r_[shared])
            row["spearman_rho"] = float(res.statistic)
            row["p_value_across_polyx"] = float(res.pvalue) if len(shared) >= int(T["concordance_min_n"]) else np.nan
        else:
            row["spearman_rho"], row["p_value_across_polyx"] = np.nan, np.nan
        row["note"] = ("ranks within dataset (no absolute GFP vs RFP intensity comparison); n = number of shared PolyX"
                       + ("; n < concordance_min_n -> not interpretable" if len(shared) < int(T["concordance_min_n"]) else ""))
        rows.append(row)
    return pd.DataFrame(rows)


def combine(cfg, n_boot, log, args):
    t0 = time.time()
    # track-level tables streamed well by well (full data ~4e5 tracks); only the columns used below are kept in memory
    tracks = _stream_part(cfg, "tracks", outp(cfg, "track_summary.csv"), outp(cfg, "track_summary.parquet"),
                          ["dataset", "sample", "sample_role", "well", "track_id", "aggregation_onset_status",
                           "time_to_aggregation_onset_h"])   # parquet = same content; faster for 08 figures
    ordt = _stream_part(cfg, "ordering", None, outp(cfg, "event_ordering_tracks.parquet"), ["dataset", "well", "track_id"])
    op = _order(cfg, _concat(cfg, "orderpairs"))
    write_csv(op, outp(cfg, "event_ordering.csv"))
    xc = _order(cfg, _concat(cfg, "xcorr"), ("pair", "lag_frames"))
    if len(xc):
        pk = []
        for (ds, w, pair), h in xc.groupby(["dataset", "well", "pair"]):
            h = h[h.n_tracks > 0]
            if not len(h) or not h.mean_r.notna().any():
                continue
            i = h.mean_r.abs().idxmax()
            pk.append(dict(dataset=ds, well=w, pair=pair, peak_abs_lag_frames=int(h.loc[i, "lag_frames"]),
                           peak_abs_mean_r=float(h.loc[i, "mean_r"]),
                           peak_lag_frames=int(h.loc[h.mean_r.idxmax(), "lag_frames"]), peak_mean_r=float(h.mean_r.max()),
                           lag0_mean_r=float(h[h.lag_frames == 0].mean_r.iloc[0]) if (h.lag_frames == 0).any() else np.nan))
            h2 = h[h.lag_frames.abs() >= 2]
            if len(h2) and h2.mean_r.notna().any():
                j = h2.mean_r.abs().idxmax()
                pk[-1].update(peak_abs_lag_ge2_frames=int(h2.loc[j, "lag_frames"]), peak_abs_lag_ge2_mean_r=float(h2.loc[j, "mean_r"]),
                              peak_abs_lag_ge2_ci_lo=float(h2.loc[j, "mean_r_ci_lo"]), peak_abs_lag_ge2_ci_hi=float(h2.loc[j, "mean_r_ci_hi"]))
        xc = xc.merge(pd.DataFrame(pk), on=["dataset", "well", "pair"], how="left") if pk else xc
    write_csv(xc, outp(cfg, "lag_xcorr.csv"))
    lm = _order(cfg, _concat(cfg, "landmark"), ("landmark_h", "endpoint", "group", "outcome"))
    write_csv(lm, outp(cfg, "landmark_outcomes.csv"))
    het = _order(cfg, _concat(cfg, "hetero"), ("time_bin",))
    write_csv(het, outp(cfg, "heterogeneity.csv"))
    stime = _order(cfg, _concat(cfg, "stime"), ("subset", "time_bin"))
    # cells per field (06 growth_counts: objects per field-frame inside the reliable window)
    gc_p = os.path.join(cfg["output_dir"], "06_morphology", "growth_counts.csv")
    if len(stime) and os.path.exists(gc_p):
        gc = pd.read_csv(gc_p, usecols=["dataset", "well", "field", "time_h", "count", "in_window"])
        gc = gc[gc.in_window.astype(str).str.lower() == "true"]
        gc["time_bin"] = np.floor(gc.time_h / float(ac.acfg(cfg)["time_bin_h"])).astype(int)
        cp = gc.groupby(["dataset", "well", "time_bin"])["count"].agg(cells_per_field_mean="mean", cells_per_field_median="median",
                                                                      n_field_frames="size").reset_index()
        stime = stime.merge(cp, on=["dataset", "well", "time_bin"], how="left")
    write_csv(stime, outp(cfg, "sample_time_summary.csv"))
    bins = _concat(cfg, "bins")
    fi = _concat(cfg, "fieldinfo")
    S = sample_summary(cfg, bins, fi, stime, tracks, n_boot, log) if len(bins) else pd.DataFrame()
    write_csv(S, outp(cfg, "sample_summary.csv"))
    C = concordance(cfg, S) if len(S) else pd.DataFrame()
    write_csv(C, outp(cfg, "gfp_rfp_concordance.csv"))
    report(cfg, dict(tracks=tracks, ordering=op, ordt=ordt, xcorr=xc, landmark=lm, het=het, stime=stime, S=S, C=C, fi=fi), args, n_boot)
    log.info(f"combine: {len(tracks)} tracks, {len(op)} ordering rows, {len(S)} samples ({time.time() - t0:.1f} s)")


# ============================================================================ report
def _md(df, cols, nd=3):
    cols = [c for c in cols if c in df]
    if not len(df) or not cols:
        return "_(no rows)_\n"
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df[cols].iterrows():
        v = []
        for c in cols:
            x = r[c]
            if isinstance(x, (float, np.floating)):
                v.append("NA" if not np.isfinite(x) else (f"{x:.{nd}g}" if abs(x) >= 1e-3 or x == 0 else f"{x:.2e}"))
            else:
                v.append(str(x))
        L.append("| " + " | ".join(v) + " |")
    return "\n".join(L) + "\n"


def _fmt(x, nd=2):
    return "NA" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def report(cfg, R, args, n_boot):
    a, T = ac.acfg(cfg), tcfg(cfg)
    S, op, xc, lm, het, st, C, tr = R["S"], R["ordering"], R["xcorr"], R["landmark"], R["het"], R["stime"], R["C"], R["tracks"]
    L = [f"# 07 Time series & summaries -- report\n",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `scripts/07_time_series_analysis.py` v{SCRIPT_VERSION} "
         f"(run: {' '.join(sys.argv[1:]) or 'default'}). Spec §5.3; config `analysis:` + `timeseries_analysis:`.\n"]
    wells = S[["dataset", "sample", "well", "n_fields"]] if len(S) else pd.DataFrame()
    pilot = len(S) and S.n_fields.max() <= 2
    L.append("## Scope and statistical design\n")
    if pilot:
        L.append("* **PILOT data only** (fields 1 and 5 of 6 wells per dataset): the 20-PolyX questions can only be answered for "
                 "A, E, K (+ FP, Vector controls). Everything below is restricted to these samples; GFP-RFP concordance "
                 "with n = 3 PolyX is not interpretable.\n")
    L.append("* ONE well per sample per dataset -> **n_wells = 1, n_biological_replicates = 1** for every condition. Fields are "
             "technical sub-samples; cells, cell-frames and tracks are observations, never replicates. All between-sample "
             "statements are descriptive; no cell-level p-values between samples.\n"
             f"* CIs: {CI_TYPE}; n_boot = {n_boot} (heterogeneity table {T['heterogeneity_n_boot']}), seed {a['bootstrap_seed']}. "
             "With 2 fields (pilot) the bootstrap has only 3 distinct resamples -> CIs are crude.\n"
             "* GFP and RFP absolute intensities are never compared (all thresholds/ratios within dataset; cross-dataset = ranks).\n"
             "* Fluorescence alone cannot prove physical aggregation: **puncta/foci** (n_foci >= 1) and **aggregation-like** "
             "(aggregation_index > FP-matched p99) are image phenotypes. Foci detection is insensitive to puncta dimmer than "
             "~1x the cytoplasm -> 'no bright puncta' != 'no aggregation'.\n")
    L.append("## Definitions\n")
    L.append(f"* Cell-frame filters, expressing threshold, puncta/aggregation_like calls: 05 call files (analysis_common definitions). "
             f"Heterogeneity state: cv OR top5_fraction > FP-control {a['heterogeneity_quantile']} quantile at matched log10 "
             f"expression (05 fp_thresholds.csv), expressing cells only. Morphology onset: 06 morph_onsets "
             f"(`{T['morph_onset_criterion']}`: area_um2 or aspect_ratio > Vector {a['morphology_quantile']} quantile, same time bin).\n"
             f"* track_summary: tracks with >= {a['min_track_frames']} analysis-grade frames. Per metric: initial (first frame), "
             f"max, min, OLS slope_per_h, AUC (trapezoid, unit*h, absolute time), change_from_first (last - first), change_per_hour "
             f"((last - first) / duration), time_to_max (h since the track's first analysis-grade frame). "
             f"{T['expressing_only_metrics']} use call-eligible (expressing) frames only. time_to_first_punctum = first "
             "single frame with n_foci >= 1 (not persistent); onset columns = persistent onsets (>= "
             f"{a['persistence_k']} of {a['persistence_w']} consecutive frames). QC fractions over all frames of the track. "
             "n_bud_events_candidate = 06-filtered bud/split events (candidate; includes segmentation flicker).\n"
             "* Event ordering: onset-eligible tracks (= 05 rule: >= min_track_frames analysis-grade frames and a persistent "
             "expressing state). Onsets on the frame grid: event = negative at entry, then persistent; left_censored = already "
             "positive at entry (onset unobserved, <= entry); right_censored = never (onset > last frame). Entry = the track's "
             "first analysis-grade frame for expression and morphology, and (as in 05, aggregation_analysis.onset_entry) the "
             "persistent expression onset for heterogeneity / puncta / aggregation-like, which are only observable in expressing "
             "frames (a state present at the expression onset is left-censored, not an event). Times in the tables are "
             "absolute (event_ordering_tracks) or since the track's first frame (track_summary). Lags only for pairs where "
             "BOTH onsets are observed events (n_both_event); frac_consistent_incl_censoring additionally uses orders fixed by "
             "the censoring intervals (e.g. left-censored at entry <= a later event; an event before a right-censored onset). "
             "**By construction** heterogeneity / puncta / aggregation-like states are "
             "defined only in expressing frames, so they cannot precede the expression onset (expression <= x is guaranteed); "
             "a bright focus also raises cv/top5 (heterogeneity <= puncta partly by construction). The informative comparisons "
             "are therefore with morphology (independent of the fluorescence calls).\n"
             f"* Lagged cross-correlation: per track with >= {a['xcorr_min_frames']} call-eligible frames, Pearson r between first "
             f"differences (consecutive frames only; gaps break the difference) of the two signals at lags "
             f"+-{a['xcorr_max_lag_frames']} frames (>= {T['xcorr_min_pairs']} pairs); mean over tracks per well. Positive lag = "
             "second signal changes after the first. Tracks with constant aggregation_index (no focus) contribute nothing.\n"
             f"* Landmark analysis: L in {a['landmark_times_h']} h, horizon H = {a['landmark_horizon_h']} h. Tracks present at L "
             f"(call-eligible frame within +-{T['landmark_tolerance_h']} h) and expressing (persistent expression onset <= L); "
             "status = persistent onset (event or already positive) at or before L. Fields whose reliable window ends before "
             "L + H are excluded (n_tracks_window_not_covering). Outcomes: track continuation (still tracked at L + H; loss = "
             "tracking end, leaving the field, segmentation failure or death -- not survival), change in area / aspect ratio "
             "(continuing tracks), candidate bud events in (L, L + H]. difference rows = mean(positive) - mean(negative), with "
             f"an expression-matched version (negative group re-weighted to the positive group's log10 expression, bins "
             f"{T['landmark_matched_bin_log10']}).\n"
             "* heterogeneity.csv: among call-eligible cells per well x time bin: robust CV = IQR/median of mean_bc, SD/IQR of "
             "log10 mean_bc, SD/IQR/p90 of aggregation_index, fractions positive.\n"
             f"* sample_time_summary: per dataset x sample x {a['time_bin_h']}-h bin: analysis-grade cell-frames; fluorescence "
             "metrics over expressing cells (Vector: all analysis-grade cells); morphology over all analysis-grade cells; "
             f"rows with < {T['min_cells_per_time_bin']} cells flagged low_n. Subset `unseg_ok` = frames with "
             f"frame_unseg_fluor_frac <= {a['max_unseg_fluor_frac_sensitivity']} (sensitivity: unmasked out-of-focus / second-layer "
             "cells). cells_per_field from 06 growth_counts (reliable window).\n"
             "* sample_summary: aggregation burden = AUC (h) of the pooled fraction aggregation_like over time bins with >= "
             f"{T['min_cells_per_time_bin']} expressing cells (own window; agg_burden_mean_frac = AUC / covered time) and over the "
             f"fixed window {T['burden_fixed_window_h']} h (NaN if not covered). Late window = last {T['late_window_h']} h of the "
             "period covered by both the sample and its reference (FP for aggregation, Vector for morphology), because reliable "
             "windows differ between wells; ratios = sample / reference over the same bins (sample and reference fields "
             "resampled independently for the CI). Medians in the late window = median of per-bin medians. Growth (06), KM "
             "onset (05; cum_incidence_end is at each well's own t_end -> compare cum_incidence_at_6h/12h), x50 (05).\n")
    # ---------------- inputs
    L.append("## Data used\n")
    if len(S):
        L.append(_md(S, ["dataset", "sample", "well", "n_fields", "n_cell_frames", "n_cell_frames_call_eligible", "n_unique_tracks",
                         "window_end_h", "window_end_min_field_h", "n_wells", "n_biological_replicates"]))
    # ---------------- per-question answers
    L.append("\n## Answers to the biological questions (descriptive; n_biological_replicates = 1)\n")
    P = S[S.sample_role.isin(["polyX", "fp_only_control", "no_fp_control"])] if len(S) else S
    stp = st[(st.subset == "primary") & (~st.low_n_fluor)] if len(st) else st

    def series(ds, w, col):
        h = stp[(stp.dataset == ds) & (stp.well == w)].sort_values("time_bin_h")
        return h.time_bin_h.to_numpy(float), h[col].to_numpy(float) if col in h else np.full(len(h), np.nan)
    # Q1
    L.append("### 1. How does the amount of PolyX protein change over time?\n")
    q1 = []
    for _, r in P.iterrows():
        if r.sample_role == "no_fp_control":
            continue
        t, y = series(r.dataset, r.well, "mean_bc_median")
        ok = np.isfinite(y) & (y > 0)
        if ok.sum() >= 3:
            sl = ac.slope_per_h(t[ok], np.log10(y[ok]))
            q1.append(dict(dataset=r.dataset, sample=r["sample"], well=r.well, first_bin_h=t[ok][0], last_bin_h=t[ok][-1],
                           median_mean_bc_first=y[ok][0], median_mean_bc_last=y[ok][-1], fold_change=y[ok][-1] / y[ok][0],
                           slope_log10_per_h=sl, n_bins=int(ok.sum())))
    q1 = pd.DataFrame(q1)
    L.append("Median background-corrected mean intensity of expressing cells per time bin (sample_time_summary). Within-dataset "
             "only; GFP and RFP values are not comparable.\n\n" + _md(q1, list(q1.columns)) if len(q1) else "_(no data)_\n")
    # Q2
    L.append("\n### 2. Does the fluorescence change from diffuse to punctate?\n")
    q2 = []
    for _, r in P.iterrows():
        if r.sample_role == "no_fp_control":
            continue
        t, y = series(r.dataset, r.well, "frac_puncta_positive")
        t2, y2 = series(r.dataset, r.well, "frac_aggregation_like")
        ok = np.isfinite(y)
        if ok.sum() >= 2:
            q2.append(dict(dataset=r.dataset, sample=r["sample"], frac_puncta_first_bin=y[ok][0], frac_puncta_last_bin=y[ok][-1],
                           frac_agg_like_first_bin=y2[ok][0], frac_agg_like_last_bin=y2[ok][-1],
                           km_puncta_cum_incidence_at_6h=r.get("km_puncta_cum_incidence_at_6h", np.nan),
                           km_puncta_cum_incidence_at_12h=r.get("km_puncta_cum_incidence_at_12h", np.nan),
                           puncta_obs_over_fp_expected=r.get("puncta_obs_over_fp_expected", np.nan)))
    q2 = pd.DataFrame(q2)
    L.append("Fraction of expressing cells with >= 1 detected punctum / aggregation-like in the first and last usable bin, "
             "cumulative incidence of a persistent puncta state (KM, 05), and the expression-standardised puncta rate "
             "(observed / FP-expected at matched expression; 1 = FP-like). The FP control itself shows puncta in a few % of "
             "cells (false-positive floor).\n\n" + (_md(q2, list(q2.columns)) if len(q2) else "_(no data)_\n"))
    # Q3
    L.append("\n### 3. Which PolyX show the strongest puncta / aggregation-like phenotype?\n")
    cols3 = ["dataset", "sample", "agg_burden_mean_frac", "agg_burden_auc_h", "agg_burden_auc_ci_lo", "agg_burden_auc_ci_hi",
             "agg_burden_auc_fixed_window_h", "late_frac_aggregation_like_rel_fp", "late_frac_aggregation_like_rel_fp_ci_lo",
             "late_frac_aggregation_like_rel_fp_ci_hi", "late_mean_aggregation_index_rel_fp", "late_median_aggregation_index_rel_fp",
             "puncta_obs_over_fp_expected", "late_window_vs_fp_h"]
    # [review fix] a run whose per_well/ holds only control wells (e.g. a first --wells B20 run) has no burden columns
    q3 = P[P.sample_role != "no_fp_control"] if len(P) else P
    q3 = q3.sort_values(["dataset", "agg_burden_mean_frac"], ascending=[True, False]) if (len(q3) and "agg_burden_mean_frac" in q3) else q3
    L.append("Ranked within dataset by the time-averaged fraction aggregation-like (agg_burden_mean_frac). Ratios to FP are "
             "time-matched (late window column). late_median_aggregation_index_rel_fp is NA where the FP median is 0 (most cells "
             "have no focus).\n\n" + _md(q3, cols3))
    # Q4
    L.append("\n### 4. When does the aggregation-like state begin?\n")
    cols4 = ["dataset", "sample", "km_puncta_n_tracks_eligible", "km_puncta_n_event", "km_puncta_km_median_onset_h",
             "km_puncta_cum_incidence_at_6h", "km_puncta_cum_incidence_at_12h", "km_aggregation_like_n_event",
             "km_aggregation_like_cum_incidence_at_6h", "km_aggregation_like_cum_incidence_at_12h", "km_aggregation_like_t_end_h"]
    L.append("KM with delayed entry (05; at risk from the persistent expression onset). Medians are NA when the cumulative "
             "incidence stays < 0.5.\n\n" + _md(P[P.sample_role != "no_fp_control"] if len(P) else P, cols4))
    if len(tr):
        ev_on = tr[(tr.aggregation_onset_status == "event") & (tr.sample_role != "no_fp_control")].groupby(
            ["dataset", "sample"]).time_to_aggregation_onset_h.agg(["size", "median"])
        L.append("\nObserved aggregation-like onsets (events only; time since track start): "
                 + "; ".join(f"{d} {s}: n = {int(v['size'])}, median {v['median']:.1f} h" for (d, s), v in ev_on.iterrows()) + ".\n")
    # Q5
    L.append("\n### 5. Does the phenotype depend on the amount of protein?\n")
    cols5 = ["dataset", "sample", "spearman_log10expr_vs_aggregation_index", "x50_log10", "x50_ci_lo", "x50_ci_hi", "puncta_fit_status",
             "x50_in_data_range"]
    L.append("From 05 (one value per track; logistic x50 = log10 expression with P(puncta) = 0.5, only with enough positive and "
             "negative tracks). Cross-correlation of first differences (lag_xcorr.csv) asks whether expression changes precede "
             "aggregation-index changes within a track:\n\n" + _md(P[P.sample_role != "no_fp_control"] if len(P) else P, cols5))
    if len(xc):
        pk = xc.drop_duplicates(["dataset", "well", "pair"])
        L.append("\n" + _md(_order(cfg, pk), ["dataset", "sample", "pair", "lag0_mean_r", "peak_lag_frames", "peak_mean_r",
                                              "peak_abs_lag_ge2_frames", "peak_abs_lag_ge2_mean_r", "peak_abs_lag_ge2_ci_lo",
                                              "peak_abs_lag_ge2_ci_hi"]))
        L.append("\nInterpretation guard: a negative lag-0 r between d log10(mean_bc) and d cv / d aggregation_index is expected from "
                 "measurement coupling (cv = SD/mean; frame-to-frame intensity noise moves both), and first-differencing turns a "
                 "lag-0 coupling into an opposite-sign peak at lag +-1. Only peaks at |lag| >= 2 frames whose CI excludes 0 would "
                 "suggest that expression changes lead (positive lag) or follow (negative lag) aggregation-index changes.\n")
        x0 = xc[xc.lag_frames == 0]
        L.append("\nn tracks with a defined lag-0 correlation: " + "; ".join(
            f"{r.dataset} {r['sample']} {r.pair.split('__')[1]}: {int(r.n_tracks)}" for _, r in x0.iterrows()) + ".\n")
    # Q6 + Q9 landmark
    L.append("\n### 6/9. Morphology and growth after onset: aggregation-like vs non-aggregating cells (landmark analysis)\n")
    if len(lm):
        d = lm[(lm.group == "difference_pos_minus_neg")]
        L.append("Mean(positive) - mean(negative) over the next H h for cells present and expressing at L (field-bootstrap CI; "
                 "expression-matched difference re-weights the negative group to the positive group's expression). Small "
                 "n_positive -> unstable.\n\n")
        d = d[d.sample_role != "no_fp_control"]
        rowsL = []
        for (ds_, smp_, Lh, ep), h in d.groupby(["dataset", "sample", "landmark_h", "endpoint"], sort=False):
            h = h.set_index("outcome")
            rr = dict(dataset=ds_, sample=smp_, L_h=Lh, status=ep)
            if "continued" in h.index:
                rr["n_pos/neg"] = f"{int(h.loc['continued', 'n_positive'])}/{int(h.loc['continued', 'n_negative'])}"
            for oc, nm in (("d_area_um2", "d_area_um2"), ("d_aspect_ratio", "d_aspect_ratio"), ("n_bud_events", "bud_events"),
                           ("continued", "continued")):
                if oc in h.index:
                    x = h.loc[oc]
                    rr[nm] = f"{_fmt(x.diff_mean, 3)} [{_fmt(x.diff_mean_ci_lo, 3)}, {_fmt(x.diff_mean_ci_hi, 3)}] m {_fmt(x.diff_mean_expression_matched, 3)}"
            rowsL.append(rr)
        dl = pd.DataFrame(rowsL)
        L.append("Cells: positive - negative mean [field-bootstrap CI] m expression-matched difference; d_area in um^2, "
                 "bud_events = candidate events per track in the horizon, continued = fraction still tracked.\n\n")
        L.append(_md(dl, list(dl.columns)) if len(dl) else "_(no rows)_\n")
    else:
        L.append("_(no landmark rows)_\n")
    # Q7
    L.append("\n### 7. Area, shape and growth differences between samples\n")
    cols7 = ["dataset", "sample", "growth_rate_log2_per_h", "doubling_time_h", "growth_rate_rel_vector",
             "growth_rate_common_window_rel_vector", "candidate_events_per_cell_hour", "late_frac_elongated",
             "late_frac_elongated_rel_vector", "late_frac_elongated_rel_vector_ci_lo", "late_frac_elongated_rel_vector_ci_hi",
             "late_median_circularity_rel_vector", "late_window_vs_vector_h"]
    L.append("Growth from 06 (population counts; common-window rate is the comparable one). Late-window morphology relative to "
             "the Vector control over the same time bins.\n\n" + _md(P, cols7))
    # Q8
    L.append("\n### 8. Within-PolyX cell-to-cell heterogeneity\n")
    if len(het):
        hh = het[~het.low_n]
        q8 = hh.groupby(["dataset", "sample", "well"]).agg(n_bins=("time_bin", "size"), median_robust_cv_mean_bc=("robust_cv_mean_bc", "median"),
                                                           median_sd_log10_mean_bc=("sd_log10_mean_bc", "median"),
                                                           median_sd_aggregation_index=("sd_aggregation_index", "median"),
                                                           max_frac_aggregation_like=("frac_aggregation_like", "max")).reset_index()
        L.append("Median over time bins (bins with >= min cells) of the per-bin spread among expressing cells (heterogeneity.csv "
                 "has per-bin values and CIs).\n\n" + _md(_order(cfg, q8), list(q8.columns)))
    fi = R.get("fi")
    if fi is not None and len(fi) and "median_het_cv_threshold" in fi:
        fw = fi.groupby(["dataset", "sample", "well"])[[c for c in fi.columns if c.startswith("median_") or c == "frac_heterogeneity_flag"]].median().reset_index()
        L.append("\nHeterogeneity-state sensitivity: FP-matched thresholds actually applied to each well's expressing cells "
                 "(median over fields). Where the FP control is itself very heterogeneous at the well's expression level (dim "
                 "cells: background noise and a concentrated-signal FP subpopulation inflate cv/top5 quantiles), the "
                 "heterogeneity onset is insensitive -> a ~0 flag fraction means 'not more heterogeneous than FP at matched "
                 "expression', not 'homogeneous'.\n\n" + _md(_order(cfg, fw), list(fw.columns)))
    # Q10
    L.append("\n### 10. Common GFP / RFP trends (ranks only)\n")
    L.append("Spearman across the PolyX shared by both datasets (n = number of PolyX; correlations across PolyX are legitimate, "
             "but with n < " + str(T["concordance_min_n"]) + " they are not interpretable). Note the RFP bright-field contains "
             "mScarlet bleed-through (RFP masks partly fluorescence-driven).\n\n" + _md(C, ["metric", "n_polyx", "polyx", "spearman_rho",
                                                                                           "p_value_across_polyx", "note"]))
    # ordering
    L.append("\n## Event ordering (event_ordering.csv)\n")
    if len(op):
        o = op
        L.append(_md(o[o.in_chain.astype(bool)], ["dataset", "sample", "event_a", "event_b", "n_tracks_eligible", "n_both_event",
                                                  "median_lag_h", "median_lag_ci_lo", "median_lag_ci_hi", "frac_consistent",
                                                  "frac_consistent_ci_lo", "frac_consistent_ci_hi", "n_determinable_incl_censoring",
                                                  "frac_consistent_incl_censoring"]))
        L.append("\nMost expressing tracks are already expressing at their first frame (expression left-censored), so pairs with "
                 "expression rarely have two observed events.\n")
    L.append("\n## Caveats carried from upstream modules\n"
             "* RFP bright-field contains mScarlet bleed-through -> RFP masks are partly fluorescence-driven (bias towards "
             "bright cells, especially late).\n"
             f"* In dense regions some out-of-focus / second-layer cells are not masked even inside the reliable window: see the "
             f"`unseg_ok` subset (frame_unseg_fluor_frac <= {a['max_unseg_fluor_frac_sensitivity']}) in sample_time_summary.csv.\n"
             "* Split/bud counts include segmentation flicker even after the parent_confidence / child-length filters -> "
             "'candidate events'.\n"
             "* Foci detection is insensitive to dim puncta (< ~1x cytoplasm brightness); aggregation_index medians are 0 in every "
             "well because most cells have no detected focus.\n"
             "* Reliable windows differ between wells (fast-growing wells become confluent earlier): whole-window quantities "
             "(AUC, cum_incidence_end, growth over the full window) are not directly comparable; use the fixed / time-matched "
             "columns.\n")
    write_text("\n".join(L), outp(cfg, "timeseries_report.md"))


# ============================================================================ self-test
def selftest(cfg, log):
    """Vectorised slope / AUC == analysis_common.slope_per_h / auc_h on random tracks of the first per-well result."""
    fs = sorted(glob.glob(outp(cfg, "per_well", "*_tracks.parquet")))
    if not fs:
        return
    ds, well = os.path.basename(fs[0]).split("_")[:2]
    smp = common.load_samples(cfg)
    log.info(f"selftest on {ds} {well}")
    ff = well_fields(cfg, ds, well, None, False, log)[:1]
    df, _ = read_well(cfg, ds, well, ff, het_thresholds(cfg), log)
    gr = df[df.analysis_grade & df.track_id.notna()].sort_values(["track_id", "timepoint"])
    ids = gr.groupby("track_id").size()
    ids = ids[ids >= 8].index.to_numpy()[:200]
    g = gr[gr.track_id.isin(ids)]
    t0 = g.groupby("track_id").time_h.first()
    worst = 0.0
    for mtr in ["mean_bc", "area_um2", "aspect_ratio"]:
        st = metric_stats(g, mtr, t0)
        for tid in ids[:60]:
            t = g[g.track_id == tid]
            s1, a1 = ac.slope_per_h(t.time_h, t[mtr]), ac.auc_h(t.time_h, t[mtr])
            s2, a2 = st.loc[tid, f"{mtr}_slope_per_h"], st.loc[tid, f"{mtr}_auc_h"]
            worst = max(worst, abs(s1 - s2) / (abs(s1) + 1e-9) if np.isfinite(s1) else 0, abs(a1 - a2) / (abs(a1) + 1e-9))
    log.info(f"selftest: max relative difference vectorised vs analysis_common = {worst:.2e}")
    assert worst < 1e-6, worst


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+")
    ap.add_argument("--wells", nargs="+")
    ap.add_argument("--fields", nargs="+", type=int)
    ap.add_argument("--pilot", action="store_true", help="segqc.pilot_wells x segqc.pilot_fields")
    ap.add_argument("--include-incomplete", action="store_true", help="also use incomplete 04 feature fields (dev only)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--n-boot", type=int, default=None, help="override analysis.n_boot (quick tests)")
    ap.add_argument("--combine-only", action="store_true")
    ap.add_argument("--selftest", action="store_true", help="check vectorised slope/AUC against analysis_common")
    ap.add_argument("--config")
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger(SCRIPT, cfg)
    n_boot = int(args.n_boot or ac.acfg(cfg)["n_boot"])
    t0 = time.time()
    log.info(f"start {' '.join(sys.argv[1:])} (n_boot {n_boot})")
    if not args.combine_only:
        sel, fields = M06.selection(cfg, args)
        hthr = het_thresholds(cfg)
        mon = pd.read_parquet(os.path.join(cfg["output_dir"], "06_morphology", "morph_onsets.parquet"),
                              columns=["dataset", "well", "track_id", "criterion", "status", "onset_time_h"],
                              filters=[("criterion", "==", tcfg(cfg)["morph_onset_criterion"])])   # 1/3 of the rows (memory)
        smp = common.load_samples(cfg)
        for ds, wells in sel.items():
            for well in wells:
                role = smp[(smp.dataset == ds) & (smp.well == well)].sample_role.iloc[0]
                if role == "empty_well":
                    log.info(f"{ds} {well}: empty (None) well -> skipped (no cells)")
                    continue
                ff = well_fields(cfg, ds, well, fields, args.include_incomplete, log)
                if not ff:
                    log.info(f"{ds} {well}: no usable fields")
                    continue
                try:
                    process_well(cfg, ds, well, ff, hthr, mon, n_boot, args.overwrite, log)
                except Exception as e:  # keep going with other wells; error is logged
                    log.exception(f"{ds} {well}: FAILED: {e}")
    combine(cfg, n_boot, log, args)
    if args.selftest:
        selftest(cfg, log)
    try:
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    except Exception:
        rss = float("nan")
    log.info(f"finished in {(time.time() - t0) / 60:.1f} min; peak RSS {rss:.0f} MB")


if __name__ == "__main__":
    main()
