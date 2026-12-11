#!/usr/bin/env python
"""STEP 10 — segmentation QC (PIPELINE_SPEC §3.4).  Analysis env:
  python 10_segmentation_qc.py [--datasets GFP RFP] [--wells B1 C1]
         [--fields 1 5] [--pilot] [--include-incomplete] [--workers N]
         [--steps stats table reliability sample plots modelfig report] [--overwrite]
  Fast per-frame reliability table for ALL complete well-fields (no PNGs; re-run after 02 finishes):
  python 10_segmentation_qc.py --reliability-only [--workers 4]
  --pilot = segqc.pilot_wells x segqc.pilot_fields.  Well-fields whose masks are not finished are skipped
  (segqc.skip_incomplete_well_fields) unless --include-incomplete.

Inputs (read-only): 02_segmentation/masks/{DS}/{well}/f{FF}/t{TTT}.tif (whatever exists -- the
well-fields are discovered from the mask folders, so the script can run while 02 is still writing),
02_segmentation/seg_log_{DS}.csv, 00_inventory/frame_times_{DS}.csv, and the raw BF + quant channel
of the *sampled* frames only.  Parameters: cfg['qc'] (area / edge / confluency thresholds) and
cfg['segqc'] (sampling, display, heuristics).

Steps
  stats    per-object area, edge contact, pixel convex-hull solidity and centroid for every existing
           mask; cached per well-field in 10_qc/segmentation/cache/objstats_{DS}_{well}_fFF.npz and
           recomputed only for new / modified masks (mtime) unless --overwrite.
  table    10_qc/segmentation_qc_summary.csv  (one row per frame of each discovered well-field)
           10_qc/segmentation/segqc_by_well_timebin.csv (per dataset x well x field x time bin)
  reliability  10_qc/segmentation/frame_reliability_{DS}.csv: per frame (join keys dataset, well, field,
           timepoint) frame_qc / frame_reliable / window_fail / first_unreliable_tp / in_reliable_window for
           03 / 04 / 05-07.  Unfiltered runs rewrite it; --pilot/--wells/--fields runs replace only their own
           well-fields.  --reliability-only = steps stats + reliability with 'lite' stats (area/edge + BF
           texture; ~0.06 vs 0.2-0.3 s/frame; frac_irregular NaN so frame_qc lacks 'many_irregular', stats_level='lite';
           in_reliable_window is identical) and without touching the summary CSV / report / PNGs.
  sample   seeded stratified sample (dataset x well x early/mid/late; one rng per stratum):
           10_qc/segmentation/frames/{key}.png  (BF+outlines | label mask | fluorescence+outlines, and a
           zoomed crop row), crops/{key}_crop.png (BF raw | BF + numbered outlines, for manual error
           counting), contact_sheet_{DS}.png, sampled_frames.csv.  Existing PNGs are kept unless --overwrite.
  plots    area distributions (um2) per well x time bin, median area / cells per field / confluency /
           object-flag fractions vs time, frame-status heat map.
  modelfig model_comparison_SC100_vs_cyto3.png from the masks written by 10b_segqc_model_comparison.py.
  report   10_qc/segmentation_qc.md.  Embeds the manual visual assessment, which cannot be automated:
           10_qc/segmentation/manual_error_counts.csv (object-by-object counts in crops) and
           10_qc/segmentation/manual_verdict.md (written after looking at the PNGs).
Aggregated outputs (tables, plots, contact sheets, report) are cheap and are rebuilt on every run.
Only BF drives segmentation; fluorescence panels are display only.  Puncta/foci are not assessed here.
"""
import os
import sys
import json
import zlib
import argparse

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

SCRIPT = "10_segmentation_qc"
STEPS = ["stats", "table", "reliability", "sample", "plots", "modelfig", "report"]
OBJ_KEYS = ["label", "area", "edge", "solidity", "cy", "cx"]
# 'full' = 1.0 for complete per-frame stats, 0.0 for the lite stats of --reliability-only (no solidity / centroid /
# fluorescence capture / focus); caches written before this key existed are full (read as 1.0).
FRAME_KEYS = ["mtime", "npix", "bf_median", "bf_textured_frac", "unseg_texture_frac", "bf_focus_var_lap",
              "fl_in_mask_frac", "fl_signal_frac", "full"]
CACHE_VERSION = 3  # bump when the cached quantities change -> full recompute
# per-frame reliability table (join keys dataset, well, field, timepoint) for 03 / 04 / 05-07
RELIABILITY_COLS = ["dataset", "well", "field", "timepoint", "sample", "sample_role", "time_min", "time_h",
                    "frame_usable", "mask_exists", "n_objects", "confluency", "above_confluency_flag",
                    "unseg_texture_frac", "count_change_vs_prev", "count_drop", "window_fail", "frame_qc",
                    "frame_reliable", "first_unreliable_tp", "first_unreliable_reason", "in_reliable_window",
                    "stats_level"]
TEX_KEYS = ["bf_texture_downsample", "bf_texture_bg_sigma_px", "bf_texture_energy_sigma_px",
            "bf_texture_threshold", "bf_texture_far_px", "fl_signal_k_mad", "fl_bg_exclude_px",
            "fl_min_signal_frac"]

# display colours (RGB) for outline categories on BF
CAT_NAMES = ["ok", "tiny", "huge", "irregular"]
CAT_RGB = np.array([[255, 215, 0], [255, 40, 40], [255, 0, 255], [255, 140, 0]], np.uint8)
BOX_RGB = (0, 230, 255)
# chart palette (dataviz reference instance): categorical slots, ordinal blue ramp, status, ink
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
ORDINAL = ["#86b6ef", "#2a78d6", "#104281", "#0d366b"]
STATUS = {"good": "#0ca30c", "warning": "#fab219", "serious": "#ec835a", "critical": "#d03b3b"}
INK = {"primary": "#0b0b0b", "secondary": "#52514e", "muted": "#898781", "grid": "#e1e0d9",
       "axis": "#c3c2b7", "surface": "#fcfcfb"}


# ----------------------------------------------------------------------------- small IO helpers
def atomic_bytes(path, data):
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)


def atomic_png(path, rgb):
    import cv2
    ok, buf = cv2.imencode(".png", cv2.cvtColor(np.ascontiguousarray(rgb), cv2.COLOR_RGB2BGR))
    if not ok:
        raise RuntimeError(f"png encode failed: {path}")
    atomic_bytes(path, buf.tobytes())


def atomic_fig(fig, path, dpi=110):
    tmp = path + ".tmp"
    fig.savefig(tmp, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    os.replace(tmp, path)


def atomic_csv(df, path):
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def atomic_text(path, text):
    atomic_bytes(path, text.encode("utf-8"))


def frame_key(ds, well, field, tp):
    return f"{ds}_{well}_f{int(field):02d}_t{int(tp):03d}"


def well_sort_key(w):
    r, c = common.parse_well(w)
    return (r, c)


# ----------------------------------------------------------------------------- discovery / inputs
def discover_well_fields(cfg, datasets, wells, fields):
    """(ds, well, field) with at least one finished mask file (tmp files ignored)."""
    root = os.path.join(cfg["output_dir"], "02_segmentation", "masks")
    out = []
    for ds in datasets:
        d = os.path.join(root, ds)
        if not os.path.isdir(d):
            continue
        ws = []
        for w in os.listdir(d):
            try:
                common.parse_well(w)
                ws.append(w)
            except (ValueError, IndexError):
                continue
        for w in sorted(ws, key=well_sort_key):
            if wells and w not in wells:
                continue
            for fd in sorted(os.listdir(os.path.join(d, w))):
                if not (fd.startswith("f") and fd[1:].isdigit()):
                    continue
                f = int(fd[1:])
                if fields and f not in fields:
                    continue
                names = os.listdir(os.path.join(d, w, fd))
                if any(n.endswith(".tif") and ".tmp" not in n for n in names):
                    out.append((ds, w, f))
    return out


def drop_incomplete_well_fields(cfg, wfs, log):
    """Keep (ds, well, field) only when every usable frame has a finished mask (02 may still be writing)."""
    keep, usable = [], {}
    for ds, w, f in wfs:
        if ds not in usable:
            ft = common.load_frame_times(cfg, ds)
            usable[ds] = ft[ft.frame_usable].groupby(["well", "field"]).size().to_dict()
        mdir = os.path.dirname(common.mask_path(cfg, ds, w, f, 0))
        n = sum(1 for n in os.listdir(mdir) if n.endswith(".tif") and ".tmp" not in n)
        need = usable[ds].get((w, int(f)), 0)
        if n >= need:
            keep.append((ds, w, f))
        else:
            log.info(f"skip incomplete {ds}:{w}:f{f} ({n}/{need} masks; --include-incomplete to use it)")
    return keep


def load_seg_log(cfg, ds):
    p = os.path.join(cfg["output_dir"], "02_segmentation", f"seg_log_{ds}.csv")
    cols = ["dataset", "well", "field", "timepoint", "status", "n_cells"]
    if not os.path.exists(p):
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(p, on_bad_lines="skip")  # file may be appended concurrently by 02
    df = df.dropna(subset=["status"])
    df["field"] = df["field"].astype(int)
    df["timepoint"] = df["timepoint"].astype(int)
    df = df.drop_duplicates(["well", "field", "timepoint"], keep="last")
    return df[cols]


def assign_time_bins(tp, tmax, sc):
    edges = np.asarray(sc["time_bin_edges_frac"], float)
    names = list(sc["time_bin_names"])
    frac = np.asarray(tp, float) / max(1, tmax)
    idx = np.searchsorted(edges[1:-1], frac, side="right")
    return np.array(names, dtype=object)[np.clip(idx, 0, len(names) - 1)]


# ----------------------------------------------------------------------------- per-object stats
def object_stats(mask, edge_margin):
    """Per label: area (px), touches border within edge_margin, pixel convex-hull solidity, centroid."""
    import cv2
    from scipy import ndimage as ndi
    counts = np.bincount(mask.ravel())
    labels = np.flatnonzero(counts)
    labels = labels[labels > 0]
    n = len(labels)
    area = counts[labels].astype(np.int32)
    m = max(1, int(edge_margin))
    border = np.unique(np.concatenate([mask[:m].ravel(), mask[-m:].ravel(),
                                       mask[:, :m].ravel(), mask[:, -m:].ravel()]))
    edge = np.isin(labels, border[border > 0])
    sol = np.full(n, np.nan, np.float32)
    cy = np.zeros(n, np.float32)
    cx = np.zeros(n, np.float32)
    slices = ndi.find_objects(mask)
    for i, lab in enumerate(labels):
        s = slices[lab - 1]
        sub = (mask[s] == lab).astype(np.uint8)
        ys, xs = np.nonzero(sub)
        cy[i] = ys.mean() + s[0].start
        cx[i] = xs.mean() + s[1].start
        cs, _ = cv2.findContours(sub, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        hull = cv2.convexHull(np.vstack(cs))
        canvas = np.zeros_like(sub)
        cv2.fillConvexPoly(canvas, hull, 1)
        sol[i] = area[i] / max(1, int(canvas.sum()))
    return {"label": labels.astype(np.int32), "area": area, "edge": edge, "solidity": sol, "cy": cy, "cx": cx}


def object_stats_lite(mask, edge_margin):
    """Area + edge contact only (what the reliable window and the size flags need); solidity / centroid NaN.
    Skips the per-object contour loop, the slowest part of object_stats."""
    counts = np.bincount(mask.ravel())
    labels = np.flatnonzero(counts)
    labels = labels[labels > 0]
    m = max(1, int(edge_margin))
    border = np.unique(np.concatenate([mask[:m].ravel(), mask[-m:].ravel(),
                                       mask[:, :m].ravel(), mask[:, -m:].ravel()]))
    nan = np.full(len(labels), np.nan, np.float32)
    return {"label": labels.astype(np.int32), "area": counts[labels].astype(np.int32),
            "edge": np.isin(labels, border[border > 0]), "solidity": nan, "cy": nan.copy(), "cx": nan.copy()}


def bf_texture(bf, mask, sc):
    """BF texture metrics on a block-downsampled grid.  Returns (metrics, unsegmented-texture bool map).
    energy = sqrt(Gauss(hp^2)) / median(BF), hp = BF - Gauss(BF).  Medium background is smooth; cells
    (in or out of focus, incl. RFP bleed-through) are textured.  Textured pixels farther than
    bf_texture_far_px from every mask (i.e. beyond the BF halo) are counted as unsegmented."""
    import cv2
    from scipy import ndimage as ndi
    k = int(sc["bf_texture_downsample"])
    n = bf.shape[0] // k
    f = bf[:n * k, :n * k].astype(np.float32)
    d = cv2.resize(f, (n, n), interpolation=cv2.INTER_AREA)
    med = float(np.median(d))
    hp = d - cv2.GaussianBlur(d, (0, 0), float(sc["bf_texture_bg_sigma_px"]))
    e = np.sqrt(cv2.GaussianBlur(hp * hp, (0, 0), float(sc["bf_texture_energy_sigma_px"]))) / max(med, 1.0)
    tex = e > float(sc["bf_texture_threshold"])
    md = mask[k // 2::k, k // 2::k][:n, :n] > 0
    far = (ndi.distance_transform_edt(~md) * k > float(sc["bf_texture_far_px"])) if md.any() else np.ones_like(md)
    unseg = tex & far
    return {"bf_median": med, "bf_textured_frac": float(tex.mean()), "unseg_texture_frac": float(unseg.mean())}, unseg


def fl_capture(fl, mask, sc):
    """Fraction of fluorescent pixels inside masks (2x-binned). Returns (fl_in_mask_frac, fl_signal_frac)."""
    import cv2
    from scipy import ndimage as ndi
    n = fl.shape[0] // 2
    f = cv2.resize(fl[:2 * n, :2 * n].astype(np.float32), (n, n), interpolation=cv2.INTER_AREA)
    md = mask[1::2, 1::2][:n, :n] > 0
    far = ndi.distance_transform_edt(~md) * 2 > float(sc["fl_bg_exclude_px"]) if md.any() else np.ones_like(md)
    bgp = f[far]
    if bgp.size < 0.02 * f.size:  # almost no clean background: fall back to the dimmest 5 %
        bgp = f[f <= np.percentile(f, 5)]
    bg = float(np.median(bgp))
    noise = 1.4826 * float(np.median(np.abs(bgp - bg))) + 1e-6
    sig = f > bg + float(sc["fl_signal_k_mad"]) * noise
    sfrac = float(sig.mean())
    if sfrac < float(sc["fl_min_signal_frac"]):
        return np.nan, sfrac
    return float((sig & md).sum() / sig.sum()), sfrac


def frame_bf_metrics(cfg, ds, well, field, tp, mask, lite=False):
    """lite: BF texture only (the reliable window needs unseg_texture_frac); focus and fluorescence capture NaN."""
    import cv2
    out = {k: np.nan for k in ["bf_median", "bf_textured_frac", "unseg_texture_frac", "bf_focus_var_lap",
                               "fl_in_mask_frac", "fl_signal_frac"]}
    try:
        bf = common.read_channel(cfg, ds, well, field, "bf", tp)
        m, _ = bf_texture(bf, mask, cfg["segqc"])
        out.update(m)
        if not lite:
            out["bf_focus_var_lap"] = float(cv2.Laplacian(bf.astype(np.float32), cv2.CV_32F).var())
    except FileNotFoundError:
        pass
    if lite:
        return out
    try:
        fl = common.read_channel(cfg, ds, well, field, cfg["quant_channel_role"], tp)
        out["fl_in_mask_frac"], out["fl_signal_frac"] = fl_capture(fl, mask, cfg["segqc"])
    except FileNotFoundError:
        pass
    return out


def cache_path(cfg, ds, well, field):
    return common.out_path(cfg, "10_qc", "segmentation", "cache", f"objstats_{ds}_{well}_f{int(field):02d}.npz")


def cache_signature(cfg):
    sc = cfg["segqc"]
    return json.dumps({"v": CACHE_VERSION, "edge": cfg["qc"]["edge_margin_px"], **{k: sc[k] for k in TEX_KEYS}},
                      sort_keys=True)


def load_cache(p, signature):
    if not os.path.exists(p):
        return {}
    with np.load(p) as z:
        if "signature" not in z.files or str(z["signature"]) != signature:
            return {}  # older cache version or changed texture parameters -> recompute
        # decompress every array ONCE (each z[k] access on an NpzFile re-reads + inflates the whole member:
        # per-frame access was O(frames x objects), 1.3 s vs 0.02 s per 100-frame well-field)
        arr = {k: z[k] for k in z.files}
    off = arr["offsets"]
    res = {}
    for i, tp in enumerate(arr["tp"]):
        sl = slice(int(off[i]), int(off[i + 1]))
        res[int(tp)] = {**{k: (arr[k][i].item() if k in arr else 1.0) for k in FRAME_KEYS},
                        **{k: arr[k][sl] for k in OBJ_KEYS}}
    return res


def save_cache(p, d, signature):
    tps = sorted(d)
    offsets = np.cumsum([0] + [len(d[t]["label"]) for t in tps]).astype(np.int64)
    arrays = {}
    dtypes = {"label": np.int32, "area": np.int32, "edge": bool, "solidity": np.float32,
              "cy": np.float32, "cx": np.float32}
    for k in OBJ_KEYS:
        arrays[k] = (np.concatenate([np.asarray(d[t][k]) for t in tps]) if tps else np.zeros(0)).astype(dtypes[k])
    for k in FRAME_KEYS:
        arrays[k] = np.array([d[t][k] for t in tps], np.float64)
    tmp = p + ".tmp"
    with open(tmp, "wb") as fh:
        np.savez_compressed(fh, tp=np.array(tps, np.int32), offsets=offsets, signature=np.array(signature), **arrays)
    os.replace(tmp, p)


def _update_one(job):
    """Stats cache of one well-field (runs in the main process or in a pool worker).
    lite=True accepts full or lite cached entries and computes missing ones as lite; lite=False recomputes lite
    entries in full.  reduce=True returns per-frame metrics only (small: used for all-well-field reliability runs)."""
    cfg, (ds, well, field), overwrite, lite, reduce = job
    em = cfg["qc"]["edge_margin_px"]
    sig = cache_signature(cfg)
    cp = cache_path(cfg, ds, well, field)
    cache = {} if overwrite else load_cache(cp, sig)
    mdir = os.path.dirname(common.mask_path(cfg, ds, well, field, 0))
    present = {}
    for n in os.listdir(mdir):
        if n.startswith("t") and n.endswith(".tif") and ".tmp" not in n and n[1:-4].isdigit():
            present[int(n[1:-4])] = os.path.join(mdir, n)
    n_new = 0
    for tp in sorted(present):
        mt = os.path.getmtime(present[tp])
        c = cache.get(tp)
        if c is not None and abs(c["mtime"] - mt) < 1e-3 and (lite or c.get("full", 1.0) >= 1.0):
            continue
        mask = common.read_mask(cfg, ds, well, field, tp)
        o = object_stats_lite(mask, em) if lite else object_stats(mask, em)
        o["mtime"], o["npix"], o["full"] = mt, int(mask.size), 0.0 if lite else 1.0
        o.update(frame_bf_metrics(cfg, ds, well, field, tp, mask, lite=lite))
        cache[tp] = o
        n_new += 1
    n_del = len([t for t in cache if t not in present])
    for tp in [t for t in cache if t not in present]:  # mask deleted/regenerated elsewhere
        del cache[tp]
    msg = None
    if n_new or n_del:
        save_cache(cp, cache, sig)
        msg = (f"stats {ds} {well} f{int(field):02d}: {len(cache)} masks cached ({n_new} new, "
               f"{'lite' if lite else 'full'})")
    if reduce:
        cache = {tp: frame_metrics(o, cfg) for tp, o in cache.items()}
    return (ds, well, field), cache, msg


def update_stats(cfg, wfs, overwrite, log, lite=False, workers=1, reduce=False):
    """Returns {(ds, well, field): {tp: objdict}} for every existing mask ({tp: frame-metrics dict} if reduce).
    workers > 1 -> one well-field per task in a process pool (each worker writes only its own cache file)."""
    out = {}
    jobs = [(cfg, wf, overwrite, lite, reduce) for wf in wfs]
    if int(workers) > 1 and len(jobs) > 1:
        import multiprocessing as mp
        try:
            with mp.get_context("spawn").Pool(int(workers), maxtasksperchild=20) as pool:
                for i, (key, cache, msg) in enumerate(pool.imap_unordered(_update_one, jobs), 1):
                    out[key] = cache
                    if msg:
                        log.info(f"[{i}/{len(jobs)}] {msg}")
            return {wf: out[wf] for wf in wfs}  # keep discovery order
        except Exception as e:  # spawn / pickling problem: finished well-fields are cached, redo the rest serially
            log.warning(f"process pool failed ({e!r}); continuing with 1 worker")
            jobs = [j for j in jobs if j[1] not in out]
    for i, job in enumerate(jobs, 1):
        key, cache, msg = _update_one(job)
        out[key] = cache
        if msg:
            log.info(f"[{i}/{len(jobs)}] {msg}")
    return out


# ----------------------------------------------------------------------------- tables
def frame_metrics(o, cfg):
    qc, sc = cfg["qc"], cfg["segqc"]
    px2 = cfg["pixel_size_um"] ** 2
    a = np.asarray(o["area"], float)
    n = len(a)
    tiny = a < qc["min_cell_area_px"]
    huge = a > qc["max_cell_area_px"]
    full = float(o.get("full", 1.0)) >= 1.0  # lite stats: no solidity -> irregular counts unknown (NaN, not 0)
    irr = np.asarray(o["solidity"]) < sc["solidity_flag"]
    edge = np.asarray(o["edge"], bool)
    fr = (lambda x: float(x.sum()) / n if n else np.nan)
    return dict(n_objects=n, n_tiny=int(tiny.sum()), n_huge=int(huge.sum()), n_edge=int(edge.sum()),
                n_irregular=int(irr.sum()) if full else np.nan, frac_tiny=fr(tiny), frac_huge=fr(huge),
                frac_edge=fr(edge), frac_irregular=fr(irr) if full else np.nan,
                median_area_px=float(np.median(a)) if n else np.nan,
                median_area_um2=float(np.median(a)) * px2 if n else np.nan,
                p05_area_um2=float(np.percentile(a, 5)) * px2 if n else np.nan,
                p95_area_um2=float(np.percentile(a, 95)) * px2 if n else np.nan,
                median_solidity=float(np.nanmedian(o["solidity"])) if (n and full) else np.nan,
                stats_level="full" if full else "lite",
                confluency=float(a.sum()) / o["npix"],
                bf_textured_frac=o.get("bf_textured_frac", np.nan),
                unseg_texture_frac=o.get("unseg_texture_frac", np.nan),
                bf_median=o.get("bf_median", np.nan), bf_focus_var_lap=o.get("bf_focus_var_lap", np.nan),
                fl_in_mask_frac=o.get("fl_in_mask_frac", np.nan), fl_signal_frac=o.get("fl_signal_frac", np.nan))


def build_frame_table(cfg, wfs, stats, datasets):
    qc, sc = cfg["qc"], cfg["segqc"]
    samples = common.load_samples(cfg)[["dataset", "well", "sample", "sample_role"]]
    parts = []
    for ds in datasets:
        these = [(w, f) for (d, w, f) in wfs if d == ds]
        if not these:
            continue
        ft = common.load_frame_times(cfg, ds)
        tmax = int(ft.timepoint.max())
        key = pd.MultiIndex.from_tuples(these, names=["well", "field"])
        ft = ft.set_index(["well", "field"]).loc[lambda x: x.index.isin(key)].reset_index()
        ft = ft[["dataset", "well", "field", "timepoint", "time_min", "frame_usable"]].copy()
        ft["time_h"] = ft["time_min"] / 60.0
        ft["time_bin"] = assign_time_bins(ft.timepoint.values, tmax, sc)
        recs = []
        for (w, f) in these:
            for tp, o in stats[(ds, w, f)].items():
                fm = o if "n_objects" in o else frame_metrics(o, cfg)  # update_stats(reduce=True) gives metrics
                recs.append(dict(dataset=ds, well=w, field=f, timepoint=tp, mask_exists=True, **fm))
        st = pd.DataFrame(recs)
        df = ft.merge(st, on=["dataset", "well", "field", "timepoint"], how="left")
        df["mask_exists"] = df["mask_exists"].eq(True)
        lg = load_seg_log(cfg, ds).rename(columns={"status": "seg_log_status", "n_cells": "n_cells_log"})
        df = df.merge(lg, on=["dataset", "well", "field", "timepoint"], how="left")
        parts.append(df)
    df = pd.concat(parts, ignore_index=True)
    df = df.merge(samples, on=["dataset", "well"], how="left")
    df["above_confluency_flag"] = df["confluency"] > qc["confluency_flag"]
    # temporal consistency: objects/field vs median of the previous `count_drop_window` segmented frames
    df = df.sort_values(["dataset", "well", "field", "timepoint"]).reset_index(drop=True)
    nobj = df["n_objects"].where(df["mask_exists"])
    W = int(sc["count_drop_window"])
    prev = nobj.groupby([df.dataset, df.well, df.field]).transform(
        lambda s: s.shift(1).rolling(W, min_periods=2).median())
    df["count_change_vs_prev"] = nobj / prev.where(prev > 0) - 1
    nmin = int(sc["frame_flag_min_objects"])
    df["count_drop"] = (df["count_change_vs_prev"] < -float(sc["count_drop_fraction"])) & (prev >= nmin)
    df["missed_cells_texture"] = df["unseg_texture_frac"] > float(sc["max_unsegmented_texture_frac"])
    df["log_row_missing"] = df["mask_exists"] & df["seg_log_status"].isna()
    df["log_count_mismatch"] = df["mask_exists"] & df["n_cells_log"].notna() & (df["n_cells_log"] != df["n_objects"])

    def reasons(r):
        if not r.frame_usable:
            return "unusable_frame"
        rs = []
        st = r.seg_log_status
        if isinstance(st, str) and st != "ok":
            rs.append("seg_error")
        if not r.mask_exists:
            rs.append("no_mask")
            return ";".join(rs)
        if r.n_objects == 0:
            rs.append("zero_cells")
        elif r.n_objects < nmin:
            rs.append("few_objects")
        if r.missed_cells_texture:
            rs.append("missed_cells")
        if r.count_drop:
            rs.append("count_drop")
        if r.above_confluency_flag:
            rs.append("confluent")
        if r.n_objects >= nmin:  # fractions of a handful of objects are noise
            if r.frac_tiny > sc["reliable_max_frac_tiny"]:
                rs.append("many_tiny")
            if r.frac_huge > sc["reliable_max_frac_huge"]:
                rs.append("many_huge")
            if r.frac_irregular > sc["reliable_max_frac_irregular"]:
                rs.append("many_irregular")
        return ";".join(rs) if rs else "ok"
    df["frame_qc"] = [reasons(r) for r in df.itertuples()]
    df["frame_reliable"] = df["frame_qc"] == "ok"
    df = add_reliable_window(df, cfg)
    df["well_col"] = [common.parse_well(w)[1] for w in df.well]
    df = df.sort_values(["dataset", "well_col", "field", "timepoint"]).drop(columns="well_col")
    cols = ["dataset", "well", "sample", "sample_role", "field", "timepoint", "time_min", "time_h", "time_bin",
            "frame_usable", "mask_exists", "seg_log_status", "n_cells_log", "log_row_missing", "log_count_mismatch",
            "n_objects", "n_tiny", "n_huge", "n_edge", "n_irregular", "frac_tiny", "frac_huge", "frac_edge",
            "frac_irregular", "median_area_px", "median_area_um2", "p05_area_um2", "p95_area_um2",
            "median_solidity", "confluency", "above_confluency_flag", "bf_textured_frac", "unseg_texture_frac",
            "missed_cells_texture", "count_change_vs_prev", "count_drop", "fl_in_mask_frac", "fl_signal_frac",
            "bf_median", "bf_focus_var_lap", "frame_qc", "frame_reliable", "window_fail",
            "first_unreliable_tp", "first_unreliable_reason", "in_reliable_window", "stats_level"]
    return df[cols].reset_index(drop=True)


def write_frame_reliability(cfg, ft, replace_all, log):
    """10_qc/segmentation/frame_reliability_{DS}.csv: one row per frame of every processed well-field, join keys
    (dataset, well, field, timepoint).  replace_all (unfiltered run) rewrites the file; a filtered run (--pilot /
    --wells / --fields) replaces only the rows of its own well-fields and keeps the others."""
    paths = []
    for ds, g in ft.groupby("dataset", sort=False):
        new = g[RELIABILITY_COLS].copy()
        p = common.out_path(cfg, "10_qc", "segmentation", f"frame_reliability_{ds}.csv")
        if not replace_all and os.path.exists(p):
            old = pd.read_csv(p, keep_default_na=False, na_values=[""])
            done = pd.MultiIndex.from_frame(new[["well", "field"]].drop_duplicates())
            old = old[~pd.MultiIndex.from_frame(old[["well", "field"]]).isin(done)]
            for c in ["frame_usable", "mask_exists", "above_confluency_flag", "count_drop", "window_fail",
                      "frame_reliable", "in_reliable_window"]:
                old[c] = old[c].astype(str).str.lower().eq("true")
            new = pd.concat([old, new], ignore_index=True)
        new["_r"], new["_c"] = zip(*[common.parse_well(w) for w in new.well])
        new = new.sort_values(["_r", "_c", "field", "timepoint"]).drop(columns=["_r", "_c"])
        atomic_csv(new, p)
        nwf = new.groupby(["well", "field"]).ngroups
        n_lite = int(new.stats_level.eq("lite").sum())
        log.info(f"reliability {ds}: {len(new)} frames of {nwf} well-fields ({int(new.in_reliable_window.sum())} in "
                 f"reliable window; {n_lite} frames with lite stats) -> {p}")
        paths.append(p)
    return paths


def add_reliable_window(df, cfg):
    """Latched per-well-field reliability window (segqc.window_*).  A frame 'fails' when mask confluency >
    qc.confluency_flag, or unsegmented BF texture > window_max_unseg_texture_frac, or (optionally) an
    object-count drop.  The window ends at the first frame where failures hold in >= persist_k of
    persist_w consecutive segmented frames; every later frame is outside the window even if the per-frame
    metrics recover (in a multilayer carpet cellpose segments fewer cells, so mask confluency falls again).
    Empty-well (sample_role empty_well) fields have no window.  Missing masks / blank frames are skipped
    (they neither fail nor break the persistence run)."""
    sc, qc = cfg["segqc"], cfg["qc"]
    k, w = int(sc["window_persist_k"]), int(sc["window_persist_w"])
    # window-specific confluency cut (segqc.window_confluency_flag, default qc.confluency_flag); qc.confluency_flag
    # itself stays the descriptive per-frame flag (and is part of the 04 feature signature)
    conf_cut = float(sc.get("window_confluency_flag", qc["confluency_flag"]))
    fail_conf = (df["confluency"] > conf_cut).to_numpy()
    fail_tex = (df["unseg_texture_frac"] > float(sc["window_max_unseg_texture_frac"])).to_numpy()
    fail_drop = (df["count_drop"].fillna(False).astype(bool) & bool(sc["window_use_count_drop"])).to_numpy()
    seg = (df["mask_exists"] & df["frame_usable"]).to_numpy(bool)
    fail = seg & (fail_conf | fail_tex | fail_drop)
    reason = np.where(fail_conf, "confluency", np.where(fail_tex, "unsegmented_texture",
                                                          np.where(fail_drop, "count_drop", "")))
    df["window_fail"] = fail
    first = np.full(len(df), np.nan)
    why_all = np.full(len(df), "", dtype=object)
    for _, g in df[seg].groupby(["dataset", "well", "field"], sort=False):
        g = g.sort_values("timepoint")
        pos = df.index.get_indexer(g.index)
        if (g["sample_role"] == "empty_well").all():
            ftp, why = int(g.timepoint.min()), "empty_well"
        else:
            b = fail[pos]
            hit = [i for i in range(len(b)) if b[i] and b[i:i + w].sum() >= k]
            if not hit:
                continue
            i = hit[0]
            ftp = int(g.timepoint.iloc[i])
            win = pos[i:i + w][b[i:i + w]]
            why = "+".join(sorted(set(r for r in reason[win] if r)))
        allpos = np.flatnonzero(((df.dataset == g.dataset.iloc[0]) & (df.well == g.well.iloc[0])
                                 & (df.field == g.field.iloc[0])).to_numpy())
        first[allpos] = ftp
        why_all[allpos] = why
    df["first_unreliable_tp"] = first
    df["first_unreliable_reason"] = why_all
    df["in_reliable_window"] = seg & (np.isnan(first) | (df["timepoint"].to_numpy() < first))
    return df


def doubling_time_h(t_h, n):
    ok = np.isfinite(t_h) & (np.asarray(n, float) > 0)
    if ok.sum() < 5:
        return np.nan
    slope = np.polyfit(np.asarray(t_h)[ok], np.log2(np.asarray(n, float)[ok]), 1)[0]
    return float(1.0 / slope) if slope > 1e-6 else np.inf


def build_well_timebin_table(cfg, ft, stats):
    qc, sc = cfg["qc"], cfg["segqc"]
    px2 = cfg["pixel_size_um"] ** 2
    rows = []
    for (ds, well, field, tb), g in ft.groupby(["dataset", "well", "field", "time_bin"], sort=False):
        gm = g[g.mask_exists]
        objs = [stats[(ds, well, field)][tp] for tp in gm.timepoint]
        a = np.concatenate([o["area"] for o in objs]) if objs else np.zeros(0)
        e = np.concatenate([o["edge"] for o in objs]) if objs else np.zeros(0, bool)
        s = np.concatenate([o["solidity"] for o in objs]) if objs else np.zeros(0)
        n = len(a)
        conf_tp = gm.loc[gm.above_confluency_flag, "timepoint"]
        rows.append(dict(
            dataset=ds, well=well, sample=g["sample"].iloc[0], sample_role=g["sample_role"].iloc[0], field=field,
            time_bin=tb, tp_min=int(g.timepoint.min()), tp_max=int(g.timepoint.max()),
            time_h_min=round(float(g.time_h.min()), 2), time_h_max=round(float(g.time_h.max()), 2),
            n_frames_usable=int(g.frame_usable.sum()), n_frames_mask=int(len(gm)),
            n_frames_reliable=int(g.frame_reliable.sum()),
            n_frames_in_window=int(g.in_reliable_window.sum()),
            n_frames_zero_cells=int((gm.n_objects == 0).sum()),
            n_frames_seg_error=int(g.frame_qc.str.contains("seg_error").sum()),
            n_frames_confluent=int(gm.above_confluency_flag.sum()),
            first_tp_confluent=int(conf_tp.min()) if len(conf_tp) else np.nan,
            n_frames_missed_cells=int(gm.missed_cells_texture.sum()),
            n_frames_count_drop=int(gm.count_drop.sum()),
            unseg_texture_median=float(gm.unseg_texture_frac.median()) if len(gm) else np.nan,
            unseg_texture_max=float(gm.unseg_texture_frac.max()) if len(gm) else np.nan,
            fl_in_mask_median=float(gm.fl_in_mask_frac.median()) if gm.fl_in_mask_frac.notna().any() else np.nan,
            fl_in_mask_min=float(gm.fl_in_mask_frac.min()) if gm.fl_in_mask_frac.notna().any() else np.nan,
            n_objects_median=float(gm.n_objects.median()) if len(gm) else np.nan,
            n_objects_min=float(gm.n_objects.min()) if len(gm) else np.nan,
            n_objects_max=float(gm.n_objects.max()) if len(gm) else np.nan,
            confluency_median=float(gm.confluency.median()) if len(gm) else np.nan,
            confluency_max=float(gm.confluency.max()) if len(gm) else np.nan,
            apparent_doubling_time_h=doubling_time_h(gm.time_h.values, gm.n_objects.values),
            n_objects_pooled=n,
            frac_tiny=float((a < qc["min_cell_area_px"]).mean()) if n else np.nan,
            frac_huge=float((a > qc["max_cell_area_px"]).mean()) if n else np.nan,
            frac_edge=float(e.mean()) if n else np.nan,
            frac_irregular=float((s < sc["solidity_flag"]).mean()) if n else np.nan,
            area_um2_p05=float(np.percentile(a, 5)) * px2 if n else np.nan,
            area_um2_median=float(np.median(a)) * px2 if n else np.nan,
            area_um2_p95=float(np.percentile(a, 95)) * px2 if n else np.nan))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- sampling
def stratified_sample(cfg, ft, stats):
    sc = cfg["segqc"]
    seed, k = int(sc["random_seed"]), int(sc["frames_per_stratum"])
    cp = int(sc["crop_px"])
    rows = []
    usable = ft[ft.frame_usable]
    for (ds, well, tb), g in usable.groupby(["dataset", "well", "time_bin"], sort=False):
        g = g.sort_values(["field", "timepoint"]).reset_index(drop=True)
        rng = np.random.default_rng([seed, zlib.crc32(f"{ds}|{well}|{tb}".encode())])
        perm = rng.permutation(len(g))  # drawn over ALL usable frames -> stable once masks exist
        picked = [i for i in perm if g.mask_exists.iloc[i]][:k]
        for i in picked:
            r = g.iloc[i]
            o = stats[(ds, well, int(r.field))][int(r.timepoint)]
            H = int(round(np.sqrt(o["npix"])))
            frng = np.random.default_rng([seed, zlib.crc32(frame_key(ds, well, r.field, r.timepoint).encode())])
            cand = np.flatnonzero(~np.asarray(o["edge"], bool))
            if len(cand):
                j = cand[frng.integers(len(cand))]
                y0 = int(np.clip(round(float(o["cy"][j]) - cp / 2), 0, H - cp))
                x0 = int(np.clip(round(float(o["cx"][j]) - cp / 2), 0, H - cp))
            else:
                y0, x0 = (int(v) for v in frng.integers(0, H - cp + 1, size=2))
            rows.append(dict(r[["dataset", "well", "sample", "sample_role", "field", "timepoint", "time_h",
                                "time_bin", "n_objects", "confluency", "unseg_texture_frac", "frac_tiny",
                                "frac_huge", "frac_edge", "frac_irregular", "median_area_um2",
                                "frame_qc"]].to_dict(),
                             crop_y0=y0, crop_x0=x0))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- rendering primitives
def to_u8(img, plo, phi):
    lo, hi = np.percentile(img[::2, ::2], [plo, phi])
    hi = hi if hi > lo else lo + 1
    out = np.clip((img.astype(np.float32) - lo) / (hi - lo), 0, 1)
    return (out * 255).astype(np.uint8), float(lo), float(hi)


def bf_u8(cfg, ds, bf):
    """Display-only BF stretch. segqc.bf_display_transform[ds] == 'log' stretches log(BF) instead of BF, so
    the ~10x brighter mScarlet bleed-through in RFP BF does not hide the transmitted-light contrast of
    non-expressing / dim cells.  Returned lo/hi are in raw counts."""
    sc = cfg["segqc"]
    tr = (sc.get("bf_display_transform") or {}).get(ds, "linear")
    if tr == "log":
        u8, lo, hi = to_u8(np.log(np.maximum(bf.astype(np.float32), 1.0)), *sc["bf_display_percentiles"])
        return u8, float(np.exp(lo)), float(np.exp(hi))
    return to_u8(bf, *sc["bf_display_percentiles"])


def down_mask(m, size):
    step = m.shape[0] / size
    idx = (np.arange(size) * step + step / 2).astype(int)
    return m[np.ix_(idx, idx)]


def down_img(u8, size):
    import cv2
    return cv2.resize(u8, (size, size), interpolation=cv2.INTER_AREA)


def zoom_nn(a, z):
    return np.repeat(np.repeat(a, z, axis=0), z, axis=1)


def boundaries(lab):
    b = np.zeros(lab.shape, bool)
    d = lab[1:, :] != lab[:-1, :]
    b[1:, :] |= d
    b[:-1, :] |= d
    d = lab[:, 1:] != lab[:, :-1]
    b[:, 1:] |= d
    b[:, :-1] |= d
    return b & (lab > 0)


def category_lut(o, max_label, cfg):
    qc, sc = cfg["qc"], cfg["segqc"]
    lut = np.zeros(max_label + 1, np.uint8)
    a, s, lab = np.asarray(o["area"]), np.asarray(o["solidity"]), np.asarray(o["label"])
    cat = np.zeros(len(lab), np.uint8)
    cat[s < sc["solidity_flag"]] = 3
    cat[a < qc["min_cell_area_px"]] = 1
    cat[a > qc["max_cell_area_px"]] = 2
    lut[lab] = cat
    return lut


def label_colour_lut(max_label, seed):
    import cv2
    rng = np.random.default_rng(seed)
    hsv = np.stack([rng.integers(0, 180, max_label + 1), rng.integers(140, 256, max_label + 1),
                    rng.integers(170, 256, max_label + 1)], axis=1).astype(np.uint8)[None]
    lut = cv2.cvtColor(hsv, cv2.COLOR_HSV2RGB)[0]
    lut[0] = 0
    return lut


def gray_rgb(u8):
    return np.repeat(u8[..., None], 3, axis=2)


def overlay_cat(gray_u8, lab, cat_lut):
    rgb = gray_rgb(gray_u8)
    b = boundaries(lab)
    rgb[b] = CAT_RGB[cat_lut[lab[b]]]
    return rgb


def fl_rgb(u8, ds):
    f = u8.astype(np.float32)
    if ds == "GFP":
        rgb = np.stack([0.30 * f, f, 0.30 * f], axis=2)
    else:
        rgb = np.stack([f, 0.25 * f, f], axis=2)
    return rgb.astype(np.uint8)


def overlay_plain(rgb, lab, colour=(255, 255, 255)):
    rgb = rgb.copy()
    rgb[boundaries(lab)] = colour
    return rgb


def draw_box(rgb, y0, x0, h, w, colour=BOX_RGB, t=2):
    import cv2
    cv2.rectangle(rgb, (int(x0), int(y0)), (int(x0 + w - 1), int(y0 + h - 1)), colour, t)


def header(width, lines, h_line=18, bg=(28, 28, 28)):
    import cv2
    img = np.full((h_line * len(lines) + 8, width, 3), bg, np.uint8)
    for i, t in enumerate(lines):
        cv2.putText(img, t, (6, 4 + h_line * (i + 1) - 5), cv2.FONT_HERSHEY_SIMPLEX, 0.45,
                    (245, 245, 245), 1, cv2.LINE_AA)
    return img


def hstack(panels, gap=4, bg=(28, 28, 28)):
    h = max(p.shape[0] for p in panels)
    out = [np.pad(p, ((0, h - p.shape[0]), (0, 0), (0, 0))) for p in panels]
    sep = np.full((h, gap, 3), bg, np.uint8)
    res = []
    for i, p in enumerate(out):
        if i:
            res.append(sep)
        res.append(p)
    return np.concatenate(res, axis=1)


def vstack(panels, gap=4, bg=(28, 28, 28)):
    w = max(p.shape[1] for p in panels)
    out = [np.pad(p, ((0, 0), (0, w - p.shape[1]), (0, 0)), constant_values=bg[0]) for p in panels]
    sep = np.full((gap, w, 3), bg, np.uint8)
    res = []
    for i, p in enumerate(out):
        if i:
            res.append(sep)
        res.append(p)
    return np.concatenate(res, axis=0)


def put_numbers(rgb, pts, z, colour=(0, 230, 255)):
    import cv2
    for i, (y, x) in enumerate(pts, 1):
        cv2.putText(rgb, str(i), (int(x * z) - 6, int(y * z) + 5), cv2.FONT_HERSHEY_SIMPLEX, 0.42,
                    colour, 1, cv2.LINE_AA)


# ----------------------------------------------------------------------------- sampled-frame figures
def render_sample(cfg, rec, o, overwrite, log):
    import cv2
    from scipy.stats import spearmanr
    sc, qc = cfg["segqc"], cfg["qc"]
    ds, well, field, tp = rec["dataset"], rec["well"], int(rec["field"]), int(rec["timepoint"])
    key = frame_key(ds, well, field, tp)
    fpng = common.out_path(cfg, "10_qc", "segmentation", "frames", f"{key}.png")
    cpng = common.out_path(cfg, "10_qc", "segmentation", "crops", f"{key}_crop.png")
    mask = common.read_mask(cfg, ds, well, field, tp)
    bf = common.read_channel(cfg, ds, well, field, "bf", tp)
    qrole = cfg["quant_channel_role"]
    fl = common.read_channel(cfg, ds, well, field, qrole, tp)
    lab = np.asarray(o["label"])
    # --- quantitative extras for the sampled frame
    area = np.bincount(mask.ravel(), minlength=int(mask.max()) + 1).astype(float)
    ok = lab[np.asarray(o["area"]) >= qc["min_cell_area_px"]]
    extras = dict(bf_focus_var_lap=float(cv2.Laplacian(bf.astype(np.float32), cv2.CV_32F).var()))
    if len(ok) >= 10:
        bfm = np.bincount(mask.ravel(), weights=bf.ravel().astype(float), minlength=len(area))[ok] / area[ok]
        flm = np.bincount(mask.ravel(), weights=fl.ravel().astype(float), minlength=len(area))[ok] / area[ok]
        extras["rho_cell_bf_vs_fl"] = float(spearmanr(bfm, flm).statistic)
        bgv = bf[mask == 0]
        extras["bf_cell_over_bg"] = float(np.median(bfm) / np.median(bgv)) if bgv.size else np.nan
    else:
        extras["rho_cell_bf_vs_fl"] = np.nan
        extras["bf_cell_over_bg"] = np.nan
    y0, x0, cp, z = int(rec["crop_y0"]), int(rec["crop_x0"]), int(sc["crop_px"]), int(sc["crop_zoom"])
    in_crop = (np.asarray(o["cy"]) >= y0) & (np.asarray(o["cy"]) < y0 + cp) & \
              (np.asarray(o["cx"]) >= x0) & (np.asarray(o["cx"]) < x0 + cp)
    extras["n_objects_centroid_in_crop"] = int(in_crop.sum())
    extras["frame_png"] = os.path.relpath(fpng, cfg["output_dir"])
    extras["crop_png"] = os.path.relpath(cpng, cfg["output_dir"])
    if os.path.exists(fpng) and os.path.exists(cpng) and not overwrite:
        return extras
    ov = int(sc["overview_px"])
    s = ov / mask.shape[0]
    bf8, blo, bhi = bf_u8(cfg, ds, bf)
    fl8, flo, fhi = to_u8(fl, *sc["fl_display_percentiles"])
    mx = int(mask.max())
    clut = category_lut(o, mx, cfg)
    llut = label_colour_lut(mx, int(sc["random_seed"]))
    lab_s = down_mask(mask, ov)
    A = overlay_cat(down_img(bf8, ov), lab_s, clut)
    B = llut[lab_s]
    _, unseg = bf_texture(bf, mask, sc)  # textured BF far from any mask -> likely missed cells
    un_s = down_mask(unseg.astype(np.uint8), ov) if unseg.shape[0] != ov else unseg.astype(np.uint8)
    B[(un_s > 0) & (lab_s == 0)] = (150, 20, 20)
    C = overlay_plain(fl_rgb(down_img(fl8, ov), ds), lab_s)
    for P in (A, B, C):
        draw_box(P, y0 * s, x0 * s, cp * s, cp * s)
    labc = zoom_nn(mask[y0:y0 + cp, x0:x0 + cp], z)
    bfc = zoom_nn(bf8[y0:y0 + cp, x0:x0 + cp], z)
    flc = zoom_nn(fl8[y0:y0 + cp, x0:x0 + cp], z)
    D = gray_rgb(bfc)
    E = overlay_cat(bfc, labc, clut)
    F = overlay_plain(fl_rgb(flc, ds), labc)
    ch = common.channel_id(cfg, ds, qrole)
    flag = " > FLAG" if rec["confluency"] > qc["confluency_flag"] else ""
    px2 = cfg["pixel_size_um"] ** 2
    L1 = (f"{ds} {well} [{rec['sample']}] f{field:02d} t{tp:03d} ({rec['time_h']:.1f} h, {rec['time_bin']}) | "
          f"objects {int(rec['n_objects'])} | confluency {rec['confluency']:.3f}{flag} | tiny {rec['frac_tiny']:.1%} "
          f"huge {rec['frac_huge']:.1%} edge {rec['frac_edge']:.1%} irregular {rec['frac_irregular']:.1%} | "
          f"median area {rec['median_area_um2']:.1f} um2")
    L1b = (f"frame_qc: {rec['frame_qc']} | unsegmented textured BF {rec['unseg_texture_frac']:.1%} of field | "
           f"cell BF-vs-fl Spearman rho {extras['rho_cell_bf_vs_fl']:.2f} | BF var(Laplacian) "
           f"{extras['bf_focus_var_lap']:.3g}")
    bft = "log-" if (sc.get("bf_display_transform") or {}).get(ds, "linear") == "log" else ""
    L2 = (f"Top: BF ({bft}stretch p{sc['bf_display_percentiles'][0]}-p{sc['bf_display_percentiles'][1]} = {blo:.0f}-{bhi:.0f}) + "
          f"outlines [yellow ok | red <{qc['min_cell_area_px']} px ({qc['min_cell_area_px'] * px2:.1f} um2) | magenta "
          f">{qc['max_cell_area_px']} px | orange solidity<{sc['solidity_flag']}]")
    L2b = (f"     label mask (dark red = textured BF >{sc['bf_texture_far_px']} px from any mask = likely missed "
           f"cells)  |  {qrole} ch{ch} raw {flo:.0f}-{fhi:.0f} counts + outlines")
    L3 = (f"Bottom: {cp}x{cp} px crop (cyan box, origin y{y0} x{x0}) at {z}x:  BF raw  |  BF + outlines  |  "
          f"fluorescence + outlines")
    top, bot = hstack([A, B, C]), hstack([D, E, F])
    img = vstack([header(max(top.shape[1], bot.shape[1]), [L1, L1b, L2, L2b, L3]), top, bot])
    atomic_png(fpng, img)
    # --- counting crop: BF raw | BF + numbered outlines (numbers at centroids of objects in crop)
    E2 = E.copy()
    idx = np.flatnonzero(in_crop)
    pts = sorted([(float(o["cy"][i]) - y0, float(o["cx"][i]) - x0) for i in idx])
    put_numbers(E2, pts, z)
    H1 = (f"{ds} {well} [{rec['sample']}] f{field:02d} t{tp:03d} ({rec['time_h']:.1f} h, {rec['time_bin']}) "
          f"crop y{y0}:{y0 + cp} x{x0}:{x0 + cp} ({cp * cfg['pixel_size_um']:.0f} um) at {z}x | "
          f"{len(idx)} objects with centroid in crop (numbered)")
    H2 = (f"left: BF raw ({bft}display stretch {blo:.0f}-{bhi:.0f}) | middle: + numbered cellpose outlines (colours as "
          f"frame PNG) | right: {qrole} + outlines (display {flo:.0f}-{fhi:.0f})")
    crop_img = vstack([header(3 * cp * z + 8, [H1, H2]), hstack([D, E2, F])])
    atomic_png(cpng, crop_img)
    log.info(f"rendered {key}")
    return extras


def manual_count_pngs(cfg):
    """Basenames of the PNGs cited in manual_error_counts.csv: evidence for the manual error rates, never deleted
    (a run over more fields redraws every stratum, e.g. pilot 2 fields -> full 9 fields)."""
    p = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "manual_error_counts.csv")
    if not os.path.exists(p):
        return set()
    return set(os.path.basename(str(x)) for x in pd.read_csv(p, usecols=["crop_png"]).crop_png.dropna())


def remove_stale_sample_pngs(cfg, samp, datasets, log):
    """While 02 is still writing masks, strata gain candidate frames and the draw can change; delete this
    script's own frame/crop PNGs that are no longer part of the sample (targeted crops and PNGs cited in
    manual_error_counts.csv are kept)."""
    keep = set(os.path.basename(p) for p in samp.frame_png) | set(os.path.basename(p) for p in samp.crop_png)
    keep |= manual_count_pngs(cfg)
    for sub in ("frames", "crops"):
        d = os.path.join(cfg["output_dir"], "10_qc", "segmentation", sub)
        for n in os.listdir(d):
            if n.endswith(".png") and not n.startswith("targeted_") and n.split("_")[0] in datasets and n not in keep:
                os.remove(os.path.join(d, n))
                log.info(f"removed stale sample PNG {sub}/{n}")


def remove_stale_dense_crops(cfg, tc, datasets, log):
    """random_dense crops are redrawn when the candidate pool changes (new well-fields); drop old draws."""
    keep = set(os.path.basename(p) for p in tc.crop_png) if len(tc) else set()
    keep |= manual_count_pngs(cfg)
    d = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "crops")
    for n in os.listdir(d):
        parts = n.split("_")
        if n.startswith("randdense_") and n.endswith(".png") and len(parts) > 1 and parts[1] in datasets \
                and n not in keep:
            os.remove(os.path.join(d, n))
            log.info(f"removed stale dense crop crops/{n}")


def render_crop_png(cfg, o, ds, well, field, tp, y0, x0, path, title):
    """BF raw | BF + numbered outlines | quant fl + outlines for one crop (manual counting / documentation)."""
    sc = cfg["segqc"]
    cp, z = int(sc["crop_px"]), int(sc["crop_zoom"])
    mask = common.read_mask(cfg, ds, well, field, tp)
    bf = common.read_channel(cfg, ds, well, field, "bf", tp)
    fl = common.read_channel(cfg, ds, well, field, cfg["quant_channel_role"], tp)
    bf8, blo, bhi = bf_u8(cfg, ds, bf)
    fl8, _, _ = to_u8(fl, *sc["fl_display_percentiles"])
    clut = category_lut(o, int(mask.max()), cfg)
    labc = zoom_nn(mask[y0:y0 + cp, x0:x0 + cp], z)
    bfc = zoom_nn(bf8[y0:y0 + cp, x0:x0 + cp], z)
    E = overlay_cat(bfc, labc, clut)
    cyv, cxv = np.asarray(o["cy"]), np.asarray(o["cx"])
    idx = np.flatnonzero((cyv >= y0) & (cyv < y0 + cp) & (cxv >= x0) & (cxv < x0 + cp))
    put_numbers(E, sorted([(float(cyv[i]) - y0, float(cxv[i]) - x0) for i in idx]), z)
    F = overlay_plain(fl_rgb(zoom_nn(fl8[y0:y0 + cp, x0:x0 + cp], z), ds), labc)
    H1 = (f"{title} | {ds} {well} f{field:02d} t{tp:03d} crop y{y0}:{y0 + cp} x{x0}:{x0 + cp} at {z}x | "
          f"{len(idx)} objects numbered")
    bft = "log-" if (sc.get("bf_display_transform") or {}).get(ds, "linear") == "log" else ""
    H2 = (f"left: BF raw ({bft}stretch {blo:.0f}-{bhi:.0f}) | middle: BF + outlines (yellow ok, red tiny, magenta huge, "
          "orange irregular) | right: quant fl + outlines")
    atomic_png(path, vstack([header(3 * cp * z + 8, [H1, H2]), hstack([gray_rgb(bfc), E, F])]))
    return int(len(idx))


def render_targeted_crops(cfg, stats, overwrite, log):
    """Crops listed in cfg['segqc']['targeted_crops'] ([DS, well, field, tp, y0, x0, note]) chosen by eye to
    document specific failure modes. They are NOT part of the random error-rate sample."""
    rows = []
    for item in cfg["segqc"].get("targeted_crops", []) or []:
        ds, well, field, tp, y0, x0, note = item
        field, tp, y0, x0 = int(field), int(tp), int(y0), int(x0)
        o = stats.get((ds, well, field), {}).get(tp)
        if o is None:
            log.info(f"targeted crop {ds} {well} f{field} t{tp}: mask not available -> skipped")
            continue
        p = common.out_path(cfg, "10_qc", "segmentation", "crops",
                            f"targeted_{frame_key(ds, well, field, tp)}_y{y0}_x{x0}.png")
        if overwrite or not os.path.exists(p):
            render_crop_png(cfg, o, ds, well, field, tp, y0, x0, p, f"TARGETED (chosen by eye): {note}")
            log.info(f"rendered targeted crop {os.path.basename(p)}")
        rows.append(dict(kind="targeted", dataset=ds, well=well, field=field, timepoint=tp, crop_y0=y0,
                         crop_x0=x0, note=note, crop_png=os.path.relpath(p, cfg["output_dir"])))
    return pd.DataFrame(rows)


def render_dense_error_crops(cfg, ft, stats, overwrite, log):
    """Extra seeded random crops from dense frames WITHOUT a missed-cell/count-drop flag (confluency >=
    segqc.error_extra_conf_min): the regime that decides the confluency cut-off for tracking."""
    sc = cfg["segqc"]
    cp = int(sc["crop_px"])
    rows = []
    cand = ft[ft.mask_exists & (ft.confluency >= float(sc["error_extra_conf_min"])) & ~ft.missed_cells_texture
              & ~ft.count_drop.fillna(False).astype(bool) & (ft.sample_role != cfg["sample_roles"].get("empty_well", "None"))
              & (ft.sample_role != "empty_well")]
    for ds, g in cand.groupby("dataset", sort=False):
        g = g.sort_values(["well", "field", "timepoint"]).reset_index(drop=True)
        rng = np.random.default_rng([int(sc["random_seed"]), zlib.crc32(f"dense|{ds}".encode())])
        for i in rng.permutation(len(g))[:int(sc["error_extra_n_per_dataset"])]:
            r = g.iloc[i]
            field, tp = int(r.field), int(r.timepoint)
            o = stats[(ds, r.well, field)][tp]
            H = int(round(np.sqrt(o["npix"])))
            frng = np.random.default_rng([int(sc["random_seed"]), zlib.crc32(("dense|" + frame_key(ds, r.well, field, tp)).encode())])
            nonedge = np.flatnonzero(~np.asarray(o["edge"], bool))
            j = nonedge[frng.integers(len(nonedge))]
            y0 = int(np.clip(round(float(o["cy"][j]) - cp / 2), 0, H - cp))
            x0 = int(np.clip(round(float(o["cx"][j]) - cp / 2), 0, H - cp))
            p = common.out_path(cfg, "10_qc", "segmentation", "crops",
                                f"randdense_{frame_key(ds, r.well, field, tp)}_y{y0}_x{x0}.png")
            if overwrite or not os.path.exists(p):
                render_crop_png(cfg, o, ds, r.well, field, tp, y0, x0, p,
                                f"RANDOM DENSE (conf {r.confluency:.2f}, {r.frame_qc})")
                log.info(f"rendered dense error crop {os.path.basename(p)}")
            rows.append(dict(kind="random_dense", dataset=ds, well=r.well, field=field, timepoint=tp,
                             crop_y0=y0, crop_x0=x0, note=f"confluency {r.confluency:.3f}; {r.frame_qc}",
                             crop_png=os.path.relpath(p, cfg["output_dir"])))
    return pd.DataFrame(rows)


def render_contact_sheets(cfg, samp, stats):
    sc, qc = cfg["segqc"], cfg["qc"]
    tpx, cp = int(sc["contact_tile_px"]), int(sc["crop_px"])
    z = max(1, tpx // cp)
    names = list(sc["time_bin_names"])
    outs = []
    for ds, gd in samp.groupby("dataset", sort=False):
        wells = sorted(gd.well.unique(), key=well_sort_key)
        rows = []
        for w in wells:
            tiles = []
            for tb in names:
                recs = gd[(gd.well == w) & (gd.time_bin == tb)]
                if not len(recs):
                    tiles.append(np.vstack([header(2 * tpx + 4, [f"{w} {tb}: no mask yet", ""]),
                                            np.full((tpx, 2 * tpx + 4, 3), 60, np.uint8)]))
                    continue
                for _, r in recs.iterrows():
                    o = stats[(ds, w, int(r.field))][int(r.timepoint)]
                    mask = common.read_mask(cfg, ds, w, int(r.field), int(r.timepoint))
                    bf = common.read_channel(cfg, ds, w, int(r.field), "bf", int(r.timepoint))
                    bf8, _, _ = bf_u8(cfg, ds, bf)
                    clut = category_lut(o, int(mask.max()), cfg)
                    ovw = overlay_cat(down_img(bf8, tpx), down_mask(mask, tpx), clut)
                    s = tpx / mask.shape[0]
                    y0, x0 = int(r.crop_y0), int(r.crop_x0)
                    draw_box(ovw, y0 * s, x0 * s, cp * s, cp * s, t=1)
                    cr = overlay_cat(zoom_nn(bf8[y0:y0 + cp, x0:x0 + cp], z),
                                     zoom_nn(mask[y0:y0 + cp, x0:x0 + cp], z), clut)
                    flag = " >FLAG" if r.confluency > qc["confluency_flag"] else ""
                    hd = header(2 * tpx + 4, [f"{w} [{r['sample']}] f{int(r.field):02d} t{int(r.timepoint):03d} "
                                              f"{r.time_h:.1f} h ({tb})",
                                              f"n={int(r.n_objects)} conf={r.confluency:.2f}{flag} "
                                              f"tiny={r.frac_tiny:.1%} irr={r.frac_irregular:.1%}"])
                    tiles.append(vstack([hd, hstack([ovw, cr])], gap=0))
            rows.append(hstack(tiles, gap=8))
        title = header(rows[0].shape[1], [f"Segmentation QC contact sheet - {ds} - cellpose {cfg['segmentation']['model_type']} "
                                          f"d={cfg['segmentation']['diameter_px']} flow={cfg['segmentation']['flow_threshold']}; "
                                          f"seeded stratified sample (well x early/mid/late)",
                                          f"each tile: full field (left, BF + outlines) | {cp}-px crop at {z}x (right). "
                                          f"Outlines: yellow ok, red tiny, magenta huge, orange low solidity"])
        sheet = vstack([title] + rows, gap=8)
        p = common.out_path(cfg, "10_qc", "segmentation", f"contact_sheet_{ds}.png")
        atomic_png(p, sheet)
        outs.append(p)
    return outs


# ----------------------------------------------------------------------------- matplotlib plots
def mpl_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.facecolor": INK["surface"], "axes.facecolor": INK["surface"], "savefig.facecolor": INK["surface"],
        "axes.edgecolor": INK["axis"], "axes.labelcolor": INK["secondary"], "axes.titlecolor": INK["primary"],
        "xtick.color": INK["muted"], "ytick.color": INK["muted"], "text.color": INK["primary"],
        "axes.grid": True, "grid.color": INK["grid"], "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "font.size": 8, "axes.titlesize": 9, "legend.fontsize": 7,
        "legend.frameon": False, "lines.linewidth": 1.4})
    return plt


def panel_layout(ft, ncols_max=6):
    """Small-multiple panels: one per (dataset, well); each dataset starts a new row."""
    layout = []
    r = 0
    for ds in ft.dataset.unique():
        wells = sorted(ft.loc[ft.dataset == ds, "well"].unique(), key=well_sort_key)
        for i, w in enumerate(wells):
            layout.append((ds, w, r + i // ncols_max, i % ncols_max))
        r += (len(wells) - 1) // ncols_max + 1
    ncols = min(ncols_max, max(c for *_, c in layout) + 1)
    return layout, r, ncols


def field_colours(ft):
    fields = sorted(ft.field.unique())
    return {f: SERIES[i] if i < len(SERIES) else INK["muted"] for i, f in enumerate(fields)}


def small_multiples(plt, ft, ycol, fname, cfg, ylabel, logy=False, band=None, flagline=None, title="",
                    flag_label=None, ylim=None):
    layout, nrows, ncols = panel_layout(ft)
    fcol = field_colours(ft)
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.8 * ncols, 2.4 * nrows + 0.5), squeeze=False, sharex=False)
    used = set()
    handles = {}
    for ds, w, r, c in layout:
        ax = axes[r][c]
        used.add((r, c))
        g = ft[(ft.dataset == ds) & (ft.well == w)]
        for f, gf in g.groupby("field"):
            gf = gf.sort_values("timepoint")
            y = gf[ycol].where(gf.mask_exists)
            ax.plot(gf.time_h, y, color=fcol[f], label=f"field {f}")
            if band is not None:
                ax.fill_between(gf.time_h, gf[band[0]].where(gf.mask_exists), gf[band[1]].where(gf.mask_exists),
                                color=fcol[f], alpha=0.15, linewidth=0)
            fl = gf[gf.above_confluency_flag.fillna(False).astype(bool)]
            if len(fl):
                ax.plot(fl.time_h, fl[ycol], linestyle="none", marker="o", markersize=3.5, markerfacecolor="none",
                        markeredgecolor=INK["primary"], markeredgewidth=0.7,
                        label=f"confluency > {cfg['qc']['confluency_flag']}")
        if flagline is not None:
            ax.axhline(flagline, color=INK["secondary"], linestyle="--", linewidth=0.9, label=flag_label)
            ax.axhspan(flagline, 1e6, color=STATUS["warning"], alpha=0.10, linewidth=0)
        if logy:
            ax.set_yscale("log")
        if ylim is not None:
            ax.set_ylim(*ylim)
        elif flagline is not None:
            top = np.nanmax(g[ycol].values) if g[ycol].notna().any() else flagline
            ax.set_ylim(0, max(top * 1.08, flagline * 1.6))
        ax.set_title(f"{ds} {w} [{g['sample'].iloc[0]}]", loc="left")
        ax.set_xlabel("time (h)")
        if c == 0:
            ax.set_ylabel(ylabel)
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(ll, hh)
    for r in range(nrows):
        for c in range(ncols):
            if (r, c) not in used:
                axes[r][c].axis("off")
    if title:
        fig.suptitle(title, x=0.01, ha="left", fontsize=10)
    fig.legend(handles.values(), handles.keys(), loc="lower center", ncol=min(6, len(handles)), fontsize=8)
    fig.tight_layout(rect=(0, 0.06 if nrows > 1 else 0.10, 1, 1))
    p = common.out_path(cfg, "10_qc", "segmentation", fname)
    atomic_fig(fig, p)
    plt.close(fig)
    return p


def plot_area_distributions(plt, cfg, ft, stats):
    sc, qc = cfg["segqc"], cfg["qc"]
    px2 = cfg["pixel_size_um"] ** 2
    bins = np.arange(0, sc["area_hist_max_um2"] + sc["area_hist_bin_um2"], sc["area_hist_bin_um2"])
    names = list(sc["time_bin_names"])
    cols = {tb: ORDINAL[min(i, len(ORDINAL) - 1)] if len(names) <= 3 else ORDINAL[i % len(ORDINAL)]
            for i, tb in enumerate(names)}
    layout, nrows, ncols = panel_layout(ft)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.0 * ncols, 2.6 * nrows), squeeze=False)
    used = set()
    for ds, w, r, c in layout:
        ax = axes[r][c]
        used.add((r, c))
        g = ft[(ft.dataset == ds) & (ft.well == w) & ft.mask_exists]
        for tb in names:
            gg = g[g.time_bin == tb]
            if not len(gg):
                continue
            a = np.concatenate([stats[(ds, w, int(f))][int(t)]["area"] for f, t in zip(gg.field, gg.timepoint)])
            if not len(a):
                continue
            au = a * px2
            ax.hist(np.clip(au, 0, bins[-1] - 1e-6), bins=bins, density=True, histtype="step", color=cols[tb],
                    linewidth=1.4,
                    label=f"{tb}: n={len(a) / 1000:.0f}k\ntiny {np.mean(a < qc['min_cell_area_px']):.1%}, "
                          f"huge {np.mean(a > qc['max_cell_area_px']):.2%}")
        for v in (qc["min_cell_area_px"] * px2, qc["max_cell_area_px"] * px2):
            ax.axvline(v, color=INK["secondary"], linestyle="--", linewidth=0.8)
        ax.set_title(f"{ds} {w} [{g['sample'].iloc[0] if len(g) else ''}]", loc="left")
        ax.set_xlabel("object area (um$^2$)")
        if c == 0:
            ax.set_ylabel("density")
        ax.legend(loc="upper right", fontsize=6, labelspacing=0.4)
    for r in range(nrows):
        for c in range(ncols):
            if (r, c) not in used:
                axes[r][c].axis("off")
    fig.suptitle(f"Object area distributions per well and time bin (all fields pooled); dashed = qc.min/max_cell_area_px "
                 f"({qc['min_cell_area_px'] * px2:.1f} / {qc['max_cell_area_px'] * px2:.1f} um$^2$); last bin = overflow",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    p = common.out_path(cfg, "10_qc", "segmentation", "area_distributions_by_well_timebin.png")
    atomic_fig(fig, p)
    plt.close(fig)
    return p


def plot_flag_fractions(plt, cfg, ft):
    datasets = list(ft.dataset.unique())
    flags = [("frac_tiny", f"tiny (< {cfg['qc']['min_cell_area_px']} px)"),
             ("frac_huge", f"huge (> {cfg['qc']['max_cell_area_px']} px)"),
             ("frac_edge", "edge-touching"),
             ("frac_irregular", f"irregular (solidity < {cfg['segqc']['solidity_flag']})")]
    fig, axes = plt.subplots(len(flags), len(datasets), figsize=(5.2 * len(datasets), 2.1 * len(flags)),
                             squeeze=False, sharex="col")
    for j, ds in enumerate(datasets):
        g = ft[(ft.dataset == ds) & ft.mask_exists]
        wells = sorted(g.well.unique(), key=well_sort_key)
        for i, (col, lab) in enumerate(flags):
            ax = axes[i][j]
            if len(wells) <= len(SERIES):
                for k, w in enumerate(wells):
                    gw = g[g.well == w].groupby("timepoint").agg(t=("time_h", "mean"), y=(col, "mean")).reset_index()
                    ax.plot(gw.t, gw.y, color=SERIES[k], label=f"{w} [{g[g.well == w]['sample'].iloc[0]}]")
            else:  # too many wells for categorical colour: median and IQR over wells
                q = g.groupby("timepoint").agg(t=("time_h", "mean"), m=(col, "median"),
                                               lo=(col, lambda x: x.quantile(.25)), hi=(col, lambda x: x.quantile(.75)))
                ax.plot(q.t, q.m, color=SERIES[0], label="median over well-fields")
                ax.fill_between(q.t, q.lo, q.hi, color=SERIES[0], alpha=0.15, linewidth=0, label="IQR")
            ax.set_ylabel(f"fraction {lab}")
            if i == 0:
                ax.set_title(f"{ds} (mean over fields per timepoint)", loc="left")
                ax.legend(ncol=3, loc="upper left")
            if i == len(flags) - 1:
                ax.set_xlabel("time (h)")
    fig.tight_layout()
    p = common.out_path(cfg, "10_qc", "segmentation", "object_flag_fractions_vs_time.png")
    atomic_fig(fig, p)
    plt.close(fig)
    return p


def plot_status_heatmap(plt, cfg, ft):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    cats = [("ok", STATUS["good"]),
            ("object flags (tiny/huge/irregular)", STATUS["serious"]),
            ("mask confluency > flag", STATUS["warning"]),
            ("missed cells (unsegmented BF texture / count drop)", STATUS["critical"]),
            ("0 cells / seg error", INK["primary"]),
            ("< frame_flag_min_objects objects (empty well)", "#86b6ef"),
            ("no mask (not segmented yet)", INK["grid"]),
            ("frame unusable (blank)", INK["muted"])]

    def code(q):
        if q == "unusable_frame":
            return 7
        if "no_mask" in q:
            return 6
        if "zero_cells" in q or "seg_error" in q:
            return 4
        if "few_objects" in q:
            return 5
        if "missed_cells" in q or "count_drop" in q:
            return 3
        if "confluent" in q:
            return 2
        if q != "ok":
            return 1
        return 0
    datasets = list(ft.dataset.unique())
    nrow = [ft[ft.dataset == d][["well", "field"]].drop_duplicates().shape[0] for d in datasets]
    fig, axes = plt.subplots(len(datasets), 1, figsize=(11, 0.9 + 0.28 * sum(nrow) + 0.6 * len(datasets)),
                             squeeze=False, gridspec_kw={"height_ratios": [max(1, n) for n in nrow]})
    cmap = ListedColormap([c for _, c in cats])
    for ax, ds in zip(axes[:, 0], datasets):
        g = ft[ft.dataset == ds].copy()
        g["code"] = g.frame_qc.map(code)
        g["wf"] = [f"{w} [{s}] f{int(f):02d}" for w, s, f in zip(g.well, g["sample"], g.field)]
        order = g.drop_duplicates("wf").assign(k=lambda x: [well_sort_key(w) for w in x.well]) \
                 .sort_values(["k", "field"]).wf.tolist()
        piv = g.pivot_table(index="wf", columns="timepoint", values="code", aggfunc="first").reindex(order)
        ax.imshow(piv.values, aspect="auto", cmap=cmap, vmin=-0.5, vmax=len(cats) - 0.5, interpolation="nearest")
        if "first_unreliable_tp" in g.columns:  # latched reliable-window end (segqc.window_*)
            ends = g.drop_duplicates("wf").set_index("wf")
            tpl = list(piv.columns.values)
            for yi, wf in enumerate(order):
                r = ends.loc[wf]
                if r.first_unreliable_reason in ("", "empty_well") or pd.isna(r.first_unreliable_tp):
                    continue
                xi = tpl.index(int(r.first_unreliable_tp)) - 0.5
                ax.plot([xi, xi], [yi - 0.5, yi + 0.5], color=INK["primary"], lw=2.5, solid_capstyle="butt")
                ax.plot([xi, len(tpl) - 0.5], [yi, yi], color=INK["primary"], lw=0.8, alpha=0.6)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order)
        tps = piv.columns.values
        step = 10
        ax.set_xticks([i for i, t in enumerate(tps) if t % step == 0])
        ax.set_xticklabels([str(t) for t in tps if t % step == 0])
        ax.set_xlabel("timepoint (15 min)")
        ax.set_title(f"{ds}: per-frame segmentation QC status", loc="left")
        ax.grid(False)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Patch(color=c, label=lb) for lb, c in cats]
               + [Line2D([0], [0], color=INK["primary"], lw=2.5,
                         label="end of latched reliable window (thin line = outside)")],
               loc="lower center", ncol=3, fontsize=7)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    p = common.out_path(cfg, "10_qc", "segmentation", "frame_status_heatmap.png")
    atomic_fig(fig, p)
    plt.close(fig)
    return p


def make_plots(cfg, ft, stats, log):
    plt = mpl_setup()
    fg = cfg["qc"]["confluency_flag"]
    out = [
        small_multiples(plt, ft, "n_objects", "cells_per_field_vs_time.png", cfg, "objects per field (log)",
                        logy=True, title="Segmented objects per field vs time (hollow circles: frame confluency > "
                                         f"qc.confluency_flag = {fg})"),
        small_multiples(plt, ft, "confluency", "confluency_vs_time.png", cfg, "mask-covered fraction",
                        flagline=fg, ylim=(0, 1), flag_label="qc.confluency_flag",
                        title=f"Confluency (mask-covered fraction of the field) vs time; dashed/shaded = "
                              f"qc.confluency_flag {fg}. NB: cells cellpose misses are not counted"),
        small_multiples(plt, ft, "unseg_texture_frac", "unsegmented_texture_vs_time.png", cfg,
                        "fraction of field", flagline=float(cfg["segqc"]["max_unsegmented_texture_frac"]),
                        flag_label="segqc.max_unsegmented_texture_frac",
                        title="Missed-cell indicator: fraction of the field with textured BF (cells) farther than "
                              f"{cfg['segqc']['bf_texture_far_px']} px from any mask"),
        small_multiples(plt, ft, "fl_in_mask_frac", "fluorescence_captured_by_masks_vs_time.png", cfg,
                        "fraction inside masks", ylim=(0, 1),
                        title="Fraction of fluorescent (quant-channel) pixels that lie inside a BF mask "
                              "(expressing wells only; gaps = too few fluorescent pixels)"),
        small_multiples(plt, ft, "median_area_um2", "median_area_vs_time.png", cfg, "object area (um$^2$)",
                        band=("p05_area_um2", "p95_area_um2"),
                        title="Median object area per frame (band = 5th-95th percentile)"),
        plot_area_distributions(plt, cfg, ft, stats),
        plot_flag_fractions(plt, cfg, ft),
        plot_status_heatmap(plt, cfg, ft)]
    for p in out:
        log.info(f"wrote {p}")
    return out


# ----------------------------------------------------------------------------- model comparison figure
def make_model_figure(cfg, log):
    import tifffile
    sc = cfg["segqc"]
    d = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "model_comparison")
    cp_ = os.path.join(d, "model_comparison_counts.csv")
    if not os.path.exists(cp_):
        log.info("model comparison: no 10b output yet -> figure skipped")
        return None
    cnt = pd.read_csv(cp_)
    runs = [r for r in ["cyto3", "SC100_d30", "SC100_dNone"] if r in set(cnt.run)]
    runs += sorted(set(cnt.run) - set(runs))
    info = {}
    ip = os.path.join(d, "model_info.json")
    if os.path.exists(ip):
        info = json.load(open(ip)).get("models", {})
    pw, crop = 270, 135  # full field 1080 -> 270 (4x down); 135-px crop at 2x
    rows = []
    for fk, g in cnt.groupby("frame", sort=False):
        r0 = g.iloc[0]
        ds, well, field, tp = r0.dataset, r0.well, int(r0.field), int(r0.timepoint)
        bf = common.read_channel(cfg, ds, well, field, "bf", tp)
        bf8, blo, bhi = bf_u8(cfg, ds, bf)
        masks = {r: tifffile.imread(os.path.join(d, f"{fk}__{r}.tif")) for r in runs
                 if os.path.exists(os.path.join(d, f"{fk}__{r}.tif"))}
        ref = masks.get("cyto3", next(iter(masks.values())))
        # crop centred on a seeded random reference object
        o = object_stats(ref, cfg["qc"]["edge_margin_px"])
        rng = np.random.default_rng([int(sc["random_seed"]), zlib.crc32(fk.encode())])
        H = bf.shape[0]
        if len(o["label"]):
            j = rng.integers(len(o["label"]))
            y0 = int(np.clip(round(float(o["cy"][j]) - crop / 2), 0, H - crop))
            x0 = int(np.clip(round(float(o["cx"][j]) - crop / 2), 0, H - crop))
        else:
            y0 = x0 = (H - crop) // 2
        full, crops = [], []
        bfs = down_img(bf8, pw)
        P = gray_rgb(bfs)
        draw_box(P, y0 * pw / H, x0 * pw / H, crop * pw / H, crop * pw / H, t=1)
        full.append(vstack([header(pw, [f"{ds} {well} f{field:02d} t{tp:03d}", "BF (full field)"]), P], gap=0))
        crops.append(vstack([header(pw, ["BF crop (2x)", f"y{y0} x{x0}"]),
                             gray_rgb(zoom_nn(bf8[y0:y0 + crop, x0:x0 + crop], 2))], gap=0))
        for r in runs:
            if r not in masks:
                continue
            m = masks[r]
            rr = g[g.run == r].iloc[0]
            lut = label_colour_lut(int(m.max()), int(sc["random_seed"]))
            ms = down_mask(m, pw)
            blend = (0.55 * gray_rgb(bfs) + 0.45 * lut[ms]).astype(np.uint8)
            blend[ms == 0] = gray_rgb(bfs)[ms == 0]
            dtxt = "cfg" if r == "cyto3" else ("None" if pd.isna(rr.diameter) else f"{rr.diameter:g}")
            h1 = f"{r}: {int(rr.n_cells)} obj, conf {rr.confluency:.2f}"
            h2 = f"d={dtxt} flow={rr.flow_threshold:g} med {rr.median_area_px:.0f} px"
            full.append(vstack([header(pw, [h1, h2]), blend], gap=0))
            mc = zoom_nn(m[y0:y0 + crop, x0:x0 + crop], 2)
            crops.append(vstack([header(pw, [r, f"{int(rr.n_cells)} objects in field"]),
                                 overlay_plain(gray_rgb(zoom_nn(bf8[y0:y0 + crop, x0:x0 + crop], 2)), mc,
                                               (255, 215, 0))], gap=0))
        rows.append(hstack(full + crops, gap=4))
    sc100 = info.get("SC100_d30", info.get("SC100_dNone", {}))
    t1 = ("Requested custom model SC_100 vs pipeline model cyto3 (same BF frames). Left block: full field with "
          "label-coloured masks; right block: 135-px crop at 2x with outlines.")
    t2 = (f"SC_100: diam_mean {sc100.get('diam_mean', float('nan')):.1f}, diam_labels {sc100.get('diam_labels', float('nan')):.1f} "
          f"(diameter=None -> image rescaled by diam_mean/diam_labels); flow_threshold/cellprob as in the original CLI run. "
          f"cyto3: cfg['segmentation'] (d={cfg['segmentation']['diameter_px']}, flow={cfg['segmentation']['flow_threshold']}).")
    t3 = "cellpose-2 option --net_avg (ensemble of 4 built-in nets; no effect for a single custom model) does not exist in cellpose 3."
    img = vstack([header(rows[0].shape[1], [t1, t2, t3])] + rows, gap=6)
    p = common.out_path(cfg, "10_qc", "segmentation", "model_comparison_SC100_vs_cyto3.png")
    atomic_png(p, img)
    log.info(f"wrote {p}")
    return p


# ----------------------------------------------------------------------------- report
def md_table(df, floatfmt="{:.3g}"):
    def f(v):
        if isinstance(v, (float, np.floating)):
            return "" if np.isnan(v) else (floatfmt.format(v) if not float(v).is_integer() or abs(v) > 1e6
                                           else str(int(v)))
        return str(v)
    head = "| " + " | ".join(df.columns) + " |\n|" + "---|" * len(df.columns) + "\n"
    return head + "".join("| " + " | ".join(f(v) for v in r) + " |\n" for r in df.itertuples(index=False))


def manual_error_table(cfg):
    p = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "manual_error_counts.csv")
    if not os.path.exists(p):
        return None, None
    m = pd.read_csv(p, keep_default_na=False, na_values=[""])
    err_cols = ["n_missed", "n_merged", "n_split", "n_false"]
    m["n_errors"] = m[err_cols].sum(axis=1)
    m["error_rate"] = m["n_errors"] / m["n_true_cells"].where(m["n_true_cells"] > 0)
    agg = m.groupby("condition").agg(crops=("crop_png", "size"), true_cells=("n_true_cells", "sum"),
                                     objects=("n_objects", "sum"), missed=("n_missed", "sum"),
                                     merged=("n_merged", "sum"), split=("n_split", "sum"),
                                     false_obj=("n_false", "sum"), errors=("n_errors", "sum")).reset_index()
    extra = []
    cellw = m[m["n_true_cells"] > 0]  # empty-well fields (false objects only) are not part of the totals
    subsets = [("ALL cell wells", cellw)]
    if "in_reliable_window" in m.columns:
        iw = cellw["in_reliable_window"].astype(str).str.lower().eq("true")
        subsets += [("ALL cell wells, in reliable window", cellw[iw]), ("ALL cell wells, outside window", cellw[~iw])]
    for name, sub in subsets:
        extra.append({"condition": name, "crops": len(sub), "true_cells": sub.n_true_cells.sum(),
                      "objects": sub.n_objects.sum(), "missed": sub.n_missed.sum(), "merged": sub.n_merged.sum(),
                      "split": sub.n_split.sum(), "false_obj": sub.n_false.sum(), "errors": sub.n_errors.sum()})
    agg = pd.concat([agg, pd.DataFrame(extra)], ignore_index=True)
    agg["error_rate_per_true_cell"] = agg["errors"] / agg["true_cells"].where(agg["true_cells"] > 0)
    return m, agg


def write_report(cfg, ft, wt, samp, figs, log):
    qc, sc, seg = cfg["qc"], cfg["segqc"], cfg["segmentation"]
    px2 = cfg["pixel_size_um"] ** 2
    L = []
    L.append("# Segmentation QC (step 10, spec §3.4)\n")
    L.append(f"Generated by `scripts/10_segmentation_qc.py` (analysis env). Masks: cellpose `{seg['model_type']}`, "
             f"diameter {seg['diameter_px']} px, flow_threshold {seg['flow_threshold']}, cellprob_threshold "
             f"{seg['cellprob_threshold']}, min_size {seg['min_size_px']} px (BF channel only). Thresholds from "
             f"`qc:` — tiny < {qc['min_cell_area_px']} px ({qc['min_cell_area_px'] * px2:.1f} µm²), huge > "
             f"{qc['max_cell_area_px']} px ({qc['max_cell_area_px'] * px2:.1f} µm²), edge margin "
             f"{qc['edge_margin_px']} px, confluency flag {qc['confluency_flag']}; `segqc:` irregular = solidity < "
             f"{sc['solidity_flag']}. Frame 'ok' = mask present, >0 objects, confluency ≤ flag, frac tiny ≤ "
             f"{sc['reliable_max_frac_tiny']}, huge ≤ {sc['reliable_max_frac_huge']}, irregular ≤ "
             f"{sc['reliable_max_frac_irregular']}. Fluorescence is shown for context only; nothing here "
             f"assesses puncta/foci or physical aggregation.\n")
    # coverage
    L.append("## 1. Coverage (masks available when this report was generated)\n")
    cov = ft.groupby(["dataset", "well", "sample", "field"], sort=False).agg(
        usable_frames=("frame_usable", "sum"), masks=("mask_exists", "sum"),
        log_rows_missing=("log_row_missing", "sum"), log_count_mismatch=("log_count_mismatch", "sum"),
        tp_first_mask=("timepoint", lambda x: x[ft.loc[x.index, "mask_exists"]].min()),
        tp_last_mask=("timepoint", lambda x: x[ft.loc[x.index, "mask_exists"]].max())).reset_index()
    L.append(md_table(cov))
    L.append("\n`log_rows_missing` = mask file exists but `seg_log_{DS}.csv` has no row for it (02 was restarted "
             "before its buffered log rows were flushed; masks are complete files written atomically, so this QC "
             "recomputes every statistic from the masks). Well-fields with masks < usable frames were still being "
             "segmented.\n")
    # failures
    L.append("## 2. Frame-level failures\n")
    z = ft[ft.mask_exists & (ft.n_objects == 0)]
    e = ft[ft.frame_qc.str.contains("seg_error")]
    L.append(f"* Frames with 0 objects: **{len(z)}**" + (" — " + ", ".join(
        frame_key(r.dataset, r.well, r.field, r.timepoint) for r in z.itertuples()) if len(z) else "") + "\n")
    L.append(f"* Frames with seg_log status != ok: **{len(e)}**" + (" — " + ", ".join(
        f"{frame_key(r.dataset, r.well, r.field, r.timepoint)} ({r.seg_log_status})" for r in e.itertuples())
        if len(e) else "") + "\n")
    L.append(f"* Unusable (blank placeholder) frames in scope: {int((~ft.frame_usable).sum())}; usable frames "
             f"without mask (pending): {int((ft.frame_usable & ~ft.mask_exists).sum())}\n")
    L.append(f"* Frames above confluency flag ({qc['confluency_flag']}): {int(ft.above_confluency_flag.sum())} "
             f"of {int(ft.mask_exists.sum())} segmented frames\n")
    L.append(f"* Frames with likely missed cells (textured BF > {sc['bf_texture_far_px']} px from any mask covering > "
             f"{sc['max_unsegmented_texture_frac']:.0%} of the field): {int(ft.missed_cells_texture.sum())}; frames "
             f"with an object-count drop > {sc['count_drop_fraction']:.0%} vs the median of the previous "
             f"{sc['count_drop_window']} frames: {int(ft.count_drop.sum())}\n")
    qcounts = ft[ft.mask_exists].frame_qc.value_counts().rename_axis("frame_qc").reset_index(name="n_frames")
    L.append("\nframe_qc categories (segmented frames):\n\n" + md_table(qcounts) + "\n")
    # latched reliable window
    L.append("## 2b. Latched reliable window per well-field\n")
    L.append(f"A frame *fails* if mask confluency > segqc.window_confluency_flag "
             f"({cfg['segqc'].get('window_confluency_flag', qc['confluency_flag'])}; the per-frame descriptive flag "
             f"qc.confluency_flag = {qc['confluency_flag']} is NOT used for the window), or unsegmented BF "
             f"texture > segqc.window_max_unseg_texture_frac ({sc['window_max_unseg_texture_frac']}), or (if "
             f"segqc.window_use_count_drop) an object-count drop > {sc['count_drop_fraction']:.0%}. The window ends at "
             f"the first frame where >= {sc['window_persist_k']} of {sc['window_persist_w']} consecutive segmented "
             "frames fail and is NOT re-opened when per-frame metrics recover (in a multilayer carpet cellpose "
             "segments fewer cells, so mask confluency falls again). Column `in_reliable_window` of "
             "`segmentation_qc_summary.csv` and of the per-frame join table "
             "`10_qc/segmentation/frame_reliability_{DS}.csv` (keys dataset, well, field, timepoint; all complete "
             "well-fields via `--reliability-only`) implements it for downstream modules. A failure that cannot be "
             "confirmed (a failing frame in the last position of a series) stays inside the window with "
             "`window_fail` = True, as do isolated failing frames; primary analyses should also drop "
             "`above_confluency_flag` frames (spec §5.0).\n\n")
    segd = ft[ft.mask_exists & ft.frame_usable]
    win = segd.groupby(["dataset", "well", "sample", "field"], sort=False).apply(lambda g: pd.Series(dict(
        n_frames=int(len(g)), n_in_window=int(g.in_reliable_window.sum()),
        first_unreliable_tp=g.first_unreliable_tp.iloc[0],
        first_unreliable_h=(float(g.loc[g.timepoint == g.first_unreliable_tp.iloc[0], "time_h"].iloc[0])
                            if pd.notna(g.first_unreliable_tp.iloc[0]) else np.nan),
        reason=g.first_unreliable_reason.iloc[0] or "(never)",
        max_conf_in_window=float(g.loc[g.in_reliable_window, "confluency"].max()) if g.in_reliable_window.any() else np.nan,
        max_objects_in_window=float(g.loc[g.in_reliable_window, "n_objects"].max()) if g.in_reliable_window.any() else np.nan,
        n_ok_after_window=int((~g.in_reliable_window & g.frame_reliable).sum()))), include_groups=False).reset_index()
    L.append(md_table(win, "{:.3g}"))
    L.append("\n`n_ok_after_window` = frames outside the window whose per-frame status is nevertheless 'ok' "
             "(false recoveries: see the frame-status heat map).\n")
    # per well x time bin
    L.append("## 3. Per well-field x time bin\n")
    show = wt[["dataset", "well", "sample", "field", "time_bin", "tp_min", "tp_max", "n_frames_mask",
               "n_frames_reliable", "n_frames_in_window", "n_objects_median", "confluency_median", "confluency_max", "first_tp_confluent",
               "n_frames_missed_cells", "n_frames_count_drop", "unseg_texture_max", "fl_in_mask_median",
               "apparent_doubling_time_h", "frac_tiny", "frac_huge", "frac_irregular",
               "area_um2_median"]].copy()
    L.append(md_table(show))
    L.append("\n`apparent_doubling_time_h` = 1/slope of log2(objects per field) vs time within the bin. It "
             "includes cells entering/leaving the field, multilayer growth and segmentation errors, so it is a "
             "segmentation sanity check, not a growth rate.\n")
    # sampled frames
    if samp is not None and len(samp):
        L.append("## 4. Stratified random sample of frames\n")
        L.append(f"Seed {sc['random_seed']}; {sc['frames_per_stratum']} frame(s) per dataset × well × time bin "
                 f"(bins = {sc['time_bin_names']} at timepoint fractions {sc['time_bin_edges_frac']}). Each "
                 "`frames/*.png`: top = full field (BF + outlines | label-coloured mask | quant fluorescence + "
                 "outlines), bottom = zoomed crop (BF raw | BF + outlines | fluorescence + outlines). "
                 "`crops/*_crop.png` = the same crop with numbered objects (used for manual counting). "
                 "`rho_cell_bf_vs_fl` = Spearman correlation between per-cell mean BF and per-cell mean quant "
                 "fluorescence (bleed-through indicator).\n")
        cols = ["dataset", "well", "sample", "field", "timepoint", "time_h", "time_bin", "n_objects", "confluency",
                "unseg_texture_frac", "frac_tiny", "frac_irregular", "rho_cell_bf_vs_fl", "bf_cell_over_bg",
                "frame_qc", "frame_png"]
        L.append(md_table(samp[[c for c in cols if c in samp.columns]]))
        L.append("\n")
    tcp = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "targeted_crops.csv")
    if os.path.exists(tcp) and os.path.getsize(tcp) > 5:
        tc = pd.read_csv(tcp)
        if len(tc):
            L.append("\nExtra crops: `targeted` = chosen by eye to document failure modes (not used for error rates); "
                     "`random_dense` = seeded random crops from frames with confluency >= "
                     f"{sc['error_extra_conf_min']} and no missed-cell flag (used for the dense-regime error rate):\n\n")
            L.append(md_table(tc[["kind", "dataset", "well", "field", "timepoint", "note", "crop_png"]]) + "\n")
    # model comparison
    mcp = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "model_comparison", "model_comparison_counts.csv")
    L.append("## 5. Requested custom model SC_100 vs cyto3\n")
    if os.path.exists(mcp):
        mc = pd.read_csv(mcp)
        piv = mc.pivot_table(index="frame", columns="run", values="n_cells", aggfunc="first").reset_index()
        L.append("Objects per full field (1080×1080 px):\n\n" + md_table(piv) + "\n")
        mi = os.path.join(os.path.dirname(mcp), "model_info.json")
        if os.path.exists(mi):
            info = json.load(open(mi))
            L.append(f"\ncellpose {info.get('cellpose')} / torch {info.get('torch')} on {info.get('device')}. "
                     f"`--net_avg` CLI check (cellpose 3 argparse): `{info.get('net_avg_cli_check', {}).get('message')}`\n")
            for k, v in info.get("models", {}).items():
                L.append(f"* {k}: diam_mean {v.get('diam_mean')}, diam_labels {v.get('diam_labels')}, eval {v.get('eval')}\n")
        L.append("\nFigure: `10_qc/segmentation/model_comparison_SC100_vs_cyto3.png`.\n")
    else:
        L.append("10b_segqc_model_comparison.py has not been run yet.\n")
    # manual assessment
    L.append("## 6. Manual error counts in crops (visual assessment)\n")
    m, agg = manual_error_table(cfg)
    if m is None:
        L.append("`10_qc/segmentation/manual_error_counts.csv` not present yet.\n")
    else:
        L.append("Counted by eye on `crops/*_crop.png` (BF raw vs numbered outlines). Definitions: *missed* = "
                 "visible cell with no object (in focus, or a clearly identifiable out-of-focus / second-layer cell, "
                 "or a bud clearly separated by a neck); *merged* = one object "
                 "covering ≥2 cells (each extra cell counted once); *split* = one cell covered by ≥2 objects (each "
                 "extra object counted once); *false* = object on no cell (debris, background, halo). Unsplit "
                 "small buds attached to the mother are counted separately (`n_bud_unsplit`) and NOT as errors, "
                 "because a BF-only segmentation cannot reliably separate them. Error rate = (missed + merged + "
                 "split + false) / true cells. Counts are approximate (one observer, no ground truth).\n\n")
        L.append(md_table(agg, "{:.3f}") + "\n\nPer crop:\n\n")
        L.append(md_table(m[[c for c in m.columns if c not in ("dataset",)]], "{:.3f}") + "\n")
    # verdict
    L.append("## 7. Visual assessment and verdict\n")
    vp = os.path.join(cfg["output_dir"], "10_qc", "segmentation", "manual_verdict.md")
    if os.path.exists(vp):
        L.append(open(vp, encoding="utf-8").read().strip() + "\n")
    else:
        L.append("_Pending: `10_qc/segmentation/manual_verdict.md` not written yet._\n")
    L.append("\n## 8. Files\n")
    for p in figs:
        if p:
            L.append(f"* `{os.path.relpath(p, cfg['output_dir'])}`\n")
    L.append("* `10_qc/segmentation_qc_summary.csv` (per frame), `10_qc/segmentation/frame_reliability_{DS}.csv` "
             "(per-frame reliable-window join table), `10_qc/segmentation/segqc_by_well_timebin.csv`, "
             "`10_qc/segmentation/sampled_frames.csv`, `10_qc/segmentation/targeted_crops.csv`, "
             "`10_qc/segmentation/frames/`, `10_qc/segmentation/crops/`\n")
    L.append("* manual inputs: `10_qc/segmentation/manual_error_counts.csv`, `10_qc/segmentation/manual_verdict.md`; "
             "SC_100 comparison masks/counts: `10_qc/segmentation/model_comparison/` "
             "(`scripts/10b_segqc_model_comparison.py`, cellpose env)\n")
    p = common.out_path(cfg, "10_qc", "segmentation_qc.md")
    atomic_text(p, "".join(x if x.endswith("\n") else x + "\n" for x in L))
    log.info(f"wrote {p}")


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+", default=["GFP", "RFP"])
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--steps", nargs="+", default=STEPS, choices=STEPS)
    ap.add_argument("--overwrite", action="store_true", help="recompute object stats and re-render frame PNGs")
    ap.add_argument("--pilot", action="store_true",
                    help="restrict to segqc.pilot_wells x segqc.pilot_fields (defaults for --wells/--fields)")
    ap.add_argument("--include-incomplete", action="store_true",
                    help="also use well-fields whose masks are not finished (overrides segqc.skip_incomplete_well_fields)")
    ap.add_argument("--reliability-only", action="store_true",
                    help="fast mode: only steps stats + reliability (no PNGs, summary CSV / report untouched) for every "
                         "complete well-field (or the --wells/--fields/--pilot subset); per-frame stats are 'lite' "
                         "when segqc.reliability_lite_stats (solidity / fluorescence capture skipped)")
    ap.add_argument("--workers", type=int, default=None,
                    help="processes for the stats step (default segqc.stats_workers)")
    args = ap.parse_args()
    cfg = common.load_config()
    log = common.get_logger(SCRIPT, cfg)
    steps = set(args.steps)
    lite = reduce = False
    if args.reliability_only:
        steps = {"stats", "reliability"}
        lite, reduce = bool(cfg["segqc"]["reliability_lite_stats"]), True
    workers = int(args.workers if args.workers is not None else cfg["segqc"]["stats_workers"])
    filtered = bool(args.pilot or args.wells or args.fields)
    figs = []
    if args.pilot:
        sc = cfg["segqc"]
        args.wells = args.wells or [w for d in args.datasets for w in sc["pilot_wells"].get(d, [])]
        args.fields = args.fields or [int(f) for f in sc["pilot_fields"]]
    wfs = discover_well_fields(cfg, args.datasets, args.wells, args.fields)
    if cfg["segqc"].get("skip_incomplete_well_fields", True) and not args.include_incomplete:
        wfs = drop_incomplete_well_fields(cfg, wfs, log)
    log.info(f"{len(wfs)} well-fields with masks: " + ", ".join(f"{d}:{w}:f{f}" for d, w, f in wfs))
    ft = wt = samp = None
    if wfs and steps & {"stats", "table", "reliability", "sample", "plots", "report"}:
        stats = update_stats(cfg, wfs, args.overwrite and "stats" in steps, log, lite=lite, workers=workers,
                             reduce=reduce)
        ft = build_frame_table(cfg, wfs, stats, args.datasets)
        if "reliability" in steps:
            write_frame_reliability(cfg, ft, replace_all=not filtered, log=log)
        if args.reliability_only:
            return
        wt = build_well_timebin_table(cfg, ft, stats)
        if "table" in steps:
            atomic_csv(ft, common.out_path(cfg, "10_qc", "segmentation_qc_summary.csv"))
            atomic_csv(wt, common.out_path(cfg, "10_qc", "segmentation", "segqc_by_well_timebin.csv"))
            log.info(f"summary: {len(ft)} frames ({int(ft.mask_exists.sum())} with masks)")
        sp = common.out_path(cfg, "10_qc", "segmentation", "sampled_frames.csv")
        if "sample" in steps:
            samp = stratified_sample(cfg, ft, stats)
            extras = [render_sample(cfg, r, stats[(r.dataset, r.well, int(r.field))][int(r.timepoint)],
                                    args.overwrite, log) for _, r in samp.iterrows()]
            samp = pd.concat([samp.reset_index(drop=True), pd.DataFrame(extras)], axis=1)
            atomic_csv(samp, sp)
            remove_stale_sample_pngs(cfg, samp, args.datasets, log)
            figs += render_contact_sheets(cfg, samp, stats)
            tc = pd.concat([render_targeted_crops(cfg, stats, args.overwrite, log),
                            render_dense_error_crops(cfg, ft, stats, args.overwrite, log)], ignore_index=True)
            atomic_csv(tc, common.out_path(cfg, "10_qc", "segmentation", "targeted_crops.csv"))
            remove_stale_dense_crops(cfg, tc, args.datasets, log)
        elif os.path.exists(sp):
            samp = pd.read_csv(sp, keep_default_na=False, na_values=[""])  # sample "None" (empty well) is not NA
        if "plots" in steps:
            figs += make_plots(cfg, ft, stats, log)
    if "modelfig" in steps:
        figs.append(make_model_figure(cfg, log))
    if "report" in steps and ft is not None:
        if not figs:
            figs = sorted(os.path.join(cfg["output_dir"], "10_qc", "segmentation", n)
                          for n in os.listdir(os.path.join(cfg["output_dir"], "10_qc", "segmentation"))
                          if n.endswith(".png"))
        write_report(cfg, ft, wt, samp, figs, log)


if __name__ == "__main__":
    main()
