#!/usr/bin/env python
"""STEP 5 - per-cell, per-frame feature extraction (PIPELINE_SPEC.md section 3.3).

Run with the *analysis* env:
  python 04_extract_features.py --pilot --all-foci-methods
  ... --datasets GFP --wells B1 --fields 1 --timepoints 0-5      # partial/debug run (never marked complete)
  ... --workers 3                                                  # full run, well-fields in parallel
  ... --merge                                                      # process, then build the merged table
  ... --merge-only                                                 # only (re)build merged table + frame QC
  ... --qc-plots                                                   # QC figures from existing outputs

Inputs per (dataset, well, field, timepoint) frame
  mask   02_segmentation/masks/{DS}/{well}/f{FF}/t{TTT}.tif (uint16 labels, 0 = background)
  raw    quant channel (cfg quant_channel_role = fl_low), fl_mid (mid__ sensitivity set and
         saturation), fl_high (saturation only), bf (variance-of-Laplacian focus score)
  prepro.load_flatfield / prepro.empty_bg_image (optional -> NaN + flag when unavailable)
  foci.METHODS / foci.detect / foci.focus_features (required unless --allow-missing-foci)

Outputs (OUTPUT_DIR/04_single_cell_features/)
  {DS}/{well}_f{FF}.parquet             one row per cell per frame, all processed timepoints of the field
  {DS}/{well}_f{FF}.json                sidecar: completeness, input signature, timings (resume logic)
  {DS}/_frame_qc/{well}_f{FF}.parquet   per-frame QC rows of that field
  frame_qc_{DS}.parquet                 concatenation of the per-field frame QC (rebuilt every run)
  single_cell_frame_features.parquet    (--merge/--merge-only) all per-field files + sample, sample_role
                                        (+ track_id, parent_track_id, link_type if 03_tracking outputs exist)
  single_cell_frame_features.manifest.json   which per-field files went into the merge and their completeness
  10_qc/features/*.png                  (--qc-plots) feature_distributions_{DS}, feature_timecourses_{DS},
                                        feature_expression_{DS} (mean_bc of controls ~0; heterogeneity vs
                                        expression, FP vs PolyX), frame_qc_{DS}, annulus_{DS}_{well}_f{FF}_t{TTT}

A field output is "complete" only when every usable timepoint had a mask, no frame failed, no
--timepoints/--max-frames restriction was used and foci were available.  Re-runs skip a field only
if it is complete AND its input signature (hash of the config sections used, script version,
availability of foci/flat-field/empty-well inputs) is unchanged; otherwise it is recomputed.

Definitions (all per cell label, quant channel unless prefixed mid__)
  Morphology: vectorised (bincount moments) and numerically identical to skimage.regionprops for
    area, centroid, bbox, axis lengths, eccentricity, orientation, extent, perimeter (4-neighbourhood
    weighting of skimage.measure.perimeter) and solidity (convex area = pixel centres inside the hull
    of the pixel-edge midpoints, as skimage.morphology.convex_hull_image).  bbox max_* exclusive.
    orientation in radians, skimage convention.  circularity = 4 pi area / perimeter^2 (px units).
  Local background: annulus = background pixels with ring_inner_px <= d <= ring_outer_px (and
    d > exclude_dilation_px), d = Euclidean distance to the nearest cell pixel; each annulus pixel is
    assigned to its nearest cell (distance_transform_edt return_indices), so pixels closer to a
    neighbour belong to the neighbour.  Background px whose Gaussian-smoothed quant intensity exceeds
    the frame's dark level by features.annulus_exclude_bright_k sigma (fluorescent cells missed by the
    BF segmentation, debris) are removed from annulus and field sets (n_bg_px_bright_excluded).  The
    dark level is the mode of the lowest histogram peak of the far px with a one-sided (lower) sigma,
    robust when unsegmented cells cover > 50 % of the "background" (late multilayer frames).
    frame_unseg_fluor_frac = such material >= ring_inner px from all masks / field area;
    frame_bg_implausible = dark level / empty-well median (prepro, quant ch) >
    features.frame_bg_max_dark_over_empty: no medium-level px left in the field (late multilayer frames
    where unsegmented cells fill every gap; pilot RFP C1/C7 t85-99: dark level 750-1100 vs ~137).
    In such frames every background estimate (annulus, field, non-mask) sits on fluorescent material,
    so bg_unreliable is set for ALL cells of the frame (spec 5.0 analysis-grade filter then drops them).
    frame_bg_suspect = frame_bg_implausible or frame_unseg_fluor_frac > features.frame_unseg_fluor_flag
    or dark sigma/level > features.frame_bg_max_rel_sigma -> segmentation and background of that frame
    are questionable (flag only; unsegmented material is only detectable in FP-expressing wells).
    bg_local = median, bg_local_mad = raw MAD (unscaled).
    bg_field = median of pixels with d > ring_outer_px (NaN if < features.min_field_bg_pixels).
    bg_used = bg_local if n_bg_px >= background.min_ring_pixels else the first finite fallback in
    features.bg_fallback_order; bg_source records which.  field_shaded = prepro empty-well image at the
    centroid + (bg_field - median of the empty-well image over the same far px): the field level with
    the empty-well spatial shading (pilot: predicts reliable annulus medians of Vector cells with IQR
    ~2 counts vs ~20 counts for the flat bg_field).  All *_bc and heterogeneity use bg_used.
  snr = mean_bc / (1.4826 * bg_used_mad); signal_to_bg = mean / bg_used.  bg_used_mad = raw MAD of the
    source actually used (annulus, field px, empty-well spatial MAD from 01b background_timecourse
    'mad', or non-mask px).
  segmentation_qc = "ok" or ";"-joined cell-level reasons (edge, too_small, too_large, low_solidity).
    Frame confluency is NOT a reason: see confluent_frame / frame_confluency columns (spec 5.0 keeps
    confluent frames for sensitivity analyses).
  Flat field: mean_bc_ff = mean_bc / F(centroid) with F = prepro.load_flatfield (mean 1).
  Heterogeneity on x = I - bg_used: cv = sd/mean_bc (population sd), mad_over_median = raw MAD/median_bc,
    p95/p99_over_median = (p9x - bg)/median_bc; gini, entropy_norm, top5_fraction on max(x, 0).
    NaN when snr < features.heterogeneity_min_snr, n < heterogeneity_min_pixels, or mean_bc <= 0
    (ratios to the median additionally need median_bc > 0).
  Foci: foci.py is self-tested on a synthetic frame at start-up (fails fast on API/config mismatch).
    Resume signature also covers the foci.py source hash and the mtimes of the 01b inputs.
    Methods: foci.primary_method (unprefixed) + the first features.max_secondary_foci_methods entries of
    features.full_run_foci_methods ("{method}__"; runtime), or every foci.METHODS detector with
    --all-foci-methods (pilot / method study); methods not run are absent from the per-field file.
    A complete output made with a superset of the requested methods (same parameters) is not recomputed.
Fluorescence alone cannot prove physical aggregation: foci columns describe puncta/foci
("aggregation-like" signal), aggregation_index = primary-method fraction_of_total_fluorescence_in_foci.
"""
import os
import sys
import json
import time
import glob
import hashlib
import argparse
import importlib
import resource
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402

SCRIPT = "04_extract_features"
SCRIPT_VERSION = "1.4"  # bump when feature semantics change -> forces recompute of complete outputs
PILOT = {"GFP": ["B1", "B7", "B17", "B18", "B20", "B22"],
         "RFP": ["C1", "C7", "C17", "C18", "C20", "C22"]}
PILOT_FIELDS = [1, 5]
FEAT_DIR = "04_single_cell_features"

FOCI_COLS = ["n_foci", "total_focus_area_px", "mean_focus_area_px", "max_focus_area_px",
             "total_focus_intensity", "max_focus_intensity", "focus_to_cytoplasm_ratio",
             "fraction_of_total_fluorescence_in_foci", "fraction_of_cell_area_in_foci",
             "brightest_focus_fraction"]
# values used for a cell the foci module did not return (API: no foci -> counts/fractions 0, ratios NaN)
FOCI_ZERO_IF_ABSENT = {"n_foci", "total_focus_area_px", "total_focus_intensity",
                       "fraction_of_total_fluorescence_in_foci", "fraction_of_cell_area_in_foci"}
KEEP_FLOAT64 = {"time_min", "integrated_fluorescence", "integrated_bc", "integrated_bc_ff"}

# Defaults mirror config.yaml `features:` (used only if a key is missing there; a warning is logged).
FEATURE_DEFAULTS = {
    "full_run_foci_methods": ["dog", "tophat", "local_ratio"],
    "max_secondary_foci_methods": 1,
    "mid_channel_foci": True,
    "bg_fallback_order": ["field_shaded", "field", "empty_well", "nonmask"],
    "min_field_bg_pixels": 2000,
    "annulus_exclude_bright_k": 5.0,
    "annulus_exclude_smooth_sigma_px": 1.0,
    "dark_level_hist_smooth_counts": 2.0,
    "frame_unseg_fluor_flag": 0.10,
    "frame_bg_max_rel_sigma": 0.30,
    "frame_bg_max_dark_over_empty": 1.5,
    "heterogeneity_min_snr": 3.0,
    "heterogeneity_min_pixels": 20,
    "top_fraction": 0.05,
    "min_solidity": 0.85,
    "bf_laplacian_ksize": 1,
    "float_dtype": "float32",
    "parquet_compression": "zstd",
    "annulus_qc_frames": [["GFP", "B1", 1, 0], ["GFP", "B1", 1, 86]],
    "qc_max_rows_per_field": 20000,
}

# skimage.measure.perimeter (neighbourhood=4) weights, indexed by the 3x3 border-configuration code
PERIM_W = np.zeros(50, dtype=np.float64)
PERIM_W[[5, 7, 15, 17, 25, 27]] = 1.0
PERIM_W[[21, 33]] = np.sqrt(2.0)
PERIM_W[[13, 23]] = (1.0 + np.sqrt(2.0)) / 2.0
NB4 = [(-1, 0), (1, 0), (0, -1), (0, 1)]
NB8_W = [((-1, 0), 2), ((1, 0), 2), ((0, -1), 2), ((0, 1), 2),
         ((-1, -1), 10), ((-1, 1), 10), ((1, -1), 10), ((1, 1), 10)]

_FRAME_TIMES = {}
_WARNED = set()


# ----------------------------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------------------------
def warn_once(log, key, msg):
    if key not in _WARNED:
        _WARNED.add(key)
        log.warning(msg)


def feat_cfg(cfg, log):
    fc = dict(FEATURE_DEFAULTS)
    user = cfg.get("features") or {}
    for k in FEATURE_DEFAULTS:
        if k in user:
            fc[k] = user[k]
        else:
            warn_once(log, f"cfgmiss:{k}", f"config features.{k} missing -> default {FEATURE_DEFAULTS[k]!r}")
    return fc


def optional_module(name):
    """Import a sibling module; return (module, None) or (None, reason) if it does not exist.
    Errors *inside* an existing module are raised (a broken module must not be silently skipped)."""
    try:
        return importlib.import_module(name), None
    except ModuleNotFoundError as e:
        if e.name == name:
            return None, f"{name}.py not found"
        raise


def atomic_parquet(df, path, compression):
    tmp = f"{path}.{os.getpid()}.tmp"  # per-process tmp: concurrent invocations never share a tmp file
    df.to_parquet(tmp, engine="pyarrow", compression=compression, index=False)
    os.replace(tmp, path)


def atomic_json(obj, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=str)
    os.replace(tmp, path)


def frame_times(cfg, ds):
    if ds not in _FRAME_TIMES:
        ft = common.load_frame_times(cfg, ds)
        _FRAME_TIMES[ds] = ft[["well", "field", "timepoint", "time_min", "frame_usable"]].copy()
    return _FRAME_TIMES[ds]


def parse_timepoints(items):
    if not items:
        return None
    out = set()
    for it in items:
        for part in str(it).split(","):
            if "-" in part:
                a, b = part.split("-")
                out.update(range(int(a), int(b) + 1))
            elif part != "":
                out.add(int(part))
    return sorted(out)


def peak_rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3  # macOS bytes, Linux kB


# ----------------------------------------------------------------------------------------------
# segment (per-label) statistics on label-sorted pixel arrays
# ----------------------------------------------------------------------------------------------
class Seg:
    """Pixels of K groups sorted by (group, value) with one integer sort.

    groups: int64 group index 0..K-1 per pixel; values: non-negative integers < 2**32.
    Attributes g (group, sorted), v (float64 values, ascending within group), n, starts."""

    def __init__(self, groups, values, K):
        vbits = max(int(values.max()).bit_length(), 1) if values.size else 1
        if int(K).bit_length() + vbits <= 32:  # 32-bit keys sort ~2x faster than 64-bit
            key = (groups.astype(np.uint32) << np.uint32(vbits)) | values.astype(np.uint32)
            key.sort()
            self.g = (key >> np.uint32(vbits)).astype(np.int64)
            self.v = (key & np.uint32((1 << vbits) - 1)).astype(np.float64)
        else:
            key = (groups.astype(np.int64) << 32) | values.astype(np.int64)
            key.sort()
            self.g = key >> 32
            self.v = (key & 0xFFFFFFFF).astype(np.float64)
        del key
        self.n = np.bincount(self.g, minlength=K)
        self.starts = np.concatenate(([0], np.cumsum(self.n)[:-1])).astype(np.int64)
        self.K = K
        self.ok = self.n > 0

    def quantile(self, q, v=None):
        """numpy 'linear' quantile per group; NaN for empty groups."""
        v = self.v if v is None else v
        out = np.full(self.K, np.nan)
        s, n = self.starts[self.ok], self.n[self.ok]
        pos = s + q * (n - 1)
        lo = np.floor(pos).astype(np.int64)
        hi = np.minimum(lo + 1, s + n - 1)
        f = pos - lo
        out[self.ok] = v[lo] * (1.0 - f) + v[hi] * f
        return out

    def mad(self, med):
        """median(|v - median|) per group (raw, unscaled). 2*|v-med| is an exact integer."""
        out = np.full(self.K, np.nan)
        if not self.ok.any():
            return out
        med_px = np.nan_to_num(med, nan=0.0)[self.g]
        d2 = np.rint(np.abs(2.0 * self.v - 2.0 * med_px)).astype(np.int64)
        s2 = Seg(self.g, d2, self.K)
        return s2.quantile(0.5) / 2.0

    def sum(self, w):
        return np.bincount(self.g, weights=w, minlength=self.K)

    def first(self):
        out = np.full(self.K, np.nan)
        out[self.ok] = self.v[self.starts[self.ok]]
        return out

    def last(self):
        out = np.full(self.K, np.nan)
        out[self.ok] = self.v[self.starts[self.ok] + self.n[self.ok] - 1]
        return out


def dark_level(vals, smooth_counts, nmax=500000):
    """Background ('dark') level robust to >50 % contamination by brighter material: mode of the
    lowest histogram peak (integer histogram, Gaussian-smoothed, searched between the 0.5th percentile
    and the median) and a one-sided noise sigma = 1.4826 * median(mode - x | x <= mode) (unsegmented
    cells only add intensity above the background, never below it).  Returns (mode, sigma)."""
    from scipy import ndimage as ndi
    if vals.size == 0:
        return np.nan, np.nan
    v = vals if vals.size <= nmax else vals[:: vals.size // nmax + 1]  # deterministic subsample
    v = v.astype(np.int64)
    lo, hi = np.percentile(v, [0.5, 50])
    h = np.bincount(v).astype(np.float64)
    if smooth_counts and smooth_counts > 0:
        h = ndi.gaussian_filter1d(h, float(smooth_counts))
    a, b = int(np.floor(lo)), int(np.floor(hi)) + 1
    mode = a + int(np.argmax(h[a:b]))
    below = v[v <= mode]
    sig = 1.4826 * float(np.median(mode - below)) if below.size else np.nan
    return float(mode), sig


def robust_median_mad(vals):
    if vals.size == 0:
        return np.nan, np.nan
    med = float(np.median(vals))
    return med, float(np.median(np.abs(vals.astype(np.float64) - med)))


# ----------------------------------------------------------------------------------------------
# morphology (vectorised; see module docstring for definitions)
# ----------------------------------------------------------------------------------------------
def morphology(L, fg, g, labels, K, px_um, edge_margin):
    import cv2
    from scipy import ndimage as ndi
    H, W = L.shape
    rr, cc = np.divmod(fg, W)
    rr = rr.astype(np.float64)
    cc = cc.astype(np.float64)
    area = np.bincount(g, minlength=K).astype(np.float64)
    cy = np.bincount(g, rr, K) / area
    cx = np.bincount(g, cc, K) / area
    dr = rr - cy[g]
    dc = cc - cx[g]
    mrr = np.bincount(g, dr * dr, K) / area
    mcc = np.bincount(g, dc * dc, K) / area
    mrc = np.bincount(g, dr * dc, K) / area
    # skimage inertia tensor [[a, b], [b, c]] = [[mcc, -mrc], [-mrc, mrr]]
    a, b, c = mcc, -mrc, mrr
    half_tr = (a + c) / 2.0
    disc = np.sqrt(np.maximum(((a - c) / 2.0) ** 2 + b ** 2, 0.0))
    l1 = np.maximum(half_tr + disc, 0.0)
    l2 = np.maximum(half_tr - disc, 0.0)
    major = 4.0 * np.sqrt(l1)
    minor = 4.0 * np.sqrt(l2)
    with np.errstate(divide="ignore", invalid="ignore"):
        ecc = np.where(l1 > 0, np.sqrt(np.maximum(1.0 - l2 / l1, 0.0)), 0.0)
    orient = 0.5 * np.arctan2(-2.0 * b, c - a)
    eq = (a - c) == 0
    orient[eq] = np.where(b[eq] < 0, np.pi / 4.0, -np.pi / 4.0)

    # bounding boxes (C-speed find_objects), exclusive max as skimage
    sl = ndi.find_objects(L)
    bb = np.empty((K, 4), dtype=np.int32)
    for k, lab in enumerate(labels):
        s = sl[lab - 1]
        bb[k] = (s[0].start, s[1].start, s[0].stop, s[1].stop)
    bbox_area = (bb[:, 2] - bb[:, 0]) * (bb[:, 3] - bb[:, 1])

    # perimeter: border = cell px with a 4-neighbour of another label/background/outside image
    Lp = np.pad(L, 1)
    C = Lp[1:-1, 1:-1]
    fgm = C != 0
    interior = fgm.copy()
    for dy, dx in NB4:
        interior &= Lp[1 + dy:1 + dy + H, 1 + dx:1 + dx + W] == C
    border = fgm & ~interior
    del interior
    Bp = np.pad(border, 1)
    code = border.astype(np.uint8)
    for (dy, dx), w in NB8_W:
        same = Bp[1 + dy:1 + dy + H, 1 + dx:1 + dx + W] & (Lp[1 + dy:1 + dy + H, 1 + dx:1 + dx + W] == C)
        code += (w * same).astype(np.uint8)
    bidx = np.flatnonzero(border)
    lut = np.full(int(L.max()) + 1, -1, np.int64)
    lut[labels] = np.arange(K)
    bg_ = lut[L.ravel()[bidx]]
    perim = np.bincount(bg_, PERIM_W[code.ravel()[bidx]], K)
    del code, Bp, Lp, border

    # convex area exactly as skimage (convex_hull_image, offset_coordinates=True, include_borders=True):
    # hull of the pixel-edge midpoints (r+-0.5, c), (r, c+-0.5) of the border pixels, then the number
    # of pixel centres inside or on that hull.  Doubled coordinates keep the hull integer-exact.
    order = np.argsort(bg_, kind="stable")
    br, bc = np.divmod(bidx[order], W)
    nb = np.bincount(bg_, minlength=K)
    ends = np.cumsum(nb)
    starts = ends - nb
    offs = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], np.int32)  # (dx, dy) in doubled units
    base = np.stack([2 * bc.astype(np.int32), 2 * br.astype(np.int32)], 1)
    allpts = np.ascontiguousarray((base[:, None, :] + offs[None]).reshape(-1, 1, 2))
    del base
    hulls = [cv2.convexHull(allpts[4 * starts[k]:4 * ends[k]]).reshape(-1, 2) for k in range(K)]
    hn = np.array([len(h) for h in hulls], np.int64)
    hv = np.concatenate(hulls).astype(np.int64)
    del allpts, hulls
    hg = np.repeat(np.arange(K), hn)
    hstart = np.cumsum(hn) - hn
    nxt = np.arange(len(hv)) + 1
    nxt[hstart + hn - 1] = hstart  # close each polygon
    x0, y0 = hv[:, 0], hv[:, 1]
    x1, y1 = x0[nxt], y0[nxt]
    # rows (even doubled y) spanned by each cell's hull
    rmin = -(-np.minimum.reduceat(y0, hstart) // 2)
    rmax = np.maximum.reduceat(y0, hstart) // 2
    nrow = np.maximum(rmax - rmin + 1, 0)
    rowoff = np.cumsum(nrow) - nrow
    # intersections of every sloped edge with the even rows it spans (horizontal edges add nothing:
    # their end points are end points of the neighbouring sloped edges)
    sl_ = y1 != y0
    ex0, ey0, ex1, ey1, eg = x0[sl_], y0[sl_], x1[sl_], y1[sl_], hg[sl_]
    elo = -(-np.minimum(ey0, ey1) // 2)
    ehi = np.maximum(ey0, ey1) // 2
    ecnt = np.maximum(ehi - elo + 1, 0)
    rep = np.repeat(np.arange(len(ecnt)), ecnt)
    row = elo[rep] + (np.arange(len(rep)) - np.repeat(np.cumsum(ecnt) - ecnt, ecnt))
    Y = 2.0 * row
    xs = ex0[rep] + (Y - ey0[rep]) * (ex1[rep] - ex0[rep]) / (ey1[rep] - ey0[rep])
    kidx = rowoff[eg[rep]] + (row - rmin[eg[rep]])
    ntot = int(nrow.sum())
    xl = np.full(ntot, np.inf)
    xr = np.full(ntot, -np.inf)
    np.minimum.at(xl, kidx, xs)
    np.maximum.at(xr, kidx, xs)
    eps = 1e-9
    cnt = np.clip(np.floor((xr + eps) / 2.0) - np.ceil((xl - eps) / 2.0) + 1.0, 0, None)
    cnt[~np.isfinite(cnt)] = 0.0
    conv_area = np.bincount(np.repeat(np.arange(K), nrow), cnt, K)

    with np.errstate(divide="ignore", invalid="ignore"):
        m = {
            "area_px": area,
            "area_um2": area * px_um ** 2,
            "perimeter_px": perim,
            "perimeter_um": perim * px_um,
            "equiv_diam_um": np.sqrt(4.0 * area / np.pi) * px_um,
            "major_axis_um": major * px_um,
            "minor_axis_um": minor * px_um,
            "aspect_ratio": np.where(minor > 0, major / minor, np.nan),
            "eccentricity": ecc,
            "circularity": np.where(perim > 0, 4.0 * np.pi * area / perim ** 2, np.nan),
            "solidity": area / conv_area,
            "extent": area / bbox_area,
            "orientation": orient,
            "centroid_y": cy,
            "centroid_x": cx,
            "bbox_min_row": bb[:, 0], "bbox_min_col": bb[:, 1],
            "bbox_max_row": bb[:, 2], "bbox_max_col": bb[:, 3],
        }
    em = int(edge_margin)
    m["edge_cell"] = ((bb[:, 0] <= em) | (bb[:, 1] <= em) |
                      (bb[:, 2] - 1 >= H - 1 - em) | (bb[:, 3] - 1 >= W - 1 - em))
    return m


# ----------------------------------------------------------------------------------------------
# per-frame features
# ----------------------------------------------------------------------------------------------
def het_metrics(S, bg, sd, mean_bc, valid, top_fraction):
    """Heterogeneity on x = I - bg per group from a Seg of raw values (ascending within group)."""
    n = S.n.astype(np.float64)
    x = S.v - np.nan_to_num(bg, nan=0.0)[S.g]
    xc = np.maximum(x, 0.0)
    sx = S.sum(xc)
    rank = np.arange(len(S.v), dtype=np.float64) - S.starts[S.g] + 1.0
    k_top = np.maximum(np.ceil(top_fraction * n), 1.0)
    is_top = rank > (n - k_top)[S.g]
    with np.errstate(divide="ignore", invalid="ignore"):
        xlogx = np.where(xc > 0, xc * np.log(np.where(xc > 0, xc, 1.0)), 0.0)
        gini = 2.0 * S.sum(rank * xc) / (n * sx) - (n + 1.0) / n
        ent = (np.log(sx) - S.sum(xlogx) / sx) / np.log(n)
        top = S.sum(xc * is_top) / sx
        cv = sd / mean_bc
    ok = valid & (sx > 0) & (n > 1)
    out = {"cv": np.where(valid, cv, np.nan),
           "gini": np.where(ok, gini, np.nan),
           "entropy_norm": np.where(ok, ent, np.nan),
           "top5_fraction": np.where(ok, top, np.nan)}
    return out


def choose_background(order, reliable, local, local_mad, field, field_mad, empty_c,
                      nonmask, nonmask_mad, empty_mad=np.nan, shaded=None):
    """Per-cell background: annulus median where reliable, else the first finite entry of `order`
    (field_shaded, field, empty_well, nonmask).  Returns (bg, raw MAD, source label)."""
    K = len(local)
    used = np.where(reliable, local, np.nan)
    mad = np.where(reliable, local_mad, np.nan)
    src = np.where(reliable, "local", "none").astype(object)
    for s in order:
        need = ~np.isfinite(used)
        if not need.any():
            break
        if s == "field_shaded" and shaded is not None:
            m = need & np.isfinite(shaded)
            used[m], mad[m], src[m] = shaded[m], field_mad, "field_shaded"
        elif s == "field" and np.isfinite(field):
            used[need], mad[need], src[need] = field, field_mad, "field"
        elif s == "empty_well" and empty_c is not None:
            m = need & np.isfinite(empty_c)
            used[m], mad[m], src[m] = empty_c[m], empty_mad, "empty_well"
        elif s == "nonmask" and np.isfinite(nonmask):
            used[need], mad[need], src[need] = nonmask, nonmask_mad, "nonmask"
        elif s not in ("field_shaded", "field", "empty_well", "nonmask"):
            raise ValueError(f"unknown features.bg_fallback_order entry {s!r}")
    assert len(used) == K
    return used, mad, src


def bg_geometry(L, Q, bgc, fc):
    """Distance-transform background geometry shared by feature extraction and QC figures.

    Returns dict: dflat (distance of every px to the nearest cell px; inf without cells),
    near_flat (flat index of that nearest cell px, or None), field_sel (bool, far px kept),
    ring (bool, annulus px kept), bright (bool or None: excluded unsegmented material),
    thr (exclusion threshold or NaN), dark_level / dark_sigma (see dark_level)."""
    import cv2
    from scipy import ndimage as ndi
    H, W = L.shape
    Lf = L.ravel()
    near_flat = None
    if Lf.any():
        dist, inds = ndi.distance_transform_edt(L == 0, return_indices=True)
        dflat = dist.ravel()
        near_flat = inds[0].ravel().astype(np.int64) * W + inds[1].ravel()
        del inds, dist
    else:
        dflat = np.full(Lf.size, np.inf)
    field_sel = dflat > bgc["ring_outer_px"]
    ring = ((dflat >= bgc["ring_inner_px"]) & (dflat <= bgc["ring_outer_px"]) &
            (dflat > bgc["exclude_dilation_px"]))
    # unsegmented fluorescent material (cells missed by the BF segmentation, debris): background px
    # whose smoothed quant intensity exceeds the frame's background level by k robust sigma are removed
    # from the annulus and field sets (nearest-cell assignment cannot exclude cells absent from the mask)
    bright, thr = None, np.nan
    kx = fc["annulus_exclude_bright_k"]
    if kx is not None:
        ref = Q.ravel()[field_sel]
        if ref.size < fc["min_field_bg_pixels"]:
            ref = Q.ravel()[(Lf == 0) & (dflat >= bgc["ring_inner_px"])]
        lvl, lsig = dark_level(ref, fc["dark_level_hist_smooth_counts"])
        del ref
        if np.isfinite(lvl) and np.isfinite(lsig) and lsig > 0:
            sig = float(fc["annulus_exclude_smooth_sigma_px"])
            Qs = cv2.GaussianBlur(Q.astype(np.float32), (0, 0), sig) if sig > 0 else Q.astype(np.float32)
            thr = lvl + kx * lsig
            bright = (Qs > thr).ravel() & (Lf == 0)
            del Qs
    else:
        lvl, lsig = np.nan, np.nan
    return {"dflat": dflat, "near_flat": near_flat, "field_sel": field_sel, "ring": ring,
            "bright": bright, "thr": thr, "dark_level": lvl, "dark_sigma": lsig}


def process_frame(cfg, fc, ctx, ds, well, field, tp, log):
    """Return (cells DataFrame, frame-QC dict, per-step timings)."""
    import pandas as pd
    import cv2
    tm = {}
    t0 = time.perf_counter()
    sat = cfg["saturation_value"]
    px_um = float(cfg["pixel_size_um"])
    qc = cfg["qc"]
    bgc = cfg["background"]
    qrole, mrole = cfg["quant_channel_role"], cfg["secondary_channel_role"]

    L = common.read_mask(cfg, ds, well, field, tp)
    if L.dtype != np.uint16:
        L = L.astype(np.uint16)
    im = {r: common.read_channel(cfg, ds, well, field, r, tp) for r in ("fl_low", "fl_mid", "fl_high", "bf")}
    for r, a in im.items():
        if a.shape != L.shape:
            raise ValueError(f"shape mismatch mask {L.shape} vs {r} {a.shape}")
    Q, M = im[qrole], im[mrole]
    tm["read"] = time.perf_counter() - t0
    H, W = L.shape
    Lf = L.ravel()

    # --- frame-level BF focus
    t = time.perf_counter()
    lap = cv2.Laplacian(im["bf"].astype(np.float32), cv2.CV_32F, ksize=int(fc["bf_laplacian_ksize"]))
    bf_var = float(lap.var(dtype=np.float64))
    bf_mean = float(im["bf"].mean())
    del lap
    tm["bf"] = time.perf_counter() - t

    fg = np.flatnonzero(Lf)
    confl = fg.size / Lf.size
    qcrow = {"dataset": ds, "well": well, "field": int(field), "timepoint": int(tp),
             "time_min": ctx["times"].get((well, int(field), int(tp)), np.nan),
             "confluency": confl, "confluent_frame": bool(confl > qc["confluency_flag"]),
             "bf_focus_var_lap": bf_var, "bf_mean": bf_mean,
             "bf_focus_var_lap_norm": bf_var / bf_mean ** 2 if bf_mean > 0 else np.nan}
    for r in ("fl_low", "fl_mid", "fl_high"):
        qcrow[f"sat_frac_img_{r[3:]}"] = float((im[r] >= sat).mean())
        eb = ctx["empty_bg"](ds, r, tp)
        qcrow[f"bg_empty_well_{r[3:]}"] = float(np.nanmedian(eb)) if eb is not None else np.nan

    # --- labels / pixel groups
    lab = Lf[fg].astype(np.int64)
    K = 0
    if fg.size:
        nlab = int(lab.max()) + 1
        counts = np.bincount(lab, minlength=nlab)
        labels = np.flatnonzero(counts)
        K = len(labels)
    qcrow["n_cells"] = K
    # --- distance transform: annulus + field background
    t = time.perf_counter()
    geo = bg_geometry(L, Q, bgc, fc)
    dflat, near_flat, field_sel, bright = geo["dflat"], geo["near_flat"], geo["field_sel"], geo["bright"]
    qcrow["bg_dark_level"], qcrow["bg_dark_sigma"] = geo["dark_level"], geo["dark_sigma"]
    rel = geo["dark_sigma"] / geo["dark_level"] if geo["dark_level"] and geo["dark_level"] > 0 else np.nan
    qcrow["bg_dark_rel_sigma"] = rel
    qcrow["bright_excl_threshold"] = geo["thr"]
    if bright is not None:
        qcrow["frac_nonmask_px_bright_excluded"] = float(bright.sum() / max(int((Lf == 0).sum()), 1))
        # fluorescent material >= ring_inner px from every segmented cell, as a fraction of the field:
        # cells missed by the BF segmentation (only detectable for FP-expressing wells)
        qcrow["unseg_fluor_frac"] = float(np.count_nonzero(bright & (dflat >= bgc["ring_inner_px"])) / Lf.size)
        field_sel &= ~bright
    else:
        qcrow["frac_nonmask_px_bright_excluded"] = np.nan
        qcrow["unseg_fluor_frac"] = np.nan
    eq = qcrow.get(f"bg_empty_well_{qrole[3:]}", np.nan)
    qcrow["bg_dark_over_empty"] = geo["dark_level"] / eq if np.isfinite(eq) and eq > 0 else np.nan
    implaus = bool(np.nan_to_num(qcrow["bg_dark_over_empty"] > fc["frame_bg_max_dark_over_empty"], nan=False))
    qcrow["frame_bg_implausible"] = implaus
    qcrow["frame_bg_suspect"] = bool(
        implaus
        or np.nan_to_num(qcrow["unseg_fluor_frac"] > fc["frame_unseg_fluor_flag"], nan=False)
        or np.nan_to_num(rel > fc["frame_bg_max_rel_sigma"], nan=False))
    nfield = int(field_sel.sum())
    qcrow["n_field_bg_px"] = nfield
    fieldbg = {}
    for r in ("fl_low", "fl_mid", "fl_high"):
        if nfield >= fc["min_field_bg_pixels"]:
            fieldbg[r] = robust_median_mad(im[r].ravel()[field_sel])
        else:
            fieldbg[r] = (np.nan, np.nan)
        qcrow[f"bg_field_{r[3:]}"], qcrow[f"bg_field_mad_{r[3:]}"] = fieldbg[r]
    tm["edt_field"] = time.perf_counter() - t
    if K == 0:
        qcrow.update(status="no_cells", n_bg_unreliable=0, t_frame_s=time.perf_counter() - t0)
        return None, qcrow, tm

    lut = np.full(nlab, -1, np.int64)
    lut[labels] = np.arange(K)
    g = lut[lab]

    # --- morphology
    t = time.perf_counter()
    mo = morphology(L, fg, g, labels, K, px_um, qc["edge_margin_px"])
    tm["morph"] = time.perf_counter() - t

    # --- local background annulus (nearest-cell assignment)
    t = time.perf_counter()
    ring_all = geo.pop("ring")
    if bright is not None:
        excl = np.flatnonzero(ring_all & bright)
        n_excl = np.bincount(lut[Lf[near_flat[excl]]], minlength=K)
        ring_all &= ~bright
        del excl
    else:
        n_excl = np.zeros(K, np.int64)
    ring_sel = np.flatnonzero(ring_all)
    del ring_all
    ring_g = lut[Lf[near_flat[ring_sel]]]
    nonmask = Lf == 0
    ring = {}
    for r in (qrole, mrole):
        Sr = Seg(ring_g, im[r].ravel()[ring_sel], K)
        med = Sr.quantile(0.5)
        ring[r] = (med, Sr.mad(med), Sr.n)
    n_bg = ring[qrole][2]
    reliable = n_bg >= bgc["min_ring_pixels"]
    cyi = np.clip(np.rint(mo["centroid_y"]).astype(np.int64), 0, H - 1)
    cxi = np.clip(np.rint(mo["centroid_x"]).astype(np.int64), 0, W - 1)
    bgsel = {}
    for r in (qrole, mrole):
        eb = ctx["empty_bg"](ds, r, tp)
        empty_c = eb[cyi, cxi].astype(np.float64) if eb is not None else None
        # field_shaded: field-background level with the empty-well spatial shading (vignetting of the
        # medium/out-of-focus background, ~95-150 counts across the field) = empty-well value at the
        # centroid + (field median - empty-well median over the same far px)
        shaded = None
        if (empty_c is not None and "field_shaded" in fc["bg_fallback_order"] and np.isfinite(fieldbg[r][0])
                and not reliable.all()):
            shaded = empty_c + (fieldbg[r][0] - float(np.median(eb.ravel()[field_sel])))
        nm_med, nm_mad = (np.nan, np.nan)
        if "nonmask" in fc["bg_fallback_order"] and not reliable.all():
            nm_med, nm_mad = robust_median_mad(im[r].ravel()[nonmask if bright is None else nonmask & ~bright])
        used, umad, src = choose_background(fc["bg_fallback_order"], reliable, ring[r][0], ring[r][1],
                                            fieldbg[r][0], fieldbg[r][1], empty_c, nm_med, nm_mad,
                                            ctx["empty_mad"](ds, r, tp) if empty_c is not None else np.nan,
                                            shaded)
        bgsel[r] = (used, umad, src, empty_c)
    del dflat, near_flat, nonmask, bright, geo
    tm["bg"] = time.perf_counter() - t


    # --- quant-channel intensity statistics
    t = time.perf_counter()
    S = Seg(g, Q.ravel()[fg], K)
    n = S.n.astype(np.float64)
    tot = S.sum(S.v)
    mean = tot / n
    sd = np.sqrt(S.sum((S.v - mean[S.g]) ** 2) / n)
    med = S.quantile(0.5)
    p90, p95, p99 = S.quantile(0.90), S.quantile(0.95), S.quantile(0.99)
    vmin, vmax = S.first(), S.last()
    madc = S.mad(med)
    bg, bgmad, bgsrc, empty_q = bgsel[qrole]
    ff = ctx["flatfield"](ds, qrole)
    ffv = ff[cyi, cxi].astype(np.float64) if ff is not None else np.full(K, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_bc = mean - bg
        median_bc = med - bg
        integ_bc = tot - n * bg
        snr = np.where(bgmad > 0, mean_bc / (1.4826 * bgmad), np.nan)
        s2b = np.where(bg > 0, mean / bg, np.nan)
        mean_bc_ff = np.where(ffv > 0, mean_bc / ffv, np.nan)
        integ_bc_ff = np.where(ffv > 0, integ_bc / ffv, np.nan)
        valid = ((n >= fc["heterogeneity_min_pixels"]) & (mean_bc > 0) &
                 np.nan_to_num(snr >= fc["heterogeneity_min_snr"], nan=False))
        hq = het_metrics(S, bg, sd, mean_bc, valid, fc["top_fraction"])
        okm = valid & (median_bc > 0)
        hq["mad_over_median"] = np.where(okm, madc / median_bc, np.nan)
        hq["p95_over_median"] = np.where(okm, (p95 - bg) / median_bc, np.nan)
        hq["p99_over_median"] = np.where(okm, (p99 - bg) / median_bc, np.nan)
    satn = {r: np.bincount(g, (im[r].ravel()[fg] >= sat).astype(np.float64), K)
            for r in ("fl_low", "fl_mid", "fl_high")}
    satc = {r: satn[r] / n for r in satn}
    # --- secondary (mid) channel sensitivity set
    Sm = Seg(g, M.ravel()[fg], K)
    mean_m = Sm.sum(Sm.v) / n
    sd_m = np.sqrt(Sm.sum((Sm.v - mean_m[Sm.g]) ** 2) / n)
    bgm, bgmad_m = bgsel[mrole][0], bgsel[mrole][1]
    with np.errstate(divide="ignore", invalid="ignore"):
        mbc = mean_m - bgm
        snr_m = np.where(bgmad_m > 0, mbc / (1.4826 * bgmad_m), np.nan)
        valid_m = ((n >= fc["heterogeneity_min_pixels"]) & (mbc > 0) &
                   np.nan_to_num(snr_m >= fc["heterogeneity_min_snr"], nan=False))
        hm = het_metrics(Sm, bgm, sd_m, mbc, valid_m, fc["top_fraction"])
    del S, Sm
    tm["intensity"] = time.perf_counter() - t

    # --- foci (foci.py API; primary unprefixed, other methods "{m}__", mid channel "mid__")
    t = time.perf_counter()
    foci_out = {}
    fmod = ctx["foci"]
    if fmod is not None:
        bg_arr = np.zeros(nlab, np.float64)
        fill = np.nanmedian(bg) if np.isfinite(bg).any() else float(np.median(Q[L == 0]))
        bg_arr[labels] = np.where(np.isfinite(bg), bg, fill)
        img_q = Q.astype(np.float32)
        runs = [(m, img_q, bg_arr, "" if m == ctx["primary"] else f"{m}__") for m in ctx["methods"]]
        if fc["mid_channel_foci"]:
            bg_arr_m = np.zeros(nlab, np.float64)
            fill_m = np.nanmedian(bgm) if np.isfinite(bgm).any() else float(np.median(M[L == 0]))
            bg_arr_m[labels] = np.where(np.isfinite(bgm), bgm, fill_m)
            runs.append((ctx["primary"], M.astype(np.float32), bg_arr_m, "mid__"))
        preps = {}
        for m, img, bga, prefix in runs:
            t1 = time.perf_counter()
            params = (cfg.get("foci") or {}).get(m, {})
            kw = {}
            if ctx["foci_has_prep"]:  # optional per-image cache (J, smoothing, per-cell noise) shared by methods
                pk = "mid" if prefix == "mid__" else "q"
                if pk not in preps:
                    preps[pk] = fmod.prepare(img, L, bga, params)
                kw["prep"] = preps[pk]
            flab = fmod.detect(img, L, bga, m, params, **kw)
            outside = int(np.count_nonzero((flab > 0) & (L == 0)))
            if outside:
                warn_once(log, f"foci_outside:{m}",
                          f"foci.detect({m}) returned {outside} focus px outside cell masks")
            fdf = fmod.focus_features(img, L, bga, flab).reindex(labels)
            missing = (fdf["n_foci"].isna().to_numpy() if "n_foci" in fdf else np.ones(K, bool))
            if prefix == "mid__":
                keep = ("fraction_of_total_fluorescence_in_foci", "n_foci")
            else:
                keep = FOCI_COLS
            for col in keep:
                if col not in fdf:
                    warn_once(log, f"foci_col:{col}", f"foci.focus_features lacks column {col} -> NaN")
                    vals = np.full(K, np.nan)
                else:
                    vals = fdf[col].to_numpy(dtype=np.float64, na_value=np.nan)
                if col in FOCI_ZERO_IF_ABSENT:
                    vals = np.where(missing, 0.0, vals)
                foci_out[prefix + col] = vals
            if missing.any():
                warn_once(log, f"foci_missing:{m}{prefix}",
                          f"foci.focus_features({m}) omitted some cell labels -> filled as 'no foci'")
            tm[f"foci_{prefix or 'q__'}{m}"] = time.perf_counter() - t1
            del flab, fdf
        del preps
    tm["foci"] = time.perf_counter() - t

    # --- assemble
    t = time.perf_counter()
    area = mo["area_px"]
    too_small = area < qc["min_cell_area_px"]
    too_large = area > qc["max_cell_area_px"]
    reasons = np.full(K, "", dtype=object)
    for cond, name in ((mo["edge_cell"], "edge"), (too_small, "too_small"), (too_large, "too_large"),
                       (mo["solidity"] < fc["min_solidity"], "low_solidity")):
        reasons[cond] = reasons[cond] + ";" + name
    segqc = np.array([s[1:] if s else "ok" for s in reasons], dtype=object)
    bg_unrel = ~reliable | qcrow["frame_bg_implausible"]
    nanK = np.full(K, np.nan)

    d = {"dataset": ds, "well": well, "field": np.int32(field), "timepoint": np.int32(tp),
         "time_min": qcrow["time_min"], "label": labels.astype(np.int32),
         "cell_id": [f"{ds}_{well}_f{int(field)}_t{int(tp):03d}_c{int(lb)}" for lb in labels]}
    for k in ("area_px", "area_um2", "perimeter_px", "perimeter_um", "equiv_diam_um", "major_axis_um",
              "minor_axis_um", "aspect_ratio", "eccentricity", "circularity", "solidity", "extent",
              "orientation", "centroid_y", "centroid_x", "bbox_min_row", "bbox_min_col", "bbox_max_row",
              "bbox_max_col"):
        d[k] = mo[k]
    d["area_px"] = area.astype(np.int32)
    d.update({
        "edge_cell": mo["edge_cell"], "too_small": too_small, "too_large": too_large,
        "saturated": satc[qrole] > qc["saturated_pixel_fraction_flag"],
        "sat_frac_low": satc["fl_low"], "sat_frac_mid": satc["fl_mid"], "sat_frac_high": satc["fl_high"],
        "low_snr": np.nan_to_num(s2b < qc["low_snr_ratio"], nan=True).astype(bool),
        "bg_unreliable": bg_unrel, "segmentation_qc": segqc,
        "confluent_frame": qcrow["confluent_frame"], "frame_confluency": confl,
        "frame_unseg_fluor_frac": qcrow["unseg_fluor_frac"], "frame_bg_suspect": qcrow["frame_bg_suspect"],
        "frame_bg_implausible": qcrow["frame_bg_implausible"],
        "bg_local": ring[qrole][0], "bg_local_mad": ring[qrole][1], "n_bg_px": n_bg.astype(np.int32),
        "n_bg_px_bright_excluded": n_excl.astype(np.int32),
        "bg_field": fieldbg[qrole][0],
        "bg_empty_well": empty_q if empty_q is not None else nanK,
        "bg_used": bg, "bg_used_mad": bgmad, "bg_source": bgsrc,
        "mean_fluorescence": mean, "median_fluorescence": med, "integrated_fluorescence": tot,
        "sd_fluorescence": sd, "p90": p90, "p95": p95, "p99": p99,
        "max_fluorescence": vmax, "min_fluorescence": vmin,
        "mean_bc": mean_bc, "integrated_bc": integ_bc, "median_bc": median_bc, "snr": snr,
        "signal_to_bg": s2b, "flatfield_value": ffv, "ff_available": bool(ff is not None),
        "mean_bc_ff": mean_bc_ff, "integrated_bc_ff": integ_bc_ff,
        "cv": hq["cv"], "mad_over_median": hq["mad_over_median"], "gini": hq["gini"],
        "entropy_norm": hq["entropy_norm"], "p95_over_median": hq["p95_over_median"],
        "p99_over_median": hq["p99_over_median"], "top5_fraction": hq["top5_fraction"],
    })
    prim = [c for c in FOCI_COLS]
    for c in prim:
        d[c] = foci_out.get(c, nanK)
    d["aggregation_index"] = d["fraction_of_total_fluorescence_in_foci"]
    for m in ctx["methods"]:
        if m != ctx["primary"]:
            for c in FOCI_COLS:
                d[f"{m}__{c}"] = foci_out.get(f"{m}__{c}", nanK)
    d.update({"mid__mean_bc": mbc, "mid__cv": hm["cv"], "mid__top5_fraction": hm["top5_fraction"],
              "mid__fraction_of_total_fluorescence_in_foci":
                  foci_out.get("mid__fraction_of_total_fluorescence_in_foci", nanK),
              "mid__n_foci": foci_out.get("mid__n_foci", nanK),
              "mid__sat_frac": satc[mrole], "mid__bg_used": bgm,
              "bf_focus_var_lap": bf_var})
    df = pd.DataFrame(d)
    if fc["float_dtype"] == "float32":
        for c in df.columns:
            if df[c].dtype == np.float64 and c not in KEEP_FLOAT64:
                df[c] = df[c].astype(np.float32)
    tot_area = float(area.sum())
    qcrow.update({
        "n_bg_unreliable": int(bg_unrel.sum()), "frac_bg_unreliable": float(bg_unrel.mean()),
        "n_annulus_too_small": int((~reliable).sum()),
        "n_edge": int(mo["edge_cell"].sum()), "n_too_small": int(too_small.sum()),
        "n_too_large": int(too_large.sum()), "median_area_px": float(np.median(area)),
        "median_bg_local": float(np.nanmedian(ring[qrole][0])) if np.isfinite(ring[qrole][0]).any() else np.nan,
        "median_mean_bc": float(np.nanmedian(mean_bc)) if np.isfinite(mean_bc).any() else np.nan,
        "cell_sat_frac_low": float(satn["fl_low"].sum() / tot_area),
        "cell_sat_frac_mid": float(satn["fl_mid"].sum() / tot_area),
        "cell_sat_frac_high": float(satn["fl_high"].sum() / tot_area),
        "ff_available": bool(ff is not None), "foci_primary_method": ctx["primary"] if fmod else "",
        "status": "ok",
    })
    tm["assemble"] = time.perf_counter() - t
    qcrow["t_frame_s"] = time.perf_counter() - t0
    qcrow["t_foci_s"] = tm["foci"]
    return df, qcrow, tm


# ----------------------------------------------------------------------------------------------
# context (optional sibling modules, caches), resume signature
# ----------------------------------------------------------------------------------------------
_CTX = None


def select_foci_methods(avail, primary, fc, all_methods):
    """Foci detectors to run: the primary first, then either every other foci.METHODS detector
    (all_methods, pilot / method study) or the first features.max_secondary_foci_methods entries of
    features.full_run_foci_methods that differ from the primary (runtime: full run)."""
    if all_methods:
        want = list(avail)
    else:
        want = fc["full_run_foci_methods"]
        want = [want] if isinstance(want, str) else list(want or [])
        bad = [m for m in want if m not in avail]
        if bad:
            raise SystemExit(f"features.full_run_foci_methods {bad} not in foci.METHODS {avail}")
        nmax = int(fc["max_secondary_foci_methods"])
        want = [m for m in dict.fromkeys(want) if m != primary][:max(nmax, 0)]
    return [primary] + [m for m in want if m != primary]


def build_context(cfg, log, allow_missing_foci=False, all_methods=False):
    global _CTX
    if _CTX is not None:
        return _CTX
    fc = feat_cfg(cfg, log)
    if "foci_methods" in (cfg.get("features") or {}):
        warn_once(log, "cfg_old_foci_methods", "config features.foci_methods is obsolete and ignored "
                  "(use features.full_run_foci_methods / max_secondary_foci_methods or --all-foci-methods)")
    foci, why = optional_module("foci")
    if foci is None:
        if not allow_missing_foci:
            raise SystemExit(f"{why}: foci columns cannot be computed (use --allow-missing-foci to run "
                             f"without them; such outputs are never marked complete)")
        log.warning(f"{why}: foci columns will be NaN (--allow-missing-foci)")
    fcfg = cfg.get("foci") or {}
    primary = fcfg.get("primary_method")
    if not primary:
        primary = "tophat"
        log.warning("config foci.primary_method missing -> default 'tophat' (06_detect_foci.py should set it)")
    methods = []
    if foci is not None:
        avail = list(foci.METHODS)
        if primary not in avail:
            raise SystemExit(f"foci.primary_method {primary!r} not in foci.METHODS {avail}")
        methods = select_foci_methods(avail, primary, fc, all_methods)
        log.info(f"foci methods: {methods} (primary {primary!r} unprefixed"
                 f"{', --all-foci-methods' if all_methods else ''}; mid channel: "
                 f"{primary if fc['mid_channel_foci'] else 'off'})")
        for m in methods:
            if m not in fcfg:
                warn_once(log, f"foci_params:{m}", f"config foci.{m} missing -> foci.detect gets params={{}}")
    prepro, why_p = optional_module("prepro")
    if prepro is None:
        log.warning(f"{why_p}: flat-field (mean_bc_ff) and empty-well background will be NaN")
    ff_cache, eb_cache = {}, {}

    def flatfield(ds, role):
        if (ds, role) not in ff_cache:
            val = None
            if prepro is not None:
                try:
                    val = prepro.load_flatfield(cfg, ds, role)
                except Exception as e:  # prepro must degrade gracefully; guard anyway
                    warn_once(log, f"ff_err:{ds}{role}", f"prepro.load_flatfield({ds},{role}) failed: {e!r}")
            if val is None:
                warn_once(log, f"ff_none:{ds}{role}", f"no flat-field for {ds} {role} -> *_ff NaN, ff_available False")
            ff_cache[(ds, role)] = val
        return ff_cache[(ds, role)]

    def empty_bg(ds, role, tp):
        key = (ds, role, int(tp))
        if key not in eb_cache:
            if len(eb_cache) > 6:
                eb_cache.clear()
            val = None
            if prepro is not None:
                try:
                    val = prepro.empty_bg_image(cfg, ds, role, int(tp))
                except Exception as e:
                    warn_once(log, f"eb_err:{ds}{role}", f"prepro.empty_bg_image({ds},{role}) failed: {e!r}")
            if val is None:
                warn_once(log, f"eb_none:{ds}{role}", f"no empty-well background for {ds} {role} -> NaN")
            eb_cache[key] = val
        return eb_cache[key]

    tc_cache = {}

    def empty_mad(ds, role, tp):
        """Raw (unscaled) spatial MAD of the empty wells' pixels at `tp` (01b background_timecourse
        column 'mad'); the noise scale for cells whose background falls back to the empty-well
        image (NaN if unavailable).  Includes the field-wide illumination/offset pattern, so it is
        >= a local annulus MAD -> the resulting snr is conservative."""
        if ds not in tc_cache:
            tc_cache[ds] = None
            p = common.out_path(cfg, "01_preprocessing", f"background_timecourse_{ds}.csv", mkdir=False)
            if os.path.exists(p):
                try:
                    import pandas as pd
                    t = pd.read_csv(p, usecols=["timepoint", "role", "mad"])
                    tc_cache[ds] = {(r.role, int(r.timepoint)): float(r.mad) for r in t.itertuples()}
                except Exception as e:
                    warn_once(log, f"tc_err:{ds}", f"cannot read {p}: {e!r} -> empty-well MAD NaN")
        d = tc_cache[ds]
        return np.nan if d is None else d.get((role, int(tp)), np.nan)

    has_prep = False
    if foci is not None and hasattr(foci, "prepare"):
        import inspect
        has_prep = "prep" in inspect.signature(foci.detect).parameters
    foci_hash = None
    if foci is not None:
        err = foci_selftest(foci, methods, fcfg, has_prep)
        if err:
            if not allow_missing_foci:
                raise SystemExit(f"foci.py self-test failed ({err}); fix foci.py / config foci: "
                                 f"(or run with --allow-missing-foci: foci columns NaN, outputs incomplete)")
            log.warning(f"foci self-test failed ({err}) -> foci columns NaN (--allow-missing-foci)")
            foci, methods, has_prep = None, [], False
        else:
            with open(foci.__file__, "rb") as fh:
                foci_hash = hashlib.sha1(fh.read()).hexdigest()[:12]
    _CTX = {"fc": fc, "foci": foci, "foci_has_prep": has_prep, "methods": methods, "primary": primary,
            "foci_hash": foci_hash, "prepro": prepro,
            "flatfield": flatfield, "empty_bg": empty_bg, "empty_mad": empty_mad, "times": {}}
    return _CTX


def foci_selftest(foci, methods, fcfg, has_prep):
    """Call the foci.py API once per method on a small synthetic frame (two touching cells, one
    bright spot) so that a config/API mismatch fails fast instead of failing every frame of a run.
    Returns None if OK, else a short error string.  Checks: detect returns an int array of the
    image shape, no focus px outside cells, no focus spanning two cells; focus_features returns a
    DataFrame indexed by every cell label with the FOCI_COLS columns."""
    H = W = 64
    yy, xx = np.mgrid[:H, :W]
    L = np.zeros((H, W), np.uint16)
    L[(yy - 32) ** 2 + (xx - 20) ** 2 <= 12 ** 2] = 1
    L[((yy - 32) ** 2 + (xx - 44) ** 2 <= 12 ** 2) & (L == 0)] = 2
    rng = np.random.default_rng(0)
    img = (100.0 + rng.normal(0, 3, (H, W))).astype(np.float32)
    img[L > 0] += 400.0
    img += (2000.0 * np.exp(-((yy - 32) ** 2 + (xx - 20) ** 2) / (2 * 1.2 ** 2))).astype(np.float32)
    bg = np.array([0.0, 100.0, 100.0])
    try:
        preps = None
        for m in methods:
            params = fcfg.get(m, {})
            kw = {}
            if has_prep:
                preps = preps or foci.prepare(img, L, bg, params)
                kw["prep"] = preps
            fl = np.asarray(foci.detect(img, L, bg, m, params, **kw))
            if fl.shape != L.shape or not np.issubdtype(fl.dtype, np.integer):
                return f"detect({m}) returned {fl.dtype} {fl.shape}"
            if np.any((fl > 0) & (L == 0)):
                return f"detect({m}) returned focus px outside cells"
            if fl.max() > 0:
                pairs = np.unique(np.stack([fl[fl > 0], L[fl > 0]], 1), axis=0)
                if len(np.unique(pairs[:, 0])) != len(pairs):
                    return f"detect({m}) returned a focus spanning two cells"
            df = foci.focus_features(img, L, bg, fl)
            miss = [c for c in FOCI_COLS if c not in df.columns]
            if miss or not set([1, 2]).issubset(set(int(i) for i in df.index)):
                return f"focus_features({m}) columns missing {miss} or labels missing (index {list(df.index)})"
    except Exception as e:
        return f"{type(e).__name__}: {e}"
    return None


# features: keys that do not change any per-cell value (method choice is tracked per method below;
# QC-figure / compression settings) -> excluded from the resume hash, so editing them never forces a
# recompute of complete outputs
SIG_EXCLUDE_FEATURES = {"full_run_foci_methods", "max_secondary_foci_methods", "qc_max_rows_per_field",
                        "annulus_qc_frames", "parquet_compression"}


def _hash(obj):
    return hashlib.sha1(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:12]


def signature_covers(old, new):
    """True if an output made with signature `old` contains everything a run with `new` would write:
    identical inputs/settings, and every foci method of `new` computed with identical parameters
    (an --all-foci-methods pilot output therefore satisfies a later default run: no recompute)."""
    if not isinstance(old, dict) or not isinstance(new, dict):
        return False
    skip = {"foci_methods", "foci_params"}
    if {k: v for k, v in old.items() if k not in skip} != {k: v for k, v in new.items() if k not in skip}:
        return False
    op, np_ = old.get("foci_params") or {}, new.get("foci_params") or {}
    return all(m in op and op[m] == np_.get(m) for m in new.get("foci_methods") or [])


def input_signature(cfg, ctx, ds):
    rel = {k: cfg.get(k) for k in ("background", "qc", "pixel_size_um",
                                   "saturation_value", "quant_channel_role", "secondary_channel_role")}
    rel["features"] = {k: v for k, v in (cfg.get("features") or {}).items() if k not in SIG_EXCLUDE_FEATURES}
    rel["channels"] = cfg["datasets"][ds]["channels"]
    # foci: only the primary choice (base hash) and the parameters of the methods actually computed
    # (per method, below); foci.study / selection_criterion (06_detect_foci.py sweep settings) are
    # not inputs of this script
    fcfg = cfg.get("foci") or {}
    rel["foci_primary"] = ctx["primary"]
    rel["foci_primary_params"] = fcfg.get(ctx["primary"])  # also the mid__ detector
    h = _hash(rel)
    q = cfg["quant_channel_role"]
    # modification times of the 01b outputs read here: a re-run of the preprocessing (new flat-field /
    # empty-well model) changes bg_empty_well / *_ff values -> complete outputs must be recomputed
    pre = {}
    for role in (q, cfg["secondary_channel_role"]):
        for stem in (f"flatfield_{ds}_{role}.npy", f"flatfield_{ds}_{role}.json", f"empty_bg_{ds}_{role}.npy"):
            p = common.out_path(cfg, "01_preprocessing", stem, mkdir=False)
            pre[stem] = int(os.path.getmtime(p)) if os.path.exists(p) else None
    p = common.out_path(cfg, "01_preprocessing", f"background_timecourse_{ds}.csv", mkdir=False)
    pre["timecourse"] = int(os.path.getmtime(p)) if os.path.exists(p) else None
    ph = hashlib.sha1(json.dumps(pre, sort_keys=True).encode()).hexdigest()[:12]
    return {"script_version": SCRIPT_VERSION, "cfg_hash": h, "foci": ctx["foci"] is not None,
            "foci_py_sha1": ctx.get("foci_hash"),
            "foci_methods": list(ctx["methods"]), "primary": ctx["primary"],
            "foci_params": {m: _hash(fcfg.get(m)) for m in ctx["methods"]},
            "flatfield": ctx["flatfield"](ds, q) is not None,
            "empty_bg": ctx["empty_bg"](ds, q, 0) is not None, "prepro_inputs": ph}


# ----------------------------------------------------------------------------------------------
# per well-field driver
# ----------------------------------------------------------------------------------------------
def field_paths(cfg, ds, well, field):
    stem = f"{well}_f{int(field):02d}"
    base = common.out_path(cfg, FEAT_DIR, ds)
    qdir = common.out_path(cfg, FEAT_DIR, ds, "_frame_qc")
    return (os.path.join(base, stem + ".parquet"), os.path.join(base, stem + ".json"),
            os.path.join(qdir, stem + ".parquet"))


def run_field(cfg, ctx, ds, well, field, tps_filter, max_frames, overwrite, log):
    import pandas as pd
    fc = ctx["fc"]
    pq_path, js_path, fq_path = field_paths(cfg, ds, well, field)
    sig = input_signature(cfg, ctx, ds)
    restricted = bool(tps_filter) or bool(max_frames)
    if not overwrite and os.path.exists(js_path) and os.path.exists(pq_path):
        try:
            with open(js_path) as f:
                old = json.load(f)
        except Exception:
            old = None
        if old and old.get("complete") and signature_covers(old.get("signature"), sig):
            log.info(f"skip {ds} {well} f{field}: complete, signature unchanged"
                     f"{'' if old.get('signature') == sig else ' (existing output has a superset of foci methods)'}")
            return old
        if old and old.get("complete") and restricted:
            log.info(f"skip {ds} {well} f{field}: a complete output exists; restricted run would "
                     f"overwrite it (use --overwrite)")
            return old
        if old:
            log.info(f"recompute {ds} {well} f{field}: complete={old.get('complete')} "
                     f"signature_changed={old.get('signature') != sig}")
    ft = frame_times(cfg, ds)
    sub = ft[(ft.well == well) & (ft.field == int(field))]
    ctx["times"] = {(well, int(field), int(r.timepoint)): float(r.time_min) for r in sub.itertuples()}
    usable = sorted(int(t) for t in sub.loc[sub.frame_usable, "timepoint"])
    unusable = sorted(int(t) for t in sub.loc[~sub.frame_usable, "timepoint"])
    tps = usable if not tps_filter else [t for t in usable if t in set(tps_filter)]
    have = [t for t in tps if os.path.exists(common.mask_path(cfg, ds, well, field, t))]
    missing = [t for t in tps if t not in set(have)]
    if max_frames and len(have) > max_frames:  # evenly spaced over time, incl. first and last
        idx = np.unique(np.round(np.linspace(0, len(have) - 1, int(max_frames))).astype(int))
        have = [have[i] for i in idx]
    if not have:
        log.warning(f"{ds} {well} f{field}: no masks available ({len(missing)} missing) -> nothing written")
        return {"dataset": ds, "well": well, "field": int(field), "complete": False,
                "n_frames_processed": 0, "missing_masks": missing}
    rows, qcs, failed, tms = [], [], [], []
    t_field = time.perf_counter()
    for tp in have:
        try:
            df, q, tm = process_frame(cfg, fc, ctx, ds, well, field, tp, log)
        except Exception as e:
            log.error(f"{ds} {well} f{field} t{tp}: {type(e).__name__}: {e}\n{traceback.format_exc()}")
            failed.append({"timepoint": tp, "error": f"{type(e).__name__}: {e}"})
            continue
        if df is not None:
            rows.append(df)
        qcs.append(q)
        tms.append(tm)
    if rows:
        out = pd.concat(rows, ignore_index=True)
    else:
        out = pd.DataFrame({"dataset": pd.Series(dtype=str), "well": pd.Series(dtype=str),
                            "field": pd.Series(dtype=np.int32), "timepoint": pd.Series(dtype=np.int32),
                            "label": pd.Series(dtype=np.int32)})
    atomic_parquet(out, pq_path, fc["parquet_compression"])
    qdf = pd.DataFrame(qcs)
    atomic_parquet(qdf, fq_path, fc["parquet_compression"])
    elapsed = time.perf_counter() - t_field
    tdf = pd.DataFrame(tms)
    nfr = len(qcs)
    complete = (not restricted) and not missing and not failed and ctx["foci"] is not None
    info = {"dataset": ds, "well": well, "field": int(field), "complete": bool(complete),
            "signature": sig, "restricted_run": restricted,
            "config_path": os.path.abspath(cfg.get("_config_path") or common.DEFAULT_CFG),
            "n_usable_timepoints": len(usable), "unusable_timepoints": unusable,
            "n_frames_processed": nfr, "n_frames_no_cells": int((qdf.n_cells == 0).sum()) if nfr else 0,
            "missing_masks": missing, "failed": failed, "n_cell_rows": int(len(out)),
            "s_per_frame_wall": elapsed / max(nfr, 1),
            "s_per_frame_excl_foci": float((qdf.t_frame_s - qdf.t_foci_s.fillna(0)).mean())
            if nfr and "t_foci_s" in qdf else np.nan,
            "timing_mean_s": {k: float(v) for k, v in tdf.mean().items()} if nfr else {},
            "peak_rss_mb": peak_rss_mb(), "written": time.strftime("%Y-%m-%d %H:%M:%S")}
    atomic_json(info, js_path)
    log.info(f"{ds} {well} f{field}: {nfr} frames, {len(out)} cell rows, {elapsed / max(nfr, 1):.2f} s/frame "
             f"(excl. foci {info['s_per_frame_excl_foci']:.2f}), missing masks {len(missing)}, failed "
             f"{len(failed)}, complete={complete}, peak RSS {info['peak_rss_mb']:.0f} MB")
    return info


def _worker(job):
    cfg, ds, well, field, tps, maxf, overwrite, allow, all_methods = job
    log = common.get_logger(SCRIPT, cfg)
    ctx = build_context(cfg, log, allow, all_methods)
    try:
        return run_field(cfg, ctx, ds, well, field, tps, maxf, overwrite, log)
    except Exception as e:
        log.error(f"{ds} {well} f{field} failed: {e}\n{traceback.format_exc()}")
        return {"dataset": ds, "well": well, "field": field, "complete": False, "error": repr(e)}


def combine_frame_qc(cfg, ds, log):
    import pandas as pd
    files = sorted(glob.glob(os.path.join(cfg["output_dir"], FEAT_DIR, ds, "_frame_qc", "*.parquet")))
    if not files:
        return None
    df = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    df = df.sort_values(["well", "field", "timepoint"]).reset_index(drop=True)
    path = common.out_path(cfg, FEAT_DIR, f"frame_qc_{ds}.parquet")
    atomic_parquet(df, path, "zstd")
    log.info(f"frame QC {ds}: {len(df)} frames from {len(files)} well-fields -> {path}")
    return df


# ----------------------------------------------------------------------------------------------
# merge: all per-field files + sample names (+ tracking ids)
# ----------------------------------------------------------------------------------------------
TRACK_COLS = ["track_id", "parent_track_id", "link_type", "in_reliable_window"]  # window flag: 03_track_cells.py
KEYS = ["dataset", "well", "field", "timepoint", "label"]


def _track_table(cfg, ds, well, field):
    import pandas as pd
    import pyarrow.parquet as pq
    for stem in (f"{well}_f{int(field):02d}", f"{well}_f{int(field)}"):
        p = os.path.join(cfg["output_dir"], "03_tracking", ds, f"{stem}_tracks.parquet")
        if os.path.exists(p):
            names = pq.read_schema(p).names
            cols = [c for c in KEYS + TRACK_COLS if c in names]
            if not all(k in cols for k in KEYS) or "track_id" not in cols:
                return None, p
            tr = pd.read_parquet(p, columns=cols)
            for k in ("field", "timepoint", "label"):
                tr[k] = tr[k].astype(np.int64)
            tr = tr.drop_duplicates(KEYS)
            return tr, p
    return None, None


def merge_all(cfg, log, out_name="single_cell_frame_features.parquet"):
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    fc = feat_cfg(cfg, log)
    files = []
    for ds in cfg["datasets"]:
        files += sorted(glob.glob(os.path.join(cfg["output_dir"], FEAT_DIR, ds, "*_f[0-9][0-9].parquet")))
    if not files:
        log.warning("merge: no per-field feature files found")
        return None
    # target schema = union over files (first-seen order); conflicting numeric types -> float64
    names, types = [], {}
    for f in files:
        for fld in pq.read_schema(f):
            if fld.name.startswith("__"):
                continue
            if fld.name not in types:
                names.append(fld.name)
                types[fld.name] = set()
            if not pa.types.is_null(fld.type):
                types[fld.name].add(fld.type)
    fields = []
    for nm in names:
        ts = types[nm]
        if len(ts) == 1:
            typ = next(iter(ts))
        elif ts and all(pa.types.is_integer(t) or pa.types.is_floating(t) for t in ts):
            typ = pa.float64()
        else:
            typ = pa.string()
        fields.append(pa.field(nm, typ))
    fields += [pa.field("sample", pa.string()), pa.field("sample_role", pa.string())]
    fields += [pa.field(c, pa.string()) for c in TRACK_COLS]
    schema = pa.schema(fields)
    samples = common.load_samples(cfg)[["dataset", "well", "sample", "sample_role"]]
    out = common.out_path(cfg, FEAT_DIR, out_name)
    tmp = out + ".tmp"
    writer = pq.ParquetWriter(tmp, schema, compression=fc["parquet_compression"])
    manifest, nrows = [], 0
    try:
        for f in files:
            ds = os.path.basename(os.path.dirname(f))
            stem = os.path.basename(f)[:-len(".parquet")]
            well, fpart = stem.rsplit("_f", 1)
            field = int(fpart)
            js = f[:-len(".parquet")] + ".json"
            complete = None
            if os.path.exists(js):
                with open(js) as fh:
                    complete = json.load(fh).get("complete")
            df = pd.read_parquet(f)
            entry = {"file": os.path.relpath(f, cfg["output_dir"]), "rows": int(len(df)), "complete": complete}
            if len(df) == 0:
                manifest.append(entry)
                continue
            df = df.merge(samples, on=["dataset", "well"], how="left")
            tr, tp_path = _track_table(cfg, ds, well, field)
            if tr is not None:
                for k in ("field", "timepoint", "label"):
                    df[k] = df[k].astype(np.int64)
                df = df.merge(tr, on=KEYS, how="left")
                entry["tracks"] = os.path.relpath(tp_path, cfg["output_dir"])
                entry["track_matched_fraction"] = float(df["track_id"].notna().mean())
            for c in TRACK_COLS:
                if c not in df:
                    df[c] = None
                else:
                    df[c] = df[c].astype(object).where(df[c].notna(), None)
            tbl = pa.Table.from_pandas(df, preserve_index=False)
            cols = []
            for fld in schema:
                if fld.name in tbl.column_names:
                    col = tbl[fld.name]
                    if col.type != fld.type:
                        col = col.cast(fld.type, safe=False)
                    cols.append(col)
                else:
                    cols.append(pa.nulls(len(tbl), type=fld.type))
            writer.write_table(pa.Table.from_arrays(cols, schema=schema))
            nrows += len(df)
            manifest.append(entry)
            del df, tbl, cols
    finally:
        writer.close()
    os.replace(tmp, out)
    n_inc = sum(1 for m in manifest if m["complete"] is not True)
    atomic_json({"output": os.path.relpath(out, cfg["output_dir"]), "n_rows": nrows,
                 "n_files": len(manifest), "n_incomplete_files": n_inc, "files": manifest,
                 "written": time.strftime("%Y-%m-%d %H:%M:%S")},
                out[:-len(".parquet")] + ".manifest.json")
    log.info(f"merge: {nrows} rows from {len(manifest)} files ({n_inc} incomplete/partial) -> {out}")
    return out


# ----------------------------------------------------------------------------------------------
# QC figures
# ----------------------------------------------------------------------------------------------
def annulus_figure(cfg, fc, ds, well, field, tp, log):
    """Crop showing per-cell outlines, annulus px coloured by their assigned (nearest) cell, field-bg px
    and background px excluded as unsegmented bright material (same code path as the features)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from skimage.segmentation import find_boundaries
    if not os.path.exists(common.mask_path(cfg, ds, well, field, tp)):
        log.warning(f"annulus QC: no mask for {ds} {well} f{field} t{tp}")
        return None
    bgc = cfg["background"]
    L = common.read_mask(cfg, ds, well, field, tp)
    Q = common.read_channel(cfg, ds, well, field, cfg["quant_channel_role"], tp)
    geo = bg_geometry(L, Q, bgc, fc)
    H, W = L.shape
    near = L.ravel()[geo["near_flat"]].reshape(H, W) if geo["near_flat"] is not None else np.zeros_like(L)
    bright = geo["bright"].reshape(H, W) if geo["bright"] is not None else np.zeros((H, W), bool)
    ring = geo["ring"].reshape(H, W) & ~bright
    far = geo["field_sel"].reshape(H, W) & ~bright
    del geo
    cs = 320  # crop the 320x320 window with the most cells
    best, by, bx = -1, 0, 0
    for y in range(0, H - cs + 1, 80):
        for x in range(0, W - cs + 1, 80):
            nc = len(np.unique(L[y:y + cs, x:x + cs])) - 1
            if nc > best:
                best, by, bx = nc, y, x
    sl = (slice(by, by + cs), slice(bx, bx + cs))
    rng = np.random.default_rng(0)
    cmap = rng.uniform(0.25, 1.0, size=(int(L.max()) + 1, 3))
    rgb = np.zeros((cs, cs, 3), np.float32)
    rs = ring[sl]
    rgb[rs] = cmap[near[sl][rs]]
    rgb[far[sl]] = 0.18
    rgb[bright[sl]] = (1.0, 0.0, 0.0)
    bnd = find_boundaries(L[sl], mode="inner")
    rgb[bnd] = 1.0
    q = Q[sl].astype(np.float32)
    lo, hi = np.percentile(q, [1, 99.7])
    gray = np.clip((q - lo) / max(hi - lo, 1), 0, 1)
    ov = np.dstack([gray] * 3)
    ov[bnd] = (1.0, 1.0, 0.0)
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.6))
    ax[0].imshow(ov)
    ax[0].set_title(f"{cfg['quant_channel_role']} (display {lo:.0f}-{hi:.0f}) + cell outlines", fontsize=10)
    ax[1].imshow(rgb)
    ax[1].set_title(f"annulus {bgc['ring_inner_px']}-{bgc['ring_outer_px']} px, colour = assigned cell; "
                    f"grey = field bg px\nred = excluded bright unsegmented material; white = outlines", fontsize=10)
    for a in ax:
        a.set_xticks([])
        a.set_yticks([])
    fig.suptitle(f"{ds} {well} f{field} t{tp}: crop y{by} x{bx} ({cs} px)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = common.out_path(cfg, "10_qc", "features", f"annulus_{ds}_{well}_f{int(field):02d}_t{int(tp):03d}.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    return out


def _slog(x):
    """sign(x) * log10(1 + |x|): display transform for background-corrected intensities around 0."""
    x = np.asarray(x, np.float64)
    return np.sign(x) * np.log10(1.0 + np.abs(x))


def expression_figure(cfg, ds, df, order, roles):
    """Sanity figure: (a) mean_bc distributions per well (Vector/None must sit at ~0), (b-d) median
    cv / top5_fraction / gini in log10(mean_bc) bins per well (FP-only control vs PolyX at matched
    expression; heterogeneity NaN for snr < features.heterogeneity_min_snr)."""
    import matplotlib.pyplot as plt
    ok = df[df.segmentation_qc == "ok"]
    if ok.empty:
        return None
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.8))
    cmap = plt.get_cmap("tab10")
    edges = np.linspace(-2.5, 4.8, 147)
    lbins = np.arange(0.5, 4.81, 0.2)
    for i, w in enumerate(order):
        s = ok[ok.wl == w]
        well = w.split()[0]
        role = roles.get((ds, well), "polyX")
        ls = "-" if role == "polyX" else ("--" if role == "fp_only_control" else ":")
        col = cmap(i % 10)
        h, _ = np.histogram(_slog(s.mean_bc.dropna()), edges)
        if h.sum():
            axs[0].step(edges[:-1], h / h.sum(), where="post", color=col, ls=ls, lw=1.2,
                        label=f"{w} n={len(s)}")
        lx = np.log10(s.mean_bc.where(s.mean_bc > 0))
        b = np.digitize(lx, lbins)
        for ax, m in zip(axs[1:], ("cv", "top5_fraction", "gini")):
            if m not in s:
                continue
            g = s[m].groupby(b)
            med, cnt = g.median(), g.count()
            keep = (cnt >= 20) & (med.index > 0) & (med.index < len(lbins))
            idx = med.index[keep]
            if len(idx):
                ax.plot(lbins[idx - 1] + 0.1, med[keep].to_numpy(), ls, color=col, lw=1.4, marker=".")
    axs[0].axvline(0, color="k", lw=0.5)
    axs[0].set_xlabel("sign(mean_bc) log10(1+|mean_bc|)  [counts, quant channel]")
    axs[0].set_ylabel("fraction of cells")
    axs[0].set_title("mean_bc per well (':' Vector/None, '--' FP, '-' PolyX)", fontsize=9)
    axs[0].legend(fontsize=6)
    for ax, m in zip(axs[1:], ("cv", "top5_fraction", "gini")):
        ax.set_xlabel("log10(mean_bc)")
        ax.set_title(f"median {m} per 0.2-dex expression bin (>= 20 cells)", fontsize=9)
    fig.suptitle(f"{ds}: expression and heterogeneity sanity check (segmentation_qc 'ok' cells, sampled rows; "
                 f"descriptive, cells are not replicates)", fontsize=10)
    fig.tight_layout()
    p = common.out_path(cfg, "10_qc", "features", f"feature_expression_{ds}.png")
    fig.savefig(p, dpi=100)
    plt.close(fig)
    return p


def frame_qc_figure(cfg, ds, order):
    """Per-frame background / flags over time from frame_qc_{DS}.parquet."""
    import matplotlib.pyplot as plt
    import pandas as pd
    path = common.out_path(cfg, FEAT_DIR, f"frame_qc_{ds}.parquet", mkdir=False)
    if not os.path.exists(path):
        return None
    q = pd.read_parquet(path)
    if q.empty:
        return None
    panels = [("bg_field_low", "field bg (median far px), quant"), ("bg_dark_level", "dark level (lowest hist. peak)"),
              ("bg_empty_well_low", "empty-well bg (median), quant"), ("unseg_fluor_frac", "unsegmented fluorescent frac."),
              ("frac_bg_unreliable", "frac. cells bg_unreliable"), ("confluency", "mask confluency"),
              ("bf_focus_var_lap_norm", "BF var(Laplacian)/mean^2"), ("cell_sat_frac_mid", "cell px saturated, fl_mid")]
    panels = [x for x in panels if x[0] in q]
    fig, axs = plt.subplots(2, 4, figsize=(19, 7.5))
    cmap = plt.get_cmap("tab10")
    for ax, (m, title) in zip(axs.ravel(), panels):
        for i, w in enumerate(order):
            well = w.split()[0]
            for fld, ls in zip(sorted(q.field.unique()), ["-", "--", ":", "-."] * 3):
                s = q[(q.well == well) & (q.field == fld)].sort_values("timepoint")
                if len(s):
                    ax.plot(s.time_min / 60.0, s[m], ls, color=cmap(i % 10), lw=1,
                            label=f"{w} f{fld}" if m == panels[0][0] else None)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("time (h)")
    for ax in axs.ravel()[len(panels):]:
        ax.axis("off")
    axs.ravel()[0].legend(fontsize=6, ncol=2)
    fig.suptitle(f"{ds}: frame QC ({len(q)} frames)", fontsize=10)
    fig.tight_layout()
    p = common.out_path(cfg, "10_qc", "features", f"frame_qc_{ds}.png")
    fig.savefig(p, dpi=100)
    plt.close(fig)
    return p


def qc_plots(cfg, log, datasets):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    fc = feat_cfg(cfg, log)
    samples = common.load_samples(cfg).set_index(["dataset", "well"])["sample"]
    cols = ["dataset", "well", "field", "timepoint", "time_min", "segmentation_qc", "bg_unreliable",
            "area_um2", "circularity", "solidity", "mean_bc", "snr", "bg_used", "cv", "gini",
            "entropy_norm", "top5_fraction", "p99_over_median", "aggregation_index", "mid__mean_bc",
            "sat_frac_low", "sat_frac_mid"]
    outs = []
    for ds in datasets:
        files = sorted(glob.glob(os.path.join(cfg["output_dir"], FEAT_DIR, ds, "*_f[0-9][0-9].parquet")))
        parts = []
        for f in files:
            import pyarrow.parquet as pq
            avail = pq.read_schema(f).names
            df = pd.read_parquet(f, columns=[c for c in cols if c in avail])
            if len(df) > fc["qc_max_rows_per_field"]:
                df = df.sample(fc["qc_max_rows_per_field"], random_state=0)
            parts.append(df)
        if not parts:
            continue
        df = pd.concat(parts, ignore_index=True)
        if df.empty:
            continue
        df["wl"] = [f"{w} ({samples.get((ds, w), '?')})" for w in df.well]
        order = sorted(df.wl.unique(), key=lambda s: int(s.split()[0][1:]))
        ok = df[df.segmentation_qc.isin(["ok"])]
        metrics = [m for m in ["area_um2", "circularity", "solidity", "bg_used", "mean_bc", "snr", "cv",
                               "gini", "entropy_norm", "top5_fraction", "p99_over_median",
                               "aggregation_index"] if m in df]
        nc = 4
        nr = int(np.ceil(len(metrics) / nc))
        fig, axs = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.2 * nr))
        for ax, m in zip(axs.ravel(), metrics):
            data = [ok.loc[ok.wl == w, m].dropna().to_numpy() for w in order]
            ax.boxplot([x if len(x) else [np.nan] for x in data], showfliers=False)
            ax.set_xticks(range(1, len(order) + 1))
            ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
            ax.set_title(m, fontsize=9)
            if m in ("mean_bc", "snr"):
                ax.axhline(0, color="k", lw=0.5)
        for ax in axs.ravel()[len(metrics):]:
            ax.axis("off")
        fig.suptitle(f"{ds}: per-cell features, segmentation_qc == 'ok' cells, all processed frames "
                     f"(boxes: IQR, whiskers 1.5 IQR; NaN = dim cells excluded)", fontsize=10)
        fig.tight_layout()
        p = common.out_path(cfg, "10_qc", "features", f"feature_distributions_{ds}.png")
        fig.savefig(p, dpi=100)
        plt.close(fig)
        outs.append(p)
        # time courses per well-field
        tc = [("n_cells", None), ("mean_bc", "median"), ("bg_used", "median"), ("cv", "median"),
              ("top5_fraction", "median"), ("aggregation_index", "mean"), ("bg_unreliable", "mean"),
              ("mid__mean_bc", "median")]
        tc = [x for x in tc if x[0] == "n_cells" or x[0] in df]
        fig, axs = plt.subplots(2, 4, figsize=(18, 7.5))
        cmap = plt.get_cmap("tab10")
        for ax, (m, how) in zip(axs.ravel(), tc):
            for i, w in enumerate(order):
                for fld, ls in zip(sorted(df.field.unique()), ["-", "--", ":", "-."] * 3):
                    s = df[(df.wl == w) & (df.field == fld)]
                    if s.empty:
                        continue
                    gb = s.groupby("time_min")
                    y = gb.size() if m == "n_cells" else gb[m].agg(how)
                    ax.plot(y.index / 60.0, y.values, ls, color=cmap(i % 10), lw=1,
                            label=f"{w} f{fld}" if m == "n_cells" else None)
            ax.set_title(f"{m} ({how or 'count, sampled'}) per frame", fontsize=9)
            ax.set_xlabel("time (h)")
        axs.ravel()[0].legend(fontsize=6, ncol=2)
        fig.suptitle(f"{ds}: frame-level summaries of per-cell features (all cells)", fontsize=10)
        fig.tight_layout()
        p = common.out_path(cfg, "10_qc", "features", f"feature_timecourses_{ds}.png")
        fig.savefig(p, dpi=100)
        plt.close(fig)
        outs.append(p)
        roles = common.load_samples(cfg).set_index(["dataset", "well"])["sample_role"]
        p = expression_figure(cfg, ds, df, order, roles)
        if p:
            outs.append(p)
        p = frame_qc_figure(cfg, ds, order)
        if p:
            outs.append(p)
    for item in fc.get("annulus_qc_frames") or []:
        ds, well, field, tp = item
        if ds in datasets:
            p = annulus_figure(cfg, fc, ds, well, int(field), int(tp), log)
            if p:
                outs.append(p)
    for p in outs:
        log.info(f"QC figure: {p}")
    return outs


# ----------------------------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------------------------
def build_jobs(cfg, args):
    jobs = []
    tps = parse_timepoints(args.timepoints)
    for ds in args.datasets:
        ft = frame_times(cfg, ds)
        all_wells = sorted(ft.well.unique(), key=lambda w: int(w[1:]))
        if args.pilot:
            wells = PILOT[ds]
        elif args.wells:
            wells = [w for w in args.wells if w in set(all_wells)]
        else:
            wells = all_wells
        if args.wells and args.pilot:
            wells = [w for w in PILOT[ds] if w in set(args.wells)]
        fields = args.fields or (PILOT_FIELDS if args.pilot else sorted(int(f) for f in ft.field.unique()))
        for w in wells:
            for f in fields:
                jobs.append((cfg, ds, w, int(f), tps, args.max_frames, args.overwrite, args.allow_missing_foci,
                             args.all_foci_methods))
    return jobs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=None)
    ap.add_argument("--datasets", nargs="+", default=["GFP", "RFP"], choices=["GFP", "RFP"])
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--timepoints", nargs="+", default=None, help="e.g. 0 5 10-20 (restricted run)")
    ap.add_argument("--max-frames", type=int, default=None,
                    help="evenly spaced subset of available frames per field (restricted run)")
    ap.add_argument("--pilot", action="store_true", help="pilot wells, fields 1 and 5")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--workers", type=int, default=1, help="processes over well-fields (default 1)")
    ap.add_argument("--allow-missing-foci", action="store_true")
    ap.add_argument("--all-foci-methods", action="store_true",
                    help="run every foci.METHODS detector (pilot / method study); default: primary + "
                         "features.max_secondary_foci_methods of features.full_run_foci_methods")
    ap.add_argument("--merge", action="store_true", help="after processing, build the merged table")
    ap.add_argument("--merge-only", action="store_true")
    ap.add_argument("--qc-plots", action="store_true", help="make QC figures (after processing, if any)")
    ap.add_argument("--qc-plots-only", action="store_true")
    args = ap.parse_args(argv)
    cfg = common.load_config(args.config)
    cfg["_config_path"] = args.config or os.environ.get("POLY10_CONFIG", common.DEFAULT_CFG)
    log = common.get_logger(SCRIPT, cfg)
    t0 = time.time()
    results = []
    if not (args.merge_only or args.qc_plots_only):
        jobs = build_jobs(cfg, args)
        log.info(f"{len(jobs)} well-fields to process (workers={args.workers}, overwrite={args.overwrite})")
        if args.workers <= 1:
            ctx = build_context(cfg, log, args.allow_missing_foci, args.all_foci_methods)
            for j in jobs:
                results.append(run_field(cfg, ctx, j[1], j[2], j[3], j[4], j[5], j[6], log))
        else:
            import multiprocessing as mp
            build_context(cfg, log, args.allow_missing_foci, args.all_foci_methods)  # fail fast before spawning
            with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=8) as pool:
                for r in pool.imap_unordered(_worker, jobs):
                    results.append(r)
                    log.info(f"done {r.get('dataset')} {r.get('well')} f{r.get('field')} "
                             f"complete={r.get('complete')}")
        for ds in args.datasets:
            combine_frame_qc(cfg, ds, log)
    if args.merge or args.merge_only:
        merge_all(cfg, log)
    if args.qc_plots or args.qc_plots_only:
        qc_plots(cfg, log, args.datasets)
    log.info(f"finished in {(time.time() - t0) / 60:.1f} min; peak RSS {peak_rss_mb():.0f} MB (main process)")
    return results


if __name__ == "__main__":
    main()
