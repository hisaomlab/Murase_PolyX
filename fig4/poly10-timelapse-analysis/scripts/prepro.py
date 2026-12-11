"""Background / illumination helpers for the Poly10 pipeline (spec section 3.1).

Public API (used by feature extraction; degrades gracefully -> None if a file is missing):
  load_flatfield(cfg, ds, role)             -> (1080,1080) float32, mean 1, or None
  empty_bg_image(cfg, ds, role, timepoint)  -> (1080,1080) float32 or None
Extra helpers (optional for downstream modules):
  flatfield_info(cfg, ds, role)             -> dict (source, validation numbers) or None
  empty_bg_image_fullres(cfg, ds, role, tp) -> static full-resolution empty-well pattern
                                               + per-timepoint smooth drift, or None
  empty_bg_value(cfg, ds, role, tp)         -> scalar empty-well median at tp (NaN if unknown)
  load_empty_bg_stack(cfg, ds, role)        -> (T,135,135) float32 (NaN rows) or None

Files are produced by 01b_preprocess_background.py in 01_preprocessing/:
  empty_bg_{DS}_{R}.npy         (T,135,135) float32  per-timepoint empty-well median, 8x block mean, Gaussian smoothed
  empty_bg_static_{DS}_{R}.npy  (1080,1080) float32  time-averaged per-pixel empty-well median (full resolution;
                                                     keeps the sCMOS fixed pattern + sensor split)
  flatfield_{DS}_{R}.npy        (1080,1080) float32  foreground illumination profile, mean 1
  flatfield_{DS}_{R}.json       provenance (source = harmony_foreground | empirical_cells | none)
  background_timecourse_{DS}.csv

Coordinate convention of the Harmony/Acapella polynomial (determined empirically in 01b; see
preprocessing_report.md): P(x, y) = sum_d sum_k C[d][k] * X^(d-k) * Y^k with
X = (column - Origin[0]) * Scale[0], Y = (row - Origin[1]) * Scale[1] (row 0 = top of the image).

Returned arrays are cached and READ-ONLY (copy before modifying in place).
"""
import os
import sys
import json
import functools

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

IMG = 1080
ROLES = ("fl_low", "fl_mid", "fl_high")

# ---------------------------------------------------------------- config helpers

DEFAULTS = {  # used only if the config section is absent (documented in config.yaml)
    "downsample": 8,
    "gaussian_sigma_blocks": 1.0,
    "max_fill_gap_timepoints": 2,
}


def pcfg(cfg):
    """preprocessing section of the config (with defaults for the few keys the API needs)."""
    sec = dict(cfg.get("preprocessing", {}) or {})
    eb = dict(sec.get("empty_bg", {}) or {})
    for k, v in DEFAULTS.items():
        eb.setdefault(k, v)
    sec["empty_bg"] = eb
    return sec


def pre_dir(cfg):
    return os.path.join(cfg["output_dir"], "01_preprocessing")


def path_empty_bg(cfg, ds, role, base=None):
    return os.path.join(base or pre_dir(cfg), f"empty_bg_{ds}_{role}.npy")


def path_empty_static(cfg, ds, role, base=None):
    return os.path.join(base or pre_dir(cfg), f"empty_bg_static_{ds}_{role}.npy")


def path_flatfield(cfg, ds, role, base=None):
    return os.path.join(base or pre_dir(cfg), f"flatfield_{ds}_{role}.npy")


def path_flatfield_meta(cfg, ds, role, base=None):
    return os.path.join(base or pre_dir(cfg), f"flatfield_{ds}_{role}.json")


def path_timecourse(cfg, ds, base=None):
    return os.path.join(base or pre_dir(cfg), f"background_timecourse_{ds}.csv")


# ---------------------------------------------------------------- cached loaders

def _mtime(p):
    try:
        return os.path.getmtime(p)
    except OSError:
        return None


@functools.lru_cache(maxsize=32)
def _load_npy_cached(path, mtime):
    a = np.load(path).astype(np.float32, copy=False)
    a.setflags(write=False)
    return a


def _load_npy(path):
    mt = _mtime(path)
    if mt is None:
        return None
    try:
        return _load_npy_cached(path, mt)
    except Exception:
        return None


@functools.lru_cache(maxsize=16)
def _load_json_cached(path, mtime):
    with open(path) as f:
        return json.load(f)


def _load_json(path):
    mt = _mtime(path)
    if mt is None:
        return None
    try:
        return _load_json_cached(path, mt)
    except Exception:
        return None


@functools.lru_cache(maxsize=8)
def _load_timecourse_cached(path, mtime):
    import pandas as pd
    return pd.read_csv(path)


# ---------------------------------------------------------------- public API

def flatfield_info(cfg, ds, role):
    """Provenance dict written next to the flat-field (source, validation numbers), or None."""
    return _load_json(path_flatfield_meta(cfg, ds, role))


def load_flatfield(cfg, ds, role):
    """Foreground illumination profile (1080,1080) float32 normalised to mean 1, or None if no
    validated profile exists (file missing, or provenance says source == 'none').
    Intended use: I_ff = (I - background) / flatfield."""
    meta = flatfield_info(cfg, ds, role)
    if meta is not None and meta.get("source", "none") == "none":
        return None
    a = _load_npy(path_flatfield(cfg, ds, role))
    if a is None or a.shape != (IMG, IMG) or not np.all(np.isfinite(a)):
        return None
    return a


def load_empty_bg_stack(cfg, ds, role):
    """(T,135,135) float32 per-timepoint smoothed empty-well background (NaN rows = no data) or None."""
    a = _load_npy(path_empty_bg(cfg, ds, role))
    if a is None or a.ndim != 3:
        return None
    return a


def _resolve_tp(stack, timepoint, max_gap):
    """Index of the row to use for `timepoint`: itself if finite, else the nearest finite row
    within max_gap timepoints (earlier row preferred on ties); None if none."""
    T = stack.shape[0]
    t = int(timepoint)
    if t < 0 or t >= T:
        return None
    if np.isfinite(stack[t, 0, 0]):
        return t
    for g in range(1, int(max_gap) + 1):
        for c in (t - g, t + g):
            if 0 <= c < T and np.isfinite(stack[c, 0, 0]):
                return c
    return None


def upsample_grid(grid, shape=(IMG, IMG)):
    """Bilinear upsampling of a block grid to full resolution. Block centres map to pixel
    centres (block i covers pixels [f*i, f*i+f); cv2 uses the half-pixel convention) and the
    border is edge-replicated."""
    import cv2
    return cv2.resize(np.ascontiguousarray(grid, dtype=np.float32), (shape[1], shape[0]),
                      interpolation=cv2.INTER_LINEAR)


@functools.lru_cache(maxsize=16)
def _empty_bg_image_cached(path, mtime, t_idx):
    st = _load_npy_cached(path, mtime)
    im = upsample_grid(st[t_idx])
    im.setflags(write=False)
    return im


def empty_bg_image(cfg, ds, role, timepoint):
    """Empty-well (medium-only) background for `timepoint`, bilinearly upsampled from the
    135x135 smoothed grid to (1080,1080) float32. Timepoints without usable empty-well frames
    borrow the nearest valid timepoint within preprocessing.empty_bg.max_fill_gap_timepoints;
    returns None if the file is missing or no timepoint is close enough."""
    p = path_empty_bg(cfg, ds, role)
    mt = _mtime(p)
    if mt is None:
        return None
    try:
        st = _load_npy_cached(p, mt)
    except Exception:
        return None
    t_idx = _resolve_tp(st, timepoint, pcfg(cfg)["empty_bg"]["max_fill_gap_timepoints"])
    if t_idx is None:
        return None
    return _empty_bg_image_cached(p, mt, t_idx)


def empty_bg_image_fullres(cfg, ds, role, timepoint):
    """Full-resolution variant: static per-pixel empty-well pattern (time-averaged median,
    keeps sCMOS fixed-pattern offsets and the sensor split at row 540) plus the smooth
    per-timepoint deviation from the time average (captures drift). float32 or None."""
    stat = _load_npy(path_empty_static(cfg, ds, role))
    st = load_empty_bg_stack(cfg, ds, role)
    if stat is None or st is None:
        return None
    t_idx = _resolve_tp(st, timepoint, pcfg(cfg)["empty_bg"]["max_fill_gap_timepoints"])
    if t_idx is None:
        return None
    mean_grid = np.nanmean(st, axis=0)
    return (stat + upsample_grid(st[t_idx] - mean_grid)).astype(np.float32)


def empty_bg_value(cfg, ds, role, timepoint):
    """Median of all usable empty-well pixels at `timepoint` (background_timecourse), NaN if unknown."""
    p = path_timecourse(cfg, ds)
    mt = _mtime(p)
    if mt is None:
        return float("nan")
    try:  # unreadable / truncated / foreign-layout CSV -> NaN (the API degrades gracefully)
        df = _load_timecourse_cached(p, mt)
        r = df[(df["role"] == role) & (df["timepoint"] == int(timepoint))]
        return float(r["median"].iloc[0]) if len(r) else float("nan")
    except Exception:
        return float("nan")


# ---------------------------------------------------------------- Harmony / Acapella profiles

def parse_acapella(s):
    """Harmony FlatfieldProfile string (YAML-like flow mapping, unquoted keys) -> dict."""
    import yaml
    return yaml.safe_load(s)


# Candidate coordinate conventions. (order, x_axis) pairs are pairwise equivalent:
#   xdk_yk(x=col) == xk_ydk(x=row)  and  xk_ydk(x=col) == xdk_yk(x=row)
# so the four named candidates give two distinct surfaces; axis sign flips are a
# supplementary check of the image y (row) direction.
CANDIDATES = [
    dict(name="xdk_yk(x=col)", order="xdk_yk", xaxis="col", flip_x=False, flip_y=False),
    dict(name="xk_ydk(x=col)", order="xk_ydk", xaxis="col", flip_x=False, flip_y=False),
    dict(name="xdk_yk(x=row)", order="xdk_yk", xaxis="row", flip_x=False, flip_y=False),
    dict(name="xk_ydk(x=row)", order="xk_ydk", xaxis="row", flip_x=False, flip_y=False),
    dict(name="xdk_yk(x=col)+flipY", order="xdk_yk", xaxis="col", flip_x=False, flip_y=True),
    dict(name="xdk_yk(x=col)+flipX", order="xdk_yk", xaxis="col", flip_x=True, flip_y=False),
    dict(name="xdk_yk(x=col)+flipXY", order="xdk_yk", xaxis="col", flip_x=True, flip_y=True),
    dict(name="xk_ydk(x=col)+flipY", order="xk_ydk", xaxis="col", flip_x=False, flip_y=True),
    dict(name="xk_ydk(x=col)+flipX", order="xk_ydk", xaxis="col", flip_x=True, flip_y=False),
    dict(name="xk_ydk(x=col)+flipXY", order="xk_ydk", xaxis="col", flip_x=True, flip_y=True),
]
PRIMARY_CANDIDATES = [c["name"] for c in CANDIDATES[:4]]


def eval_polynomial(coefs, origin, scale, dims, order="xdk_yk", xaxis="col",
                    flip_x=False, flip_y=False, rows=None, cols=None):
    """Evaluate an Acapella polynomial. coefs[d][k] multiplies X^(d-k) Y^k ('xdk_yk') or
    X^k Y^(d-k) ('xk_ydk'). X runs along image columns if xaxis == 'col' (Origin/Scale index 0
    belongs to X). rows/cols: 1-D pixel-centre coordinates to evaluate (default full image)."""
    W, H = int(dims[0]), int(dims[1])
    rows = np.arange(H, dtype=np.float64) if rows is None else np.asarray(rows, np.float64)
    cols = np.arange(W, dtype=np.float64) if cols is None else np.asarray(cols, np.float64)
    rr, cc = np.meshgrid(rows, cols, indexing="ij")
    if xaxis == "col":
        X = (cc - origin[0]) * scale[0]
        Y = (rr - origin[1]) * scale[1]
    else:
        X = (rr - origin[0]) * scale[0]
        Y = (cc - origin[1]) * scale[1]
    if flip_x:
        X = -X
    if flip_y:
        Y = -Y
    P = np.zeros_like(X)
    for d, row in enumerate(coefs):
        for k, c in enumerate(row):
            if order == "xdk_yk":
                P += float(c) * X ** (d - k) * Y ** k
            else:
                P += float(c) * X ** k * Y ** (d - k)
    return P


def eval_profile(profile, cand, rows=None, cols=None):
    """profile: parsed {'Coefficients','Origin','Scale','Dims','Type'}; cand: CANDIDATES entry."""
    if profile.get("Type") != "Polynomial":
        return None
    return eval_polynomial(profile["Coefficients"], profile["Origin"], profile["Scale"],
                           profile["Dims"], cand["order"], cand["xaxis"],
                           cand["flip_x"], cand["flip_y"], rows=rows, cols=cols)


def candidate(name):
    for c in CANDIDATES:
        if c["name"] == name:
            return c
    raise KeyError(name)


# ---------------------------------------------------------------- small numeric helpers

def block_mean(img, f):
    """Mean over non-overlapping f x f blocks (image size must be divisible by f)."""
    H, W = img.shape
    return img.reshape(H // f, f, W // f, f).mean(axis=(1, 3))


def block_sum(img, f):
    H, W = img.shape
    return img.reshape(H // f, f, W // f, f).sum(axis=(1, 3))


def hist_stats(counts):
    """Exact median/p05/p95/MAD/mean of integer data given its bincount histogram."""
    counts = np.asarray(counts, dtype=np.float64)
    n = counts.sum()
    if n <= 0:
        return dict(median=np.nan, p05=np.nan, p95=np.nan, p999=np.nan, mad=np.nan, mean=np.nan)
    vals = np.arange(len(counts), dtype=np.float64)
    cdf = np.cumsum(counts)

    def q(p):  # lower-interpolation quantile on the histogram
        return float(vals[np.searchsorted(cdf, p * n, side="left")])

    def median_of(v, c):  # exact median of a multiset given (values, integer counts)
        order = np.argsort(v, kind="stable")
        vs, cc = v[order], np.cumsum(c[order])
        m = int(round(cc[-1]))

        def kth(k):  # k-th smallest (1-based)
            return vs[np.searchsorted(cc, k, side="left")]
        return float(0.5 * (kth((m + 1) // 2) + kth(m // 2 + 1)))

    nz = counts > 0
    med = median_of(vals[nz], counts[nz])
    mad = median_of(np.abs(vals[nz] - med), counts[nz])
    mean = float((vals * counts).sum() / n)
    return dict(median=med, p05=q(0.05), p95=q(0.95), p999=q(0.999), mad=mad, mean=mean)


def poly_design(X, Y, degree):
    cols = []
    for d in range(degree + 1):
        for k in range(d + 1):
            cols.append(X ** (d - k) * Y ** k)
    return np.stack(cols, axis=-1)


def fit_polynomial_profile(grid, weights, block_px, degree, shape=(IMG, IMG)):
    """Weighted least-squares fit of a 2-D polynomial (same monomial basis/normalisation as the
    Acapella profiles: X=(col-539.5)/1080, Y=(row-539.5)/1080) to a block-level profile.
    Returns (full-res profile normalised to mean 1, coefficient list-of-lists), or (None, None)
    if fewer than 2x the number of terms blocks are valid."""
    G0, G1 = grid.shape
    c0 = (shape[0] - 1) / 2.0
    rc = np.arange(G0) * block_px + (block_px - 1) / 2.0
    cc = np.arange(G1) * block_px + (block_px - 1) / 2.0
    RR, CC = np.meshgrid(rc, cc, indexing="ij")
    X = (CC - c0) / shape[1]
    Y = (RR - c0) / shape[0]
    ok = np.isfinite(grid) & (weights > 0)
    n_terms = (degree + 1) * (degree + 2) // 2
    if ok.sum() < 2 * n_terms:  # under-determined / unstable fit
        return None, None
    A = poly_design(X[ok], Y[ok], degree)
    w = np.sqrt(weights[ok] / weights[ok].max())
    coef, *_ = np.linalg.lstsq(A * w[:, None], grid[ok] * w, rcond=None)
    rows = np.arange(shape[0], dtype=np.float64)
    cols_ = np.arange(shape[1], dtype=np.float64)
    R2, C2 = np.meshgrid(rows, cols_, indexing="ij")
    full = poly_design((C2 - c0) / shape[1], (R2 - c0) / shape[0], degree) @ coef
    full = full / full.mean()
    cl, i = [], 0
    for d in range(degree + 1):
        cl.append([float(v) for v in coef[i:i + d + 1]])
        i += d + 1
    return full.astype(np.float32), cl


def pearson(a, b, w=None):
    a = np.asarray(a, np.float64).ravel()
    b = np.asarray(b, np.float64).ravel()
    ok = np.isfinite(a) & np.isfinite(b)
    if w is not None:
        w = np.asarray(w, np.float64).ravel()
        ok &= np.isfinite(w) & (w > 0)
    if ok.sum() < 3:
        return float("nan")
    a, b = a[ok], b[ok]
    if w is None:
        return float(np.corrcoef(a, b)[0, 1])
    w = w[ok] / w[ok].sum()
    ma, mb = (w * a).sum(), (w * b).sum()
    cov = (w * (a - ma) * (b - mb)).sum()
    return float(cov / np.sqrt((w * (a - ma) ** 2).sum() * (w * (b - mb) ** 2).sum()))
