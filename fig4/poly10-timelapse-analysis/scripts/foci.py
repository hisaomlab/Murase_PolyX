"""Focus (punctum) detection inside segmented yeast cells — pure functions, no file IO.

Public API (imported by 04_extract_features.py and 06_detect_foci.py)
---------------------------------------------------------------------
    METHODS = ["tophat", "dog", "log", "local_ratio"]
    detect(img, labels, bg_per_label, method, params, prep=None) -> int32 focus-label image
    focus_features(img, labels, bg_per_label, focus_lab) -> DataFrame indexed by cell label
    prepare(img, labels, bg_per_label, params) -> Prep  (optional cache shared by all methods
                                                          of one image; pass as detect(..., prep=))

Terminology: "focus"/"punctum" = a small region that is brighter than the surrounding
cytoplasm of the same cell.  Fluorescence alone does not prove physical aggregation;
downstream text should say "puncta / foci / aggregation-like".

Design (identical post-processing for every method; only the response image differs)
----------------------------------------------------------------------------------
Let J = I - bg_cell (background-subtracted raw quant-channel counts, per-cell background
from `bg_per_label`), Js = Gaussian(J, smooth_sigma_px) (≈ PSF-matched smoothing).
Per cell c (vectorised with label-sorted pixel arrays, no Python loop over cells):
    sigma_noise_c = sqrt(read_var + shot_slope * mean_c(I))  Poisson + read noise, estimated from the
               image itself (second differences along x, binned by intensity), so the same code works
               for GFP/RFP and low/mid channels without per-channel constants.
    sigma_c  (params['sigma_mode'], all floored by sigma_noise_c):
               'mad'    = 1.4826 * MAD_c(J)                 (spec default; includes vacuole/cytoplasm
                                                             structure -> very conservative)
               'mad_hp' = 1.4826 * MAD_c(J - G(hp_sigma)*J)  (fine-scale clutter + noise)
               'noise'  = sigma_noise_c                     (measurement noise only)
    ref_c    = max(median_c(J), sigma_noise_c)             diffuse (reference) level
    cyto_c   = quantile_c(J, cyto_quantile)                 cytoplasm level; a punctum must be brighter
               than the typical cytoplasm, not only than the dark vacuole.
Response R (intensity units, ~ "excess over the local surround at the punctum scale"):
    tophat      : white top-hat of Js with a disk of radius radius_px
    dog         : G(sigma1)*J - G(sigma2)*J   (optionally mask-normalised convolution)
    log         : -2 s^2 LoG_s(J)             (factor 2: a matched Gaussian spot of amplitude A gives ~A)
    local_ratio : Js - ref_c                  (adaptive, cell-relative level; significance uses
                                               ratio: Js > ratio * ref_c)
Regions: connected pixels with R > grow_k_sigma * sigma_noise_c in the SAME cell (skimage.label on
         the cell-label image restricted to candidate pixels -> a focus never spans two cells);
         log (split_touching): one component per 3x3 local maximum of R (watershed of -R); the
         unsplit component's half-max core must also satisfy max_area_px ("parent_area"), so a
         nucleus-sized plateau fragmented into several maxima is not called as several foci;
         then each component is reduced to its core, R >= region_peak_fraction x its peak
         (half-maximum area), split into connected pieces.  Regions therefore do not depend on
         sigma_mode / k_sigma / contrast, which lets 06_detect_foci.py sweep those exactly.
Signif.: region peak R > thr_c,  thr_c = max(k_sigma * sigma_c, min_contrast * ref_c)
Filters: min_area_px <= area <= max_area_px          (dim-cell single-pixel noise; nucleus/vacuole
                                                        sized compartments are not puncta)
         elongation <= max_elongation               (cytoplasmic rims around vacuoles / cell-edge
                                                        bands are elongated arcs)
         distance of the response peak to the cell boundary >= min_edge_dist_px
                                                     (neighbour-cell bleed / mask misalignment and
                                                        cell-edge brightening peak on the boundary)
         peak Js >= min_peak_over_cyto * cyto_c     (vacuole-exclusion rims are at cytoplasm level)
         OPTIONAL large-focus exception (2026-10-06, keys large_max_area_px / large_min_contrast;
         absent or large_max_area_px <= max_area_px = off = previous behaviour): a region with
         max_area_px < area <= large_max_area_px is kept if peak R > large_min_contrast * ref_c
         (and all other filters pass) -> bright compact blobs whose half-max core exceeds
         max_area_px (large aggregation-like foci) are no longer rejected for size alone.
         Calibration: scripts/06b_foci_sensitivity.py + 05_aggregation/foci_sensitivity_update.md.
All thresholds are taken from params (= cfg["foci"][method]); missing keys raise KeyError
(except the optional keys in OPTIONAL_KEYS).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

METHODS = ["tophat", "dog", "log", "local_ratio"]

FEATURE_COLUMNS = ["n_foci", "total_focus_area_px", "mean_focus_area_px", "max_focus_area_px",
                   "total_focus_intensity", "max_focus_intensity", "focus_to_cytoplasm_ratio",
                   "fraction_of_total_fluorescence_in_foci", "fraction_of_cell_area_in_foci",
                   "brightest_focus_fraction"]

# keys shared by all methods; method-specific keys (radius_px, sigma*_px, ratio, ...) are read in response()
COMMON_KEYS = ["smooth_sigma_px", "use_noise_model", "cyto_quantile", "sigma_mode", "hp_sigma_px",
               "k_sigma", "min_contrast", "grow_k_sigma", "region_peak_fraction", "min_area_px",
               "max_area_px", "max_elongation", "min_edge_dist_px", "min_peak_over_cyto", "connectivity"]
# optional keys (default = off -> backward compatible): large-focus exception to max_area_px, see select()
OPTIONAL_KEYS = {"large_max_area_px": 0, "large_min_contrast": None}


# ----------------------------------------------------------------------------- helpers
def _gauss(a, sigma):
    """Gaussian blur (float32, replicate border = scipy mode 'nearest'), truncated at 3.5 sigma."""
    if sigma is None or sigma <= 0:
        return a
    import cv2
    r = int(np.ceil(3.5 * float(sigma)))
    return cv2.GaussianBlur(np.ascontiguousarray(a, np.float32), (2 * r + 1, 2 * r + 1), float(sigma),
                            borderType=cv2.BORDER_REPLICATE)


def _per_label_sorted(values, lab, nlab):
    """Sort `values` within labels. Returns (sorted values, counts[nlab], starts[nlab]).
    argsort by value, then a stable (radix for <=16-bit ints) sort by label."""
    o1 = np.argsort(values, kind="quicksort")
    labt = lab.astype(np.uint16) if nlab <= 65536 else lab
    order = o1[np.argsort(labt[o1], kind="stable")]
    v = values[order]
    counts = np.bincount(lab, minlength=nlab)
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    return v, counts, starts


def _quantile_from_sorted(v, counts, starts, q):
    """Per-label quantile (linear interpolation) from label-sorted values; NaN for empty labels."""
    out = np.full(len(counts), np.nan)
    ok = counts > 0
    pos = q * (counts[ok] - 1)
    lo = np.floor(pos).astype(np.int64)
    hi = np.minimum(lo + 1, counts[ok] - 1)
    frac = pos - lo
    s = starts[ok]
    out[ok] = v[s + lo] * (1 - frac) + v[s + hi] * frac
    return out


def per_label_median_mad(values, lab, nlab):
    """Per-label median and raw MAD (not scaled) of `values` (1-D) grouped by int `lab`."""
    v, counts, starts = _per_label_sorted(values, lab, nlab)
    med = _quantile_from_sorted(v, counts, starts, 0.5)
    dev = np.abs(values - med[lab])
    dv, _, _ = _per_label_sorted(dev, lab, nlab)
    mad = _quantile_from_sorted(dv, counts, starts, 0.5)
    return med, mad


def estimate_noise_model(img, n_bins=10):
    """Poisson + read-noise model var(I) = read_var + shot_slope * I, estimated from the image.

    Uses the second difference along x, d = (I[x-1] - 2 I[x] + I[x+1]) / sqrt(6), whose
    variance equals the pixel noise variance for spatially white noise and is insensitive to
    smooth gradients.  read_var = (1.4826 MAD)^2 of d over the dimmest 30 % of pixels (background);
    shot_slope = median over intensity-quantile bins of pixels > base + 20 read_sd of
    (var - read_var)/(I - base), using the dimmer half of those bins (>= 0).
    Returned model: var(I) = read_var + shot_slope * max(I - base, 0) is approximated in
    `prepare` by read_var + shot_slope * I (slightly conservative-high floor).
    Residual biological structure inflates the bright bins, so this is used only as a FLOOR.
    """
    im = np.asarray(img, np.float32)
    d = (im[:, :-2] - 2 * im[:, 1:-1] + im[:, 2:]).ravel() / np.float32(np.sqrt(6.0))
    mu = ((im[:, :-2] + im[:, 1:-1] + im[:, 2:]) / 3).ravel()
    if d.size > 150_000:  # deterministic subsample for speed (noise stats need few pixels)
        step = d.size // 150_000 + 1
        d, mu = d[::step], mu[::step]
    d = d.astype(np.float64)
    mu = mu.astype(np.float64)
    # read noise: the dimmest pixels (below the 30th intensity percentile ~ background)
    lo = mu <= np.quantile(mu, 0.30)
    dl = d[lo]
    read_var = float((1.4826 * np.median(np.abs(dl - np.median(dl)))) ** 2)
    base = float(np.median(mu[lo]))
    # shot-noise slope: quantile bins of the pixels clearly above background
    br = mu > base + 20.0 * np.sqrt(max(read_var, 1.0))
    if br.sum() < 50 * n_bins:
        return read_var, 0.0
    mb, db = mu[br], d[br]
    edges = np.unique(np.quantile(mb, np.linspace(0, 1, n_bins + 1)))
    if len(edges) < 3:
        return read_var, 0.0
    b = np.clip(np.searchsorted(edges, mb, side="right") - 1, 0, len(edges) - 2)
    nb = len(edges) - 1
    _, mad_d = per_label_median_mad(db, b, nb)
    med_mu, _ = per_label_median_mad(mb, b, nb)
    var = (1.4826 * mad_d) ** 2
    ok = np.isfinite(var) & (med_mu > base)
    if not ok.any():
        return read_var, 0.0
    # lower half of the bins (least contaminated by structure); photons ~ (I - base)
    k = max(1, ok.sum() // 2)
    slope = float(np.median(np.clip((var[ok][:k] - read_var) / (med_mu[ok][:k] - base), 0, None)))
    return read_var, slope


class Prep:
    """Per-image quantities shared by all methods (computed once by `prepare`)."""
    __slots__ = ("labels", "nlab", "inside", "lab_in", "J", "Js", "sigma_c", "sigma_all", "ref_c", "cyto_c",
                 "sig_noise_c", "dist", "read_var", "shot_slope", "key")


def _prep_key(params):
    """Settings a Prep depends on. sigma_mode is NOT part of it: every mode is computed in
    `prepare` (Prep.sigma_all) and the thresholds pick theirs, so one Prep serves all methods."""
    return (float(params["smooth_sigma_px"]), bool(params["use_noise_model"]),
            float(params["cyto_quantile"]), float(params["hp_sigma_px"]))


def prepare(img, labels, bg_per_label, params):
    """Compute J, smoothed J, per-cell sigma / reference / cytoplasm levels and the distance of
    every cell pixel to its own cell boundary.  Vectorised over all cells."""
    img = np.asarray(img, np.float32)
    labels = np.asarray(labels)
    nlab = int(labels.max()) + 1
    bg = np.asarray(bg_per_label, np.float64)
    if bg.shape[0] < nlab:
        raise ValueError(f"bg_per_label has length {bg.shape[0]} < labels.max()+1 = {nlab}")
    bg = bg[:nlab].copy()
    bg_fill = float(np.nanmedian(bg[1:])) if nlab > 1 else 0.0
    bg[~np.isfinite(bg)] = bg_fill
    bg[0] = bg_fill  # outside cells: typical local background of this frame
    lab_img = labels.astype(np.int64, copy=False)
    J = img - bg.astype(np.float32)[lab_img]
    Js = _gauss(J, params["smooth_sigma_px"]).astype(np.float32, copy=False)

    inside = labels > 0
    lab_in = lab_img[inside]
    Jin = J[inside].astype(np.float64)
    med, mad = per_label_median_mad(Jin, lab_in, nlab)
    v, counts, starts = _per_label_sorted(Jin, lab_in, nlab)
    cyto = _quantile_from_sorted(v, counts, starts, float(params["cyto_quantile"]))

    if params["use_noise_model"]:
        read_var, slope = estimate_noise_model(img)
        mean_I = np.bincount(lab_in, weights=img[inside].astype(np.float64), minlength=nlab) \
            / np.maximum(counts, 1)
        sig_noise = np.sqrt(read_var + slope * np.clip(mean_I, 0, None))
    else:
        read_var, slope = np.nan, np.nan
        sig_noise = np.zeros(nlab)
    # sigma modes: 'mad' = 1.4826 MAD of J (spec default; includes vacuole/cytoplasm structure),
    # 'mad_hp' = 1.4826 MAD of the high-pass residual J - G(hp_sigma)*J (fine-scale clutter + noise),
    # 'noise' = Poisson+read model only.  All floored by the noise model.
    sig_mad = np.fmax(1.4826 * mad, sig_noise)
    hp = (J - _gauss(J, float(params["hp_sigma_px"])))[inside].astype(np.float64)
    _, mad_hp = per_label_median_mad(hp, lab_in, nlab)
    sig_hp = np.fmax(1.4826 * mad_hp, sig_noise)
    sig_all = {"mad": sig_mad, "mad_hp": sig_hp, "noise": np.fmax(sig_noise, 1e-6)}
    mode = str(params["sigma_mode"])
    if mode not in sig_all:
        raise ValueError(f"sigma_mode {mode!r} not in {list(sig_all)}")
    sigma = sig_all[mode]
    ref = np.fmax(med, sig_noise)
    ref = np.where(np.isfinite(ref), ref, 0.0)

    # distance of each cell pixel to its own cell's boundary (touching cells handled because
    # pixels adjacent to a different label count as boundary)
    lab_pad = np.pad(lab_img, 1, mode="constant", constant_values=0)
    c = lab_pad[1:-1, 1:-1]
    bnd = ((c != lab_pad[:-2, 1:-1]) | (c != lab_pad[2:, 1:-1]) |
           (c != lab_pad[1:-1, :-2]) | (c != lab_pad[1:-1, 2:])) & inside
    import cv2
    dist = cv2.distanceTransform((inside & ~bnd).astype(np.uint8), cv2.DIST_L2, cv2.DIST_MASK_PRECISE)

    p = Prep()
    p.labels, p.nlab, p.inside, p.lab_in = labels, nlab, inside, lab_in
    p.J, p.Js = J, Js
    p.sigma_c, p.ref_c, p.cyto_c, p.sig_noise_c = sigma, ref, cyto, sig_all["noise"]
    p.sigma_all = sig_all
    p.dist, p.read_var, p.shot_slope = dist, read_var, slope
    p.key = _prep_key(params)
    return p


def _norm_conv(a, mask_f, sigma):
    """Gaussian smoothing restricted to the cell mask (normalised convolution), so dark
    non-cell background does not create a bright band on the inner side of every cell edge."""
    num = _gauss(a * mask_f, sigma)
    den = _gauss(mask_f, sigma)
    out = np.where(den > 1e-3, num / np.maximum(den, 1e-3), 0.0)
    return out.astype(np.float32, copy=False)


def disk(r):
    r = int(r)
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return (x * x + y * y <= r * r).astype(np.uint8)


def response(method, prep, params):
    """Method-specific response image R (float32, intensity units). Exposed so that a
    parameter sweep can reuse R across thresholds (06_detect_foci.py)."""
    if method == "tophat":
        import cv2
        return cv2.morphologyEx(prep.Js, cv2.MORPH_TOPHAT, disk(params["radius_px"]))
    if method == "dog":
        s1, s2 = float(params["sigma1_px"]), float(params["sigma2_px"])
        if params.get("normalized_conv", False):
            mf = prep.inside.astype(np.float32)
            return _norm_conv(prep.J, mf, s1) - _norm_conv(prep.J, mf, s2)
        return (_gauss(prep.J, s1) - _gauss(prep.J, s2)).astype(np.float32)
    if method == "log":
        s = float(params["sigma_px"])
        if params.get("normalized_conv", False):
            sm = _norm_conv(prep.J, prep.inside.astype(np.float32), s)
        else:
            sm = _gauss(prep.J, s)
        import cv2
        lap = cv2.Laplacian(sm, cv2.CV_32F, ksize=1, borderType=cv2.BORDER_REPLICATE)  # 4-neighbour
        return (-2.0 * s * s * lap).astype(np.float32)
    if method == "local_ratio":
        return (prep.Js - prep.ref_c.astype(np.float32)[prep.labels.astype(np.int64)]).astype(np.float32)
    raise ValueError(f"unknown foci method {method!r}; expected one of {METHODS}")


def seed_threshold(method, prep, params):
    """Per-cell significance threshold on the region's peak R: max(k_sigma*sigma_c, contrast*ref_c)
    (sigma_c per params['sigma_mode']; contrast = min_contrast; for local_ratio contrast =
    ratio - 1, i.e. Js > ratio*ref_c)."""
    contrast = (float(params["ratio"]) - 1.0) if method == "local_ratio" else float(params["min_contrast"])
    sig = prep.sigma_all[str(params["sigma_mode"])]
    return np.fmax(float(params["k_sigma"]) * sig, contrast * prep.ref_c)


def grow_threshold(prep, params):
    """Per-cell low threshold defining candidate components: grow_k_sigma * sigma_noise
    (measurement noise only, so regions do not depend on sigma_mode / k_sigma)."""
    return float(params["grow_k_sigma"]) * prep.sig_noise_c


REGION_PROPS = ["cell", "area", "parent_area", "peak_r", "peak_js", "peak_dist", "elong", "sum_j", "sum_jp"]


def _region_max(R, comp):
    """Per-label maximum of R over labels 1..comp.max() (index 0 = -inf, never used because callers
    index with comp > 0).  Equivalent to ndi.maximum(R, comp, index=arange(n+1)) for labels >= 1
    but only touches labelled pixels (ndi.maximum argsorts the whole image on every call)."""
    n = int(comp.max()) + 1
    out = np.full(n, -np.inf, np.float32)
    m = comp > 0
    np.maximum.at(out, comp[m], R[m].astype(np.float32, copy=False))
    return out


def candidates(method, R, prep, params, low_c=None):
    """Candidate focus regions: connected pixels of one cell with R > low_c (default
    grow_k_sigma*sigma_c), for 'log' with split_touching split into one region per 3x3 local
    maximum of R.  Depends only on the response, the region threshold and connectivity, NOT on
    the significance / shape filters, so a parameter sweep can evaluate `select` post hoc.
    Returns (comp int64 image 0..n, props dict of float arrays of length n+1; index 0 unused)."""
    from skimage.measure import label as sk_label
    labels, inside = prep.labels, prep.inside
    lab64 = labels.astype(np.int64, copy=False)
    if low_c is None:
        low_c = grow_threshold(prep, params)
    low = np.where(np.isfinite(low_c), low_c, np.inf).astype(np.float32)
    low[0] = np.inf
    cand = (R > low[lab64]) & inside
    conn = int(params["connectivity"])
    comp = sk_label(np.where(cand, labels, 0), connectivity=conn, background=0)
    frac = float(params["region_peak_fraction"])
    parent = None
    if method == "log" and params.get("split_touching", False):
        # Parent = the UNSPLIT component's core (R >= frac x its peak).  Splitting at every 3x3
        # maximum fragments a flat nucleus-sized compartment (noisy plateau / LoG rim response)
        # into several focus-sized pieces; max_area_px is therefore also applied to the parent
        # core (see select), so such compartments are rejected as a whole.
        parent = comp
        if frac > 0 and comp.max() > 0:
            ppk = _region_max(R, comp)
            pcore = (comp > 0) & (R >= frac * ppk[comp])
        else:
            pcore = comp > 0
        parent_core_area = np.bincount(comp[pcore].astype(np.int64), minlength=int(comp.max()) + 1)
        comp = _split_at_maxima(comp, cand & (R >= ndi.maximum_filter(R, size=3, mode="nearest")), R, conn)
    # region = punctum core: pixels >= region_peak_fraction x the component's peak response
    # (half-maximum for 0.5), re-split into connected pieces (a piece never leaves its component)
    if frac > 0 and comp.max() > 0:
        pk = _region_max(R, comp)
        core = (comp > 0) & (R >= frac * pk[comp])
        comp = sk_label(np.where(core, comp, 0), connectivity=conn, background=0)
    ncomp = int(comp.max())
    props = {k: np.zeros(ncomp + 1) for k in REGION_PROPS}
    if ncomp == 0:
        return comp, props
    yy, xx = np.nonzero(comp)
    cid = comp[yy, xx].astype(np.int64)
    n1 = ncomp + 1
    area = np.bincount(cid, minlength=n1).astype(np.float64)
    a = np.maximum(area, 1)
    sy = np.bincount(cid, yy, n1) / a
    sx = np.bincount(cid, xx, n1) / a
    dy, dx = yy - sy[cid], xx - sx[cid]
    vyy = np.bincount(cid, dy * dy, n1) / a + 1 / 12   # + pixel extent -> finite for 1-px regions
    vxx = np.bincount(cid, dx * dx, n1) / a + 1 / 12
    vxy = np.bincount(cid, dy * dx, n1) / a
    tr, det = vyy + vxx, vyy * vxx - vxy ** 2
    disc = np.sqrt(np.maximum(tr * tr / 4 - det, 0))
    elong = np.sqrt((tr / 2 + disc) / np.maximum(tr / 2 - disc, 1e-9))
    rv = R[yy, xx].astype(np.float64)
    o1 = np.argsort(rv, kind="quicksort")
    order = o1[np.argsort(cid[o1], kind="stable")]          # by region, then R ascending
    cs = cid[order]
    last = np.r_[cs[1:] != cs[:-1], True]                   # response maximum of each region
    pk = order[last]
    props["cell"][cs[last]] = lab64[yy[pk], xx[pk]]
    props["peak_r"][cs[last]] = rv[pk]
    props["peak_dist"][cs[last]] = prep.dist[yy[pk], xx[pk]]
    pj = np.full(n1, -np.inf)
    np.maximum.at(pj, cid, prep.Js[yy, xx].astype(np.float64))
    jv = prep.J[yy, xx].astype(np.float64)
    if parent is None:
        parent_area = area
    else:  # core area of the unsplit component that contains the region's response maximum
        parent_area = np.zeros(n1)
        parent_area[cs[last]] = parent_core_area[parent[yy[pk], xx[pk]].astype(np.int64)]
    props.update(area=area, parent_area=parent_area, elong=elong, peak_js=pj,
                 sum_j=np.bincount(cid, jv, n1), sum_jp=np.bincount(cid, np.clip(jv, 0, None), n1))
    return comp, props


def select(method, props, prep, params):
    """Boolean keep[region] for the significance, contrast, size, shape and edge filters.

    Optional large-focus exception (keys absent / large_max_area_px <= max_area_px -> off, i.e. the
    pre-2026-10-06 behaviour): a region with max_area_px < area <= large_max_area_px (same test on
    parent_area) is kept if its peak response also exceeds large_min_contrast x ref_c (the cell's
    diffuse level, same units as min_contrast) and it passes every other filter.  Bright compact
    aggregation-like blobs whose half-max core exceeds max_area_px are then detected, while large
    low-contrast compartments (nucleus / vacuole-sized plateaus) stay rejected.
    """
    cell = props["cell"].astype(np.int64)
    thr = seed_threshold(method, prep, params)[cell]
    cyto = prep.cyto_c[cell]
    cyto = np.where(np.isfinite(cyto), np.maximum(cyto, 0), np.inf)
    amax = float(params["max_area_px"])
    size_ok = (props["area"] <= amax) & (props["parent_area"] <= amax)  # parent: log split whole-structure size
    lmax = float(params.get("large_max_area_px") or 0)
    if lmax > amax:
        big_c = float(params["large_min_contrast"])
        size_ok |= ((props["area"] <= lmax) & (props["parent_area"] <= lmax)
                    & (props["peak_r"] > big_c * prep.ref_c[cell]))
    keep = ((props["peak_r"] > thr)
            & (props["area"] >= float(params["min_area_px"])) & size_ok
            & (props["elong"] <= float(params["max_elongation"]))
            & (props["peak_dist"] >= float(params["min_edge_dist_px"]))
            & (props["peak_js"] >= float(params["min_peak_over_cyto"]) * cyto))
    keep[0] = False
    return keep


def relabel(comp, keep):
    newid = np.zeros(len(keep), np.int32)
    newid[keep] = np.arange(1, int(keep.sum()) + 1, dtype=np.int32)
    return newid[comp]


def segment(method, R, prep, params):
    """Candidates -> filters -> int32 focus labels (0 = none), sequential from 1.
    Requires k_sigma >= grow_k_sigma (all sigma modes are >= sigma_noise), so any peak passing
    the significance threshold lies inside a candidate component."""
    if float(params["k_sigma"]) < float(params["grow_k_sigma"]):
        raise ValueError("foci: k_sigma must be >= grow_k_sigma")
    comp, props = candidates(method, R, prep, params)
    return relabel(comp, select(method, props, prep, params))


def _split_at_maxima(comp, maxima, R, conn):
    """Split regions containing >= 2 separate local maxima by a watershed of -R, run only on
    the bounding boxes of those regions (cheap: regions are small). Regions already lie in one
    cell, so the basins do too."""
    from skimage.measure import label as sk_label
    from skimage.segmentation import watershed
    mk = sk_label(maxima, connectivity=2)
    ncomp = int(comp.max())
    if ncomp == 0 or mk.max() == 0:
        return comp
    m = mk > 0
    key = np.unique(comp[m].astype(np.int64) * (int(mk.max()) + 1) + mk[m])
    nmax = np.bincount(key // (int(mk.max()) + 1), minlength=ncomp + 1)
    multi = np.nonzero(nmax >= 2)[0]
    if len(multi) == 0:
        return comp
    out = comp.astype(np.int64, copy=True)
    nxt = ncomp + 1
    objs = ndi.find_objects(comp)
    for c in multi:
        sl = objs[c - 1]
        if sl is None:
            continue
        sub = comp[sl] == c
        ws = watershed(-R[sl], markers=np.where(sub, mk[sl], 0), mask=sub, connectivity=conn)
        view = out[sl]
        for i in np.unique(ws[ws > 0])[1:]:  # first basin keeps id c
            view[ws == i] = nxt
            nxt += 1
    return out


def detect(img, labels, bg_per_label, method, params, prep=None):
    """Detect foci of `method` inside cell masks.

    img : float32 raw quant-channel image; labels : uint16 cell labels (0 = background);
    bg_per_label : float64 array, len >= labels.max()+1 (index 0 unused);
    params : cfg["foci"][method].  prep : optional Prep from `prepare` (reused if its
    smoothing/noise/cyto settings match params).
    Returns int32 focus-label image, 0 = none; every focus lies in exactly one cell.
    """
    if method not in METHODS:
        raise ValueError(f"unknown foci method {method!r}; expected one of {METHODS}")
    missing = [k for k in COMMON_KEYS if k not in params]
    if missing:
        raise KeyError(f"foci params for {method} missing keys {missing}")
    labels = np.asarray(labels)
    if labels.max() == 0:
        return np.zeros(labels.shape, np.int32)
    if prep is None or prep.key != _prep_key(params) or prep.labels.shape != labels.shape:
        prep = prepare(img, labels, bg_per_label, params)
    R = response(method, prep, params)
    return segment(method, R, prep, params)


def focus_features(img, labels, bg_per_label, focus_lab):
    """Per-cell focus features (DataFrame indexed by cell label, every label in `labels`).

    Intensities use J = I - bg_cell.  Definitions:
      n_foci, total/mean/max_focus_area_px    (mean = NaN when n_foci == 0)
      total_focus_intensity  = sum_{focus px} J
      max_focus_intensity    = max over the cell's foci of the focus-integrated J
      focus_to_cytoplasm_ratio = mean_{focus px} J / mean_{non-focus cell px} J
                                 (NaN if no foci or non-focus mean <= 0)
      fraction_of_total_fluorescence_in_foci = sum_foci J+ / sum_cell J+   with J+ = max(J, 0)
                                 (pixel-wise clipping keeps the fraction in [0, 1] for dim
                                  cells whose noise makes some pixels negative)
      fraction_of_cell_area_in_foci = total_focus_area_px / cell area
      brightest_focus_fraction = sum_{brightest focus} J+ / sum_cell J+  (0 without foci;
                                 consolidation = brightest_focus_fraction / fraction_in_foci)
    Cells without foci: counts/areas/intensities/fractions 0, ratios NaN.
    """
    img = np.asarray(img, np.float32)
    labels = np.asarray(labels)
    focus_lab = np.asarray(focus_lab)
    nlab = int(labels.max()) + 1
    present = np.unique(labels)
    present = present[present > 0]
    if len(present) == 0:
        return pd.DataFrame(columns=FEATURE_COLUMNS, index=pd.Index([], name="label"), dtype=float)
    bg = np.asarray(bg_per_label, np.float64)[:nlab].copy()
    bg[~np.isfinite(bg)] = np.nanmedian(bg[1:]) if nlab > 1 else 0.0
    inside = labels > 0
    lab_in = labels[inside].astype(np.int64)
    J = img[inside].astype(np.float64) - bg[lab_in]
    Jp = np.clip(J, 0, None)
    f_in = focus_lab[inside].astype(np.int64)
    isf = f_in > 0

    cell_area = np.bincount(lab_in, minlength=nlab).astype(np.float64)
    cell_sumJ = np.bincount(lab_in, J, nlab)
    cell_sumJp = np.bincount(lab_in, Jp, nlab)
    fa = np.bincount(lab_in[isf], minlength=nlab).astype(np.float64)
    fJ = np.bincount(lab_in[isf], J[isf], nlab)
    fJp = np.bincount(lab_in[isf], Jp[isf], nlab)

    nf = int(focus_lab.max())
    n_foci = np.zeros(nlab)
    max_area = np.zeros(nlab)
    max_int = np.zeros(nlab)
    bright_p = np.zeros(nlab)
    if nf > 0 and isf.any():
        fid = f_in[isf]
        f_area = np.bincount(fid, minlength=nf + 1).astype(np.float64)
        f_int = np.bincount(fid, J[isf], nf + 1)
        f_intp = np.bincount(fid, Jp[isf], nf + 1)
        f_cell = np.zeros(nf + 1, np.int64)
        f_cell[fid] = lab_in[isf]
        valid = f_area > 0
        valid[0] = False
        fc = f_cell[valid]
        n_foci = np.bincount(fc, minlength=nlab).astype(np.float64)
        np.maximum.at(max_area, fc, f_area[valid])
        mi = np.full(nlab, -np.inf)
        np.maximum.at(mi, fc, f_int[valid])
        max_int = np.where(np.isfinite(mi), mi, 0.0)
        # brightest focus = the one with the largest integrated J; report its clipped share
        order = np.lexsort((f_int[valid], fc))  # last per cell = brightest
        fcs = fc[order]
        last = np.r_[fcs[1:] != fcs[:-1], True]
        bright_p[fcs[last]] = f_intp[valid][order][last]

    has = n_foci > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_area = np.where(has, fa / np.maximum(n_foci, 1), np.nan)
        nonf_area = cell_area - fa
        nonf_mean = np.where(nonf_area > 0, (cell_sumJ - fJ) / np.maximum(nonf_area, 1), np.nan)
        f_mean = fJ / np.maximum(fa, 1)
        f2c = np.where(has & (nonf_mean > 0), f_mean / nonf_mean, np.nan)
        denom = np.where(cell_sumJp > 0, cell_sumJp, np.nan)
        frac_fl = np.where(has, fJp / denom, 0.0)
        frac_fl = np.where(has & ~np.isfinite(frac_fl), np.nan, frac_fl)
        brightest = np.where(has, bright_p / denom, 0.0)
        brightest = np.where(has & ~np.isfinite(brightest), np.nan, brightest)
        frac_area = fa / np.maximum(cell_area, 1)

    df = pd.DataFrame({
        "n_foci": n_foci, "total_focus_area_px": fa, "mean_focus_area_px": mean_area,
        "max_focus_area_px": max_area, "total_focus_intensity": fJ, "max_focus_intensity": max_int,
        "focus_to_cytoplasm_ratio": f2c, "fraction_of_total_fluorescence_in_foci": frac_fl,
        "fraction_of_cell_area_in_foci": frac_area, "brightest_focus_fraction": brightest,
    })
    df = df.iloc[present].copy()
    df.index = pd.Index(present.astype(np.int64), name="label")
    df["n_foci"] = df["n_foci"].astype(np.int64)
    return df[FEATURE_COLUMNS]
