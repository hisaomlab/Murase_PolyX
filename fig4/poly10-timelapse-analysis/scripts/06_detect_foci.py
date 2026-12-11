#!/usr/bin/env python
"""06_detect_foci.py — focus-detection method comparison on pilot data (spec §3.3).

Run with the analysis env:
  python 06_detect_foci.py --stage extract   # per well-field, resumable
  python 06_detect_foci.py --stage analyse   # sweep + selection + report
  python 06_detect_foci.py --stage examples  # overlay figures
  python 06_detect_foci.py --stage spikein   # synthetic-punctum sensitivity
  python 06_detect_foci.py --stage persistence  # lag-1 persistence in tracks
  python 06_detect_foci.py --stage report    # re-run analyse -> final markdown
  python 06_detect_foci.py                   # everything in this order

Study design
  * Wells/fields/timepoints from cfg['foci']['study'] (pilot wells, fields 1+5, every
    `timepoint_step`-th usable frame whose mask exists).  Per-cell background = annulus median
    (cfg['background'], computed here so the study does not depend on 04_extract_features.py).
  * extract: for every frame, both the quant channel (fl_low) and fl_mid:
      - cell table (expression, saturation, per-cell sigma/ref/cyto used by the detectors),
      - candidate focus regions of every method *variant* (response scale) via
        foci.candidates(); the significance/shape filters of foci.select() are evaluated later
        post hoc, which is exactly what foci.detect() does (verified in --stage examples);
      - wall time of foci.detect() with the current config parameters (runtime comparison).
  * analyse: every (variant x k_sigma x min_contrast x min_peak_over_cyto x min_area_px) combo:
      (1) false-positive rate = fraction of cells with >= 1 focus in FP-only (diffuse) and
          Vector (no FP) control cells, per FP-control expression bin (equal-count bins of
          mean_bc); (2) PolyX detection rate and expression-matched excess over the FP control;
      (3) low vs mid agreement (Cohen's kappa of has-focus) on cells unsaturated in fl_mid.
      Selection (explicit): feasible = FP-control rate <= fp_target in EVERY bin with
      >= min_cells_per_bin cells, in every dataset analysed, and Vector rate <= vector_target;
      among feasible combos maximise the mean expression-matched PolyX excess; combos within
      `detection_tolerance` of the best are tie-broken by kappa, then by lower worst-bin FP.
  * examples: overlays (fluorescence crop + cell outline + focus contours) for each method's
    selected parameters on the same example cells (diffuse FP, bright PolyX, dim cells).
Outputs: 05_aggregation/foci_study/*.parquet|csv, 05_aggregation/foci_method_comparison.md,
05_aggregation/figures/foci_*.png, 05_aggregation/foci_selected_params.yaml (the block that is
copied into config.yaml `foci:`; this script never rewrites the shared config itself).
"""
import os
import sys
import json
import time
import argparse
import itertools

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import foci  # noqa: E402

CH_CODES = {"fl_low": 0, "fl_mid": 1}
METHOD_COLORS = {"tophat": "#2a78d6", "dog": "#eb6834", "log": "#1baf7a", "local_ratio": "#eda100"}
GRID_KEYS = ["sigma_mode", "k_sigma", "min_contrast", "min_peak_over_cyto", "min_area_px"]
SIGMA_MODES = ["mad", "mad_hp", "noise"]


# ----------------------------------------------------------------------------- utilities
def atomic_parquet(df, path):
    tmp = path + ".tmp.parquet"
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def atomic_text(text, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def study_signature(cfg, kind, tps):
    """Fingerprint of everything a cached extract/spike file depends on: foci.py source, the
    region-defining (non-swept) method parameters, variants/grid, background/qc/saturation
    settings, the frame list (and spike-in settings).  Swept keys (GRID_KEYS, ratio) and keys that
    every variant overrides are excluded: copying the selected values into config must not
    invalidate the cache."""
    import hashlib
    with open(foci.__file__, "rb") as f:
        h = hashlib.sha1(f.read())
    st = cfg["foci"]["study"]
    # method keys that every study variant overrides (radius_px, sigma*_px, ...) are fixed by `variants` itself
    over = {m: set().union(*[set(v or {}) for v in st["variants"][m]]) for m in foci.METHODS}
    meth = {m: {k: v for k, v in cfg["foci"][m].items() if k not in GRID_KEYS + ["ratio"] and k not in over[m]}
            for m in foci.METHODS}
    dep = {"kind": kind, "methods": meth, "variants": st["variants"], "grid": st["grid"],
           "exclude_confluent": st["exclude_confluent"], "background": cfg["background"], "qc": cfg["qc"],
           "saturation": cfg["saturation_value"], "tps": [int(t) for t in tps],
           "spikein": st["spikein"] if kind == "spike" else None, "seed": st["random_seed"]}
    h.update(json.dumps(dep, sort_keys=True, default=str).encode())
    return h.hexdigest()[:20]


def sig_ok(path, sig):
    try:
        with open(path) as f:
            return f.read().strip() == sig
    except OSError:
        return False


def atomic_savefig(fig, path, dpi):
    tmp = path[:-4] + ".tmp.png"
    fig.savefig(tmp, dpi=dpi)
    os.replace(tmp, path)


def variants(cfg):
    """[(vid, method, params)] — method params from cfg['foci'][method] + study overrides."""
    out = []
    for m in foci.METHODS:
        for ov in cfg["foci"]["study"]["variants"][m]:
            p = dict(cfg["foci"][m])
            p.update(ov or {})
            out.append((len(out), m, p))
    return out


def variant_name(method, params):
    if method == "tophat":
        return f"tophat r{params['radius_px']}"
    if method == "dog":
        return f"dog {params['sigma1_px']}/{params['sigma2_px']}"
    if method == "log":
        return f"log s{params['sigma_px']}"
    return "local_ratio"


def loose_params(p, g):
    """Loosest point of the sweep grid (sigma_noise is the smallest sigma mode): regions failing
    it can never pass any grid point, so they are not stored."""
    return dict(p, sigma_mode="noise", k_sigma=min(g["k_sigma"]), min_contrast=min(g["min_contrast"]),
                ratio=1.0 + min(g["min_contrast"]), min_peak_over_cyto=min(g["min_peak_over_cyto"]),
                min_area_px=min(g["min_area_px"]))


def annulus_bg(img, labels, bcfg):
    """Per-label local background = median of annulus pixels [ring_inner_px, ring_outer_px]
    around each cell, excluding all cells dilated by exclude_dilation_px; each background pixel
    belongs to its nearest cell.  Cells with < min_ring_pixels fall back to the field median."""
    nl = int(labels.max()) + 1
    cellm = labels > 0
    excl = ndi.binary_dilation(cellm, iterations=int(bcfg["exclude_dilation_px"]))
    d, (iy, ix) = ndi.distance_transform_edt(~cellm, return_indices=True)
    ring = (~excl) & (d >= bcfg["ring_inner_px"]) & (d <= bcfg["ring_outer_px"])
    lab = labels[iy[ring], ix[ring]].astype(np.int64)
    med, _ = foci.per_label_median_mad(img[ring].astype(np.float64), lab, nl)
    n = np.bincount(lab, minlength=nl)
    field = float(np.median(img[~excl])) if (~excl).any() else float(np.median(img))
    med = np.where(n >= bcfg["min_ring_pixels"], med, field)
    med[0] = field
    return med, n


# ----------------------------------------------------------------------------- extract
def extract_field(cfg, ds, well, field, tps, samples, lg, overwrite):
    st = cfg["foci"]["study"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    fc, fr, ft = (os.path.join(odir, f"{ds}_{well}_f{field:02d}_{k}.parquet") for k in ("cells", "regions", "timing"))
    fsig = os.path.join(odir, f"{ds}_{well}_f{field:02d}_sig.txt")
    sig = study_signature(cfg, "extract", tps)
    if all(os.path.exists(p) for p in (fc, fr, ft)) and not overwrite:
        # resumable, but outputs made with other code/parameters/frames (signature mismatch or
        # missing) are recomputed, so a re-run never mixes stale and current study files
        if sig_ok(fsig, sig):
            lg.info(f"skip {ds} {well} f{field} (exists, signature {sig})")
            return
        lg.info(f"{ds} {well} f{field}: missing/outdated signature -> recomputing")
    srow = samples[(samples.dataset == ds) & (samples.well == well)].iloc[0]
    var = variants(cfg)
    sat = cfg["saturation_value"]
    qc = cfg["qc"]
    cells_all, regs_all, timing = [], [], []
    for tp in tps:
        t_frame = time.time()
        labels = common.read_mask(cfg, ds, well, field, tp)
        if labels.max() == 0:
            continue
        nl = int(labels.max()) + 1
        inside = labels > 0
        lab_in = labels[inside].astype(np.int64)
        area = np.bincount(lab_in, minlength=nl)
        present = np.nonzero(area)[0]
        present = present[present > 0]
        conf = float(inside.mean())
        if st["exclude_confluent"] and conf > cfg["qc"]["confluency_flag"]:
            lg.info(f"{ds} {well} f{field} t{tp:03d}: confluency {conf:.2f} > qc.confluency_flag -> not extracted")
            continue  # these cells would be excluded by cell_qc_mask anyway (re-extract if exclude_confluent: false)
        # cell-level geometry flags (edge / size) as in qc section
        m = int(qc["edge_margin_px"])
        border = np.zeros_like(inside)
        border[:m + 1, :] = border[-m - 1:, :] = border[:, :m + 1] = border[:, -m - 1:] = True
        edge = np.bincount(labels[border & inside].astype(np.int64), minlength=nl) > 0
        cdf = pd.DataFrame({"dataset": ds, "well": well, "field": field, "timepoint": tp,
                            "label": present, "sample": srow["sample"], "sample_role": srow["sample_role"],
                            "area_px": area[present], "edge_cell": edge[present],
                            "confluency": conf})
        for role, code in CH_CODES.items():
            img = common.read_channel(cfg, ds, well, field, role, tp).astype(np.float32)
            t0 = time.time()
            bg, nring = annulus_bg(img, labels, cfg["background"])
            t_bg = time.time() - t0
            sfx = "low" if role == "fl_low" else "mid"
            J = img[inside].astype(np.float64) - bg[lab_in]
            cdf[f"bg_{sfx}"] = bg[present]
            cdf[f"sum_j_{sfx}"] = np.bincount(lab_in, J, nl)[present]
            cdf[f"sum_jp_{sfx}"] = np.bincount(lab_in, np.clip(J, 0, None), nl)[present]
            cdf[f"mean_bc_{sfx}"] = cdf[f"sum_j_{sfx}"] / cdf["area_px"]
            cdf[f"sat_{sfx}"] = (np.bincount(lab_in, (img[inside] >= sat).astype(np.float64), nl) > 0)[present]
            if role == "fl_low":
                cdf["n_ring_px"] = nring[present]
            t0 = time.time()
            prep = foci.prepare(img, labels, bg, cfg["foci"]["tophat"])
            t_prep = time.time() - t0
            for sm in SIGMA_MODES:
                cdf[f"sigma_{sm}_{sfx}"] = prep.sigma_all[sm][present]
            cdf[f"ref_{sfx}"] = prep.ref_c[present]
            cdf[f"cyto_{sfx}"] = prep.cyto_c[present]
            cdf[f"signoise_{sfx}"] = prep.sig_noise_c[present]
            if role == "fl_low":
                cdf["read_sd_low"] = float(np.sqrt(prep.read_var))
                cdf["shot_slope_low"] = prep.shot_slope
            # candidate regions per variant, pre-filtered at the loosest grid settings
            g = st["grid"]
            for vid, meth, p in var:
                R = foci.response(meth, prep, p)
                comp, props = foci.candidates(meth, R, prep, p)
                cell = props["cell"].astype(np.int64)
                loose = loose_params(p, g)
                keep = foci.select(meth, props, prep, loose)
                if keep.any():
                    regs_all.append(pd.DataFrame({
                        "timepoint": np.int16(tp), "label": cell[keep].astype(np.int32),
                        "channel": np.int8(code), "variant": np.int8(vid),
                        "area": props["area"][keep].astype(np.int16),
                        "peak_r": props["peak_r"][keep].astype(np.float32),
                        "peak_js": props["peak_js"][keep].astype(np.float32),
                        "sum_jp": props["sum_jp"][keep].astype(np.float32),
                        "sum_j": props["sum_j"][keep].astype(np.float32),
                        "elong": props["elong"][keep].astype(np.float32),
                        "peak_dist": props["peak_dist"][keep].astype(np.float32)}))
            # runtime of the full public detect() with the current config parameters (every n-th frame)
            if role == "fl_low" and len(cells_all) % int(st["timing_every_n_frames"]) == 0:
                rt = {"dataset": ds, "well": well, "field": field, "timepoint": tp, "n_cells": len(present),
                      "t_bg_s": t_bg, "t_prepare_s": t_prep}
                for meth in foci.METHODS:
                    t0 = time.time()
                    foci.detect(img, labels, bg, meth, cfg["foci"][meth], prep=prep)
                    rt[f"t_detect_{meth}_s"] = time.time() - t0
                    t0 = time.time()
                    foci.detect(img, labels, bg, meth, cfg["foci"][meth])  # incl. its own prepare()
                    rt[f"t_detect_{meth}_cold_s"] = time.time() - t0
                timing.append(rt)
            del img, prep
        cells_all.append(cdf)
        lg.info(f"{ds} {well} f{field} t{tp:03d}: {len(present)} cells, conf {conf:.2f}, {time.time() - t_frame:.1f}s")
    if not cells_all:
        lg.warning(f"{ds} {well} f{field}: no frames")
        return
    atomic_parquet(pd.concat(regs_all, ignore_index=True) if regs_all else pd.DataFrame(), fr)
    atomic_parquet(pd.DataFrame(timing), ft)
    atomic_parquet(pd.concat(cells_all, ignore_index=True), fc)
    atomic_text(sig + "\n", fsig)  # written last: marks the three files as complete and current


def study_frames(cfg, ds, well, field, args):
    st = cfg["foci"]["study"]
    ft = common.load_frame_times(cfg, ds)
    ft = ft[(ft.well == well) & (ft.field == field) & ft.frame_usable]
    tps = sorted(ft.timepoint.unique())
    if args.timepoints:
        tps = [t for t in tps if t in parse_tps(args.timepoints)]
    else:
        tps = [t for t in tps if t % int(st["timepoint_step"]) == 0]
    return [t for t in tps if os.path.exists(common.mask_path(cfg, ds, well, field, t))]


def parse_tps(s):
    out = set()
    for part in s.split(","):
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return out


def stage_extract(cfg, args, lg):
    st = cfg["foci"]["study"]
    samples = common.load_samples(cfg)
    for ds in args.datasets:
        row = int(cfg["datasets"][ds]["plate_row"])
        wells = [w for w in (args.wells or st["wells"][ds]) if common.parse_well(w)[0] == row]
        ft = common.load_frame_times(cfg, ds)
        for well in wells:
            for field in (args.fields or st["fields"]):
                tps = study_frames(cfg, ds, well, field, args)
                if not tps:
                    lg.warning(f"{ds} {well} f{field}: no masks yet -> not analysed")
                    continue
                # only analyse a well-field once all its sampled masks exist (no partial fields)
                if not args.timepoints:
                    want = ft[(ft.well == well) & (ft.field == field) & ft.frame_usable].timepoint
                    want = [t for t in want if t % int(st["timepoint_step"]) == 0]
                    if len(tps) < len(want):
                        lg.warning(f"{ds} {well} f{field}: only {len(tps)}/{len(want)} sampled masks exist -> skipped for now")
                        continue
                extract_field(cfg, ds, well, field, tps, samples, lg, args.overwrite)


# ----------------------------------------------------------------------------- spike-in
def spike_field(cfg, ds, well, field, tps, lg, overwrite):
    """Synthetic sensitivity test: plant one Gaussian punctum (random sigma / relative peak
    amplitude from cfg) into each expressing cell of real fl_low frames, add matching shot
    noise, and record the candidate region that covers the planted centre for every variant.
    Recovery for any parameter combo is evaluated post hoc exactly like the real data."""
    sp = cfg["foci"]["study"]["spikein"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    fo = os.path.join(odir, f"spike_{ds}_{well}_f{field:02d}.parquet")
    fsig = fo[:-len(".parquet")] + "_sig.txt"
    sgn = study_signature(cfg, "spike", tps)  # (not `sig`: that name holds the planted sigmas below)
    if os.path.exists(fo) and not overwrite:
        # resumable, but files made with other code/parameters (e.g. an older schema with a single
        # sigma_c column, which would make --stage analyse fail) are recomputed
        if sig_ok(fsig, sgn):
            lg.info(f"skip spike {ds} {well} f{field} (exists, signature {sgn})")
            return
        lg.info(f"spike {ds} {well} f{field}: missing/outdated signature -> recomputing")
    rng = np.random.default_rng([int(cfg["foci"]["study"]["random_seed"]), common.parse_well(well)[1], field])
    var = variants(cfg)
    qc = cfg["qc"]
    g = cfg["foci"]["study"]["grid"]
    rows = []
    for tp in tps:
        labels = common.read_mask(cfg, ds, well, field, tp)
        if labels.max() == 0:
            continue
        img = common.read_channel(cfg, ds, well, field, "fl_low", tp).astype(np.float32)
        bg, _ = annulus_bg(img, labels, cfg["background"])
        p0 = foci.prepare(img, labels, bg, cfg["foci"]["tophat"])
        nl = p0.nlab
        area = np.bincount(p0.lab_in, minlength=nl)
        # eligible cells: qc-size, clearly expressing (cytoplasm >> noise)
        elig = (area >= qc["min_cell_area_px"]) & (area <= qc["max_cell_area_px"]) & \
               (np.nan_to_num(p0.cyto_c) >= float(sp["min_cyto_over_noise"]) * p0.sig_noise_c)
        elig[0] = False
        med = np.full(nl, np.inf)
        ok_med = np.isfinite(p0.ref_c)
        med[ok_med] = p0.ref_c[ok_med]
        # candidate centre pixels: >= min_edge_px inside the cell and at cytoplasm level (not vacuole)
        yy, xx = np.nonzero((p0.dist >= float(sp["min_edge_px"])) & p0.inside)
        lab_c = p0.labels[yy, xx].astype(np.int64)
        okpx = elig[lab_c] & (p0.Js[yy, xx] >= med[lab_c])
        yy, xx, lab_c = yy[okpx], xx[okpx], lab_c[okpx]
        if len(lab_c) == 0:
            continue
        perm = rng.permutation(len(lab_c))
        yy, xx, lab_c = yy[perm], xx[perm], lab_c[perm]
        _, first = np.unique(lab_c, return_index=True)  # one random pixel per cell
        cy, cx, cl = yy[first], xx[first], lab_c[first]
        amp_rel = rng.choice(np.asarray(sp["amplitudes_rel_cyto"], float), len(cl))
        sig = rng.choice(np.asarray(sp["sigmas_px"], float), len(cl))
        A = amp_rel * p0.cyto_c[cl]
        S = np.zeros(img.shape, np.float32)
        H, W = img.shape
        for y0, x0, a, s_ in zip(cy, cx, A, sig):
            r = int(np.ceil(4 * s_))
            ys, xs = slice(max(y0 - r, 0), min(y0 + r + 1, H)), slice(max(x0 - r, 0), min(x0 + r + 1, W))
            gy, gx = np.ogrid[ys, xs]
            S[ys, xs] += (a * np.exp(-((gy - y0) ** 2 + (gx - x0) ** 2) / (2 * s_ * s_))).astype(np.float32)
        noise = rng.standard_normal(img.shape).astype(np.float32) * np.sqrt(max(p0.shot_slope, 0) * S)
        img2 = img + S + noise
        prep = foci.prepare(img2, labels, bg, cfg["foci"]["tophat"])
        base = {"dataset": ds, "well": well, "field": field, "timepoint": tp}
        for vid, meth, p in var:
            R = foci.response(meth, prep, p)
            comp, props = foci.candidates(meth, R, prep, p)
            loose = loose_params(p, g)
            keep = foci.select(meth, props, prep, loose)
            # region covering the planted centre (or its 3x3 neighbourhood) in the same cell
            rid = comp[cy, cx].astype(np.int64)
            for dy, dx in ((-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)):
                alt = comp[np.clip(cy + dy, 0, H - 1), np.clip(cx + dx, 0, W - 1)].astype(np.int64)
                rid = np.where(rid > 0, rid, alt)
            rid = np.where((rid > 0) & (props["cell"][rid].astype(np.int64) == cl), rid, 0)
            rows.append(pd.DataFrame({**base, "label": cl.astype(np.int32), "variant": np.int8(vid),
                                      "amp_rel": amp_rel.astype(np.float32), "sigma_px": sig.astype(np.float32),
                                      "fixed_ok": (rid > 0) & keep[rid],
                                      "area": props["area"][rid].astype(np.float32),
                                      "peak_r": props["peak_r"][rid].astype(np.float32),
                                      "peak_js": props["peak_js"][rid].astype(np.float32),
                                      **{f"sigma_{sm}": prep.sigma_all[sm][cl].astype(np.float32) for sm in SIGMA_MODES},
                                      "ref_c": prep.ref_c[cl].astype(np.float32),
                                      "cyto_c": prep.cyto_c[cl].astype(np.float32)}))
        lg.info(f"spike {ds} {well} f{field} t{tp:03d}: {len(cl)} planted puncta")
        del img, img2, S, noise, prep, p0
    if rows:
        atomic_parquet(pd.concat(rows, ignore_index=True), fo)
        atomic_text(sgn + "\n", fsig)


def stage_spikein(cfg, args, lg):
    st = cfg["foci"]["study"]
    sp = st["spikein"]
    samples = common.load_samples(cfg)
    for ds in args.datasets:
        row = int(cfg["datasets"][ds]["plate_row"])
        roles = samples[(samples.dataset == ds)].set_index("well").sample_role
        wells = [w for w in (args.wells or st["wells"][ds]) if common.parse_well(w)[0] == row
                 and roles.get(w) in ("polyX", "fp_only_control")]
        for well in wells:
            for field in (args.fields or st["fields"]):
                tps = [t for t in study_frames(cfg, ds, well, field, args) if t % int(sp["timepoint_step"]) == 0]
                if not tps:
                    lg.warning(f"spike {ds} {well} f{field}: no masks -> skipped")
                    continue
                spike_field(cfg, ds, well, field, tps, lg, args.overwrite)


def load_spikes(cfg, datasets, args=None, lg=None):
    """Spike-in files of `datasets` whose signature matches the current code/config (others ignored)."""
    d = common.out_path(cfg, "05_aggregation", "foci_study")
    sp = cfg["foci"]["study"]["spikein"]
    fs = []
    for f in sorted(os.listdir(d)):
        if not (f.startswith("spike_") and f.endswith(".parquet")) or f.split("_")[1] not in datasets:
            continue
        if args is not None:
            _, ds, well, ff = f[:-len(".parquet")].split("_")
            tps = [t for t in study_frames(cfg, ds, well, int(ff[1:]), args) if t % int(sp["timepoint_step"]) == 0]
            if not sig_ok(os.path.join(d, f[:-len(".parquet")] + "_sig.txt"), study_signature(cfg, "spike", tps)):
                if lg is not None:
                    lg.warning(f"ignored spike file with missing/outdated signature: {f} (re-run --stage spikein)")
                continue
        fs.append(os.path.join(d, f))
    return pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True) if fs else pd.DataFrame()


# ----------------------------------------------------------------------------- analyse
def load_study(cfg, args=None, lg=None):
    """Load the extract files of the configured study wells/fields whose signature matches the
    current code + config + frame list (stale files are reported and ignored, never mixed in)."""
    d = common.out_path(cfg, "05_aggregation", "foci_study")
    st = cfg["foci"]["study"]
    cells, regs, tim = [], [], []
    stale = []
    for fn in sorted(os.listdir(d)):
        if not fn.endswith("_cells.parquet"):
            continue
        base = fn[:-len("_cells.parquet")]
        pr = os.path.join(d, base + "_regions.parquet")
        pt = os.path.join(d, base + "_timing.parquet")
        if not (os.path.exists(pr) and os.path.exists(pt)):
            continue
        ds, well, f = base.split("_")
        if ds not in st["wells"] or well not in st["wells"][ds] or int(f[1:]) not in st["fields"]:
            continue
        if args is not None:
            tps = study_frames(cfg, ds, well, int(f[1:]), args)
            if not sig_ok(os.path.join(d, base + "_sig.txt"), study_signature(cfg, "extract", tps)):
                stale.append(base)
                continue
        c = pd.read_parquet(os.path.join(d, fn))
        r = pd.read_parquet(pr)
        if len(r):
            r["dataset"], r["well"], r["field"] = ds, well, int(f[1:])
        cells.append(c)
        regs.append(r)
        tim.append(pd.read_parquet(pt))
    if stale and lg is not None:
        lg.warning(f"ignored {len(stale)} study files with missing/outdated signature (re-run --stage extract): {stale}")
    if not cells:
        raise SystemExit("no current study files: run --stage extract first")
    cells = pd.concat(cells, ignore_index=True)
    regs = pd.concat([r for r in regs if len(r)], ignore_index=True)
    return cells, regs, pd.concat(tim, ignore_index=True)


def cell_qc_mask(cells, cfg):
    qc = cfg["qc"]
    st = cfg["foci"]["study"]
    ok = (~cells.edge_cell) & (cells.area_px >= qc["min_cell_area_px"]) & (cells.area_px <= qc["max_cell_area_px"])
    if st["exclude_confluent"]:
        ok &= cells.confluency <= qc["confluency_flag"]
    ok &= cells.n_ring_px >= cfg["background"]["min_ring_pixels"]  # reliable local background
    # annulus contaminated by unsegmented / out-of-focus fluorescent cells -> unreliable bg
    frame_bg = cells.groupby(["dataset", "well", "field", "timepoint"]).bg_low.transform("median")
    ok &= cells.bg_low <= float(st["max_bg_over_frame_median"]) * frame_bg
    return ok


def cohen_kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    n = len(a)
    if n == 0:
        return np.nan
    po = np.mean(a == b)
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return np.nan if pe >= 1 else (po - pe) / (1 - pe)


def expr_bins(cells, cfg):
    """Expression bins per dataset (fl_low mean_bc) -> column 'ebin'.
    bin 0 = 'non-expressing': below the Vector (no-FP) cells' `expressing_vector_quantile`
    (autofluorescence level; FP/PolyX wells contain many such cells); bins 1..n_expr_bins =
    equal-count quantile bins of the EXPRESSING FP-control cells.  Cells outside the FP range
    are clipped into the outer bins."""
    st = cfg["foci"]["study"]
    nb = int(st["n_expr_bins"])
    cells["ebin"] = -1
    edges = {}
    for ds in cells.dataset.unique():
        s = (cells.dataset == ds) & cells.qc_ok
        vec = cells[s & (cells.sample_role == "no_fp_control")]
        if len(vec) >= 50:
            thr = float(vec.mean_bc_low.quantile(float(st["expressing_vector_quantile"])))
        else:  # no Vector cells available: fall back to a noise-based threshold
            thr = float(st["expressing_fallback_noise_k"]) * float(cells.loc[s, "signoise_low"].median())
        fp = cells[s & (cells.sample_role == "fp_only_control") & (cells.mean_bc_low > thr)]
        if len(fp) < nb * 10:
            continue
        q = np.quantile(fp.mean_bc_low, np.linspace(0, 1, nb + 1))
        e = np.r_[min(cells.loc[s, "mean_bc_low"].min(), thr - 1), thr, q[1:]]
        edges[ds] = e
        sd = cells.dataset == ds
        cells.loc[sd, "ebin"] = np.clip(np.searchsorted(e, cells.loc[sd, "mean_bc_low"], side="right") - 1, 0, len(e) - 2)
    return edges


def combo_list(cfg):
    g = cfg["foci"]["study"]["grid"]
    return [dict(zip(GRID_KEYS, v)) for v in itertools.product(*[g[k] for k in GRID_KEYS])]


def region_pass(regs_v, cell_idx, cells_arr, sfx, meth, combo):
    """Vectorised foci.select() for pre-filtered regions of one variant/channel."""
    sig = cells_arr[f"sigma_{combo['sigma_mode']}_{sfx}"][cell_idx]
    ref = cells_arr[f"ref_{sfx}"][cell_idx]
    cyto = cells_arr[f"cyto_{sfx}"][cell_idx]
    cyto = np.where(np.isfinite(cyto), np.maximum(cyto, 0), np.inf)
    thr = np.fmax(combo["k_sigma"] * sig, combo["min_contrast"] * ref)
    return ((regs_v["peak_r"] > thr) & (regs_v["area"] >= combo["min_area_px"])
            & (regs_v["peak_js"] >= combo["min_peak_over_cyto"] * cyto))


def stage_analyse(cfg, args, lg):
    st = cfg["foci"]["study"]
    cells, regs, tim = load_study(cfg, args, lg)
    cells = cells[cells.dataset.isin(args.datasets)].reset_index(drop=True)
    regs = regs[regs.dataset.isin(args.datasets)].reset_index(drop=True)
    cells["qc_ok"] = cell_qc_mask(cells, cfg)
    edges = expr_bins(cells, cfg)
    cells["gid"] = np.arange(len(cells))
    key = ["dataset", "well", "field", "timepoint", "label"]
    regs = regs.merge(cells[key + ["gid"]], on=key, how="inner")
    # fixed (non-swept) filters are already applied at extraction (max_area, elongation, edge)
    carr = {c: cells[c].to_numpy() for c in cells.columns if c.startswith(("sigma_", "ref_", "cyto_"))}
    ncell = len(cells)
    role = cells.sample_role.to_numpy()
    ds_arr = cells.dataset.to_numpy()
    well_arr = cells.well.to_numpy()
    ebin = cells.ebin.to_numpy()
    qc_ok = cells.qc_ok.to_numpy()
    unsat_mid = ~cells.sat_mid.to_numpy()
    dsets = [d for d in args.datasets if d in edges]
    polyx_wells = sorted({(d, w) for d, w in zip(ds_arr[role == "polyX"], well_arr[role == "polyX"])})
    var = variants(cfg)
    combos = combo_list(cfg)
    lg.info(f"analyse: {ncell} cells ({qc_ok.sum()} qc_ok), {len(regs)} regions, {len(var)} variants x {len(combos)} combos; datasets {dsets}")

    # per-variant/channel region arrays
    rv = {}
    for (vid, ch), g in regs.groupby(["variant", "channel"]):
        rv[(vid, ch)] = ({k: g[k].to_numpy() for k in ("peak_r", "peak_js", "area", "sum_jp")}, g["gid"].to_numpy())

    # synthetic spike-in puncta (only in qc-passing expressing cells of analysed datasets)
    spk = load_spikes(cfg, dsets, args, lg)
    spv = {}
    if len(spk):
        spk = spk.merge(cells[key + ["qc_ok", "ebin", "sample_role"]], on=key, how="inner")
        spk = spk[spk.qc_ok & (spk.ebin >= 1)]
        for vid, g in spk.groupby("variant"):
            spv[vid] = {k: g[k].to_numpy() for k in ("fixed_ok", "peak_r", "peak_js", "area", "ref_c", "cyto_c",
                                                        "amp_rel", "sigma_px", "dataset")
                        + tuple(f"sigma_{sm}" for sm in SIGMA_MODES)}
    lg.info(f"spike-in rows used: {len(spk)}")

    def spike_rec(vid, combo):
        if vid not in spv:
            return None
        a = spv[vid]
        cy = np.where(np.isfinite(a["cyto_c"]), np.maximum(a["cyto_c"], 0), np.inf)
        thr = np.fmax(combo["k_sigma"] * a[f"sigma_{combo['sigma_mode']}"], combo["min_contrast"] * a["ref_c"])
        return (a["fixed_ok"] & (a["peak_r"] > thr) & (a["area"] >= combo["min_area_px"])
                & (a["peak_js"] >= combo["min_peak_over_cyto"] * cy))

    # precomputed cell subsets (indices) per dataset
    sub = {}
    for d in dsets:
        sd = (ds_arr == d) & qc_ok
        fp = sd & (role == "fp_only_control")
        sub[d] = {
            "fp_bins": [np.nonzero(fp & (ebin == b))[0] for b in range(len(edges[d]) - 1)],
            "fp": np.nonzero(fp)[0], "fp_expr": np.nonzero(fp & (ebin >= 1))[0],
            "vec": np.nonzero(sd & (role == "no_fp_control"))[0],
            "fp_mid": np.nonzero(fp & unsat_mid)[0],
            "wells": {w: (np.nonzero(sd & (well_arr == w))[0], np.nonzero(sd & (well_arr == w) & (ebin >= 1))[0])
                      for (d2, w) in polyx_wells if d2 == d},
            "agree": np.nonzero(sd & unsat_mid & ((role == "polyX") | (role == "fp_only_control")))[0]}
    mcb = int(st["min_cells_per_bin"])

    def has_focus(vid, meth, combo, ch, sfx):
        h = np.zeros(ncell, bool)
        if (vid, ch) in rv:
            arr, gid = rv[(vid, ch)]
            h[gid[region_pass(arr, gid, carr, sfx, meth, combo)]] = True
        return h

    rows = []
    for vid, meth, p in var:
        for ci, combo in enumerate(combos):
            hl = has_focus(vid, meth, combo, 0, "low")
            hm = has_focus(vid, meth, combo, 1, "mid")
            row = {"variant": vid, "method": meth, "variant_name": variant_name(meth, p), "combo": ci, **combo}
            worst = 0.0
            for d in dsets:
                S = sub[d]
                rates = [hl[ix].mean() if len(ix) >= mcb else np.nan for ix in S["fp_bins"]]
                for b, r in enumerate(rates):
                    row[f"{d}_fp_bin{b}"] = r
                fin = np.isfinite(rates)
                row[f"{d}_fp_max"] = float(np.nanmax(rates)) if fin.any() else np.nan
                row[f"{d}_fp_all"] = hl[S["fp"]].mean()
                row[f"{d}_fp_expr"] = hl[S["fp_expr"]].mean() if len(S["fp_expr"]) else np.nan
                row[f"{d}_vector"] = hl[S["vec"]].mean() if len(S["vec"]) else np.nan
                row[f"{d}_fp_mid_all"] = hm[S["fp_mid"]].mean() if len(S["fp_mid"]) else np.nan
                worst = max(worst, np.nan_to_num(row[f"{d}_fp_max"], nan=1.0))
                # expression-matched expected FP rate per bin (under-populated bins -> worst bin)
                fpr_bin = np.where(fin, np.nan_to_num(rates), np.nanmax(rates) if fin.any() else 0.0)
                for w, (ix_all, ix_expr) in S["wells"].items():
                    row[f"detall_{d}_{w}"] = hl[ix_all].mean() if len(ix_all) else np.nan
                    if len(ix_expr):
                        det = hl[ix_expr].mean()
                        row[f"det_{d}_{w}"] = det
                        row[f"exc_{d}_{w}"] = det - fpr_bin[ebin[ix_expr]].mean()
                ia = S["agree"]
                row[f"{d}_kappa"] = cohen_kappa(hl[ia], hm[ia])
                row[f"{d}_pos_low"] = hl[ia].mean() if len(ia) else np.nan
                row[f"{d}_pos_mid"] = hm[ia].mean() if len(ia) else np.nan
                row[f"{d}_n_agree_cells"] = int(len(ia))
            rec = spike_rec(vid, combo)
            if rec is not None:
                row["spike_recovery"] = float(rec.mean())
                for d in dsets:
                    sd_ = spv[vid]["dataset"] == d
                    row[f"{d}_spike_recovery"] = float(rec[sd_].mean()) if sd_.any() else np.nan
            else:
                row["spike_recovery"] = np.nan
            row["fp_worst"] = worst
            row["vector_worst"] = np.nanmax([row.get(f"{d}_vector", np.nan) for d in dsets])
            exc = [row[k] for k in row if k.startswith("exc_")]
            row["polyx_excess_mean"] = float(np.mean(exc)) if exc else np.nan
            det = [row[k] for k in row if k.startswith("det_")]
            row["polyx_det_mean"] = float(np.mean(det)) if det else np.nan
            kap = [row[f"{d}_kappa"] for d in dsets]
            row["kappa_mean"] = float(np.mean(np.nan_to_num(kap, nan=0.0)))
            row["feasible"] = bool((worst <= st["fp_target"]) and
                                   (np.nan_to_num(row["vector_worst"], nan=0.0) <= st["vector_target"]))
            rows.append(row)
    res = pd.DataFrame(rows)
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    res.to_csv(os.path.join(odir, "sweep_results.csv.tmp"), index=False)
    os.replace(os.path.join(odir, "sweep_results.csv.tmp"), os.path.join(odir, "sweep_results.csv"))

    # ---- selection
    tol = float(st["detection_tolerance"])

    stol = float(st["spike_tolerance"])

    def rank(f):
        """Lexicographic: PolyX excess (within tol of best) -> spike recovery (within stol) ->
        kappa -> lower worst-bin FP."""
        best = f.polyx_excess_mean.max()
        cand = f[f.polyx_excess_mean >= best - tol]
        if cand.spike_recovery.notna().any():
            bs = cand.spike_recovery.max()
            cand = cand[cand.spike_recovery >= bs - stol]
        return cand.sort_values(["kappa_mean", "fp_worst", "spike_recovery"], ascending=[False, True, False])

    def pick(df):
        f = df[df.feasible]
        if len(f) == 0:
            return None
        return rank(f).iloc[0]

    chosen = {}
    for m in foci.METHODS:
        c = pick(res[res.method == m])
        chosen[m] = c
    feas_best = [chosen[m] for m in foci.METHODS if chosen[m] is not None]
    primary = None
    if feas_best:
        dfb = pd.DataFrame(feas_best)
        best = dfb.polyx_excess_mean.max()
        cand = dfb[dfb.polyx_excess_mean >= best - tol]
        if cand.spike_recovery.notna().any():
            cand = cand[cand.spike_recovery >= cand.spike_recovery.max() - stol]
        rt_mean = {m: tim[f"t_detect_{m}_s"].median() for m in foci.METHODS}
        cand = cand.assign(rt=[rt_mean[m] for m in cand.method])
        primary = cand.sort_values(["kappa_mean", "fp_worst", "rt"], ascending=[False, True, True]).iloc[0]["method"]
    # least-bad fallback per method if none feasible (reported, not used as primary)
    fallback = {}
    for m in foci.METHODS:
        if chosen[m] is None:
            sub = res[res.method == m]
            fallback[m] = sub.sort_values(["fp_worst", "polyx_excess_mean"], ascending=[True, False]).iloc[0]

    sel = {"primary_method": primary, "per_method": {}}
    for m in foci.METHODS:
        c = chosen[m] if chosen[m] is not None else fallback[m]
        vid = int(c.variant)
        p = dict(variants(cfg)[vid][2])
        for k in GRID_KEYS:
            p[k] = str(c[k]) if k == "sigma_mode" else (int(c[k]) if k == "min_area_px" else float(c[k]))
        if m == "local_ratio":
            p["ratio"] = 1.0 + float(c["min_contrast"])
        sel["per_method"][m] = {"feasible": chosen[m] is not None, "variant": variant_name(m, p),
                                "combo": int(c.combo), "params": _clean(p),
                                "fp_worst": float(c.fp_worst), "vector_worst": float(c.vector_worst),
                                "polyx_excess_mean": float(c.polyx_excess_mean),
                                "polyx_det_mean": float(c.polyx_det_mean), "kappa_mean": float(c.kappa_mean),
                                "spike_recovery": float(c.spike_recovery)}
    with open(os.path.join(odir, "selection.json.tmp"), "w") as f:
        json.dump(sel, f, indent=1, default=float)
    os.replace(os.path.join(odir, "selection.json.tmp"), os.path.join(odir, "selection.json"))

    # per-cell has-focus for the selected combos (used by figures/examples)
    sel_has = pd.DataFrame({"gid": cells.gid})
    for m in foci.METHODS:
        c = chosen[m] if chosen[m] is not None else fallback[m]
        sel_has[m] = has_focus(int(c.variant), m, {k: c[k] for k in GRID_KEYS}, 0, "low")
    frac = {}
    for m in foci.METHODS:
        c = chosen[m] if chosen[m] is not None else fallback[m]
        combo = {k: c[k] for k in GRID_KEYS}
        for ch, sfx in ((0, "low"), (1, "mid")):
            f = np.zeros(ncell)
            if (int(c.variant), ch) in rv:
                arr, gid = rv[(int(c.variant), ch)]
                ok = region_pass(arr, gid, carr, sfx, m, combo)
                f = np.bincount(gid[ok], arr["sum_jp"][ok], ncell) / np.maximum(cells[f"sum_jp_{sfx}"].to_numpy(), 1e-9)
                if ch == 1:
                    h = np.zeros(ncell, bool)
                    h[gid[ok]] = True
                    sel_has[m + "__mid"] = h
            frac[(m, sfx)] = np.clip(f, 0, 1)
            sel_has[f"{m}__frac_{sfx}"] = frac[(m, sfx)]
    spike_tab = []
    for m in foci.METHODS:
        c = chosen[m] if chosen[m] is not None else fallback[m]
        rec = spike_rec(int(c.variant), {k: c[k] for k in GRID_KEYS})
        if rec is None:
            continue
        a = spv[int(c.variant)]
        t = pd.DataFrame({"method": m, "dataset": a["dataset"], "amp_rel": a["amp_rel"], "sigma_px": a["sigma_px"], "rec": rec})
        spike_tab.append(t.groupby(["method", "dataset", "amp_rel", "sigma_px"]).rec.agg(["mean", "size"]).reset_index())
    spike_tab = pd.concat(spike_tab, ignore_index=True) if spike_tab else pd.DataFrame()
    if len(spike_tab):
        spike_tab.to_csv(os.path.join(odir, "spike_recovery_selected.csv"), index=False)
    # focus-size distribution per sample (selected sets, fl_low, qc cells); regions > max_area_px are never stored
    psz = float(cfg["pixel_size_um"])
    size_rows = []
    smp_arr = cells["sample"].to_numpy()
    for m in foci.METHODS:
        c = chosen[m] if chosen[m] is not None else fallback[m]
        if (int(c.variant), 0) not in rv:
            continue
        arr, gid = rv[(int(c.variant), 0)]
        ok = region_pass(arr, gid, carr, "low", m, {k: c[k] for k in GRID_KEYS}) & qc_ok[gid]
        big = 0.75 * float(cfg["foci"][m]["max_area_px"])
        t = pd.DataFrame({"dataset": ds_arr[gid[ok]], "well": well_arr[gid[ok]], "sample": smp_arr[gid[ok]],
                          "gid": gid[ok], "area": arr["area"][ok].astype(float)})
        for (d, w, smp), u in t.groupby(["dataset", "well", "sample"]):
            size_rows.append({"method": m, "dataset": d, "well": w, "sample": smp, "n_foci": len(u),
                              "n_pos_cells": u.gid.nunique(), "median_area_px": u.area.median(),
                              "p90_area_px": u.area.quantile(0.9), "max_area_px": u.area.max(),
                              "median_eq_diam_um": 2 * np.sqrt(u.area.median() / np.pi) * psz,
                              "frac_ge_075_max_area": float((u.area >= big).mean())})
    size_tab = pd.DataFrame(size_rows)
    if len(size_tab):
        size_tab.to_csv(os.path.join(odir, "focus_size_selected.csv"), index=False)
    synth = synthetic_compartments(cfg, {m: sel["per_method"][m]["params"] for m in foci.METHODS})
    synth.to_csv(os.path.join(odir, "synthetic_compartments.csv"), index=False)
    cells_out = cells.merge(sel_has, on="gid")
    atomic_parquet(cells_out, os.path.join(odir, "cells_selected.parquet"))
    make_figures(cfg, cells_out, res, sel, edges, tim, dsets, lg, spike_tab)
    write_report(cfg, cells_out, res, sel, edges, tim, dsets, polyx_wells, lg, spike_tab, size_tab, synth)
    write_selected_yaml(cfg, sel, lg)
    return sel


def _clean(p):
    out = {}
    for k, v in p.items():
        if isinstance(v, (np.floating,)):
            v = float(v)
        if isinstance(v, (np.integer,)):
            v = int(v)
        out[k] = v
    return out


# ----------------------------------------------------------------------------- figures
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#8a8984", "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e",
                         "ytick.color": "#52514e", "axes.grid": True, "grid.color": "#e6e5e0",
                         "grid.linewidth": 0.6, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb",
                         "savefig.facecolor": "#fcfcfb"})
    return plt


def make_figures(cfg, cells, res, sel, edges, tim, dsets, lg, spike_tab):
    plt = _plt()
    fdir = common.out_path(cfg, "05_aggregation", "figures")
    dpi = int(cfg["foci"]["study"]["figure_dpi"])
    st = cfg["foci"]["study"]
    qc = cells[cells.qc_ok]
    # (A) trade-off: worst-bin FP-control rate vs PolyX excess and vs synthetic-punctum recovery
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for ax, col, ylab in [(axs[0], "polyx_excess_mean", "PolyX excess detection over\nexpression-matched FP control (% cells)"),
                          (axs[1], "spike_recovery", "recovery of synthetic puncta\n(% planted, all amplitudes/sizes)")]:
        for m in foci.METHODS:
            s_ = res[res.method == m]
            ax.scatter(s_.fp_worst * 100, s_[col] * 100, s=9, color=METHOD_COLORS[m], alpha=0.35, linewidths=0, label=m)
            c = sel["per_method"][m]
            ax.scatter([c["fp_worst"] * 100], [c[col] * 100], s=80, color=METHOD_COLORS[m],
                       edgecolor="#0b0b0b", linewidths=1.0, zorder=5, marker="D")
        ax.axvline(st["fp_target"] * 100, color="#52514e", lw=1, ls="--")
        ax.text(st["fp_target"] * 100, ax.get_ylim()[1], f" FP target {st['fp_target']:.0%}", va="top", fontsize=8,
                color="#52514e")
        ax.set_xscale("symlog", linthresh=1)
        ax.set_xlabel("worst expression-bin FP-control rate (% cells with >=1 focus)")
        ax.set_ylabel(ylab)
    axs[0].set_title("Sweep: false positives vs PolyX excess (diamond = selected)", fontsize=9)
    axs[1].set_title("Sweep: false positives vs synthetic-punctum sensitivity", fontsize=9)
    axs[0].legend(frameon=False, fontsize=8, markerscale=2)
    fig.tight_layout()
    atomic_savefig(fig, os.path.join(fdir, "foci_sweep_tradeoff.png"), dpi)
    plt.close(fig)

    # (A2) synthetic-punctum recovery vs amplitude (selected sets), one panel per spike sigma
    if len(spike_tab):
        sigs = sorted(spike_tab.sigma_px.unique())
        fig, axs = plt.subplots(len(dsets), len(sigs), figsize=(3.6 * len(sigs), 3.2 * len(dsets)), squeeze=False)
        for i, d in enumerate(dsets):
            for j, sg in enumerate(sigs):
                ax = axs[i, j]
                for m in foci.METHODS:
                    t = spike_tab[(spike_tab.method == m) & (spike_tab.dataset == d) & (spike_tab.sigma_px == sg)]
                    ax.plot(t.amp_rel, t["mean"] * 100, "-o", color=METHOD_COLORS[m], lw=2, ms=5, label=m)
                ax.set_xscale("log", base=2)
                ax.set_ylim(-3, 103)
                ax.set_xlabel("planted peak / cell cytoplasm level (p75 of I-bg)")
                ax.set_ylabel("% recovered")
                ax.set_title(f"{d}: punctum sigma {sg:g} px ({2.355 * sg * cfg['pixel_size_um']:.2f} um FWHM)", fontsize=8)
        axs[0, 0].legend(frameon=False, fontsize=7)
        fig.tight_layout()
        atomic_savefig(fig, os.path.join(fdir, "foci_spike_recovery.png"), dpi)
        plt.close(fig)

    # (B) FP rate vs expression bin (selected combos), FP-control and PolyX wells, per dataset
    fig, axs = plt.subplots(1, len(dsets), figsize=(5.2 * len(dsets), 3.8), squeeze=False)
    for j, d in enumerate(dsets):
        ax = axs[0, j]
        e = edges[d]
        mids = np.sqrt(np.clip(e[:-1], 1, None) * np.clip(e[1:], 1, None))
        for m in foci.METHODS:
            s = qc[(qc.dataset == d) & (qc.sample_role == "fp_only_control")]
            r = s.groupby("ebin")[m].mean().reindex(range(len(mids)))
            ax.plot(mids, r.values * 100, "-o", color=METHOD_COLORS[m], lw=2, ms=5, label=f"{m} FP control")
            s2 = qc[(qc.dataset == d) & (qc.sample_role == "polyX")]
            r2 = s2.groupby("ebin")[m].mean().reindex(range(len(mids)))
            ax.plot(mids, r2.values * 100, ":s", color=METHOD_COLORS[m], lw=1.5, ms=4, label=f"{m} PolyX (pooled)")
            s3 = qc[(qc.dataset == d) & (qc.sample_role == "no_fp_control")]
            g3 = s3.groupby("ebin")[m].agg(["mean", "size"]).reindex(range(len(mids)))
            g3.loc[g3["size"] < int(st["min_cells_per_bin"]), "mean"] = np.nan  # Vector cells: bin 0 only in practice
            ax.plot(mids, g3["mean"].values * 100, "x", color=METHOD_COLORS[m], ms=7, mew=1.5, label=f"{m} Vector")
        ax.axhline(st["fp_target"] * 100, color="#52514e", lw=1, ls="--")
        ax.set_xscale("log")
        ax.set_xlabel(f"{d}: cell mean_bc (fl_low, counts), FP-control quantile bins")
        ax.set_ylabel("% cells with >=1 focus")
        ax.set_title(f"{d}: focus rate vs expression (selected params)", fontsize=9)
        if j == 0:
            ax.legend(frameon=False, fontsize=7, ncol=2)
    fig.tight_layout()
    atomic_savefig(fig, os.path.join(fdir, "foci_fp_vs_expression.png"), dpi)
    plt.close(fig)

    # (C) detection per well (all roles) for selected params
    wells = qc.groupby(["dataset", "well", "sample", "sample_role"]).size().reset_index()[["dataset", "well", "sample", "sample_role"]]
    fig, ax = plt.subplots(1, 1, figsize=(max(6, 0.9 * len(wells)), 3.8))
    x = np.arange(len(wells))
    w = 0.2
    for i, m in enumerate(foci.METHODS):
        vals = [qc[(qc.dataset == r.dataset) & (qc.well == r.well) & ((qc.ebin >= 1) | (qc.sample_role == "no_fp_control"))][m].mean() * 100
                for r in wells.itertuples()]
        ax.bar(x + (i - 1.5) * w, vals, width=w * 0.9, color=METHOD_COLORS[m], label=m)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r.dataset} {r.well}\n{r.sample}" for r in wells.itertuples()], fontsize=8)
    ax.axhline(st["fp_target"] * 100, color="#52514e", lw=1, ls="--")
    ax.set_ylabel("% expressing cells with >=1 focus (fl_low)")
    ax.set_title("Focus rate per well, selected parameters (qc expressing cells; Vector: all cells)", fontsize=9)
    ax.legend(frameon=False, fontsize=8, ncol=4)
    fig.tight_layout()
    atomic_savefig(fig, os.path.join(fdir, "foci_rate_per_well.png"), dpi)
    plt.close(fig)

    # (D) focus rate vs time for the primary method (or tophat) per well
    pm = sel["primary_method"] or "tophat"
    fig, axs = plt.subplots(1, len(dsets), figsize=(5.2 * len(dsets), 3.6), squeeze=False)
    for j, d in enumerate(dsets):
        ax = axs[0, j]
        s = qc[qc.dataset == d]
        s = s[(s.ebin >= 1) | (s.sample_role == "no_fp_control")]
        for k, (wname, g) in enumerate(s.groupby("well")):
            r = g.groupby("timepoint")[pm].mean() * 100
            lab = f"{wname} ({g['sample'].iloc[0]})"
            ax.plot(r.index * cfg["time"]["interval_nominal_min"] / 60, r.values, "-o", ms=3, lw=1.5, label=lab,
                    color=["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"][k % 8])
        ax.set_xlabel("time (h, nominal 15 min/frame)")
        ax.set_ylabel(f"% cells with >=1 focus ({pm})")
        ax.set_title(f"{d}: focus rate over time", fontsize=9)
        ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    atomic_savefig(fig, os.path.join(fdir, "foci_rate_vs_time.png"), dpi)
    plt.close(fig)

    # (E) low vs mid fraction-in-foci for unsaturated cells (primary method)
    fig, axs = plt.subplots(1, len(dsets), figsize=(4.4 * len(dsets), 4.0), squeeze=False)
    for j, d in enumerate(dsets):
        ax = axs[0, j]
        s = qc[(qc.dataset == d) & (~qc.sat_mid) & qc.sample_role.isin(["polyX", "fp_only_control"])]
        a, b = s[f"{pm}__frac_low"], s[f"{pm}__frac_mid"]
        ax.scatter(a, b, s=5, alpha=0.4, color="#2a78d6", linewidths=0)
        ax.plot([0, 1], [0, 1], color="#8a8984", lw=1)
        lim = max(0.05, float(np.nanquantile(np.r_[a, b], 0.999)) * 1.1) if len(s) else 1
        ax.set_xlim(-0.002, lim)
        ax.set_ylim(-0.002, lim)
        ax.set_xlabel("fraction of fluorescence in foci, fl_low")
        ax.set_ylabel("fraction in foci, fl_mid (unsaturated cells)")
        ax.set_title(f"{d}: low vs mid ({pm}), n={len(s)}", fontsize=9)
    fig.tight_layout()
    atomic_savefig(fig, os.path.join(fdir, "foci_low_vs_mid.png"), dpi)
    plt.close(fig)
    lg.info("figures written")


# ----------------------------------------------------------------------------- report
def _fmt(x, pct=True):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "–"
    return f"{100 * x:.1f}%" if pct else f"{x:.2f}"


def synthetic_compartments(cfg, params_by_method):
    """Known-truth check of every method (given parameters) on synthetic cells with structures that are
    NOT puncta (diffuse, vacuole-exclusion rim, bright cell edge, nucleus-sized bright compartments)
    and with true Gaussian puncta.  Noise: Gaussian approximation of read + shot noise.  Returns one
    row per (method, cytoplasm level, structure) with the number of foci and their areas."""
    sc = cfg["foci"]["study"]["synthetic"]
    rng = np.random.default_rng(int(cfg["foci"]["study"]["random_seed"]))
    S, R0 = int(sc["box_px"]), int(sc["cell_radius_px"])
    yy, xx = np.mgrid[0:S, 0:S] - S // 2
    kinds = (["diffuse", "vacuole", "bright_edge"] + [f"compartment_r{r}" for r in sc["compartment_radii_px"]]
             + [f"punctum_amp{a:g}" for a in sc["punctum_amplitudes_rel_cyto"]])

    def cell(kind, C):
        img = np.zeros((S, S))
        m = yy ** 2 + xx ** 2 <= R0 ** 2
        img[m] = C
        if kind == "vacuole":
            img[(yy - 2) ** 2 + (xx + 1) ** 2 <= int(sc["vacuole_radius_px"]) ** 2] = float(sc["vacuole_rel_cyto"]) * C
        elif kind == "bright_edge":
            img[m & (yy ** 2 + xx ** 2 >= (R0 - 2) ** 2)] = float(sc["edge_rel_cyto"]) * C
        elif kind.startswith("compartment_r"):
            r = int(kind[len("compartment_r"):])
            img[(yy + 3) ** 2 + (xx - 2) ** 2 <= r * r] = float(sc["compartment_rel_cyto"]) * C
        elif kind.startswith("punctum_amp"):
            a, s_ = float(kind[len("punctum_amp"):]), float(sc["punctum_sigma_px"])
            img += m * a * C * np.exp(-((yy - 4) ** 2 + (xx - 3) ** 2) / (2 * s_ * s_))
        return img, m

    rows = []
    bg = float(sc["bg_counts"])
    for C in sc["cyto_levels"]:
        W = S * len(kinds)
        img = np.full((S * 3, W), bg)
        lab = np.zeros(img.shape, np.uint16)
        for i, k in enumerate(kinds):
            c, m = cell(k, float(C))
            img[:S, i * S:(i + 1) * S] += c
            lab[:S, i * S:(i + 1) * S][m] = i + 1
        img = img + rng.standard_normal(img.shape) * np.sqrt(float(sc["read_sd"]) ** 2 + float(sc["gain"]) * img)
        img = img.astype(np.float32)
        bga = np.full(len(kinds) + 1, bg)
        for meth in foci.METHODS:
            p = dict(cfg["foci"][meth], **params_by_method[meth])
            fl = foci.detect(img, lab, bga, meth, p)
            for i, k in enumerate(kinds):
                ids = np.unique(fl[lab == i + 1])
                ids = ids[ids > 0]
                areas = sorted(int((fl == j).sum()) for j in ids)
                rows.append({"method": meth, "cyto_counts": C, "structure": k, "n_foci": len(ids),
                             "areas_px": " ".join(map(str, areas))})
    return pd.DataFrame(rows)


def write_report(cfg, cells, res, sel, edges, tim, dsets, polyx_wells, lg, spike_tab, size_tab=None, synth=None):
    st = cfg["foci"]["study"]
    qc = cells[cells.qc_ok]
    L = []
    L.append("# Focus (punctum) detection — method comparison\n")
    L.append("Generated by `scripts/06_detect_foci.py` (detectors in `scripts/foci.py`, parameters in "
             "`config/config.yaml: foci`). Fluorescence puncta are called *foci / aggregation-like*; "
             "fluorescence alone does not prove physical aggregation.\n")
    L.append("## Data used\n")
    n = cells.groupby(["dataset", "well", "sample", "sample_role"]).agg(
        fields=("field", "nunique"), cells=("label", "size"), qc_ok=("qc_ok", "sum")).reset_index()
    fr = cells[["dataset", "well", "field", "timepoint"]].drop_duplicates().groupby(["dataset", "well"]).size().rename("frames")
    n = n.merge(fr.reset_index(), on=["dataset", "well"])
    L.append("| dataset | well | sample | role | fields | frames | cells | qc-passing cells |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in n.itertuples():
        L.append(f"| {r.dataset} | {r.well} | {r.sample} | {r.sample_role} | {r.fields} | {r.frames} | {r.cells} | {r.qc_ok} |")
    L.append("")
    L.append(f"Frames: every {st['timepoint_step']}th usable timepoint whose mask existed when the study ran; "
             f"fields {st['fields']}. qc-passing cells: not touching the image border, area within "
             f"[{cfg['qc']['min_cell_area_px']}, {cfg['qc']['max_cell_area_px']}] px, >= "
             f"{cfg['background']['min_ring_pixels']} background-annulus pixels"
             + (f", frame confluency <= {cfg['qc']['confluency_flag']}" if st["exclude_confluent"] else "")
             + ". Per-cell background = annulus median (config `background`), computed in this script.\n")
    missing = [f"{d} {w}" for d in cfg["foci"]["study"]["wells"] for w in cfg["foci"]["study"]["wells"][d]
               if not ((cells.dataset == d) & (cells.well == w)).any()]
    if missing:
        L.append(f"**Not analysed (no/incomplete masks at run time):** {', '.join(missing)}.\n")
    L.append("## Methods (common noise-aware framework)\n")
    L.append("All methods share `foci.prepare()` (J = I − bg_cell; per-cell σ_c in three modes, all floored by a "
             "Poisson+read noise model σ_noise estimated from the image's second differences: `mad` = 1.4826·MAD(J in cell) "
             "(spec default), `mad_hp` = 1.4826·MAD of the high-pass residual J − G(2 px)*J, `noise` = σ_noise; "
             "ref_c = cell median J; cyto_c = cell 75th-percentile J) and `foci.candidates()/select()`: a region "
             "(connected pixels of ONE cell with response > grow_k_sigma·σ_noise, reduced to its half-maximum core) "
             "is a focus if its peak response > max(k_sigma·σ_c, min_contrast·ref_c), "
             "its smoothed peak intensity ≥ min_peak_over_cyto·cyto_c (vacuole-exclusion rims sit at cytoplasm "
             "level), area within [min_area_px, max_area_px], elongation ≤ max_elongation (rims/edge bands are "
             "arcs), and its response peak lies ≥ min_edge_dist_px inside the cell (neighbour bleed / mask offset). "
             "Responses: **tophat** = white top-hat of smoothed J (disk r); **dog** = G(σ1)−G(σ2) (mask-normalised "
             "convolution); **log** = −2σ²∇²G (mask-normalised, one focus per local maximum); **local_ratio** = "
             "smoothed J − ref_c with contrast = ratio − 1 (pixel > ratio × cell median).\n")
    g = st["grid"]
    L.append(f"Sweep: {len(res)} parameter sets = {len(variants(cfg))} response variants × sigma_mode {g['sigma_mode']} × k_sigma {g['k_sigma']} × "
             f"min_contrast {g['min_contrast']} (local_ratio: ratio = 1 + value) × min_peak_over_cyto "
             f"{g['min_peak_over_cyto']} × min_area_px {g['min_area_px']}. Fixed: max_area_px, max_elongation, "
             "min_edge_dist_px, grow_k_sigma, region_peak_fraction, smoothing (see config comments).\n")
    L.append("## Selection criterion\n")
    L.append(f"* **Feasible**: FP-only control (diffuse FP) cells with ≥1 focus ≤ **{st['fp_target']:.0%} in every "
             f"expression bin** ({st['n_expr_bins']} equal-count bins of fl_low mean_bc per dataset; bins with "
             f"≥ {st['min_cells_per_bin']} qc cells) in every analysed dataset ({', '.join(dsets)}), and Vector "
             f"(no-FP) cells with ≥1 focus ≤ {st['vector_target']:.0%}.")
    L.append("* **Objective**: maximise the mean over PolyX wells of the *expression-matched excess* detection "
             "(PolyX rate − FP-control rate of the same expression bin, weighted by the PolyX cells' bins).")
    L.append(f"* Sets within {st['detection_tolerance']:.0%} of the best excess are then ranked by recovery of synthetic "
             f"puncta planted into real expressing FP/PolyX cells (sets within {st['spike_tolerance']:.0%} of the best "
             "recovery tie), then by low/mid Cohen's κ (cells unsaturated in fl_mid, same parameters applied to fl_mid), "
             "then by lower worst-bin FP; the primary method is chosen across methods by the same rule (last tie-break: runtime).")
    fe = res[res.feasible]
    best_exc = float(fe.polyx_excess_mean.max()) if len(fe) else np.nan
    n_tie = int((fe.polyx_excess_mean >= best_exc - float(st["detection_tolerance"])).sum()) if len(fe) else 0
    L.append(f"* Why the synthetic step: over all {len(fe)} feasible sets the best mean PolyX expression-matched excess is "
             f"{_fmt(best_exc)} and {n_tie} feasible sets lie within {st['detection_tolerance']:.0%} of it, so the pilot PolyX "
             "wells alone " + ("cannot discriminate between parameter sets" if n_tie > 1 else "determine the choice")
             + "; the spike-in gives a known-truth sensitivity measure under the real per-cell backgrounds, vacuoles and noise.\n")
    L.append("## Result per method (selected parameter set)\n")
    L.append("| method | feasible | variant | sigma_mode | k_sigma | min_contrast | min_peak/cyto | min_area | worst-bin FP | Vector | PolyX det. (mean) | PolyX excess (mean) | synthetic recovery | κ low/mid |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m in foci.METHODS:
        c = sel["per_method"][m]
        p = c["params"]
        L.append(f"| {m} | {'yes' if c['feasible'] else '**no** (least-FP set shown)'} | {c['variant']} | {p['sigma_mode']} | {p['k_sigma']} | "
                 f"{p['min_contrast']} | {p['min_peak_over_cyto']} | {p['min_area_px']} | {_fmt(c['fp_worst'])} | "
                 f"{_fmt(c['vector_worst'])} | {_fmt(c['polyx_det_mean'])} | {_fmt(c['polyx_excess_mean'])} | "
                 f"{_fmt(c['spike_recovery'])} | {_fmt(c['kappa_mean'], pct=False)} |")
    L.append("")
    L.append(f"**Primary method: `{sel['primary_method']}`**" if sel["primary_method"] else
             "**No method met the FP criterion — no primary method selected (config keeps the provisional choice; see discussion).**")
    L.append("")
    # FP per bin table
    L.append("### (1) False-positive rate in controls vs expression (selected sets)\n")
    for d in dsets:
        e = edges[d]
        hdr = " | ".join((f"non-expr. (<{e[1]:.0f})" if b == 0 else f"{e[b]:.0f}–{e[b + 1]:.0f}") for b in range(len(e) - 1))
        L.append(f"**{d}** FP-control bins (mean_bc counts): ")
        L.append(f"| method | {hdr} | all FP | Vector | FP in fl_mid (unsat.) |")
        L.append("|---|" + "---|" * (len(e) + 2))
        for m in foci.METHODS:
            s = qc[(qc.dataset == d) & (qc.sample_role == "fp_only_control")]
            r = s.groupby("ebin")[m].agg(["mean", "size"]).reindex(range(len(e) - 1))
            v = qc[(qc.dataset == d) & (qc.sample_role == "no_fp_control")][m].mean()
            mm = s[~s.sat_mid][m + "__mid"].mean()
            L.append(f"| {m} | " + " | ".join(f"{_fmt(x)} (n={int(nn) if np.isfinite(nn) else 0})" for x, nn in zip(r["mean"], r["size"]))
                     + f" | {_fmt(s[m].mean())} | {_fmt(v)} | {_fmt(mm)} |")
        # Vector (no FP) cells binned with the same edges: almost all fall into the non-expressing bin
        vq = qc[(qc.dataset == d) & (qc.sample_role == "no_fp_control")]
        for m in foci.METHODS:
            r = vq.groupby("ebin")[m].agg(["mean", "size"]).reindex(range(len(e) - 1))
            L.append(f"| {m} (Vector cells) | " + " | ".join(
                (f"{_fmt(x)} (n={int(nn)})" if np.isfinite(nn) and nn > 0 else "–") for x, nn in zip(r["mean"], r["size"]))
                + f" | – | {_fmt(vq[m].mean())} | – |")
        L.append("")
    L.append("### (2) Detection in PolyX wells (selected sets, fl_low)\n")
    L.append("Rates among *expressing* cells (mean_bc above the Vector 99th percentile); in brackets the "
             "expression-matched excess over the FP control (PolyX rate − FP-control rate of the same bin).\n")
    L.append("| dataset | well | sample | cells | expressing | " + " | ".join(f"{m} rate (excess)" for m in foci.METHODS) + " |")
    L.append("|---|---|---|---|---|" + "---|" * len(foci.METHODS))
    for (d, w) in polyx_wells:
        s_all = qc[(qc.dataset == d) & (qc.well == w)]
        s = s_all[s_all.ebin >= 1]
        cells_fp = qc[(qc.dataset == d) & (qc.sample_role == "fp_only_control")]
        parts = []
        for m in foci.METHODS:
            g_ = cells_fp.groupby("ebin")[m].agg(["mean", "size"])
            fpb = g_["mean"][g_["size"] >= int(st["min_cells_per_bin"])]  # as in the sweep: sparse bins -> worst bin
            exp = s.ebin.map(fpb).fillna(fpb.max() if len(fpb) else 0).mean()
            parts.append(f"{_fmt(s[m].mean())} ({_fmt(s[m].mean() - exp)})")
        L.append(f"| {d} | {w} | {s_all['sample'].iloc[0]} | {len(s_all)} | {_fmt(len(s) / max(len(s_all), 1))} | " + " | ".join(parts) + " |")
    L.append("")
    if len(spike_tab):
        sp = st["spikein"]
        L.append("### (2b) Sensitivity to synthetic puncta (selected sets)\n")
        L.append(f"One Gaussian punctum per qc-passing expressing FP-control/PolyX cell (random position ≥ {sp['min_edge_px']} px "
                 "inside the cell at ≥ cell-median intensity, i.e. cytoplasm not vacuole), peak = amplitude × the cell's "
                 f"cytoplasm level (p75 of I−bg), sigma ∈ {sp['sigmas_px']} px, amplitude ∈ {sp['amplitudes_rel_cyto']}, "
                 f"added shot noise from the image noise model; every {sp['timepoint_step']}th frame. Recovered = the "
                 "candidate region covering the planted centre passes all filters.\n")
        piv = spike_tab.groupby(["dataset", "method", "amp_rel"]).apply(
            lambda t: np.average(t["mean"], weights=t["size"])).unstack("amp_rel")
        L.append("| dataset | method | " + " | ".join(f"amp {a:g}×" for a in piv.columns) + " |")
        L.append("|---|---|" + "---|" * len(piv.columns))
        for (d, m), r in piv.iterrows():
            L.append(f"| {d} | {m} | " + " | ".join(_fmt(v) for v in r.values) + " |")
        piv2 = spike_tab.groupby(["dataset", "method", "sigma_px"]).apply(
            lambda t: np.average(t["mean"], weights=t["size"])).unstack("sigma_px")
        L.append("\n| dataset | method | " + " | ".join(f"sigma {g_:g} px" for g_ in piv2.columns) + " |")
        L.append("|---|---|" + "---|" * len(piv2.columns))
        for (d, m), r in piv2.iterrows():
            L.append(f"| {d} | {m} | " + " | ".join(_fmt(v) for v in r.values) + " |")
        L.append("\nCaveat: planted puncta are isotropic Gaussians, which favours blob detectors (dog/log); real "
                 "inclusions may be irregular.\n")
    if synth is not None and len(synth):
        sc = st["synthetic"]
        psz = float(cfg["pixel_size_um"])
        L.append("### (2c) Known-truth check: structures that are not puncta vs true puncta (selected sets)\n")
        L.append(f"Synthetic cells (radius {sc['cell_radius_px']} px = {sc['cell_radius_px'] * psz:.1f} µm) at cytoplasm level "
                 f"{sc['cyto_levels']} counts above bg, read sd {sc['read_sd']} + shot noise (gain {sc['gain']}): diffuse; dark "
                 f"vacuole (r {sc['vacuole_radius_px']} px at {sc['vacuole_rel_cyto']}× cytoplasm, i.e. an exclusion rim); bright "
                 f"cell edge (2 px at {sc['edge_rel_cyto']}×); ONE bright compartment of radius r px at {sc['compartment_rel_cyto']}× "
                 f"cytoplasm (nucleus-like; r = 4 px ≈ {2 * 4 * psz:.1f} µm diameter); and a Gaussian punctum (sigma "
                 f"{sc['punctum_sigma_px']} px) of peak amplitude a × cytoplasm. Entry = number of foci [areas px] summed over "
                 "cytoplasm levels.\n")
        kinds = list(dict.fromkeys(synth.structure))
        L.append("| method | " + " | ".join(kinds) + " |")
        L.append("|---|" + "---|" * len(kinds))
        for m in foci.METHODS:
            parts = []
            for k in kinds:
                u = synth[(synth.method == m) & (synth.structure == k)]
                ar = " ".join(a for a in u.areas_px if isinstance(a, str) and a)
                parts.append(f"{int(u.n_foci.sum())}/{len(u)}" + (f" [{ar}]" if ar else ""))
            L.append(f"| {m} | " + " | ".join(parts) + " |")
        L.append("\n(n foci / n cytoplasm levels.) Structures other than `punctum_*` should give 0; a compartment of "
                 "r ≤ 3 px (≤ 1.1 µm diameter) is focus-sized by construction (max_area_px).\n")
    if size_tab is not None and len(size_tab):
        L.append("### (2d) Focus-size distribution per sample (selected sets, fl_low, qc cells)\n")
        L.append("Regions larger than `max_area_px` are rejected before this table (the half-maximum core of a "
                 "nucleus-sized compartment cannot enter it); `≥0.75·max` = fraction of foci close to that cap.\n")
        L.append("| method | dataset | well | sample | foci | positive cells | median area px | p90 px | max px | "
                 "median eq. diam µm | ≥0.75·max |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in size_tab.itertuples():
            L.append(f"| {r.method} | {r.dataset} | {r.well} | {r.sample} | {r.n_foci} | {r.n_pos_cells} | "
                     f"{r.median_area_px:.0f} | {r.p90_area_px:.0f} | {r.max_area_px:.0f} | {r.median_eq_diam_um:.2f} | "
                     f"{_fmt(r.frac_ge_075_max_area)} |")
        L.append("")
    # config consistency: what 04_extract_features.py will run == what was selected here
    L.append("### Config consistency (selected set vs `config.yaml: foci`)\n")
    mism = []
    if cfg["foci"].get("primary_method") != sel["primary_method"]:
        mism.append(f"primary_method: config {cfg['foci'].get('primary_method')!r} vs selected {sel['primary_method']!r}")
    for m in foci.METHODS:
        for k, v in sel["per_method"][m]["params"].items():
            cv = cfg["foci"][m].get(k)
            same = (cv == v) if isinstance(v, str) or cv is None else np.isclose(float(cv), float(v))
            if not same:
                mism.append(f"{m}.{k}: config {cv!r} vs selected {v!r}")
    L.append("All selected parameters equal the config values used by `foci.detect()` in 04_extract_features.py.\n"
             if not mism else "**Config differs from the selection (copy `foci_selected_params.yaml` into config):** "
             + "; ".join(mism) + "\n")
    L.append("### (3) Low vs mid channel agreement (cells unsaturated in fl_mid, FP + PolyX)\n")
    L.append("| dataset | method | n cells | has-focus low | has-focus mid | Cohen's κ | Spearman ρ (fraction in foci) |")
    L.append("|---|---|---|---|---|---|---|")
    for d in dsets:
        s = qc[(qc.dataset == d) & (~qc.sat_mid) & qc.sample_role.isin(["polyX", "fp_only_control"])]
        for m in foci.METHODS:
            k = cohen_kappa(s[m], s[m + "__mid"])
            rho = s[[f"{m}__frac_low", f"{m}__frac_mid"]].corr(method="spearman").iloc[0, 1] if len(s) > 2 else np.nan
            L.append(f"| {d} | {m} | {len(s)} | {_fmt(s[m].mean())} | {_fmt(s[m + '__mid'].mean())} | {_fmt(k, False)} | {_fmt(rho, False)} |")
    nsat = cells[cells.qc_ok & cells.sample_role.isin(["polyX", "fp_only_control"])].groupby("dataset").sat_mid.mean()
    L.append("")
    L.append("Fraction of qc FP+PolyX cells saturated in fl_mid (excluded above): " +
             ", ".join(f"{d} {_fmt(v)}" for d, v in nsat.items()) + ". The mid channel has ~15–20× the counts "
             "of fl_low, so noise-limited calls differ between channels; κ therefore measures robustness of the "
             "calls to photon noise (and to the 1-2 s acquisition offset between channels).\n")
    L.append("### (4) Runtime (s per 1080×1080 frame, median over study frames; Apple M2 while segmentation ran)\n")
    L.append("| step | median s | p90 s |")
    L.append("|---|---|---|")
    for c in ["t_bg_s", "t_prepare_s"] + [f"t_detect_{m}_s" for m in foci.METHODS] + [f"t_detect_{m}_cold_s" for m in foci.METHODS]:
        L.append(f"| {c[len('t_'):-len('_s')]} | {tim[c].median():.3f} | {tim[c].quantile(0.9):.3f} |")
    L.append(f"\n(`detect_*` reuses a shared `prepare()`; `*_cold` includes it; median cells/frame {tim.n_cells.median():.0f}.)\n")
    fps = common.out_path(cfg, "05_aggregation", "foci_study", "persistence_summary.csv")
    has_persist = os.path.exists(fps)
    if has_persist:
        ps = pd.read_csv(fps)
        cur = selection_sig({m: dict(cfg["foci"][m], **sel["per_method"][m]["params"]) for m in foci.METHODS})
        if "sel_sig" not in ps or not (ps.sel_sig.astype(str) == cur).all():
            has_persist = False
            L.append("### (5) Temporal persistence\n\nThe existing persistence results were computed with a different "
                     "parameter selection and are not shown (re-run `--stage persistence`).\n")
    if has_persist:
        pc = st["persistence"]
        L.append("### (5) Temporal persistence of calls within tracks (selected sets, fl_low)\n")
        L.append(f"Every usable non-confluent frame (15 min apart) of fields {pc['fields']} of the tracked wells "
                 "(`03_tracking`); qc-passing expressing cells; pairs = the same track at t and t+1. "
                 "A real punctum should persist (P(pos at t+1 | pos at t) ≫ marginal rate, lift ≫ 1); noise calls "
                 f"are transient (lift ≈ 1). NaN when < {pc['min_pairs']} positive cells at t.\n")
        L.append("| dataset | well | sample | method | cell-frames | pairs | marginal rate | P(pos t+1 given pos t) | "
                 "P(pos t+1 given neg t) | lift | positive tracks | positive tracks with ≥2 positive frames | "
                 "Spearman lag-1 fraction in foci |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in ps.itertuples():
            L.append(f"| {r.dataset} | {r.well} | {r.sample} | {r.method} | {r.cell_frames} | {r.pairs} | {_fmt(r.p_pos)} | "
                     f"{_fmt(r.p_pos_next_given_pos)} | {_fmt(r.p_pos_next_given_neg)} | {_fmt(r.lift, False)} | "
                     f"{r.tracks_pos} | {_fmt(r.frac_pos_tracks_ge2_frames)} | {_fmt(r.spearman_frac_lag1, False)} |")
        L.append("")
    L.append("## Figures\n")
    for fn, cap in [("foci_sweep_tradeoff.png", "All parameter sets: worst-bin FP-control rate vs PolyX expression-matched excess (left) and vs synthetic-punctum recovery (right); diamonds = selected."),
                    ("foci_spike_recovery.png", "Recovery of synthetic puncta vs planted amplitude, per punctum size (selected sets)."),
                    ("foci_fp_vs_expression.png", "Focus rate vs expression bin: FP control (solid), pooled PolyX (dotted) and Vector cells (x; bins with >= min_cells_per_bin cells only), selected sets."),
                    ("foci_rate_per_well.png", "Focus rate per well among expressing cells (Vector: all cells), selected sets."),
                    ("foci_rate_vs_time.png", "Focus rate over time among expressing cells (Vector: all cells), primary method."),
                    ("foci_low_vs_mid.png", "Fraction of fluorescence in foci, fl_low vs fl_mid (unsaturated cells), primary method.")]:
        L.append(f"![{cap}](figures/{fn})\n\n*{cap}*\n")
    for d in dsets:
        L.append(f"![overlays {d}](figures/foci_overlays_{d}.png)\n\n*{d}: example cells, fl_low crop (per-cell contrast), "
                 "cell outline (white) and focus contours per method (selected sets). Rows: diffuse FP-control, bright "
                 "PolyX, dim cells.*\n")
    L.append("## Observations and discussion\n")
    obs = common.out_path(cfg, "05_aggregation", "foci_study", "observations.md")
    if os.path.exists(obs):  # analyst's notes after looking at the figures (kept across re-runs)
        with open(obs) as f:
            L.append(f.read().strip() + "\n")
    else:
        L.append("(no analyst observations recorded yet: write 05_aggregation/foci_study/observations.md)\n")
    L.append("## Not done / limitations\n")
    if not has_persist:
        ntr = sum(os.path.exists(common.out_path(cfg, "03_tracking", d, f"{w}_f{int(f):02d}_tracks.parquet", mkdir=False))
                  for d, ws in st["persistence"]["wells"].items() for w in ws for f in st["persistence"]["fields"])
        L.append("* Temporal persistence of foci within tracks: not computed for the current selection "
                 + (f"(`--stage persistence` not run; {ntr} tracked pilot well-fields exist)." if ntr else
                    "(no `03_tracking` outputs)."))
    else:
        L.append(f"* Persistence only for datasets/wells with tracks at run time ({', '.join(sorted(set(ps.dataset)))}; "
                 f"fields {st['persistence']['fields']}).")
    L.append("* Pilot fields only (2 of 9 fields, sampled timepoints); PolyX wells A, E, K only — the 17 other "
             "PolyX wells (possibly with stronger puncta) were not available (segmentation still running), so "
             "sensitivity to real puncta rests on the synthetic spike-in.")
    L.append("* One well per sample: rates are per-well descriptive numbers, not replicated estimates.")
    atomic_text("\n".join(L) + "\n", common.out_path(cfg, "05_aggregation", "foci_method_comparison.md"))
    lg.info("report written")


def write_selected_yaml(cfg, sel, lg):
    st = cfg["foci"]["study"]
    lines = [f"# generated by 06_detect_foci.py {time.strftime('%Y-%m-%d %H:%M')}: selected foci parameters",
             f"primary_method: {json.dumps(sel['primary_method'])}",
             f"# criterion: FP-control cells with >=1 focus <= {st['fp_target']} in every expression bin, Vector <= "
             f"{st['vector_target']}; maximise PolyX expression-matched excess (tol {st['detection_tolerance']}) -> synthetic-punctum recovery (tol {st['spike_tolerance']}) -> kappa low/mid"]
    for m, c in sel["per_method"].items():
        lines.append(f"{m}:  # feasible={c['feasible']} fp_worst={c['fp_worst']:.3f} excess={c['polyx_excess_mean']:.3f} spike_rec={c['spike_recovery']:.3f} kappa={c['kappa_mean']:.2f}")
        for k in GRID_KEYS + ["radius_px", "sigma1_px", "sigma2_px", "sigma_px", "ratio"]:
            if k in c["params"]:
                v = c["params"][k]
                lines.append(f"  {k}: {json.dumps(v) if isinstance(v, str) else v}")
    atomic_text("\n".join(lines) + "\n", common.out_path(cfg, "05_aggregation", "foci_selected_params.yaml"))


# ----------------------------------------------------------------------------- examples
def stage_examples(cfg, args, lg):
    """Overlay figures using the public foci.detect() with the selected parameters, and an
    exactness check of the post-hoc sweep against detect()."""
    plt = _plt()
    from skimage.segmentation import find_boundaries
    st = cfg["foci"]["study"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    with open(os.path.join(odir, "selection.json")) as f:
        sel = json.load(f)
    cells = pd.read_parquet(os.path.join(odir, "cells_selected.parquet"))
    rng = np.random.default_rng(int(st["random_seed"]))
    params = {m: dict(cfg["foci"][m], **sel["per_method"][m]["params"]) for m in foci.METHODS}
    fdir = common.out_path(cfg, "05_aggregation", "figures")
    check_rows = []
    for d in args.datasets:
        qc = cells[(cells.dataset == d) & cells.qc_ok]
        if len(qc) == 0:
            continue
        anym = qc[foci.METHODS].any(axis=1)
        hi_fp = qc[(qc.sample_role == "fp_only_control")]
        hi_fp = hi_fp[hi_fp.ebin >= hi_fp.ebin.max() - 1]  # two brightest expression bins
        px = qc[qc.sample_role == "polyX"]
        px_hi = px[px.ebin >= 3]  # upper expressing bins
        dim = qc[qc.sample_role.isin(["polyX", "fp_only_control"]) & (qc.ebin == 1)]  # lowest expressing bin
        groups = [("diffuse FP (bright)", hi_fp, int(st["n_examples_fp"]), anym),
                  ("PolyX bright, >=1 method calls a focus", px_hi[anym.loc[px_hi.index]], int(st["n_examples_polyx_pos"]), None),
                  ("PolyX bright, no call", px_hi[~anym.loc[px_hi.index]], int(st["n_examples_polyx_neg"]), None),
                  ("dim expressing", dim, int(st["n_examples_dim"]), anym)]
        ex = []
        for name, pool, n, prefer in groups:
            if len(pool) == 0:
                continue
            if prefer is not None:  # half of the examples where some method (falsely) calls a focus
                pos = pool[prefer.loc[pool.index]]
                k = min(len(pos), n // 2)
                pick = list(pos.sample(k, random_state=int(rng.integers(1e9))).index) if k else []
                rest = pool.drop(pick)
                pick += list(rest.sample(min(len(rest), n - k), random_state=int(rng.integers(1e9))).index)
            else:
                pick = list(pool.sample(min(len(pool), n), random_state=int(rng.integers(1e9))).index)
            ex += [(name, i) for i in pick]
        if not ex:
            continue
        ncol = 2 + len(foci.METHODS)
        fig, axs = plt.subplots(len(ex), ncol, figsize=(1.55 * ncol, 1.62 * len(ex)), squeeze=False)
        cache = {}
        for r, (gname, idx) in enumerate(ex):
            c = cells.loc[idx]
            k = (c.well, int(c.field), int(c.timepoint))
            if k not in cache:
                labels = common.read_mask(cfg, d, c.well, int(c.field), int(c.timepoint))
                img = common.read_channel(cfg, d, c.well, int(c.field), "fl_low", int(c.timepoint)).astype(np.float32)
                imm = common.read_channel(cfg, d, c.well, int(c.field), "fl_mid", int(c.timepoint)).astype(np.float32)
                bg, _ = annulus_bg(img, labels, cfg["background"])
                prep = foci.prepare(img, labels, bg, params["tophat"])
                fl = {m: foci.detect(img, labels, bg, m, params[m], prep=prep) for m in foci.METHODS}
                # exactness check: detect() vs post-hoc sweep for all qc cells of this frame
                fr = cells[(cells.dataset == d) & (cells.well == c.well) & (cells.field == c.field) & (cells.timepoint == c.timepoint)]
                for m in foci.METHODS:
                    ff = foci.focus_features(img, labels, bg, fl[m])
                    det_has = ff.n_foci.reindex(fr.label.values).fillna(0).to_numpy() > 0
                    check_rows.append({"dataset": d, "well": c.well, "field": int(c.field), "timepoint": int(c.timepoint),
                                       "method": m, "n_cells": len(fr), "mismatch": int((det_has != fr[m].to_numpy()).sum())})
                cache = {k: (labels, img, imm, fl)}
            labels, img, imm, fl = cache[k]
            objs = ndi.find_objects((labels == int(c.label)).astype(np.uint8))
            sl = objs[0]
            pad = 5
            sl = (slice(max(sl[0].start - pad, 0), min(sl[0].stop + pad, labels.shape[0])),
                  slice(max(sl[1].start - pad, 0), min(sl[1].stop + pad, labels.shape[1])))
            cm = labels[sl] == int(c.label)
            bgv = float(c.bg_low)
            crop = img[sl] - bgv
            hi = max(np.percentile(crop[cm], 99.7), 1.0)
            base = np.clip(crop / hi, 0, 1)
            outline = find_boundaries(cm, mode="inner")
            for j in range(ncol):
                ax = axs[r, j]
                if j == 1:
                    cropm = imm[sl] - float(c.bg_mid)
                    him = max(np.percentile(cropm[cm], 99.7), 1.0)
                    rgb = np.dstack([np.clip(cropm / him, 0, 1)] * 3)
                    ttl = "fl_mid" + (" SAT" if c.sat_mid else "")
                else:
                    rgb = np.dstack([base] * 3)
                    ttl = f"{gname}\n{c.well} t{int(c.timepoint)} mean {c.mean_bc_low:.0f}" if j == 0 else ""
                rgb[outline] = [1, 1, 1]
                if j >= 2:
                    m = foci.METHODS[j - 2]
                    fm = (fl[m][sl] > 0) & cm
                    fb = find_boundaries(np.where(cm, fl[m][sl], 0), mode="inner") & fm
                    rgb[fb] = np.array([int(METHOD_COLORS[m][i:i + 2], 16) / 255 for i in (1, 3, 5)])
                    nf = len(np.unique(fl[m][sl][fm]))
                    ttl = f"{m}: {nf}"
                ax.imshow(rgb, interpolation="nearest")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.grid(False)
                for sp in ax.spines.values():
                    sp.set_visible(False)
                ax.set_title(ttl, fontsize=6, loc="left")
        fig.suptitle(f"{d}: fl_low crops (per-cell contrast, bg-subtracted), white = cell outline, coloured = focus contour; "
                     "column 2 = fl_mid", fontsize=7)
        fig.tight_layout(rect=(0, 0, 1, 0.985))
        atomic_savefig(fig, os.path.join(fdir, f"foci_overlays_{d}.png"), int(st["figure_dpi"]))
        plt.close(fig)
        lg.info(f"overlays {d}: {len(ex)} cells")
    if check_rows:
        ck = pd.DataFrame(check_rows)
        ck.to_csv(os.path.join(odir, "detect_vs_sweep_check.csv"), index=False)
        lg.info(f"detect() vs post-hoc sweep: {ck.mismatch.sum()} mismatching cells of {ck.n_cells.sum()} (cell x method)")


# ----------------------------------------------------------------------------- persistence
def persist_field(cfg, ds, well, field, params, lg, overwrite, tp_filter=None):
    """Every usable (non-confluent) frame of one tracked well-field: public foci.detect() with the
    selected parameters of every method (fl_low) -> per cell-frame has-focus / fraction in foci."""
    st = cfg["foci"]["study"]
    qc = cfg["qc"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    fo = os.path.join(odir, f"persist_{ds}_{well}_f{field:02d}.parquet")
    ftr = common.out_path(cfg, "03_tracking", ds, f"{well}_f{field:02d}_tracks.parquet", mkdir=False)
    if not os.path.exists(ftr):
        lg.warning(f"persistence {ds} {well} f{field}: no tracks ({ftr}) -> skipped")
        return
    tr = pd.read_parquet(ftr, columns=["timepoint", "label", "track_id", "link_type"])
    step = int(st["persistence"]["timepoint_step"])
    tps = [t for t in sorted(tr.timepoint.unique()) if t % step == 0
           and os.path.exists(common.mask_path(cfg, ds, well, field, t))]
    if tp_filter is not None:
        tps = [t for t in tps if t in tp_filter]
    # the file depends on the SELECTED parameters (unlike extract): signature = extract signature + params
    sig = study_signature(cfg, "persist:" + json.dumps(params, sort_keys=True, default=str), tps)
    fsig = fo[:-len(".parquet")] + "_sig.txt"
    if os.path.exists(fo) and not overwrite:
        if sig_ok(fsig, sig):
            lg.info(f"skip persistence {ds} {well} f{field} (exists, signature {sig})")
            return fo
        lg.info(f"persistence {ds} {well} f{field}: missing/outdated signature -> recomputing")
    rows = []
    for tp in tps:
        t0 = time.time()
        labels = common.read_mask(cfg, ds, well, field, int(tp))
        if labels.max() == 0:
            continue
        inside = labels > 0
        conf = float(inside.mean())
        if st["exclude_confluent"] and conf > qc["confluency_flag"]:
            continue
        nl = int(labels.max()) + 1
        lab_in = labels[inside].astype(np.int64)
        area = np.bincount(lab_in, minlength=nl)
        present = np.nonzero(area)[0]
        present = present[present > 0]
        m_ = int(qc["edge_margin_px"])
        border = np.zeros_like(inside)
        border[:m_ + 1, :] = border[-m_ - 1:, :] = border[:, :m_ + 1] = border[:, -m_ - 1:] = True
        edge = np.bincount(labels[border & inside].astype(np.int64), minlength=nl) > 0
        img = common.read_channel(cfg, ds, well, field, "fl_low", int(tp)).astype(np.float32)
        bg, nring = annulus_bg(img, labels, cfg["background"])
        prep = foci.prepare(img, labels, bg, params["tophat"])
        df = pd.DataFrame({"timepoint": np.int16(tp), "label": present.astype(np.int32),
                           "area_px": area[present], "edge_cell": edge[present], "n_ring_px": nring[present],
                           "bg_low": bg[present], "confluency": conf,
                           "mean_bc_low": np.bincount(lab_in, img[inside] - bg[lab_in], nl)[present] / area[present]})
        for m in foci.METHODS:
            fl = foci.detect(img, labels, bg, m, params[m], prep=prep)
            ff = foci.focus_features(img, labels, bg, fl).reindex(present)
            df[m] = ff.n_foci.to_numpy() > 0
            df[f"{m}__frac"] = ff.fraction_of_total_fluorescence_in_foci.to_numpy(np.float32)
        rows.append(df)
        lg.info(f"persistence {ds} {well} f{field} t{int(tp):03d}: {len(present)} cells, {time.time() - t0:.1f}s")
        del img, prep, labels
    if not rows:
        return
    out = pd.concat(rows, ignore_index=True)
    out = out.merge(tr, on=["timepoint", "label"], how="left")
    out.insert(0, "field", field)
    out.insert(0, "well", well)
    out.insert(0, "dataset", ds)
    atomic_parquet(out, fo)
    atomic_text(sig + "\n", fsig)
    return fo


def selection_sig(params):
    """Short hash of the per-method parameters used for persistence (ties summary rows to a selection)."""
    import hashlib
    return hashlib.sha1(json.dumps(params, sort_keys=True, default=str).encode()).hexdigest()[:12]


def persistence_summary(cfg, lg, files=None, sel_sig=None):
    """Lag-1 (consecutive frame, same track) persistence of has-focus calls per well and method,
    among qc-passing expressing cells. Expressing threshold = the study's Vector-p99 bin edge."""
    st = cfg["foci"]["study"]
    pc = st["persistence"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    fs = sorted(f for f in os.listdir(odir) if f.startswith("persist_") and f.endswith(".parquet"))
    if files is not None:  # only the files verified current in this run (stale ones are never summarised)
        fs = [f for f in fs if os.path.join(odir, f) in files]
    if not fs:
        return None
    cs = pd.read_parquet(os.path.join(odir, "cells_selected.parquet"),
                         columns=["dataset", "sample_role", "qc_ok", "mean_bc_low"])
    samples = common.load_samples(cfg).set_index(["dataset", "well"])
    rows = []
    for fn in fs:
        d = pd.read_parquet(os.path.join(odir, fn))
        ds, well = d.dataset.iloc[0], d.well.iloc[0]
        vec = cs[(cs.dataset == ds) & cs.qc_ok & (cs.sample_role == "no_fp_control")]
        if len(vec) < 50:
            continue
        thr = float(vec.mean_bc_low.quantile(float(st["expressing_vector_quantile"])))
        qc = cfg["qc"]
        frame_bg = d.groupby("timepoint").bg_low.transform("median")
        d["ok"] = ((~d.edge_cell) & (d.area_px >= qc["min_cell_area_px"]) & (d.area_px <= qc["max_cell_area_px"])
                   & (d.n_ring_px >= cfg["background"]["min_ring_pixels"])
                   & (d.bg_low <= float(st["max_bg_over_frame_median"]) * frame_bg)
                   & (d.mean_bc_low > thr) & d.track_id.notna())
        a = d[d.ok].copy()
        b = a[["track_id", "timepoint"] + foci.METHODS + [f"{m}__frac" for m in foci.METHODS]].copy()
        b["timepoint"] = b.timepoint - 1  # value at t+1 aligned to t
        pr = a.merge(b, on=["track_id", "timepoint"], suffixes=("", "_next"))
        for m in foci.METHODS:
            x, y = pr[m].to_numpy(bool), pr[m + "_next"].to_numpy(bool)
            npos = int(x.sum())
            p_marg = float(a[m].mean()) if len(a) else np.nan
            p_pp = float(y[x].mean()) if npos >= int(pc["min_pairs"]) else np.nan
            p_np = float(y[~x].mean()) if (~x).any() else np.nan
            # per-track: fraction of positive tracks that are positive in >= 2 frames
            tpos = a.groupby("track_id")[m].sum()
            rows.append({"dataset": ds, "well": well, "field": int(d.field.iloc[0]),
                         "sample": samples.loc[(ds, well), "sample"], "method": m,
                         "cell_frames": len(a), "pairs": len(pr), "pos_at_t": npos, "p_pos": p_marg,
                         "p_pos_next_given_pos": p_pp, "p_pos_next_given_neg": p_np,
                         "lift": p_pp / p_marg if (p_marg and np.isfinite(p_pp)) else np.nan,
                         "tracks_pos": int((tpos >= 1).sum()),
                         "frac_pos_tracks_ge2_frames": float((tpos >= 2).sum() / max((tpos >= 1).sum(), 1))
                         if (tpos >= 1).any() else np.nan,
                         "spearman_frac_lag1": pr[[f"{m}__frac", f"{m}__frac_next"]].corr(method="spearman").iloc[0, 1]
                         if (pr[f"{m}__frac"] > 0).sum() >= int(pc["min_pairs"]) else np.nan})
    out = pd.DataFrame(rows)
    if len(out):
        out["sel_sig"] = sel_sig
        out.to_csv(os.path.join(odir, "persistence_summary.csv.tmp"), index=False)
        os.replace(os.path.join(odir, "persistence_summary.csv.tmp"), os.path.join(odir, "persistence_summary.csv"))
        lg.info(f"persistence summary: {len(out)} rows")
    return out


def stage_persistence(cfg, args, lg):
    st = cfg["foci"]["study"]
    pc = st["persistence"]
    odir = common.out_path(cfg, "05_aggregation", "foci_study")
    with open(os.path.join(odir, "selection.json")) as f:
        sel = json.load(f)
    params = {m: dict(cfg["foci"][m], **sel["per_method"][m]["params"]) for m in foci.METHODS}
    tpf = parse_tps(args.timepoints) if args.timepoints else None  # e.g. 0-35: consecutive early frames only
    done = []
    for ds in args.datasets:
        row = int(cfg["datasets"][ds]["plate_row"])
        wells = [w for w in (args.wells or pc["wells"].get(ds, [])) if common.parse_well(w)[0] == row]
        for well in wells:
            for field in (args.fields or pc["fields"]):
                fo = persist_field(cfg, ds, well, int(field), params, lg, args.overwrite, tpf)
                if fo:
                    done.append(fo)
    persistence_summary(cfg, lg, files=done, sel_sig=selection_sig(params))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--datasets", nargs="+", default=["GFP", "RFP"])
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--timepoints", default=None, help="override sampling, e.g. 0-20 or 0,40,80")
    ap.add_argument("--stage", choices=["extract", "spikein", "analyse", "examples", "persistence", "report", "all"],
                    default="all", help="report = rewrite the markdown from saved study outputs (after persistence / observations)")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()
    cfg = common.load_config()
    lg = common.get_logger("06_detect_foci", cfg)
    lg.info(f"start stage={args.stage} datasets={args.datasets} wells={args.wells} fields={args.fields}")
    if args.stage in ("extract", "all"):
        stage_extract(cfg, args, lg)
    if args.stage in ("spikein", "all"):
        stage_spikein(cfg, args, lg)
    if args.stage in ("analyse", "all"):
        stage_analyse(cfg, args, lg)
    if args.stage in ("examples", "all"):
        stage_examples(cfg, args, lg)
    if args.stage in ("persistence", "all"):
        stage_persistence(cfg, args, lg)
    if args.stage in ("report", "all"):
        stage_analyse(cfg, args, lg)  # cheap re-run: sweep + selection are deterministic; picks up persistence/observations
    lg.info("done")


if __name__ == "__main__":
    main()
