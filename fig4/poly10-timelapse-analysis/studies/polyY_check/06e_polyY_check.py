#!/usr/bin/env python
"""06e_polyY_check.py -- blind visual audit of Poly10Y cells (2026-10).

Why: the current DoG detector calls PolyY only slightly above the FP-only control (puncta obs/FP-expected
GFP 1.11, RFP 1.43), and the earlier blind study (06b, detection-stratified) saw many PolyY cells described as
"lumpy / textured / vacuolated diffuse / bright patches between vacuoles".  This audit asks annotators, blind,
whether randomly drawn PolyY cells show discrete puncta, next to expression-matched FP-only (negative
reference), Poly10H (diffuse reference) and Poly10W (punctate reference) cells.  Fluorescence alone does not
prove physical aggregation: puncta / foci / aggregation-like.  One well per condition (n = 1 biological
replicate); any proportion from this audit is a cell-level technical estimate within that single well.

Run (analysis env; main process + <= 3 workers):
  python 06e_polyY_check.py                 # = --stage all
  ... --stage sample | render     [--workers 3]

Outputs (05_aggregation/polyY_check_2026-10/; everything that could unblind an annotator is ONLY in hidden/):
  annotation_sheets/sheet_XX.png        40 cells per sheet, ids P001..P224 (random order, both datasets mixed)
  annotation_sheets/README.txt          instructions for annotators
  annotation_sheets/annotation_template.csv   id, label, pattern, confidence, note
  hidden/cell_key.parquet / .csv        id -> dataset, well, field, timepoint, time_h, label (= MASK label), track_id,
                                         sample, group, time_stratum, stored per-cell values (05 calls + 04 features),
                                         matching info, detector recompute check
  hidden/galleries/{DS}_{group}.png     the same tiles + current DoG foci contours (cyan; fl_low), one per group x dataset
  hidden/build_log.md                   design, counts, matching quality, recompute check

Sample design (seed SEED), per dataset (GFP B-row, RFP C-row; wells from the sample map common.load_samples):
  pool   = call-eligible cells (analysis_grade & is_expressing, 05 calls) of all 9 fields whose mask exists;
           time strata STRATA on the cell's time_h (0-6 h, 6-12 h, >= 12 h); one frame per track at most
           (global per well, across strata).
  PolyY  48 cells: equal shares per stratum (capped by availability), simple random over the stratum's cell-frames
           (random order, a cell is skipped if its track was already used) -> NOT stratified by detection, so the
           visual prevalence is estimable per stratum (design_weight = stratum pool n / n drawn).
  FP 24, H 24, W 16: per stratum equal shares; targets = the stratum's PolyY cells at evenly spaced ranks of
           log10_mean_bc (so the targets reproduce the PolyY expression distribution); each target (random order)
           gets one control cell without replacement: random among unused cells with |d log10| <= CALIPER and
           |d time| <= MATCH_DT_H (tier 1), else |d log10| <= CALIPER (tier 2), else the nearest log10 (tier 3).
Rendering: crops exactly as 06b stage_sheets (06b._crop / _tile: 56 px centred on the mask centroid, x3 nearest,
  yellow outline, per-cell stretch p1 of cell+3 px ring .. p99.8 of the 2-px-eroded interior), three panels per cell:
  A = fl_low (quantified channel) per-cell stretch + 5 um scale bar; B = fl_low on a FIXED cell-relative scale
  (J = I - bg_used; black = background, J / cyto_p75 = 1 -> 1/3 grey, >= FIXED_MAX x cyto_p75 -> white; cyto_p75 =
  the detector's cytoplasm level foci.Prep.cyto_c, i.e. the 75th pct of J in the cell); C = fl_mid per-cell stretch
  (as 06b; 'sat' = the cell has saturated fl_mid pixels).
Detector check: images / masks / per-cell background are rebuilt exactly as 04 (06b.frame_inputs), foci.detect(dog,
  cfg foci.dog) + focus_features are run on the full frame, and the recomputed n_foci / aggregation_index are compared
  with the stored 05 values for every sampled cell (key columns n_foci_recomputed, recompute_n_foci_match, ...).
"""
import os
import sys
import time
import argparse
import importlib.util

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))  # repository scripts/
import common  # noqa: E402
import foci  # noqa: E402

_spec = importlib.util.spec_from_file_location("s06b", os.path.join(HERE, "..", "foci_sensitivity",
                                                                    "06b_foci_sensitivity.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)

SEED = 20261007
OUT_SUB = ("05_aggregation", "polyY_check_2026-10")
STRATA = [("0-6h", 0.0, 6.0), ("6-12h", 6.0, 12.0), (">=12h", 12.0, np.inf)]
# group name, sample-map Sample string, cells per dataset, role
GROUPS = [("PolyY", "Y", 48, "target"), ("FP", "FP", 24, "fp_control"),
          ("PolyH", "H", 24, "diffuse_reference"), ("PolyW", "W", 16, "punctate_reference")]
CALIPER = 0.05          # log10 mean_bc
MATCH_DT_H = 1.5        # preferred |time difference| within the caliper (tier 1)
FIXED_MAX = 3.0         # panel B: white = 3 x the cell's cytoplasm level (p75 of I - bg)
CELLS_PER_SHEET, GRID_COLS = 40, 5
GAP = 6
SCALE_UM = 5.0

SAMPLE_COLS = ["field", "timepoint", "label", "track_id", "time_h", "call_eligible", "log10_mean_bc"]
KEY_CALL_COLS = ["timepoint", "label", "sample", "sample_role", "time_min", "time_bin", "in_window", "analysis_grade",
                 "is_expressing", "call_eligible", "mean_bc", "n_foci", "puncta_positive",
                 "aggregation_index", "aggregation_like", "aggregation_like_threshold", "aggregation_like_extrapolated",
                 "tophat__n_foci", "local_ratio__n_foci", "mid__n_foci", "mid__sat_frac", "cv", "top5_fraction", "gini",
                 "inv_entropy_norm", "p99_over_median", "area_um2", "bg_source", "segmentation_qc"]
FEAT_COLS = ["timepoint", "label", "bg_used", "mid__bg_used", "fraction_of_cell_area_in_foci"]


# ----------------------------------------------------------------------------- utilities
def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def out_dir(cfg, *parts):
    base = os.path.join(cfg["output_dir"], *OUT_SUB)
    p = os.path.join(base, *parts)
    rp = os.path.realpath(p)
    assert rp.startswith(os.path.realpath(base)), p
    assert not rp.startswith(os.path.realpath(cfg["input_root"]) + os.sep), "refusing to write under raw data"
    return p


def ensure_dir(p):
    os.makedirs(p, exist_ok=True)
    return p


def atomic_parquet(df, path):
    tmp = path + ".tmp.parquet"
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def calls_path(cfg, ds, well, field):
    return os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{field:02d}.parquet")


def feats_path(cfg, ds, well, field):
    return os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet")


def well_fields(cfg, ds, well):
    d = os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds)
    fs = sorted(int(f[len(well) + 2:-8]) for f in os.listdir(d)
                if f.startswith(f"{well}_f") and f.endswith(".parquet"))
    return fs


def stratum_of(t):
    t = np.asarray(t, float)
    out = np.full(len(t), "", dtype=object)
    for name, lo, hi in STRATA:
        out[(t >= lo) & (t < hi)] = name
    return out


# ----------------------------------------------------------------------------- stage sample
def load_pool(cfg, ds, well):
    parts = []
    for f in well_fields(cfg, ds, well):
        c = pd.read_parquet(calls_path(cfg, ds, well, f), columns=SAMPLE_COLS)
        c = c[c.call_eligible.astype(bool)]
        tps = [int(t) for t in c.timepoint.unique()]
        ok = [t for t in tps if os.path.exists(common.mask_path(cfg, ds, well, f, t))]
        c = c[c.timepoint.isin(ok)].copy()
        c["field"] = int(f)
        parts.append(c)
    pool = pd.concat(parts, ignore_index=True)
    pool["time_stratum"] = stratum_of(pool.time_h.to_numpy())
    pool = pool[pool.time_stratum != ""].reset_index(drop=True)
    return pool


def equal_alloc(n, avail, rng):
    """n over the strata in equal shares capped by avail; remainder and shortfalls go to random other strata."""
    k = len(avail)
    alloc = np.zeros(k, int)
    remaining = int(n)
    active = [i for i in range(k) if avail[i] > 0]
    while remaining > 0 and active:
        base, rem = divmod(remaining, len(active))
        add = {i: base for i in active}
        for i in rng.permutation(np.array(active))[:rem]:
            add[int(i)] += 1
        for i in active:
            t = min(add[i], avail[i] - alloc[i])
            alloc[i] += t
            remaining -= t
        active = [i for i in active if alloc[i] < avail[i]]
    return alloc


def draw_random(ps, n, used, rng):
    """Simple random sample of n cell-frames of ps (random order; a cell whose track is used is skipped)."""
    trk = ps.track_id.to_numpy()
    picks = []
    for i in rng.permutation(len(ps)):
        if trk[i] in used:
            continue
        used.add(trk[i])
        picks.append(i)
        if len(picks) == n:
            break
    return ps.iloc[np.sort(picks)].copy()


def match_controls(ps, targets, used, rng):
    """targets: DataFrame (tmp_id, log10_mean_bc, time_h). One control per target without replacement."""
    x = ps.log10_mean_bc.to_numpy(float)
    th = ps.time_h.to_numpy(float)
    trk = ps.track_id.to_numpy()
    ok = ~np.isin(trk, np.array(sorted(used), dtype=object)) if used else np.ones(len(ps), bool)
    rows = []
    for ti in rng.permutation(len(targets)):
        tg = targets.iloc[ti]
        v, t0 = float(tg.log10_mean_bc), float(tg.time_h)
        dx = np.abs(x - v)
        tier = 1
        cand = np.flatnonzero(ok & (dx <= CALIPER) & (np.abs(th - t0) <= MATCH_DT_H))
        if not len(cand):
            tier = 2
            cand = np.flatnonzero(ok & (dx <= CALIPER))
        if len(cand):
            pick = int(rng.choice(cand))
        else:
            tier = 3
            idx = np.flatnonzero(ok)
            pick = int(idx[np.argmin(dx[idx])])
        ok &= trk != trk[pick]          # this cell and every other frame of its track
        used.add(trk[pick])
        rows.append((pick, tg.tmp_id, v, t0, tier))
    sel = ps.iloc[[r[0] for r in rows]].copy()
    sel["match_target_tmp"] = [r[1] for r in rows]
    sel["match_target_log10"] = [r[2] for r in rows]
    sel["match_target_time_h"] = [r[3] for r in rows]
    sel["match_tier"] = [r[4] for r in rows]
    sel["match_delta_log10"] = sel.log10_mean_bc.to_numpy(float) - sel.match_target_log10.to_numpy(float)
    sel["match_dtime_h"] = sel.time_h.to_numpy(float) - sel.match_target_time_h.to_numpy(float)
    return sel


def attach_values(cfg, ds, well, sel):
    """Stored per-cell values (05 calls + 04 features) for the selected cells."""
    parts = []
    for f, g in sel.groupby("field"):
        tps = sorted(set(int(t) for t in g.timepoint))
        c = pd.read_parquet(calls_path(cfg, ds, well, int(f)), columns=KEY_CALL_COLS,
                            filters=[("timepoint", "in", tps)])
        ft = pd.read_parquet(feats_path(cfg, ds, well, int(f)), columns=FEAT_COLS,
                             filters=[("timepoint", "in", tps)])
        c = c.drop(columns=[k for k in c.columns if k in g.columns and k not in ("timepoint", "label")])
        h = g.merge(c, on=["timepoint", "label"], how="left", validate="1:1")
        h = h.merge(ft[["timepoint", "label", "fraction_of_cell_area_in_foci", "bg_used"]],
                    on=["timepoint", "label"], how="left", validate="1:1")
        parts.append(h)
    return pd.concat(parts, ignore_index=True)


def stage_sample(cfg, args):
    rng = np.random.default_rng(SEED)
    smp = common.load_samples(cfg)
    allrows = []
    for ds in ("GFP", "RFP"):
        wells = {}
        for grp, sname, n, role in GROUPS:
            w = smp[(smp.dataset == ds) & (smp["sample"] == sname)].well.tolist()
            assert len(w) == 1, (ds, sname, w)
            wells[grp] = w[0]
        # --- PolyY: simple random within stratum
        grp = "PolyY"
        well = wells[grp]
        pool = load_pool(cfg, ds, well)
        avail = [pool[pool.time_stratum == s].track_id.nunique() for s, _, _ in STRATA]
        alloc = equal_alloc(GROUPS[0][2], avail, rng)
        used = set()
        ysel = []
        for (s, _, _), k in zip(STRATA, alloc):
            ps = pool[pool.time_stratum == s].reset_index(drop=True)
            if k:
                t = draw_random(ps, int(k), used, rng)
                t["stratum_pool_n"] = len(ps)
                t["design_weight"] = len(ps) / int(k)
                ysel.append(t)
        ysel = pd.concat(ysel, ignore_index=True)
        ysel["tmp_id"] = [f"{ds}_Y{i:03d}" for i in range(len(ysel))]
        ysel = ysel.assign(dataset=ds, well=well, group=grp, sampling="simple_random_within_stratum")
        log(f"{ds} {grp} {well}: pool {len(pool)} cell-frames, strata alloc {dict(zip([s for s, _, _ in STRATA], alloc))}")
        del pool
        sel_all = [ysel]
        # --- controls: matched to PolyY log10 mean_bc within stratum
        for grp, sname, n, role in GROUPS[1:]:
            well = wells[grp]
            pool = load_pool(cfg, ds, well)
            ny = [int((ysel.time_stratum == s).sum()) for s, _, _ in STRATA]
            avail = [min(ny[i], pool[pool.time_stratum == s].track_id.nunique()) for i, (s, _, _) in enumerate(STRATA)]
            alloc = equal_alloc(n, avail, rng)
            used = set()
            csel = []
            for i, ((s, _, _), k) in enumerate(zip(STRATA, alloc)):
                if not k:
                    continue
                ys = ysel[ysel.time_stratum == s].sort_values("log10_mean_bc").reset_index(drop=True)
                ranks = np.floor((np.arange(k) + 0.5) * len(ys) / k).astype(int)
                targets = ys.iloc[ranks][["tmp_id", "log10_mean_bc", "time_h"]].reset_index(drop=True)
                ps = pool[pool.time_stratum == s].reset_index(drop=True)
                m = match_controls(ps, targets, used, rng)
                m["stratum_pool_n"] = len(ps)
                csel.append(m)
            csel = pd.concat(csel, ignore_index=True)
            csel = csel.assign(dataset=ds, well=well, group=grp, sampling="expression_matched_to_PolyY")
            log(f"{ds} {grp} {well}: pool {len(pool)}, alloc {dict(zip([s for s, _, _ in STRATA], alloc))}, "
                f"median |d log10| {np.median(np.abs(csel.match_delta_log10)):.4f}, tiers "
                f"{csel.match_tier.value_counts().sort_index().to_dict()}")
            sel_all.append(csel)
            del pool
        for t in sel_all:
            allrows.append(attach_values(cfg, ds, t.well.iloc[0], t))
    key = pd.concat(allrows, ignore_index=True)
    key["group_role"] = key.group.map({g: r for g, _, _, r in GROUPS})
    # shuffle across datasets and groups -> anonymous ids and sheet positions
    key = key.iloc[rng.permutation(len(key))].reset_index(drop=True)
    key["id"] = [f"P{i + 1:03d}" for i in range(len(key))]
    key["sheet"] = np.arange(len(key)) // CELLS_PER_SHEET + 1
    key["slot"] = np.arange(len(key)) % CELLS_PER_SHEET
    tmp2id = dict(zip(key.tmp_id.dropna(), key.id[key.tmp_id.notna()]))
    key["match_target_id"] = key.match_target_tmp.map(tmp2id)
    # matching quality per dataset x group (and stratum)
    ctrl = key.match_delta_log10.notna()
    key["match_abs_delta_log10"] = key.match_delta_log10.abs()
    gm = key[ctrl].groupby(["dataset", "group"]).match_abs_delta_log10.median()
    key["match_group_median_abs_delta_log10"] = [gm.get((d, g), np.nan) for d, g in zip(key.dataset, key.group)]
    sm = key[ctrl].groupby(["dataset", "group", "time_stratum"]).match_abs_delta_log10.median()
    key["match_stratum_median_abs_delta_log10"] = [sm.get((d, g, s), np.nan)
                                                   for d, g, s in zip(key.dataset, key.group, key.time_stratum)]
    cols = ["id", "sheet", "slot", "dataset", "well", "field", "timepoint", "time_h", "time_min", "time_bin", "label",
            "track_id", "sample", "sample_role", "group", "group_role", "time_stratum", "sampling",
            "stratum_pool_n", "design_weight", "mean_bc", "log10_mean_bc", "n_foci", "aggregation_index",
            "puncta_positive", "aggregation_like", "aggregation_like_threshold", "aggregation_like_extrapolated",
            "tophat__n_foci", "local_ratio__n_foci", "mid__n_foci", "mid__sat_frac", "cv", "top5_fraction", "gini",
            "inv_entropy_norm", "p99_over_median", "fraction_of_cell_area_in_foci", "area_um2", "bg_used",
            "bg_source", "segmentation_qc", "in_window", "analysis_grade", "is_expressing", "call_eligible",
            "match_target_id", "match_target_log10", "match_target_time_h", "match_delta_log10",
            "match_abs_delta_log10", "match_dtime_h", "match_tier", "match_group_median_abs_delta_log10",
            "match_stratum_median_abs_delta_log10"]
    key = key[cols]
    assert key.call_eligible.astype(bool).all() and key.analysis_grade.astype(bool).all()
    assert not key.duplicated(["dataset", "well", "track_id"]).any()
    hd = ensure_dir(out_dir(cfg, "hidden"))
    atomic_parquet(key, os.path.join(hd, "cell_key.parquet"))
    log(f"sample: {len(key)} cells -> hidden/cell_key.parquet")
    log("\n" + key.groupby(["dataset", "group", "time_stratum"]).size().unstack(fill_value=0).to_string())


# ----------------------------------------------------------------------------- per-frame worker
def frame_job(job):
    cfg, ds, well, field, tp, cells = job  # cells: list of (id, label)
    import cv2
    cv2.setNumThreads(1)
    P = S.dog_params(cfg)
    sat = cfg["saturation_value"]
    ft = pd.read_parquet(feats_path(cfg, ds, well, field), columns=FEAT_COLS, filters=[("timepoint", "==", int(tp))])
    L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(cfg, ds, well, field, tp, ft)
    pr = foci.prepare(Q, L, bg_lo, P)
    fl = foci.detect(Q, L, bg_lo, "dog", P, prep=pr)
    ff = foci.focus_features(Q, L, bg_lo, fl)
    out = []
    for cid, lab in cells:
        lab = int(lab)
        cm = L == lab
        yy, xx = np.nonzero(cm)
        cy, cx = int(round(yy.mean())), int(round(xx.mean()))
        m = S._crop(cm.astype(np.float32), cy, cx) > 0.5
        flc = np.nan_to_num(S._crop(np.where(cm, fl, 0).astype(np.float32), cy, cx), nan=0).astype(np.int32)
        out.append(dict(
            id=cid, crop_cy=cy, crop_cx=cx, mask=m,
            q=S._crop(Q, cy, cx), mid=S._crop(M, cy, cx),
            j=S._crop(Q - np.float32(bg_lo[lab]), cy, cx), fl=flc,
            cyto_p75_low=float(pr.cyto_c[lab]), ref_median_low=float(pr.ref_c[lab]),
            mid_sat_any=bool((M[cm] >= sat).any()), low_sat_any=bool((Q[cm] >= sat).any()),
            n_foci_recomputed=int(ff.n_foci.get(lab, 0)),
            aggregation_index_recomputed=float(ff.fraction_of_total_fluorescence_in_foci.get(lab, np.nan)),
            n_focus_px_recomputed=int((fl[cm] > 0).sum())))
    return out


# ----------------------------------------------------------------------------- rendering
def panel_fixed(j, mask, cyto):
    """fl_low on a fixed cell-relative scale: 0 = background (bg_used), FIXED_MAX x cyto_p75 = white; x UPS + outline."""
    scale = FIXED_MAX * cyto if np.isfinite(cyto) and cyto > 0 else np.nanmax(j[mask]) if mask.any() else 1.0
    g = np.clip(np.nan_to_num(j, nan=0.0) / max(scale, 1e-6), 0, 1)
    g = np.repeat(np.repeat(g, S.UPS, 0), S.UPS, 1)
    mu = np.repeat(np.repeat(mask, S.UPS, 0), S.UPS, 1)
    ring = ndi.binary_dilation(mu) & ~mu
    rgb = np.stack([g, g, g], -1)
    rgb[ring] = (1.0, 0.85, 0.1)
    return rgb


def draw_scale_bar(rgb, px_um):
    T = rgb.shape[0]
    L = int(round(SCALE_UM / px_um * S.UPS))
    y1, x0 = T - 8, 7
    rgb[y1 - 6:y1 + 1, x0 - 1:x0 + L + 1] = 0.0
    rgb[y1 - 5:y1, x0:x0 + L] = 1.0
    return rgb


def focus_contours(rgb, flc):
    up = np.repeat(np.repeat(flc, S.UPS, 0), S.UPS, 1)
    for v in np.unique(up[up > 0]):
        r = up == v
        rgb[ndi.binary_dilation(r) & ~r] = (0.0, 0.9, 1.0)
    return rgb


def make_tile(c, px_um, contours=False):
    a = draw_scale_bar(S._tile(c["q"], c["mask"]), px_um)
    b = panel_fixed(c["j"], c["mask"], c["cyto_p75_low"])
    cc = S._tile(c["mid"], c["mask"])
    if contours:
        a = focus_contours(a, c["fl"])
        b = focus_contours(b, c["fl"])
    T = a.shape[0]
    tile = np.ones((T, 3 * T + 2 * GAP, 3), np.float32)
    tile[:, :T] = a
    tile[:, T + GAP:2 * T + GAP] = b
    tile[:, 2 * T + 2 * GAP:] = cc
    return tile


def render_grid(path, items, header_lines, px_um, contours=False, cols=GRID_COLS, rows=None):
    """items: list of (cell dict, caption, small caption).  06b sheet geometry, 3 panels per cell."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = S.CROP * S.UPS
    bw = 3 * T + 2 * GAP
    lab_h, pad = 28, 16
    head = 24 + 26 * len(header_lines)
    rows = rows or int(np.ceil(len(items) / cols))
    bh = T + lab_h
    W, H = pad + cols * (bw + pad), head + rows * (bh + pad) + pad
    img = np.ones((H, W, 3), np.float32)
    texts = []
    for k, (c, cap, small) in enumerate(items):
        row, col = divmod(k, cols)
        x0, y0 = pad + col * (bw + pad), head + row * (bh + pad)
        img[y0 + lab_h:y0 + lab_h + T, x0:x0 + bw] = make_tile(c, px_um, contours)
        texts.append(("cap", x0 + 1, y0 + lab_h - 7, cap))
        if small:
            texts.append(("small", x0 + bw - 2, y0 + lab_h - 7, small))
        for i, letter in enumerate("ABC"):
            texts.append(("letter", x0 + i * (T + GAP) + 4, y0 + lab_h + 15, letter))
        if c["mid_sat_any"]:
            texts.append(("sat", x0 + bw - 5, y0 + lab_h + 15, "sat"))
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, interpolation="nearest")
    for kind, x, y, s in texts:
        if kind == "cap":
            ax.text(x, y, s, color="black", fontsize=14, fontweight="bold")
        elif kind == "small":
            ax.text(x, y, s, color="0.2", fontsize=10, ha="right")
        elif kind == "letter":
            ax.text(x, y, s, color="white", fontsize=10, fontweight="bold",
                    bbox=dict(facecolor="black", edgecolor="none", pad=1.0, alpha=0.6))
        else:
            ax.text(x, y, s, color="red", fontsize=11, fontweight="bold", ha="right",
                    bbox=dict(facecolor="black", edgecolor="none", pad=1.2))
    for i, (line, fs, fw) in enumerate(header_lines):
        ax.text(pad, 30 + 26 * i, line, fontsize=fs, fontweight=fw, color="black")
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    fig.savefig(path, dpi=100)
    plt.close(fig)


README = """Blind annotation of yeast cells  (Poly10 time-lapse, 2026-10 audit)
=====================================================================

What you get
  sheet_01.png ... sheet_{last:02d}.png   {n} cells, {per} per sheet (ids P001-P{n:03d}; sheet 01 = P001-P040, ...).
  annotation_template.csv            one row per cell: fill in label, pattern, confidence, note.
  The cells come from several samples and time points and are in random order.  Nothing on the sheets
  shows the sample, well, time point or any automatic detection result.  Please do NOT open the folder
  "hidden" (it contains the key) and do not try to guess the sample; judge each cell on its own.

What each cell shows (three panels of the SAME cell, same crop, ~10.6 um wide, pixels enlarged x3)
  Yellow line = the outline of the cell to score.  Score ONLY the outlined cell; ignore neighbours,
  even if they overlap the crop.
  A  fluorescence, quantified (short) exposure, contrast stretched for THIS cell (dark end = local
     background, bright end = the cell's brightest ~0.2 % of pixels, which therefore look white).
     White bar = 5 um  (so 1 um = one fifth of the bar).
  B  the same image as A on a FIXED scale relative to this cell: black = background, mid-dark grey
     (about 1/3) = the cell's typical cytoplasm level (75th percentile), white = 3 x that level or more.
     A real punctum usually stays clearly whiter than its surroundings in B; bright cytoplasm squeezed
     between vacuoles usually does not.
  C  second, brighter exposure of the same cell (taken at the same time point), contrast stretched for
     this cell.  Use it to confirm what you see in A/B.  "sat" = some pixels of this cell are clipped
     (saturated) in C, so its brightest region looks flat white there; rely on A/B for that cell.
  Judge A and B first, then check C.

How to score (columns of annotation_template.csv)
  id          printed above each cell (P001 ...).  Do not change.
  label       1 = at least one discrete punctum: a compact bright spot, roughly <= 1 um across
                  (<= 1/5 of the scale bar), clearly brighter than the cytoplasm immediately around it.
                  NOT a punctum: the rim / crescent of cytoplasm around a dark vacuole, or the bright
                  cytoplasm squeezed between vacuoles.
              0 = no punctum.
              2 = cannot decide (e.g. out of focus, outline does not fit the cell, ambiguous spot).
  pattern     the ONE word that best describes the cell's overall fluorescence pattern:
                diffuse              even cytoplasm, no dark vacuole dominating
                diffuse_vacuolated   bright cytoplasm with one or more dark vacuole(s), otherwise even
                patchy               uneven / lumpy / textured cytoplasm or irregular brighter patches,
                                     but no compact spot
                punctate             one or more compact bright spots (normally label = 1)
                ring_or_rim          fluorescence mainly as a ring / rim (e.g. around a vacuole or the
                                     cell periphery)
                nuclear_like         one roundish, larger (~1.5-2 um) moderately brighter body
                other                anything else (say what in note)
  confidence  1 = low, 2 = medium, 3 = high (how sure you are about label).
  note        short free text (optional), e.g. "spot only in C", "2 spots", "patch at vacuole edge".

Practical
  - Score every id; if a cell is unusable, label 2 and say why in note.
  - Do not change the order or the ids.  Save as CSV (UTF-8), keep the 5 columns.
  - Work sheet by sheet; take a break between sheets.  Zooming into the PNG is fine.
  - Fluorescence alone cannot show that a spot is a protein aggregate; you are only scoring what is
    visible (puncta / spots), not aggregation.
"""


def stage_render(cfg, args):
    import multiprocessing as mp
    hd = out_dir(cfg, "hidden")
    key = pd.read_parquet(os.path.join(hd, "cell_key.parquet"))
    px_um = float(cfg["pixel_size_um"])
    jobs = []
    for (ds, well, f, tp), g in key.groupby(["dataset", "well", "field", "timepoint"]):
        jobs.append((cfg, ds, well, int(f), int(tp), list(zip(g.id, g.label.astype(int)))))
    log(f"render: {len(jobs)} frames for {len(key)} cells, {args.workers} workers")
    t0 = time.time()
    res = []
    if args.workers <= 1:
        for j in jobs:
            res += frame_job(j)
    else:
        with mp.get_context("spawn").Pool(min(args.workers, 3), maxtasksperchild=40) as pool:
            for k, r in enumerate(pool.imap_unordered(frame_job, jobs, chunksize=2)):
                res += r
                if (k + 1) % 50 == 0:
                    log(f"  {k + 1}/{len(jobs)} frames ({time.time() - t0:.0f}s)")
    t_frames = time.time() - t0
    log(f"render: frames done in {t_frames:.0f}s")
    cells = {c["id"]: c for c in res}
    assert set(cells) == set(key.id), "missing cells"
    # --- recompute check
    sc = ["crop_cy", "crop_cx", "cyto_p75_low", "ref_median_low", "mid_sat_any", "low_sat_any", "n_foci_recomputed",
          "aggregation_index_recomputed", "n_focus_px_recomputed"]
    rc = pd.DataFrame([{k: c[k] for k in ["id"] + sc} for c in res])
    key = key.drop(columns=[c for c in sc if c in key], errors="ignore").merge(rc, on="id", how="left")
    key["recompute_n_foci_match"] = key.n_foci_recomputed.to_numpy(float) == key.n_foci.to_numpy(float)
    key["recompute_abs_diff_aggregation_index"] = np.abs(key.aggregation_index_recomputed.to_numpy(float)
                                                         - key.aggregation_index.to_numpy(float))
    key = key.sort_values("id").reset_index(drop=True)
    atomic_parquet(key, os.path.join(hd, "cell_key.parquet"))
    key.to_csv(os.path.join(hd, "cell_key.csv"), index=False)
    n_mis = int((~key.recompute_n_foci_match).sum())
    log(f"recompute: n_foci mismatches {n_mis}/{len(key)}; max |d aggregation_index| "
        f"{key.recompute_abs_diff_aggregation_index.max():.3g}")

    # --- blind sheets
    sd = ensure_dir(out_dir(cfg, "annotation_sheets"))
    nsh = int(key.sheet.max())
    for sh, g in key.groupby("sheet"):
        g = g.sort_values("slot")
        items = [(cells[i], i, "") for i in g.id]
        ids = f"{g.id.iloc[0]}-{g.id.iloc[-1]}"
        hdr = [(f"Sheet {int(sh):02d} of {nsh:02d}   (ids {ids})   Score ONLY the cell inside the yellow outline: "
                f"label 1 = discrete punctum, 0 = none, 2 = cannot decide; + pattern, confidence 1-3 (README.txt)",
                15, "bold"),
               ("A = fluorescence (quantified exposure), contrast stretched per cell; white bar = 5 um.     "
                "B = same image, FIXED scale: black = background, dark grey (~1/3) = this cell's typical "
                "cytoplasm, white = 3x cytoplasm or more.", 12, "normal"),
               ("C = second, brighter exposure, contrast stretched per cell; 'sat' = some pixels of this cell "
                "are clipped in C.     Crop 10.6 um, pixels x3.     Judge A and B first, then check C.", 12, "normal")]
        render_grid(os.path.join(sd, f"sheet_{int(sh):02d}.png"), items, hdr, px_um, rows=CELLS_PER_SHEET // GRID_COLS)
        log(f"sheet {int(sh):02d}: {len(g)} cells")
    tmpl = key.sort_values("id")[["id"]].assign(label="", pattern="", confidence="", note="")
    tmpl.to_csv(os.path.join(sd, "annotation_template.csv"), index=False)
    with open(os.path.join(sd, "README.txt"), "w") as fh:
        fh.write(README.format(last=nsh, n=len(key), per=CELLS_PER_SHEET))

    # --- hidden galleries (same tiles + current DoG foci contours)
    gd = ensure_dir(os.path.join(hd, "galleries"))
    so = {s: i for i, (s, _, _) in enumerate(STRATA)}
    for (ds, grp), g in key.groupby(["dataset", "group"]):
        g = g.assign(_s=g.time_stratum.map(so)).sort_values(["_s", "log10_mean_bc"])
        items = []
        for r in g.itertuples():
            nf = int(r.n_foci)
            cap = f"{r.id} {r.sample} n={nf}" + ("" if r.recompute_n_foci_match else f" (rec {int(r.n_foci_recomputed)})")
            small = f"{r.time_h:.1f} h  log10 {r.log10_mean_bc:.2f}"
            items.append((cells[r.id], cap, small))
        well = g.well.iloc[0]
        npos = int((g.n_foci > 0).sum())
        hdr = [(f"HIDDEN (analysis only) -- {ds} {grp}  well {well}, sample {g['sample'].iloc[0]}: {len(g)} cells "
                f"(sorted by time stratum, then log10 mean_bc); stored n_foci > 0 in {npos}", 15, "bold"),
               ("Cyan = current DoG foci (cfg foci.dog, fl_low; recomputed with foci.detect on the 04 frame inputs) drawn "
                "on A and B.  Panels as the blind sheets: A fl_low per-cell stretch (bar 5 um) | B fl_low fixed scale "
                "(white = 3x cyto p75) | C fl_mid per-cell stretch.", 12, "normal"),
               ("Caption: id, sample, stored n_foci (+ recomputed if different); time_h, log10 mean_bc.  Strata "
                + ", ".join(f"{s}: {int((g.time_stratum == s).sum())}" for s, _, _ in STRATA), 12, "normal")]
        render_grid(os.path.join(gd, f"{ds}_{grp}.png"), items, hdr, px_um, contours=True)
        log(f"gallery {ds}_{grp}: {len(g)} cells")
    write_build_log(cfg, key, t_frames)


def write_build_log(cfg, key, t_frames):
    hd = out_dir(cfg, "hidden")
    L = ["# polyY_check_2026-10 build log (HIDDEN: do not show to annotators)", "",
         f"Script: scripts/06e_polyY_check.py, seed {SEED}, built {time.strftime('%Y-%m-%d %H:%M')}.  "
         f"Detector: cfg foci.dog = {dict(S.dog_params(cfg))}.", "",
         "Design: call-eligible cells (analysis-grade & expressing, 05 calls) of all 9 fields, <= 1 frame per track "
         "(per well), time strata " + ", ".join(s for s, _, _ in STRATA) + ".  PolyY = simple random within stratum "
         "(NOT stratified by detection).  FP / PolyH / PolyW = matched to PolyY log10 mean_bc within stratum: targets = "
         "PolyY cells at evenly spaced log10 ranks; per target a random unused control with |d log10| <= "
         f"{CALIPER} and |d t| <= {MATCH_DT_H} h (tier 1), else |d log10| <= {CALIPER} (tier 2), else nearest (tier 3).", "",
         "One well per condition (n = 1 biological replicate); proportions from this audit are cell-level technical "
         "estimates within one well (field-cluster bootstrap at most); cells are not replicates.  Fluorescence alone "
         "does not show aggregation: puncta / foci / aggregation-like.  GFP and RFP absolute intensities are not "
         "comparable (matching is within dataset only).", "",
         "## Counts (dataset x group x time stratum)", "", "```",
         key.groupby(["dataset", "group", "time_stratum"]).size().unstack(fill_value=0)
         [[s for s, _, _ in STRATA]].to_string(), "```", "",
         "## Matching quality (controls vs their PolyY target)", "", "```"]
    c = key[key.match_delta_log10.notna()]
    mq = c.groupby(["dataset", "group"]).agg(
        n=("id", "size"), median_abs_dlog10=("match_abs_delta_log10", "median"),
        max_abs_dlog10=("match_abs_delta_log10", "max"),
        median_abs_dtime_h=("match_dtime_h", lambda x: float(np.median(np.abs(x)))),
        tier1=("match_tier", lambda x: int((x == 1).sum())), tier2=("match_tier", lambda x: int((x == 2).sum())),
        tier3=("match_tier", lambda x: int((x == 3).sum())))
    L += [mq.round(4).to_string(), "```", "", "Median log10 mean_bc per dataset x group x stratum:", "", "```",
          key.groupby(["dataset", "group", "time_stratum"]).log10_mean_bc.median().unstack()[[s for s, _, _ in STRATA]]
          .round(3).to_string(), "```", ""]
    n_mis = int((~key.recompute_n_foci_match).sum())
    L += ["## Detector recompute check", "",
          f"foci.detect(dog) + focus_features on the 04 frame inputs (06b.frame_inputs: raw fl_low, 02 mask, per-cell "
          f"bg_used from 04) for all {key[['dataset', 'well', 'field', 'timepoint']].drop_duplicates().shape[0]} frames "
          f"({t_frames:.0f} s): n_foci mismatches vs stored 05 n_foci = {n_mis} / {len(key)}; max |d aggregation_index| = "
          f"{key.recompute_abs_diff_aggregation_index.max():.3g}.", ""]
    if n_mis:
        L += ["```", key[~key.recompute_n_foci_match][["id", "dataset", "well", "field", "timepoint", "label", "n_foci",
                                                         "n_foci_recomputed"]].to_string(index=False), "```", ""]
    L += ["## Stored detector calls in the sample (hidden; for the analysis stage)", "", "```",
          key.groupby(["dataset", "group", "time_stratum"]).apply(
              lambda g: f"{int((g.n_foci > 0).sum())}/{len(g)}", include_groups=False).unstack()
          [[s for s, _, _ in STRATA]].to_string(), "```", "",
          "## Notes for the analysis stage", "",
          "- key column `label` is the MASK label; the annotators' column `label` in annotation_template.csv is the "
          "visual call (1/0/2).  Rename one before merging on `id`.",
          "- PolyY prevalence per stratum: weight by design_weight (= stratum pool cell-frames / n drawn) to pool strata; "
          "unweighted pooling over-represents the early stratum (fewer cell-frames).",
          "- Controls are expression-matched to the PolyY sample (not random within their own well): their visual rate "
          "is a matched reference, not the well's prevalence.",
          f"- Panel B scale: J = fl_low - bg_used, white = {FIXED_MAX} x cyto_p75_low (key column).  'sat' marks "
          "mid_sat_any (any saturated fl_mid pixel in the cell).", ""]
    with open(os.path.join(hd, "build_log.md"), "w") as fh:
        fh.write("\n".join(L))


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="all", choices=["all", "sample", "render"])
    ap.add_argument("--workers", type=int, default=3, help="frame worker processes (<= 3)")
    args = ap.parse_args()
    args.workers = min(args.workers, 3)
    cfg = common.load_config()
    ensure_dir(out_dir(cfg))
    for st in (["sample", "render"] if args.stage == "all" else [args.stage]):
        t0 = time.time()
        globals()[f"stage_{st}"](cfg, args)
        log(f"stage {st} done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
