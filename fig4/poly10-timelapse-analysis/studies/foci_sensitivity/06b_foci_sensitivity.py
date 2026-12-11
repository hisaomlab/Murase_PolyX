#!/usr/bin/env python
"""06b_foci_sensitivity.py — sensitivity study of the primary focus detector (dog).

Why: visual inspection of the images showed FALSE NEGATIVES (visible puncta / aggregation-like
foci not detected), so a higher detection sensitivity was needed.  The 2026-10-01 tuning
(06_detect_foci.py) used only pilot wells A/E/K (few aggregates) and never varied max_area_px,
min_edge_dist_px, region_peak_fraction or the detection channel.  Fluorescence alone does not
prove aggregation: puncta / foci / aggregation-like.

Run with the analysis env (stages in this order; default = all):
  python 06b_foci_sensitivity.py --stage sample
  ... --stage sheets | extract | diagnose | sweep | verify
  ... --stage sweep --grid my_grid.json     # other post-hoc grid (must lie inside the extract prefilter)

Outputs (05_aggregation/sensitivity_2026-10/; everything that could unblind the annotator --
detection results, sample names, wells -- is ONLY in hidden/):
  annotation_sheets/sheet_XX.png, README.txt, annotation_template.csv   blind sheets (40 cells each)
  hidden/cell_key.parquet        anon id -> dataset/well/field/timepoint/label/sample/stratum/current detection
  hidden/frames.parquet          processed frames (kind main = sample + FP-control frames; spike)
  hidden/extract/*.parquet       per well-field candidate regions, cells, diagnostics, spike-ins, timing
  hidden/rejections.parquet      every current-parameter candidate region of every sampled cell + failed filters
  hidden/rejection_summary.csv   rejection reasons for sampled cells with 0 foci (by dataset x group)
  hidden/sweep_results.parquet   one row per parameter set (sample / FP / spike-in / per-group rates, runtime)
  hidden/sweep_cells.parquet     per set x sampled cell: n_foci (has_focus = n_foci > 0), aggregation_index
  hidden/sweep_fp_bins.parquet   per set x dataset x expression bin: FP-control rate (bins >= 100 cells)
  hidden/sweep_well_rates.parquet per set x well: fraction of call-eligible cells with >= 1 focus (processed frames)
  hidden/sweep_spike_classes.parquet per set x dataset x spike sigma x amplitude: recall
  hidden/verify_posthoc.csv      post-hoc engine vs foci.detect() / 04 stored values

Design
  Cell sample (stage sample, seed SEED): call-eligible (analysis-grade & expressing) cells of the
    wells in ALLOC, fields 1/5/9, 5 frames per well-field at fractions TP_FRACS of its in-window
    frames (FP wells: snapped to the every-4th-frame FP-control grid).  Within each well the pool is
    stratified by current detection (n_foci > 0 vs 0) x expression tertile (log10 mean_bc, within
    well), weights STRATUM_W (2/3 zero-focus, brighter tertiles favoured -> rich in potential misses).
  Background, images, masks are exactly those of 04_extract_features.py (per-cell bg_used /
    mid__bg_used read back from the per-cell tables; fill rule copied), so the current parameter set
    reproduces the stored n_foci / aggregation_index (stage verify).
  Response variants (full frame, foci.prepare/response/candidates of foci.py, method dog):
    channel {fl_low, fl_mid} x sigma2 {3, 4} px x region_peak_fraction {0.5, 0.3}.
    "hybrid_mid" set = fl_mid regions for cells without any saturated fl_mid pixel, fl_low regions
    otherwise; the foci MASK comes from the detection channel, QUANTIFICATION is always fl_low
    (aggregation_index = sum_{focus px} J+_low / sum_{cell} J+_low, J = I - bg_used, as focus_features).
  Candidate regions do not depend on k_sigma / min_contrast / min_peak_over_cyto / area / edge
    filters (foci.py docstring), so each filter set is evaluated post hoc with the same arithmetic as
    foci.select (posthoc_keep).  Regions failing the loosest grid point (LOOSE) are not stored.
  FP-control rate: call-eligible FP-only cells (GFP B18, RFP C18), fields 1/5/9, every 4th in-window
    frame; overall and per 0.25-log10 mean_bc bin (analysis_common.expression_bins, bins >= 100 cells).
  Spike-ins: FP-control frames every 12th in-window frame; one Gaussian per call-eligible cell, class
    = sigma {0.6, 1.0, 1.6, 2.5, 3.5} px x amplitude {0.5, 1, 2} x cell cytoplasm level (p75 of J_low),
    balanced per frame; centre >= 3 px (4 px for sigma >= 2.5) inside the cell at a pixel with
    Js >= the cell median (not in the vacuole).  fl_low += S + shot noise; fl_mid += r*S + independent
    shot noise, r = frame median of sum J_mid / sum J_low over unsaturated eligible cells; both rounded
    and clipped to [0, saturation_value] (so a bright spike can saturate fl_mid -> hybrid uses fl_low).
    Recovered = any candidate region of that cell with its response peak within max(1.5, sigma) px of
    the planted centre (or covering the centre) passes the filters.
"""
import os
import sys
import json
import time
import argparse
import itertools
import hashlib

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))  # repository scripts/
import common  # noqa: E402
import foci  # noqa: E402

SEED = 20261006
FIELDS = [1, 5, 9]
TP_FRACS = (0.1, 0.3, 0.5, 0.7, 0.9)
FP_WELL = {"GFP": "B18", "RFP": "C18"}
FP_TP_STEP, SPIKE_TP_STEP = 4, 12
# per-well target cell counts (240 per dataset) and well groups
ALLOC = {
    "GFP": {"B15": 28, "B9": 28, "B19": 28, "B21": 28, "B12": 28, "B14": 28,
            "B17": 32, "B18": 20, "B13": 20},
    "RFP": {"C21": 28, "C9": 28, "C19": 28, "C15": 28, "C12": 28, "C14": 28,
            "C3": 16, "C16": 16, "C18": 20, "C13": 20},
}
GROUP = {"GFP": {**{w: "agg_prone" for w in ["B15", "B9", "B19", "B21", "B12", "B14"]},
                 "B17": "intermediate", "B18": "fp_control", "B13": "diffuse_H"},
         "RFP": {**{w: "agg_prone" for w in ["C21", "C9", "C19", "C15", "C12", "C14"]},
                 "C3": "intermediate", "C16": "intermediate", "C18": "fp_control", "C13": "diffuse_H"}}
# stratum weights (has current focus, expression tertile 0..2)
STRATUM_W = {(False, 0): 0.25 * 2 / 3, (False, 1): 0.35 * 2 / 3, (False, 2): 0.40 * 2 / 3,
             (True, 0): 0.25 / 3, (True, 1): 0.35 / 3, (True, 2): 0.40 / 3}
CELLS_PER_SHEET, GRID_COLS = 40, 5
CROP, UPS = 56, 3

CHANNELS = ["low", "hybrid_mid"]
SIGMA2 = [3.0, 4.0]
RPF = [0.5, 0.3]
DEFAULT_GRID = {"k_sigma": [2.5, 3.0, 4.0], "min_contrast": [0.25, 0.5, 0.75, 1.0],
                "min_peak_over_cyto": [0.8, 1.0], "max_area_px": [40, 80, 160],
                "min_edge_dist_px": [1, 2], "min_area_px": [3]}
FILTER_KEYS = list(DEFAULT_GRID)
# loosest point of the grid: regions failing it are never stored (any grid must lie inside it)
LOOSE = {"k_sigma": 2.5, "min_contrast": 0.25, "min_peak_over_cyto": 0.8, "max_area_px": 160,
         "min_edge_dist_px": 1, "min_area_px": 3}
SPIKE_SIGMAS = [0.6, 1.0, 1.6, 2.5, 3.5]
SPIKE_AMPS = [0.5, 1.0, 2.0]
EXTRACT_VERSION = "1"


# ----------------------------------------------------------------------------- utilities
def base_dir(cfg):
    return os.path.join(cfg["output_dir"], "05_aggregation", "sensitivity_2026-10")


def hid(cfg, *parts):
    p = os.path.join(base_dir(cfg), "hidden", *parts)
    os.makedirs(os.path.dirname(p) if parts else p, exist_ok=True)
    return p


def atomic_parquet(df, path):
    tmp = path + ".tmp.parquet"
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def dog_params(cfg):
    p = dict(cfg["foci"]["dog"])
    assert cfg["foci"]["primary_method"] == "dog", "this study assumes primary_method dog"
    return p


def variant_code(ch, s2, rpf):
    """ch 0 = fl_low, 1 = fl_mid regions (stored); hybrid is assembled at sweep time."""
    return np.int8(ch * 4 + SIGMA2.index(float(s2)) * 2 + RPF.index(float(rpf)))


def signature(cfg):
    with open(foci.__file__, "rb") as f:
        h = hashlib.sha1(f.read()).hexdigest()[:12]
    blob = json.dumps({"foci": h, "dog": dog_params(cfg), "loose": LOOSE, "s2": SIGMA2, "rpf": RPF,
                       "spike": [SPIKE_SIGMAS, SPIKE_AMPS], "v": EXTRACT_VERSION, "seed": SEED},
                      sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()[:12]


CALL_COLS = ["timepoint", "label", "sample", "sample_role", "in_window", "call_eligible", "mean_bc",
             "log10_mean_bc", "n_foci", "aggregation_index", "track_id"]
FEAT_COLS = ["timepoint", "label", "bg_used", "mid__bg_used"]


def read_calls(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{well}_f{field:02d}.parquet")
    return pd.read_parquet(p, columns=CALL_COLS)


def read_feats(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "04_single_cell_features", ds, f"{well}_f{field:02d}.parquet")
    return pd.read_parquet(p, columns=FEAT_COLS)


def window_tps(cfg, ds, well, field, calls):
    tps = sorted(int(t) for t in calls.loc[calls.in_window.astype(bool), "timepoint"].unique())
    return [t for t in tps if os.path.exists(common.mask_path(cfg, ds, well, field, t))]


# ----------------------------------------------------------------------------- stage sample
def allocate(pool, n_target):
    """Largest-remainder allocation of n_target over the strata in STRATUM_W, capped by
    availability; shortfalls are redistributed to the other strata of the same well."""
    avail = pool.groupby(["det", "tert"]).size().to_dict()
    alloc = {s: 0 for s in STRATUM_W}
    remaining = min(n_target, len(pool))
    active = [s for s in STRATUM_W if avail.get(s, 0) > 0]
    while remaining > 0 and active:
        wsum = sum(STRATUM_W[s] for s in active)
        raw = {s: remaining * STRATUM_W[s] / wsum for s in active}
        add = {s: int(np.floor(raw[s])) for s in active}
        for s in sorted(active, key=lambda s: raw[s] - add[s], reverse=True)[:remaining - sum(add.values())]:
            add[s] += 1
        for s in active:
            take = min(add[s], avail[s] - alloc[s])
            alloc[s] += take
            remaining -= take
        active = [s for s in active if alloc[s] < avail[s]]
    return alloc


def stage_sample(cfg, args):
    rng = np.random.default_rng(SEED)
    picks, frames = [], []
    for ds in ("GFP", "RFP"):
        for well, n_target in ALLOC[ds].items():
            pool = []
            for f in FIELDS:
                c = read_calls(cfg, ds, well, f)
                tps = window_tps(cfg, ds, well, f, c)
                if well == FP_WELL[ds]:
                    fp_tps = [t for t in tps if t % FP_TP_STEP == 0]
                    frames += [dict(dataset=ds, well=well, field=f, timepoint=t, kind="main") for t in fp_tps]
                    frames += [dict(dataset=ds, well=well, field=f, timepoint=t, kind="spike")
                               for t in tps if t % SPIKE_TP_STEP == 0]
                    tps = fp_tps
                sel = sorted({tps[int(round(q * (len(tps) - 1)))] for q in TP_FRACS}) if tps else []
                if well != FP_WELL[ds]:
                    frames += [dict(dataset=ds, well=well, field=f, timepoint=t, kind="main") for t in sel]
                el = c[c.timepoint.isin(sel) & c.call_eligible.astype(bool)].copy()
                el["field"] = f
                pool.append(el)
            pool = pd.concat(pool, ignore_index=True)
            pool["det"] = pool.n_foci.to_numpy(float) > 0
            r = pool.log10_mean_bc.rank(method="first").to_numpy()
            pool["tert"] = np.minimum((3 * (r - 1) / len(pool)).astype(int), 2)
            alloc = allocate(pool, n_target)
            for s, n in alloc.items():
                idx = np.flatnonzero((pool.det.to_numpy() == s[0]) & (pool.tert.to_numpy() == s[1]))
                if n:
                    take = pool.iloc[np.sort(rng.choice(idx, n, replace=False))].copy()
                    take["stratum"] = f"{'pos' if s[0] else 'zero'}_T{s[1] + 1}"
                    # design weight: pool cells (this well, sampled frames) represented by each sampled cell
                    take["stratum_pool_n"] = len(idx)
                    take["design_weight"] = len(idx) / n
                    picks.append(take.assign(dataset=ds, well=well, group=GROUP[ds][well]))
            log(f"sample {ds} {well}: pool {len(pool)} -> {sum(alloc.values())} ({alloc})")
    key = pd.concat(picks, ignore_index=True)
    key = key.rename(columns={"n_foci": "n_foci_current", "aggregation_index": "aggregation_index_current"})
    out = []
    for ds, g in key.groupby("dataset", sort=False):
        g = g.iloc[rng.permutation(len(g))].reset_index(drop=True)
        pre = "G" if ds == "GFP" else "R"
        g["anon_id"] = [f"{pre}{i + 1:03d}" for i in range(len(g))]
        out.append(g)
    key = pd.concat(out, ignore_index=True)
    key["sheet"] = 0
    off = 0
    for ds in ("GFP", "RFP"):
        m = key.dataset.eq(ds).to_numpy()
        pos = np.arange(m.sum())
        key.loc[m, "sheet"] = off + pos // CELLS_PER_SHEET + 1
        key.loc[m, "slot"] = pos % CELLS_PER_SHEET
        off = int(key.loc[m, "sheet"].max())
    key["slot"] = key.slot.astype(int)
    cols = ["anon_id", "sheet", "slot", "dataset", "well", "field", "timepoint", "label", "track_id", "sample",
            "sample_role", "group", "stratum", "det", "tert", "mean_bc", "log10_mean_bc", "n_foci_current",
            "aggregation_index_current", "stratum_pool_n", "design_weight"]
    key = key[cols]
    atomic_parquet(key, hid(cfg, "cell_key.parquet"))
    fr = pd.DataFrame(frames).drop_duplicates().sort_values(["dataset", "well", "field", "kind", "timepoint"])
    atomic_parquet(fr, hid(cfg, "frames.parquet"))
    log(f"sample: {len(key)} cells ({key.dataset.value_counts().to_dict()}), frames {fr.kind.value_counts().to_dict()}")
    log(key.groupby(["dataset", "group", "stratum"]).size().unstack(fill_value=0).to_string())


# ----------------------------------------------------------------------------- stage sheets
def _crop(a, cy, cx, h=CROP // 2):
    out = np.full((2 * h, 2 * h), np.nan, np.float32)
    H, W = a.shape
    y0, x0 = cy - h, cx - h
    ys, xs = max(y0, 0), max(x0, 0)
    ye, xe = min(y0 + 2 * h, H), min(x0 + 2 * h, W)
    out[ys - y0:ye - y0, xs - x0:xe - x0] = a[ys:ye, xs:xe]
    return out


STRETCH_RING_PX = 3


def _tile(c, mask):
    """grey stretch from p1 of THIS cell + a 3-px ring to p99.8 of the cell interior (2-px eroded; not of the whole
    crop: a bright neighbour would otherwise set the range and render a dim target cell black), x3
    nearest, yellow outer outline."""
    sm = ndi.binary_dilation(mask, iterations=STRETCH_RING_PX) & np.isfinite(c)
    lo = np.nanpercentile(c[sm] if sm.sum() >= 20 else c, 1)          # dark end incl. local background
    cm = ndi.binary_erosion(mask, iterations=2) & np.isfinite(c)   # cell interior: edge px carry neighbour glow
    if cm.sum() < 20:
        cm = mask & np.isfinite(c)
    hi = np.nanpercentile(c[cm] if cm.sum() >= 20 else c, 99.8)       # bright end from the cell only
    g = np.clip((np.nan_to_num(c, nan=lo) - lo) / max(hi - lo, 1e-6), 0, 1)
    g = np.repeat(np.repeat(g, UPS, 0), UPS, 1)
    m = np.repeat(np.repeat(mask, UPS, 0), UPS, 1)
    ring = ndi.binary_dilation(m) & ~m
    rgb = np.stack([g, g, g], -1)
    rgb[ring] = (1.0, 0.85, 0.1)
    return rgb


def stage_sheets(cfg, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    key = pd.read_parquet(hid(cfg, "cell_key.parquet"))
    sat = cfg["saturation_value"]
    tiles = {}
    for (ds, well, f, tp), g in key.groupby(["dataset", "well", "field", "timepoint"]):
        L = common.read_mask(cfg, ds, well, f, tp)
        Q = common.read_channel(cfg, ds, well, f, "fl_low", tp).astype(np.float32)
        M = common.read_channel(cfg, ds, well, f, "fl_mid", tp).astype(np.float32)
        for r in g.itertuples():
            yy, xx = np.nonzero(L == r.label)
            cy, cx = int(round(yy.mean())), int(round(xx.mean()))
            m = _crop((L == r.label).astype(np.float32), cy, cx) > 0.5
            tiles[r.anon_id] = (_tile(_crop(Q, cy, cx), m), _tile(_crop(M, cy, cx), m),
                                bool((M[yy, xx] >= sat).any()))
    sdir = os.path.join(base_dir(cfg), "annotation_sheets")
    os.makedirs(sdir, exist_ok=True)
    T = CROP * UPS
    gap, lab_h, pad, head = 6, 24, 14, 64
    bw, bh = 2 * T + gap, T + lab_h
    rows = int(np.ceil(CELLS_PER_SHEET / GRID_COLS))
    W, H = pad + GRID_COLS * (bw + pad), head + rows * (bh + pad) + pad
    for sh, g in key.groupby("sheet"):
        img = np.ones((H, W, 3), np.float32)
        fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
        ax = fig.add_axes([0, 0, 1, 1])
        texts = []
        for r in g.sort_values("slot").itertuples():
            row, col = divmod(int(r.slot), GRID_COLS)
            x0, y0 = pad + col * (bw + pad), head + row * (bh + pad)
            lo_t, mi_t, s = tiles[r.anon_id]
            img[y0 + lab_h:y0 + lab_h + T, x0:x0 + T] = lo_t
            img[y0 + lab_h:y0 + lab_h + T, x0 + T + gap:x0 + bw] = mi_t
            texts.append((x0 + 2, y0 + lab_h - 6, r.anon_id, "black", 13, "bold"))
            texts.append((x0 + T - 4, y0 + lab_h - 6, "low", "0.35", 10, "normal"))
            texts.append((x0 + bw - 4, y0 + lab_h - 6, "mid", "0.35", 10, "normal"))
            if s:
                ax.text(x0 + bw - 6, y0 + lab_h + 18, "SAT", color="red", fontsize=12, fontweight="bold",
                        ha="right", bbox=dict(facecolor="black", edgecolor="none", pad=1.5))
        ax.imshow(img, interpolation="nearest")
        for x, y, t, c, fs, fw in texts:
            ax.text(x, y, t, color=c, fontsize=fs, fontweight=fw,
                    ha="right" if t in ("low", "mid") else "left")
        ds = g.dataset.iloc[0]
        ax.text(pad, 24, f"Sheet {int(sh):02d}  ({ds})   Score each cell inside the yellow outline: "
                         "visible punctum / focus? (0 = none, 1 = yes, ? = unsure; optional count)",
                fontsize=14, fontweight="bold")
        ax.text(pad, 48, f"left = fl_low (quantification), right = fl_mid (2nd, longer exposure); own stretch per image "
                         f"(p1 of cell+ring .. p99.8 of cell interior); crop {CROP * cfg['pixel_size_um']:.1f} um, x{UPS}.  "
                         f"SAT = cell has saturated fl_mid pixels.", fontsize=11)
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        ax.axis("off")
        fig.savefig(os.path.join(sdir, f"sheet_{int(sh):02d}.png"), dpi=100)
        plt.close(fig)
        log(f"sheet {int(sh):02d}: {len(g)} cells")
    tmpl = key.sort_values(["sheet", "slot"])[["anon_id", "sheet"]].assign(
        punctum_visible="", n_puncta="", confidence="", comment="")
    tmpl.to_csv(os.path.join(sdir, "annotation_template.csv"), index=False)
    with open(os.path.join(sdir, "README.txt"), "w") as fh:
        fh.write("Blind annotation sheets for the focus-detection sensitivity study (2026-10).\n"
                 f"{len(key)} cells, {CELLS_PER_SHEET} per sheet; ids are random (G = GFP dataset, R = RFP).\n"
                 "No detection result or sample name is shown.  Fill annotation_template.csv:\n"
                 "  punctum_visible: 1 = at least one punctum/focus brighter than the surrounding cytoplasm,\n"
                 "                   0 = diffuse, ? = unsure;  n_puncta (optional); confidence 1-3 (optional).\n"
                 "Judge fl_low first; fl_mid is the same cell ~0.1-1 s later with a longer exposure.\n"
                 "The key (hidden/) must not be opened before scoring.\n")


# ----------------------------------------------------------------------------- extraction core
def frame_inputs(cfg, ds, well, field, tp, feat_t):
    """Mask, images and per-label background arrays exactly as 04_extract_features.py builds them."""
    L = common.read_mask(cfg, ds, well, field, tp)
    if L.dtype != np.uint16:
        L = L.astype(np.uint16)
    Q = common.read_channel(cfg, ds, well, field, "fl_low", tp).astype(np.float32)
    M = common.read_channel(cfg, ds, well, field, "fl_mid", tp).astype(np.float32)
    nlab = int(L.max()) + 1
    counts = np.bincount(L.ravel(), minlength=nlab)
    labels = np.flatnonzero(counts)
    labels = labels[labels > 0]
    ft = feat_t.set_index("label")

    def bgarr(col, img):
        bg = ft[col].reindex(labels).to_numpy(np.float64)
        fill = np.nanmedian(bg) if np.isfinite(bg).any() else float(np.median(img[L == 0]))
        a = np.zeros(nlab, np.float64)
        a[labels] = np.where(np.isfinite(bg), bg, fill)
        return a
    return L, Q, M, bgarr("bg_used", Q), bgarr("mid__bg_used", M), labels


def cell_values(prep):
    """Per-label values used by foci.select for sigma_mode 'noise' (same arithmetic)."""
    sig = prep.sigma_all["noise"]
    cy = prep.cyto_c
    cyto = np.where(np.isfinite(cy), np.maximum(cy, 0), np.inf)
    return sig, prep.ref_c, cyto


def region_table(comp, props, prep, jp_low, keep_mask=None):
    """Props of the regions selected by keep_mask (bool over 0..n) + the cell's select values."""
    n1 = int(comp.max()) + 1
    sjp = np.bincount(comp.ravel(), weights=jp_low.ravel(), minlength=n1)
    idx = np.flatnonzero(keep_mask) if keep_mask is not None else np.arange(1, n1)
    cell = props["cell"].astype(np.int64)[idx]
    sig, ref, cyto = cell_values(prep)
    return pd.DataFrame({"label": cell.astype(np.int32), "rid": idx.astype(np.int32),
                         "area": props["area"][idx].astype(np.int16),
                         "peak_r": props["peak_r"][idx], "peak_js": props["peak_js"][idx],
                         "elong": props["elong"][idx], "peak_dist": props["peak_dist"][idx].astype(np.float32),
                         "sum_jp_low": sjp[idx], "sig": sig[cell], "ref": ref[cell], "cyto": cyto[cell]})


def run_variants(prep, P, jp_low, ch, timing, tkey):
    """Yield (s2, rpf, R, comp, props) for every response variant of one channel (timed)."""
    for s2 in SIGMA2:
        t0 = time.perf_counter()
        R = foci.response("dog", prep, dict(P, sigma2_px=s2))
        timing[f"t_resp_{tkey}_s{s2:g}"] = time.perf_counter() - t0
        for rpf in RPF:
            t0 = time.perf_counter()
            comp, props = foci.candidates("dog", R, prep, dict(P, region_peak_fraction=rpf))
            timing[f"t_cand_{tkey}_s{s2:g}_r{rpf:g}"] = time.perf_counter() - t0
            yield s2, rpf, R, comp, props


def process_frame(cfg, ds, well, field, tp, feat_t, calls_t, sample_labels, P):
    tm = {"dataset": ds, "well": well, "field": field, "timepoint": tp}
    t0 = time.perf_counter()
    L, Q, M, bg_lo, bg_mi, labels = frame_inputs(cfg, ds, well, field, tp, feat_t)
    tm["t_read_s"] = time.perf_counter() - t0
    sat = cfg["saturation_value"]
    t0 = time.perf_counter()
    pl = foci.prepare(Q, L, bg_lo, P)
    tm["t_prep_low"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    pm = foci.prepare(M, L, bg_mi, P)
    tm["t_prep_mid"] = time.perf_counter() - t0
    jp_low = np.clip(Q.astype(np.float64) - bg_lo[L.astype(np.int64)], 0, None)
    jp_low[L == 0] = 0
    nl = pl.nlab
    midsat = np.bincount(L[M >= sat].astype(np.int64), minlength=nl) > 0
    el = calls_t[calls_t.call_eligible.astype(bool)]
    want = np.zeros(nl, bool)
    want[el.label.to_numpy(np.int64)] = True
    want[list(sample_labels)] = True
    want[0] = False
    wl = np.flatnonzero(want)
    ct = calls_t.set_index("label").reindex(wl)
    lab_in = pl.lab_in
    area = np.bincount(lab_in, minlength=nl)
    sjp_cell = np.bincount(lab_in, weights=jp_low[pl.inside], minlength=nl)
    sj_lo = np.bincount(lab_in, weights=pl.J[pl.inside].astype(np.float64), minlength=nl)
    sj_mi = np.bincount(lab_in, weights=pm.J[pm.inside].astype(np.float64), minlength=nl)
    s_lo, r_lo, c_lo = cell_values(pl)
    s_mi, r_mi, c_mi = cell_values(pm)
    cells = pd.DataFrame({"dataset": ds, "well": well, "field": np.int16(field), "timepoint": np.int16(tp),
                          "label": wl.astype(np.int32), "sample": ct["sample"].to_numpy(),
                          "sample_role": ct["sample_role"].to_numpy(),
                          "call_eligible": ct["call_eligible"].fillna(False).astype(bool).to_numpy(),
                          "mean_bc": ct["mean_bc"].to_numpy(np.float64),
                          "log10_mean_bc": ct["log10_mean_bc"].to_numpy(np.float64),
                          "n_foci_04": ct["n_foci"].to_numpy(np.float64),
                          "agg_04": ct["aggregation_index"].to_numpy(np.float64),
                          "is_sample": np.isin(wl, list(sample_labels)),
                          "area_px": area[wl], "sum_jp_low": sjp_cell[wl], "mid_sat": midsat[wl],
                          "sum_j_low": sj_lo[wl], "sum_j_mid": sj_mi[wl],
                          "sig_low": s_lo[wl], "ref_low": r_lo[wl], "cyto_low": c_lo[wl],
                          "sig_mid": s_mi[wl], "ref_mid": r_mi[wl], "cyto_mid": c_mi[wl]})
    loose = dict(P, **LOOSE)
    regs, diag = [], []
    for ch, prep in ((0, pl), (1, pm)):
        for s2, rpf, _R, comp, props in run_variants(prep, P, jp_low, ch, tm, "low" if ch == 0 else "mid"):
            t0 = time.perf_counter()
            keep = foci.select("dog", props, prep, loose)
            tm[f"t_select_{ch}"] = time.perf_counter() - t0
            cell = props["cell"].astype(np.int64)
            k = keep & want[cell]
            k[0] = False
            if k.any():
                regs.append(region_table(comp, props, prep, jp_low, k).assign(vcode=variant_code(ch, s2, rpf)))
            if ch == 0 and s2 == float(P["sigma2_px"]) and rpf == float(P["region_peak_fraction"]) and sample_labels:
                ks = np.isin(cell, list(sample_labels))
                ks[0] = False
                if ks.any():
                    diag.append(region_table(comp, props, prep, jp_low, ks))
    hdr = {"dataset": ds, "well": well, "field": np.int16(field), "timepoint": np.int16(tp)}
    regs = pd.concat(regs, ignore_index=True).assign(**hdr) if regs else None
    diag = pd.concat(diag, ignore_index=True).assign(**hdr) if diag else None
    # one cold foci.detect() with the current config (true production runtime)
    t0 = time.perf_counter()
    foci.detect(Q, L, bg_lo, "dog", P)
    tm["t_detect_current_cold"] = time.perf_counter() - t0
    tm["n_cells"] = len(labels)
    return cells, regs, diag, tm


def spike_frame(cfg, ds, well, field, tp, feat_t, calls_t, P, rng):
    """Plant one Gaussian per call-eligible FP cell (balanced sigma x amplitude classes) into fl_low and,
    scaled by the frame's mid/low ratio, into fl_mid; return spike meta + candidate regions near centres."""
    sat = float(cfg["saturation_value"])
    L, Q, M, bg_lo, bg_mi, labels = frame_inputs(cfg, ds, well, field, tp, feat_t)
    p0 = foci.prepare(Q, L, bg_lo, P)
    q0 = foci.prepare(M, L, bg_mi, P)
    nl = p0.nlab
    lab_in = p0.lab_in
    midsat0 = np.bincount(L[M >= sat].astype(np.int64), minlength=nl) > 0
    el = calls_t[calls_t.call_eligible.astype(bool)].label.to_numpy(np.int64)
    sj_lo = np.bincount(lab_in, weights=p0.J[p0.inside].astype(np.float64), minlength=nl)
    sj_mi = np.bincount(lab_in, weights=q0.J[q0.inside].astype(np.float64), minlength=nl)
    okr = el[(~midsat0[el]) & (sj_lo[el] > 0) & (sj_mi[el] > 0)]
    ratio = float(np.median(sj_mi[okr] / sj_lo[okr])) if len(okr) >= 5 else np.nan
    if not np.isfinite(ratio) or len(el) == 0:
        return None, None
    classes = [(s, a) for s in SPIKE_SIGMAS for a in SPIKE_AMPS]
    cls = rng.permutation(np.resize(np.arange(len(classes)), len(el)))
    ref0 = np.where(np.isfinite(p0.ref_c), p0.ref_c, np.inf)
    H, W = Q.shape
    S = np.zeros(Q.shape, np.float32)
    meta = []
    elset = np.zeros(nl, bool)
    elset[el] = True
    yy, xx = np.nonzero(p0.inside)
    lab_px = L[yy, xx].astype(np.int64)
    dist_px = p0.dist[yy, xx]
    js_ok = p0.Js[yy, xx] >= ref0[lab_px]
    sel = elset[lab_px]
    yy, xx, lab_px, dist_px, js_ok = yy[sel], xx[sel], lab_px[sel], dist_px[sel], js_ok[sel]
    order = np.argsort(lab_px, kind="stable")
    yy, xx, lab_px, dist_px, js_ok = yy[order], xx[order], lab_px[order], dist_px[order], js_ok[order]
    starts = np.searchsorted(lab_px, el)
    ends = np.searchsorted(lab_px, el, side="right")
    for i, (lab, c) in enumerate(zip(el, cls)):
        s_, a_rel = classes[c]
        emin = 4.0 if s_ >= 2.5 else 3.0
        sl = slice(starts[i], ends[i])
        ok = np.flatnonzero((dist_px[sl] >= emin) & js_ok[sl])
        if len(ok) == 0:
            ok = np.flatnonzero(dist_px[sl] >= 3.0)
        if len(ok) == 0:
            continue
        j = starts[i] + ok[rng.integers(len(ok))]
        y0, x0 = int(yy[j]), int(xx[j])
        A = a_rel * max(float(p0.cyto_c[lab]), 0.0)
        r = int(np.ceil(4 * s_))
        ys, xs = slice(max(y0 - r, 0), min(y0 + r + 1, H)), slice(max(x0 - r, 0), min(x0 + r + 1, W))
        gy, gx = np.ogrid[ys, xs]
        S[ys, xs] += (A * np.exp(-((gy - y0) ** 2 + (gx - x0) ** 2) / (2 * s_ * s_))).astype(np.float32)
        meta.append((lab, y0, x0, s_, a_rel, A))
    if not meta:
        return None, None
    meta = pd.DataFrame(meta, columns=["label", "cy", "cx", "sigma_px", "amp_rel", "amp"])
    nlo = rng.standard_normal(Q.shape).astype(np.float32) * np.sqrt(max(p0.shot_slope, 0) * S)
    Smi = S * np.float32(ratio)
    nmi = rng.standard_normal(Q.shape).astype(np.float32) * np.sqrt(max(q0.shot_slope, 0) * Smi)
    Q2 = np.clip(np.rint(Q + S + nlo), 0, sat).astype(np.float32)
    M2 = np.clip(np.rint(M + Smi + nmi), 0, sat).astype(np.float32)
    del S, Smi, nlo, nmi
    pl = foci.prepare(Q2, L, bg_lo, P)
    pm = foci.prepare(M2, L, bg_mi, P)
    jp_low = np.clip(Q2.astype(np.float64) - bg_lo[L.astype(np.int64)], 0, None)
    jp_low[L == 0] = 0
    midsat = np.bincount(L[M2 >= sat].astype(np.int64), minlength=nl) > 0
    lab = meta.label.to_numpy(np.int64)
    meta["mid_sat_after"] = midsat[lab]
    meta["mid_sat_before"] = midsat0[lab]
    meta["mid_low_ratio"] = ratio
    meta["cyto_low0"] = p0.cyto_c[lab]
    meta["signoise_low0"] = p0.sig_noise_c[lab]
    meta["log10_mean_bc"] = calls_t.set_index("label").log10_mean_bc.reindex(lab).to_numpy(np.float64)
    meta["si"] = np.arange(len(meta), dtype=np.int32)
    rows = []
    cy, cx = meta.cy.to_numpy(), meta.cx.to_numpy()
    rad = np.maximum(1.5, meta.sigma_px.to_numpy())
    tm = {}
    for ch, prep in ((0, pl), (1, pm)):
        for s2, rpf, R, comp, props in run_variants(prep, P, jp_low, ch, tm, "x"):
            pr = props["cell"].astype(np.int64)
            pk_y = np.zeros(len(pr))
            pk_x = np.zeros(len(pr))
            # response-peak pixel of each region (same ordering rule as foci.candidates)
            n1 = int(comp.max()) + 1
            rr_, cc_ = np.nonzero(comp)
            cid = comp[rr_, cc_].astype(np.int64)
            Rv = R[rr_, cc_].astype(np.float64)
            o1 = np.argsort(Rv, kind="quicksort")
            o = o1[np.argsort(cid[o1], kind="stable")]
            last = np.r_[cid[o][1:] != cid[o][:-1], True]
            pk_y[cid[o][last]] = rr_[o][last]
            pk_x[cid[o][last]] = cc_[o][last]
            hit_si, hit_rid = [], []
            for si in range(len(meta)):
                y0, x0, rd, lb = cy[si], cx[si], rad[si], lab[si]
                w = int(np.ceil(rd)) + 1
                sub = comp[max(y0 - w, 0):y0 + w + 1, max(x0 - w, 0):x0 + w + 1]
                ids = np.unique(sub[sub > 0])
                ids = ids[pr[ids] == lb]
                if len(ids):
                    d2 = (pk_y[ids] - y0) ** 2 + (pk_x[ids] - x0) ** 2
                    cov = ids == comp[y0, x0]
                    ids = ids[(d2 <= rd * rd) | cov]
                hit_si += [si] * len(ids)
                hit_rid += list(ids)
            hit_rid = np.asarray(hit_rid, np.int64)
            k = np.zeros(n1, bool)
            if len(hit_rid):
                k[hit_rid] = True
                rt = region_table(comp, props, prep, jp_low, k).set_index("rid")
                rt = rt.loc[hit_rid].reset_index()
                rt["si"] = np.asarray(hit_si, np.int32)
                rt["vcode"] = variant_code(ch, s2, rpf)
                rows.append(rt)
    hdr = {"dataset": ds, "well": well, "field": np.int16(field), "timepoint": np.int16(tp)}
    regs = pd.concat(rows, ignore_index=True).assign(**hdr) if rows else pd.DataFrame()
    return meta.assign(**hdr), regs


def extract_wf(job):
    cfg, ds, well, field, main_tps, spike_tps, sample_by_tp, sig = job
    P = dog_params(cfg)
    stem = f"{ds}_{well}_f{field:02d}"
    ed = hid(cfg, "extract", "x")
    ed = os.path.dirname(ed)
    done = os.path.join(ed, f"{stem}_done.json")
    if os.path.exists(done):
        with open(done) as fh:
            if json.load(fh).get("sig") == sig:
                return f"skip {stem}"
    import cv2
    cv2.setNumThreads(2)
    t_wf = time.time()
    feats = read_feats(cfg, ds, well, field)
    calls = read_calls(cfg, ds, well, field)
    cells, regs, diag, tms = [], [], [], []
    for tp in main_tps:
        c, r, d, tm = process_frame(cfg, ds, well, field, tp, feats[feats.timepoint == tp],
                                    calls[calls.timepoint == tp], set(sample_by_tp.get(tp, [])), P)
        cells.append(c)
        if r is not None:
            regs.append(r)
        if d is not None:
            diag.append(d)
        tms.append(tm)
    if cells:
        cells = pd.concat(cells, ignore_index=True)
        cells["ci"] = np.arange(len(cells), dtype=np.int32)
        key = cells.set_index(["timepoint", "label"]).ci
        regs = pd.concat(regs, ignore_index=True) if regs else pd.DataFrame(columns=["timepoint", "label"])
        regs["ci"] = key.reindex(pd.MultiIndex.from_arrays([regs.timepoint, regs.label])).to_numpy(np.int32)
        atomic_parquet(cells, os.path.join(ed, f"{stem}_cells.parquet"))
        atomic_parquet(regs, os.path.join(ed, f"{stem}_regions.parquet"))
        atomic_parquet(pd.DataFrame(tms), os.path.join(ed, f"{stem}_timing.parquet"))
        if diag:
            atomic_parquet(pd.concat(diag, ignore_index=True), os.path.join(ed, f"{stem}_diag.parquet"))
    if spike_tps:
        rng = np.random.default_rng([SEED, common.parse_well(well)[1], field, 7])
        metas, sregs = [], []
        off = 0
        for tp in spike_tps:
            m, r = spike_frame(cfg, ds, well, field, tp, feats[feats.timepoint == tp],
                               calls[calls.timepoint == tp], P, rng)
            if m is None:
                continue
            m["si"] += off
            if len(r):
                r["si"] += off
                sregs.append(r)
            off += len(m)
            metas.append(m)
        if metas:
            atomic_parquet(pd.concat(metas, ignore_index=True), os.path.join(ed, f"{stem}_spikes.parquet"))
            atomic_parquet(pd.concat(sregs, ignore_index=True) if sregs else pd.DataFrame(),
                           os.path.join(ed, f"{stem}_spikeregs.parquet"))
    with open(done, "w") as fh:
        json.dump({"sig": sig, "main_tps": list(map(int, main_tps)), "spike_tps": list(map(int, spike_tps))}, fh)
    return f"{stem}: {len(main_tps)} main + {len(spike_tps)} spike frames, {time.time() - t_wf:.0f}s"


def stage_extract(cfg, args):
    import multiprocessing as mp
    fr = pd.read_parquet(hid(cfg, "frames.parquet"))
    key = pd.read_parquet(hid(cfg, "cell_key.parquet"))
    sig = signature(cfg)
    jobs = []
    for (ds, well, field), g in fr.groupby(["dataset", "well", "field"]):
        k = key[(key.dataset == ds) & (key.well == well) & (key.field == field)]
        sample_by_tp = {int(t): list(map(int, h.label)) for t, h in k.groupby("timepoint")}
        main = sorted(map(int, g[g.kind == "main"].timepoint))
        spike = sorted(map(int, g[g.kind == "spike"].timepoint))
        jobs.append((cfg, ds, well, int(field), main, spike, sample_by_tp, sig))
    # spike jobs (largest) first
    jobs.sort(key=lambda j: -(len(j[4]) + 3 * len(j[5])))
    t0 = time.time()
    if args.workers <= 1:
        for j in jobs:
            log(extract_wf(j))
    else:
        with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=4) as pool:
            for msg in pool.imap_unordered(extract_wf, jobs):
                log(msg)
    log(f"extract: {len(jobs)} well-fields in {time.time() - t0:.0f}s")


# ----------------------------------------------------------------------------- stage diagnose
FILTER_NAMES = ["k_sigma", "min_contrast", "min_peak_over_cyto", "area_lt_min", "area_gt_max", "elongation",
                "edge_dist"]


def fail_flags(r, P):
    return pd.DataFrame({
        "fail_k_sigma": ~(r.peak_r.to_numpy() > float(P["k_sigma"]) * r.sig.to_numpy()),
        "fail_min_contrast": ~(r.peak_r.to_numpy() > float(P["min_contrast"]) * r.ref.to_numpy()),
        "fail_min_peak_over_cyto": ~(r.peak_js.to_numpy() >= float(P["min_peak_over_cyto"]) * r.cyto.to_numpy()),
        "fail_area_lt_min": r.area.to_numpy() < float(P["min_area_px"]),
        "fail_area_gt_max": r.area.to_numpy() > float(P["max_area_px"]),
        "fail_elongation": ~(r.elong.to_numpy() <= float(P["max_elongation"])),
        "fail_edge_dist": ~(r.peak_dist.to_numpy() >= float(P["min_edge_dist_px"])),
    }, index=r.index)


def stage_diagnose(cfg, args):
    P = dog_params(cfg)
    key = pd.read_parquet(hid(cfg, "cell_key.parquet"))
    ed = os.path.dirname(hid(cfg, "extract", "x"))
    d = pd.concat([pd.read_parquet(os.path.join(ed, f)) for f in sorted(os.listdir(ed)) if f.endswith("_diag.parquet")],
                  ignore_index=True)
    d = d.merge(key[["anon_id", "dataset", "well", "field", "timepoint", "label", "group", "stratum",
                     "n_foci_current"]], on=["dataset", "well", "field", "timepoint", "label"], how="inner")
    ff = fail_flags(d, P)
    d = pd.concat([d, ff], axis=1)
    fc = [f"fail_{n}" for n in FILTER_NAMES]
    d["n_fail"] = d[fc].sum(axis=1).astype(np.int8)
    d["kept"] = d.n_fail.eq(0)
    d["thr_sig"] = np.fmax(float(P["k_sigma"]) * d.sig, float(P["min_contrast"]) * d.ref)
    d["peak_over_thr"] = d.peak_r / d.thr_sig
    d["peak_js_over_cyto"] = d.peak_js / d.cyto
    d["contrast_obs"] = d.peak_r / d.ref           # response peak in units of the cell median
    d["snr_obs"] = d.peak_r / d.sig                # response peak in units of sigma_noise
    d["failed"] = d[fc].apply(lambda r: "+".join(n for n, v in zip(FILTER_NAMES, r) if v), axis=1)
    # consistency: kept regions per cell == n_foci stored by 04
    nk = d.groupby("anon_id").kept.sum()
    chk = key.set_index("anon_id").n_foci_current.reindex(nk.index)
    mism = int((nk.to_numpy() != chk.to_numpy()).sum())
    log(f"diagnose: {len(d)} candidate regions of {d.anon_id.nunique()} cells; kept==04 n_foci mismatches: {mism}")
    atomic_parquet(d, hid(cfg, "rejections.parquet"))

    # cells with 0 foci: (a) best candidate = fewest failed filters (tie: highest peak/threshold),
    # (b) brightest candidate (max peak_r): which filters block them
    z = key[key.n_foci_current.fillna(0) == 0][["anon_id", "dataset", "group"]]
    dz = d[d.anon_id.isin(z.anon_id)]
    best = dz.sort_values(["anon_id", "n_fail", "peak_over_thr"], ascending=[True, True, False]).groupby("anon_id").head(1)
    bright = dz.sort_values(["anon_id", "peak_r"], ascending=[True, False]).groupby("anon_id").head(1)
    # candidates that are significant (pass k_sigma AND contrast): what else blocks them
    sigc = dz[~dz.fail_k_sigma & ~dz.fail_min_contrast]
    rows = []
    for (ds, grp), g in z.groupby(["dataset", "group"]):
        ids = g.anon_id
        b = best[best.anon_id.isin(ids)]
        br = bright[bright.anon_id.isin(ids)]
        n = len(ids)
        row = {"dataset": ds, "group": grp, "n_zero_focus_cells": n,
               "frac_with_any_candidate": b.anon_id.nunique() / n if n else np.nan,
               "frac_with_candidate_area_ge3": dz[dz.anon_id.isin(ids) & (dz.area >= 3)].anon_id.nunique() / n,
               "frac_with_significant_candidate": sigc[sigc.anon_id.isin(ids)].anon_id.nunique() / n,
               "median_best_peak_over_thr": float(b.peak_over_thr.median()) if len(b) else np.nan}
        for f in FILTER_NAMES:
            row[f"best_sole_{f}"] = float(((b.n_fail == 1) & b[f"fail_{f}"]).sum() / n) if n else np.nan
        for f in FILTER_NAMES:
            row[f"best_any_{f}"] = float(b[f"fail_{f}"].sum() / n) if n else np.nan
        for f in FILTER_NAMES:
            row[f"brightest_any_{f}"] = float(br[f"fail_{f}"].sum() / n) if n else np.nan
        row["best_n_fail_1"] = float((b.n_fail == 1).sum() / n) if n else np.nan
        row["best_n_fail_2"] = float((b.n_fail == 2).sum() / n) if n else np.nan
        row["best_n_fail_ge3"] = float((b.n_fail >= 3).sum() / n) if n else np.nan
        s = sigc[sigc.anon_id.isin(ids)]
        sb = s.sort_values(["anon_id", "n_fail"]).groupby("anon_id").head(1)
        for f in ["min_peak_over_cyto", "area_lt_min", "area_gt_max", "elongation", "edge_dist"]:
            row[f"significant_best_fails_{f}"] = float(sb[f"fail_{f}"].sum() / n) if n else np.nan
        rows.append(row)
    summ = pd.DataFrame(rows)
    summ.to_csv(hid(cfg, "rejection_summary.csv"), index=False)
    best.groupby(["dataset"]).failed.value_counts().rename("n").reset_index().to_csv(
        hid(cfg, "rejection_best_combos.csv"), index=False)
    pd.set_option("display.width", 250)
    log("\n" + summ.T.to_string())
    ag = best.merge(z[["anon_id", "group"]], on="anon_id", suffixes=("", "_z"))
    log("best-candidate failed-filter combos, aggregation-prone 0-focus cells:\n" +
        ag[ag.group == "agg_prone"].groupby("dataset").failed.value_counts().head(30).to_string())


# ----------------------------------------------------------------------------- sweep engine
def build_sets(grid):
    rows = []
    for ch, s2, rpf in itertools.product(CHANNELS, SIGMA2, RPF):
        for vals in itertools.product(*[grid[k] for k in FILTER_KEYS]):
            rows.append(dict(channel=ch, sigma2_px=s2, region_peak_fraction=rpf, **dict(zip(FILTER_KEYS, vals))))
    s = pd.DataFrame(rows)
    s.insert(0, "set_id", np.arange(len(s), dtype=np.int32))
    return s


def posthoc_keep(peak_r, sig, ref, peak_js, cyto, area, elong, peak_dist, f, max_elong):
    """Exactly foci.select (dog, sigma_mode 'noise') on stored region props."""
    thr = np.fmax(float(f["k_sigma"]) * sig, float(f["min_contrast"]) * ref)
    return ((peak_r > thr) & (area >= float(f["min_area_px"])) & (area <= float(f["max_area_px"]))
            & (elong <= float(max_elong)) & (peak_dist >= float(f["min_edge_dist_px"]))
            & (peak_js >= float(f["min_peak_over_cyto"]) * cyto))


def load_extract(cfg):
    ed = os.path.dirname(hid(cfg, "extract", "x"))
    files = sorted(os.listdir(ed))
    cells, regs, spk, sregs, tim = [], [], [], [], []
    off, soff = 0, 0
    for f in files:
        if not f.endswith("_cells.parquet"):
            continue
        stem = f[:-len("_cells.parquet")]
        c = pd.read_parquet(os.path.join(ed, f))
        r = pd.read_parquet(os.path.join(ed, f"{stem}_regions.parquet"),
                            columns=["ci", "vcode", "area", "peak_r", "peak_js", "elong", "peak_dist", "sum_jp_low",
                                     "sig", "ref", "cyto"])
        c["ci"] += off
        r["ci"] += off
        off += len(c)
        cells.append(c)
        regs.append(r)
        tim.append(pd.read_parquet(os.path.join(ed, f"{stem}_timing.parquet")))
        sp = os.path.join(ed, f"{stem}_spikes.parquet")
        if os.path.exists(sp):
            m = pd.read_parquet(sp)
            rr = pd.read_parquet(os.path.join(ed, f"{stem}_spikeregs.parquet"))
            m["si"] += soff
            if len(rr):
                rr["si"] += soff
                sregs.append(rr)
            soff += len(m)
            spk.append(m)
    cells = pd.concat(cells, ignore_index=True)
    regs = pd.concat(regs, ignore_index=True)
    spk = pd.concat(spk, ignore_index=True) if spk else pd.DataFrame()
    sregs = pd.concat(sregs, ignore_index=True) if sregs else pd.DataFrame()
    return cells, regs, spk, sregs, pd.concat(tim, ignore_index=True)


def _variant_rows(vcode, midsat_of_row, ch, s2, rpf):
    if ch == "low":
        return vcode == variant_code(0, s2, rpf)
    return ((vcode == variant_code(1, s2, rpf)) & ~midsat_of_row) | ((vcode == variant_code(0, s2, rpf)) & midsat_of_row)


def sweep(cells, regs, spk, sregs, grid, max_elong, edges, min_bin_cells=100, timing=None, key=None):
    """Evaluate every parameter set post hoc.  Returns (results, sample_cells, fp_bins, well_rates, spike_classes)."""
    sets = build_sets(grid)
    N = len(cells)
    ci = regs.ci.to_numpy(np.int64)
    rmid = cells.mid_sat.to_numpy(bool)[ci]
    vcode = regs.vcode.to_numpy()
    arr = {c: regs[c].to_numpy() for c in ["peak_r", "sig", "ref", "peak_js", "cyto", "area", "elong", "peak_dist",
                                           "sum_jp_low"]}
    elig = cells.call_eligible.to_numpy(bool)
    role = cells.sample_role.astype(str).to_numpy()
    ds_ = cells.dataset.astype(str).to_numpy()
    grp = np.array([GROUP[d].get(w, "other") for d, w in zip(ds_, cells.well.astype(str))])
    sumjp = cells.sum_jp_low.to_numpy(float)
    smp = cells.is_sample.to_numpy(bool)
    smp_idx = np.flatnonzero(smp)
    # FP-control set: eligible FP-only cells in FP frames (every 4th in-window frame, all main FP frames)
    fpm = elig & (role == "fp_only_control") & (cells.timepoint.to_numpy() % FP_TP_STEP == 0)
    ebin = np.clip(np.digitize(cells.log10_mean_bc.to_numpy(float), edges) - 1, 0, len(edges) - 2)
    group_codes = {}
    for d in ("GFP", "RFP"):
        for g in ("agg_prone", "intermediate", "diffuse_H", "fp_control"):
            m = elig & (ds_ == d) & (grp == g)
            if m.any():
                group_codes[f"{d}_{g}"] = m
    wells = cells.dataset.astype(str) + "_" + cells.well.astype(str)
    wcat = pd.Categorical(wells)
    wcode = wcat.codes
    w_n = np.bincount(wcode[elig], minlength=len(wcat.categories))
    fp_bins = {}
    for d in ("GFP", "RFP"):
        m = fpm & (ds_ == d)
        cnt = np.bincount(ebin[m], minlength=len(edges) - 1)
        fp_bins[d] = (m, np.flatnonzero(cnt >= min_bin_cells), cnt)
    # spike tables
    has_spk = len(spk) > 0 and len(sregs) > 0
    if has_spk:
        s_si = sregs.si.to_numpy(np.int64)
        s_mid = spk.mid_sat_after.to_numpy(bool)[s_si]
        s_v = sregs.vcode.to_numpy()
        s_arr = {c: sregs[c].to_numpy() for c in arr if c != "sum_jp_low"}
        NS = len(spk)
        sp_ds = spk.dataset.astype(str).to_numpy()
        sp_sig = spk.sigma_px.to_numpy(float)
        sp_amp = spk.amp_rel.to_numpy(float)
        sp_bright = (spk.cyto_low0.to_numpy(float) >= 10 * spk.signoise_low0.to_numpy(float))
        cls_cat = pd.Categorical([f"{d}|{s:g}|{a:g}" for d, s, a in zip(sp_ds, sp_sig, sp_amp)])
        cls_code = cls_cat.codes
        cls_n = np.bincount(cls_code, minlength=len(cls_cat.categories))
    tsum = None
    if timing is not None:
        tsum = timing.median(numeric_only=True)
    res, smp_rows, fpb_rows, wr_rows, sc_rows = [], [], [], [], []
    t_eval = time.perf_counter()
    for (ch, s2, rpf), sg in sets.groupby(["channel", "sigma2_px", "region_peak_fraction"], sort=False):
        vm = _variant_rows(vcode, rmid, ch, s2, rpf)
        a = {k: v[vm] for k, v in arr.items()}
        vci = ci[vm]
        if has_spk:
            svm = _variant_rows(s_v, s_mid, ch, s2, rpf)
            sa = {k: v[svm] for k, v in s_arr.items()}
            ssi = s_si[svm]
        for srow in sg.itertuples(index=False):
            f = {k: getattr(srow, k) for k in FILTER_KEYS}
            t1 = time.perf_counter()
            keep = posthoc_keep(a["peak_r"], a["sig"], a["ref"], a["peak_js"], a["cyto"], a["area"], a["elong"],
                                a["peak_dist"], f, max_elong)
            nf = np.bincount(vci[keep], minlength=N)
            fj = np.bincount(vci[keep], weights=a["sum_jp_low"][keep], minlength=N)
            t_post = time.perf_counter() - t1
            has = nf > 0
            with np.errstate(invalid="ignore", divide="ignore"):
                agg = np.where(has, np.where(sumjp > 0, fj / sumjp, np.nan), 0.0)
            r = {"set_id": srow.set_id, "t_posthoc_s": t_post}
            r["sample_has_focus_rate"] = float(has[smp_idx].mean())
            for d in ("GFP", "RFP"):
                for g in ("agg_prone", "intermediate", "diffuse_H", "fp_control"):
                    m = smp & (ds_ == d) & (grp == g)
                    if m.any():
                        r[f"sample_rate_{d}_{g}"] = float(has[m].mean())
            for nm, m in group_codes.items():
                r[f"elig_rate_{nm}"] = float(has[m].mean())
                r[f"elig_mean_agg_{nm}"] = float(np.nanmean(agg[m]))
            for d in ("GFP", "RFP"):
                m, okb, cnt = fp_bins[d]
                r[f"fp_rate_{d}"] = float(has[m].mean()) if m.any() else np.nan
                r[f"fp_n_{d}"] = int(m.sum())
                pos = np.bincount(ebin[m & has], minlength=len(edges) - 1)
                rates = pos[okb] / cnt[okb]
                r[f"fp_worst_bin_rate_{d}"] = float(rates.max()) if len(okb) else np.nan
                r[f"fp_worst_bin_{d}"] = float(edges[okb[np.argmax(rates)]]) if len(okb) else np.nan
                for b, rt, n in zip(okb, rates, cnt[okb]):
                    fpb_rows.append((srow.set_id, d, float(edges[b]), int(n), float(rt)))
            r["fp_worst_bin_rate"] = max(r["fp_worst_bin_rate_GFP"], r["fp_worst_bin_rate_RFP"])
            wp = np.bincount(wcode[elig & has], minlength=len(wcat.categories))
            for wi, wname in enumerate(wcat.categories):
                if w_n[wi]:
                    wr_rows.append((srow.set_id, wname, int(w_n[wi]), float(wp[wi] / w_n[wi])))
            smp_rows.append((np.full(len(smp_idx), srow.set_id, np.int16), smp_idx, nf[smp_idx], agg[smp_idx]))
            if has_spk:
                sk = posthoc_keep(sa["peak_r"], sa["sig"], sa["ref"], sa["peak_js"], sa["cyto"], sa["area"],
                                  sa["elong"], sa["peak_dist"], f, max_elong)
                hit = np.bincount(ssi[sk], minlength=NS) > 0
                for d in ("GFP", "RFP"):
                    m = sp_ds == d
                    r[f"spike_recall_{d}"] = float(hit[m].mean()) if m.any() else np.nan
                    mb = m & sp_bright
                    r[f"spike_recall_bright_{d}"] = float(hit[mb].mean()) if mb.any() else np.nan
                    for s_ in SPIKE_SIGMAS:
                        ms = m & (sp_sig == s_)
                        r[f"spike_recall_{d}_sigma{s_:g}"] = float(hit[ms].mean()) if ms.any() else np.nan
                    for a_ in SPIKE_AMPS:
                        ma = m & (sp_amp == a_)
                        r[f"spike_recall_{d}_amp{a_:g}"] = float(hit[ma].mean()) if ma.any() else np.nan
                r["spike_recall"] = float(hit.mean())
                r["spike_recall_puncta"] = float(hit[sp_sig <= 1.6].mean())
                r["spike_recall_large"] = float(hit[sp_sig >= 2.5].mean())
                cp = np.bincount(cls_code[hit], minlength=len(cls_n))
                for ci_, nm in enumerate(cls_cat.categories):
                    d, s_, a_ = nm.split("|")
                    sc_rows.append((srow.set_id, d, float(s_), float(a_), int(cls_n[ci_]), float(cp[ci_] / cls_n[ci_])))
            if tsum is not None:
                t = tsum.get("t_prep_low", 0) + tsum.get(f"t_resp_low_s{s2:g}", 0) + \
                    tsum.get(f"t_cand_low_s{s2:g}_r{rpf:g}", 0)
                if ch == "hybrid_mid":
                    t += tsum.get("t_prep_mid", 0) + tsum.get(f"t_resp_mid_s{s2:g}", 0) + \
                        tsum.get(f"t_cand_mid_s{s2:g}_r{rpf:g}", 0)
                r["t_detect_frame_s_median"] = float(t)
            res.append(r)
    t_eval = time.perf_counter() - t_eval
    results = sets.merge(pd.DataFrame(res), on="set_id")
    results["max_elongation"] = max_elong
    results["t_sweep_total_s"] = t_eval
    sc = pd.DataFrame({"set_id": np.concatenate([x[0] for x in smp_rows]),
                       "ci": np.concatenate([x[1] for x in smp_rows]).astype(np.int32),
                       "n_foci": np.concatenate([x[2] for x in smp_rows]).astype(np.int16),
                       "aggregation_index": np.concatenate([x[3] for x in smp_rows]).astype(np.float32)})
    sc["has_focus"] = sc.n_foci > 0
    ids = cells.loc[smp_idx, ["ci", "dataset", "well", "field", "timepoint", "label"]]
    if key is not None:
        ids = ids.merge(key[["anon_id", "dataset", "well", "field", "timepoint", "label"]],
                        on=["dataset", "well", "field", "timepoint", "label"], how="left")
        sc = sc.merge(ids[["ci", "anon_id"]], on="ci", how="left")
        sc = sc[["set_id", "anon_id", "has_focus", "n_foci", "aggregation_index"]]
    fpb = pd.DataFrame(fpb_rows, columns=["set_id", "dataset", "bin_log10_lo", "n_cells", "fp_rate"])
    wr = pd.DataFrame(wr_rows, columns=["set_id", "dataset_well", "n_cells", "has_focus_rate"])
    scl = pd.DataFrame(sc_rows, columns=["set_id", "dataset", "sigma_px", "amp_rel", "n_spikes", "recall"])
    return results, sc, fpb, wr, scl


def load_grid(path):
    if not path:
        return DEFAULT_GRID
    with open(path) as fh:
        g = json.load(fh)
    g = {k: g.get(k, DEFAULT_GRID[k]) for k in FILTER_KEYS}
    bad = [k for k in ("k_sigma", "min_contrast", "min_peak_over_cyto", "min_edge_dist_px", "min_area_px")
           if min(g[k]) < LOOSE[k]] + (["max_area_px"] if max(g["max_area_px"]) > LOOSE["max_area_px"] else [])
    if bad:
        raise SystemExit(f"grid keys {bad} lie outside the extract prefilter LOOSE={LOOSE}; re-extract with wider LOOSE")
    return g


def stage_sweep(cfg, args):
    import analysis_common as ac
    P = dog_params(cfg)
    grid = load_grid(args.grid)
    t0 = time.perf_counter()
    cells, regs, spk, sregs, tim = load_extract(cfg)
    log(f"sweep: loaded {len(cells)} cells, {len(regs)} regions, {len(spk)} spikes, {len(sregs)} spike regions "
        f"in {time.perf_counter() - t0:.1f}s")
    key = pd.read_parquet(hid(cfg, "cell_key.parquet"))
    edges = ac.expression_bins(cfg)
    res, sc, fpb, wr, scl = sweep(cells, regs, spk, sregs, grid, float(P["max_elongation"]), edges,
                                  min_bin_cells=int(cfg["foci"]["study"].get("min_cells_per_bin", 100)),
                                  timing=tim, key=key)
    cur = ((res.channel == "low") & (res.sigma2_px == float(P["sigma2_px"]))
           & (res.region_peak_fraction == float(P["region_peak_fraction"])))
    for k in FILTER_KEYS:
        cur &= res[k] == float(P[k])
    res["is_current"] = cur
    res["t_detect_current_cold_median_s"] = float(tim.t_detect_current_cold.median())
    res["t_read_frame_median_s"] = float(tim.t_read_s.median())
    atomic_parquet(res, hid(cfg, "sweep_results.parquet"))
    atomic_parquet(sc, hid(cfg, "sweep_cells.parquet"))
    atomic_parquet(fpb, hid(cfg, "sweep_fp_bins.parquet"))
    atomic_parquet(wr, hid(cfg, "sweep_well_rates.parquet"))
    atomic_parquet(scl, hid(cfg, "sweep_spike_classes.parquet"))
    log(f"sweep: {len(res)} sets in {res.t_sweep_total_s.iloc[0]:.1f}s; current set id(s) {list(res.set_id[cur])}")
    # consistency of the current set with 04 (all processed eligible cells)
    c = res[cur].iloc[0]
    log("current set: " + ", ".join(f"{k}={c[k]:.4g}" for k in res.columns if k.startswith(("fp_rate", "fp_worst_bin_rate",
                                                                                        "spike_recall_GFP", "spike_recall_RFP",
                                                                                        "sample_has", "elig_rate"))
                                     and isinstance(c[k], (float, np.floating))))


# ----------------------------------------------------------------------------- stage verify
def stage_verify(cfg, args):
    """foci.detect()+focus_features vs the post-hoc engine (stored, prefiltered regions) for three sets
    (current low; loosest low with sigma2 4 / rpf 0.3; current params on fl_mid), plus current vs 04."""
    P = dog_params(cfg)
    ed = os.path.dirname(hid(cfg, "extract", "x"))
    fr = pd.read_parquet(hid(cfg, "frames.parquet"))
    picks = [("GFP", "B15", 1), ("GFP", "B21", 5), ("GFP", "B18", 9), ("RFP", "C21", 5), ("RFP", "C14", 1),
             ("RFP", "C18", 1)]
    sets = [("current_low", 0, P),
            ("loosest_low_s4_r03", 0, dict(P, sigma2_px=4.0, region_peak_fraction=0.3, **LOOSE)),
            ("current_mid", 1, P)]
    rows = []
    for ds, well, field in picks:
        stem = f"{ds}_{well}_f{field:02d}"
        cells = pd.read_parquet(os.path.join(ed, f"{stem}_cells.parquet"))
        regs = pd.read_parquet(os.path.join(ed, f"{stem}_regions.parquet"))
        feats = read_feats(cfg, ds, well, field)
        tps = sorted(fr[(fr.dataset == ds) & (fr.well == well) & (fr.field == field) & (fr.kind == "main")].timepoint)
        for tp in tps[len(tps) // 2:len(tps) // 2 + 1] + tps[-1:]:
            L, Q, M, bg_lo, bg_mi, labels = frame_inputs(cfg, ds, well, field, tp, feats[feats.timepoint == tp])
            c = cells[cells.timepoint == tp].set_index("label")
            for name, ch, p in sets:
                img, bg = (Q, bg_lo) if ch == 0 else (M, bg_mi)
                fl = foci.detect(img, L, bg, "dog", p)
                ffq = foci.focus_features(Q, L, bg_lo, fl).reindex(c.index)  # quantification on fl_low
                rr = regs[(regs.timepoint == tp) & (regs.vcode == variant_code(ch, p["sigma2_px"], p["region_peak_fraction"]))]
                k = posthoc_keep(rr.peak_r.to_numpy(), rr.sig.to_numpy(), rr.ref.to_numpy(), rr.peak_js.to_numpy(),
                                 rr.cyto.to_numpy(), rr.area.to_numpy(), rr.elong.to_numpy(), rr.peak_dist.to_numpy(),
                                 p, p["max_elongation"])
                nf = rr[k].groupby("label").size().reindex(c.index, fill_value=0).to_numpy()
                fj = rr[k].groupby("label").sum_jp_low.sum().reindex(c.index, fill_value=0).to_numpy()
                agg = np.where(nf > 0, fj / c.sum_jp_low.to_numpy(), 0.0)
                d_nf = ffq.n_foci.to_numpy() - nf
                d_ag = np.abs(ffq.fraction_of_total_fluorescence_in_foci.to_numpy() - agg)
                row = dict(dataset=ds, well=well, field=field, timepoint=tp, set=name, n_cells=len(c),
                           n_cells_mismatch_n_foci=int((d_nf != 0).sum()), max_abs_diff_agg=float(np.nanmax(d_ag)),
                           n_cells_with_focus=int((nf > 0).sum()))
                if name == "current_low":
                    row["n_mismatch_vs_04_n_foci"] = int((c.n_foci_04.to_numpy() != nf).sum())
                    row["max_abs_diff_vs_04_agg"] = float(np.nanmax(np.abs(c.agg_04.to_numpy() - agg)))
                rows.append(row)
            log(f"verify {stem} t{tp}: " + "; ".join(f"{r['set']} mism {r['n_cells_mismatch_n_foci']}/{r['n_cells']}"
                                                        for r in rows[-3:]))
    v = pd.DataFrame(rows)
    v.to_csv(hid(cfg, "verify_posthoc.csv"), index=False)
    log("\n" + v.to_string())


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="all",
                    choices=["all", "sample", "sheets", "extract", "diagnose", "sweep", "verify"])
    ap.add_argument("--workers", type=int, default=2, help="extract worker processes (main + workers <= 3)")
    ap.add_argument("--grid", default=None, help="JSON file overriding post-hoc filter grid keys")
    args = ap.parse_args()
    cfg = common.load_config()
    stages = ["sample", "sheets", "extract", "diagnose", "sweep", "verify"] if args.stage == "all" else [args.stage]
    for st in stages:
        t0 = time.time()
        globals()[f"stage_{st}"](cfg, args)
        log(f"stage {st} done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
