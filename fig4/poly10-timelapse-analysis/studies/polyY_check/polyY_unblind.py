#!/usr/bin/env python
"""polyY_unblind.py -- unblinding / analysis stage of the 2026-10 Poly10Y blind visual audit.

Inputs (read only): labels_annotator_{A,B}.csv, hidden/cell_key.parquet (06e), 04 frame inputs via
06b.frame_inputs, cfg foci.dog.  Writes ONLY under 05_aggregation/polyY_check_2026-10/{results,figures}/.
Does not change config, scripts or existing outputs.

Stages
  frames : rebuild the 04 frame inputs for the 216 frames (<= 3 workers), run the current DoG candidates /
           select, store per-cell crops (cache) and per-region tables with fail flags, mask-fit metrics.
  tables : agreement, consensus, prevalence tables with field-cluster bootstrap, detector vs visual.
  figures: illustrative crops (with / without contours).

One well per condition (n = 1 biological replicate); CIs = field-cluster bootstrap within well (technical only).
Fluorescence alone does not show aggregation: puncta / foci / aggregation-like.
"""
import os
import sys
import time
import pickle
import argparse
import importlib.util

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, "..", "..", "scripts"))  # repository scripts/
sys.path.insert(0, SCRIPTS)
import common  # noqa: E402
import foci  # noqa: E402

_spec = importlib.util.spec_from_file_location("s06e", os.path.join(HERE, "06e_polyY_check.py"))
E = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(E)
S = E.S  # 06b module

_CFG = common.load_config()
ROOT = _CFG["output_dir"]                   # analysis output root (config output_dir)
RAW = os.path.realpath(_CFG["input_root"])  # raw data (read-only; never written)
BASE = os.path.join(ROOT, "05_aggregation", "polyY_check_2026-10")

RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
CACHE = os.path.join(RES, "cell_crops.pkl")
REGIONS = os.path.join(RES, "candidate_regions.csv")
NBOOT = 2000
SEED = 20261007
GROUPS = ["PolyY", "FP", "PolyH", "PolyW"]
STRATA = ["0-6h", "6-12h", ">=12h"]
PATTERNS = ["diffuse", "diffuse_vacuolated", "patchy", "ring_or_rim", "nuclear_like", "punctate", "other"]


def safe(p):
    rp = os.path.realpath(p)
    assert rp.startswith(os.path.realpath(BASE) + os.sep), p
    assert not rp.startswith(RAW + os.sep), p
    return p


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ----------------------------------------------------------------------------- frames
def frame_job(job):
    cfg, ds, well, field, tp, cells = job
    import cv2
    cv2.setNumThreads(1)
    P = S.dog_params(cfg)
    ft = pd.read_parquet(E.feats_path(cfg, ds, well, field), columns=E.FEAT_COLS,
                         filters=[("timepoint", "==", int(tp))])
    L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(cfg, ds, well, field, tp, ft)
    pr = foci.prepare(Q, L, bg_lo, P)
    R = foci.response("dog", pr, P)
    comp, props = foci.candidates("dog", R, pr, P)
    keep = foci.select("dog", props, pr, P)
    fl = foci.relabel(comp, keep)
    # per-region table (all candidate regions of the sampled cells)
    n1 = int(comp.max()) + 1
    cell = props["cell"].astype(np.int64)
    thr = foci.seed_threshold("dog", pr, P)
    sig = pr.sigma_all["noise"]
    cyto = np.where(np.isfinite(pr.cyto_c), np.maximum(pr.cyto_c, 0), np.inf)
    amax, lmax, bigc = float(P["max_area_px"]), float(P["large_max_area_px"]), float(P["large_min_contrast"])
    cy_r = np.zeros(n1)
    cx_r = np.zeros(n1)
    if n1 > 1:
        idx = np.arange(1, n1)
        com = ndi.center_of_mass(np.ones_like(comp), comp, idx)
        cy_r[1:] = [c[0] for c in com]
        cx_r[1:] = [c[1] for c in com]
    rows, out = [], []
    for cid, lab in cells:
        lab = int(lab)
        cm = L == lab
        yy, xx = np.nonzero(cm)
        cy, cx = int(round(yy.mean())), int(round(xx.mean()))
        rids = np.flatnonzero(cell == lab)
        rids = rids[rids > 0]
        for r in rids:
            a = props["area"][r]
            size_ok = (a <= amax) or (a <= lmax and props["peak_r"][r] > bigc * pr.ref_c[lab])
            rows.append(dict(
                id=cid, rid=int(r), area=int(a), peak_r=float(props["peak_r"][r]),
                peak_js=float(props["peak_js"][r]), elong=float(props["elong"][r]),
                peak_dist=float(props["peak_dist"][r]), sig=float(sig[lab]), ref=float(pr.ref_c[lab]),
                cyto=float(cyto[lab]), thr=float(thr[lab]),
                contrast=float(props["peak_r"][r] / max(pr.ref_c[lab], 1e-6)),
                snr=float(props["peak_r"][r] / max(sig[lab], 1e-6)),
                peak_over_cyto=float(props["peak_js"][r] / max(cyto[lab], 1e-6)),
                fail_k_sigma=not props["peak_r"][r] > float(P["k_sigma"]) * sig[lab],
                fail_min_contrast=not props["peak_r"][r] > float(P["min_contrast"]) * pr.ref_c[lab],
                fail_min_peak_over_cyto=not props["peak_js"][r] >= float(P["min_peak_over_cyto"]) * cyto[lab],
                fail_area_lt_min=a < float(P["min_area_px"]), fail_size_gt_max=not size_ok,
                fail_elongation=not props["elong"][r] <= float(P["max_elongation"]),
                fail_edge_dist=not props["peak_dist"][r] >= float(P["min_edge_dist_px"]),
                kept=bool(keep[r]), dy=float(cy_r[r] - cy), dx=float(cx_r[r] - cx)))
        # mask-fit metrics: is the outline on a fluorescent cell?
        J = pr.J
        jin = J[cm]
        ring = ndi.binary_dilation(cm, iterations=4) & ~cm
        jr = J[ring]
        p75_in = float(np.percentile(jin, 75))
        nz = float(sig[lab])
        crop_comp = S._crop(np.where(cm, comp, 0).astype(np.float32), cy, cx)
        out.append(dict(
            id=cid, mask=S._crop(cm.astype(np.float32), cy, cx) > 0.5, q=S._crop(Q, cy, cx), mid=S._crop(M, cy, cx),
            j=S._crop(Q - np.float32(bg_lo[lab]), cy, cx),
            fl=np.nan_to_num(S._crop(np.where(cm, fl, 0).astype(np.float32), cy, cx), nan=0).astype(np.int32),
            cand=np.nan_to_num(crop_comp, nan=0).astype(np.int64),
            cyto_p75_low=float(pr.cyto_c[lab]), ref_median_low=float(pr.ref_c[lab]),
            mid_sat_any=bool((M[cm] >= cfg["saturation_value"]).any()),
            fit_ring_p75_over_cell_p75=float(np.percentile(jr, 75) / max(p75_in, 1e-6)) if jr.size else np.nan,
            fit_frac_px_below_3sigma=float((jin < 3 * nz).mean()),
            fit_cell_p75_over_frame_cell_median=np.nan, n_cand=int(len(rids)), n_kept=int(keep[rids].sum())))
        # frame-level: median p75 of all cells in this frame (relative brightness of the target cell)
    if out:
        med_all = np.nanmedian(pr.cyto_c[labels])
        for o in out:
            o["fit_cell_p75_over_frame_cell_median"] = float(o["cyto_p75_low"] / max(med_all, 1e-6))
    return out, rows


def stage_frames(cfg, args):
    import multiprocessing as mp
    key = pd.read_parquet(os.path.join(BASE, "hidden", "cell_key.parquet"))
    jobs = [(cfg, ds, w, int(f), int(tp), list(zip(g.id, g.label.astype(int))))
            for (ds, w, f, tp), g in key.groupby(["dataset", "well", "field", "timepoint"])]
    log(f"frames: {len(jobs)} frames, {len(key)} cells")
    res, rows = [], []
    with mp.get_context("spawn").Pool(3, maxtasksperchild=40) as pool:
        for o, r in pool.imap_unordered(frame_job, jobs, chunksize=2):
            res += o
            rows += r
    cells = {c["id"]: c for c in res}
    assert set(cells) == set(key.id)
    with open(safe(CACHE), "wb") as fh:
        pickle.dump(cells, fh)
    reg = pd.DataFrame(rows).sort_values(["id", "rid"])
    reg.to_csv(safe(REGIONS), index=False)
    chk = reg.groupby("id").kept.sum().reindex(key.id, fill_value=0)
    mis = (chk.to_numpy() != key.set_index("id").n_foci.reindex(key.id).to_numpy()).sum()
    log(f"frames done; kept-region count vs stored n_foci mismatches: {mis}/{len(key)}")


# ----------------------------------------------------------------------------- tables
def load_merged():
    key = pd.read_parquet(os.path.join(BASE, "hidden", "cell_key.parquet")).rename(columns={"label": "mask_label"})
    rd = lambda x: pd.read_csv(os.path.join(BASE, f"labels_annotator_{x}.csv"), keep_default_na=False, na_values=[""])
    A, B = rd("A"), rd("B")
    d = key.merge(A.add_suffix("_A").rename(columns={"id_A": "id"}), on="id") \
           .merge(B.add_suffix("_B").rename(columns={"id_B": "id"}), on="id")
    assert len(d) == 224
    d["cons"] = np.where((d.label_A == 1) & (d.label_B == 1), "pos",
                         np.where((d.label_A == 0) & (d.label_B == 0), "neg", "amb"))
    d["any_pos"] = (d.label_A == 1) | (d.label_B == 1)
    d["unusable_A"] = (d.label_A == 2) & (d.pattern_A == "other")
    d["unusable_B"] = (d.label_B == 2) & (d.pattern_B == "other")
    d["unusable_any"] = d.unusable_A | d.unusable_B
    d["det_pos"] = d.n_foci > 0
    for c in ["tophat__n_foci", "local_ratio__n_foci", "mid__n_foci"]:
        d[c.split("__")[0] + "_pos"] = d[c] > 0
    d["pattern_cons"] = np.where(d.pattern_A == d.pattern_B, d.pattern_A, "disagree")
    if os.path.exists(CACHE):
        with open(CACHE, "rb") as fh:
            cells = pickle.load(fh)
        fit = pd.DataFrame([{k: v for k, v in c.items() if k.startswith("fit_") or k in ("id", "n_cand", "n_kept")}
                            for c in cells.values()])
        d = d.merge(fit, on="id", how="left")
    if os.path.exists(REGIONS):
        reg = pd.read_csv(REGIONS)
        f = reg[[c for c in reg if c.startswith("fail_")]].astype(bool)
        reg["sole_fail"] = np.where(f.sum(1) == 1, f.idxmax(1).str.replace("fail_", ""), "")
        # 'large patch' as in quant: region passing all filters except size
        lp = reg[(reg.sole_fail == "size_gt_max")].groupby("id").size()
        d["large_patch"] = d.id.map(lp).fillna(0) > 0
        nr = reg[reg.sole_fail.isin(["min_peak_over_cyto", "min_contrast", "k_sigma"])].groupby("id").size()
        d["near_miss_intensity"] = d.id.map(nr).fillna(0) > 0
    return d


def kappa(a, b):
    a, b = np.asarray(a), np.asarray(b)
    cats = np.union1d(a, b)
    po = (a == b).mean()
    pe = sum((a == c).mean() * (b == c).mean() for c in cats)
    return (po - pe) / (1 - pe) if pe < 1 else np.nan, po


def boot_rate(g, col, weight=None, rng=None, nboot=NBOOT):
    """field-cluster bootstrap within one well: resample fields with replacement."""
    v = g[col].astype(float).to_numpy()
    w = np.ones(len(g)) if weight is None else g[weight].to_numpy(float)
    est = np.sum(w * v) / np.sum(w) if len(g) else np.nan
    fields = g.field.to_numpy()
    uf = np.unique(fields)
    idx = {f: np.flatnonzero(fields == f) for f in uf}
    bs = []
    for _ in range(nboot):
        pick = np.concatenate([idx[f] for f in rng.choice(uf, len(uf), replace=True)])
        bs.append(np.sum(w[pick] * v[pick]) / np.sum(w[pick]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return est, lo, hi


def boot_diff(gy, gc, col, rng, nboot=NBOOT):
    def one(g):
        f = g.field.to_numpy()
        uf = np.unique(f)
        pick = np.concatenate([np.flatnonzero(f == x) for x in rng.choice(uf, len(uf), replace=True)])
        return g[col].astype(float).to_numpy()[pick].mean()
    est = gy[col].astype(float).mean() - gc[col].astype(float).mean()
    bs = [one(gy) - one(gc) for _ in range(nboot)]
    return est, *np.percentile(bs, [2.5, 97.5])


def fmt(e, lo, hi, pct=True):
    s = 100 if pct else 1
    return f"{e * s:.1f} [{lo * s:.1f}–{hi * s:.1f}]"


def stage_tables(cfg, args):
    os.makedirs(safe(RES), exist_ok=True)
    d = load_merged()
    rng = np.random.default_rng(SEED)
    out = {}
    # --- agreement
    both01 = d[d.label_A.isin([0, 1]) & d.label_B.isin([0, 1])]
    kl, pol = kappa(both01.label_A, both01.label_B)
    k3, po3 = kappa(d.label_A, d.label_B)
    kp, pop = kappa(d.pattern_A, d.pattern_B)
    usable = d[~d.unusable_any]
    kpu, popu = kappa(usable.pattern_A, usable.pattern_B)
    agr = pd.DataFrame([
        dict(measure="label kappa (both 0/1)", n=len(both01), kappa=kl, pct_agree=pol),
        dict(measure="label kappa (0/1/2, all)", n=len(d), kappa=k3, pct_agree=po3),
        dict(measure="pattern kappa (all)", n=len(d), kappa=kp, pct_agree=pop),
        dict(measure="pattern kappa (excl. unusable)", n=len(usable), kappa=kpu, pct_agree=popu)])
    agr.to_csv(safe(os.path.join(RES, "agreement.csv")), index=False)
    pd.crosstab(d.label_A, d.label_B).to_csv(safe(os.path.join(RES, "label_crosstab.csv")))
    pd.crosstab(d.pattern_A, d.pattern_B).to_csv(safe(os.path.join(RES, "pattern_crosstab.csv")))
    log("\n" + agr.to_string())

    # --- prevalence tables per dataset x group (x stratum)
    d["cons_pos"] = d.cons == "pos"
    d["cons_neg"] = d.cons == "neg"
    d["cons_amb"] = d.cons == "amb"
    for p in PATTERNS:
        d[f"patA_{p}"] = d.pattern_A == p
        d[f"patB_{p}"] = d.pattern_B == p
        d[f"patC_{p}"] = d.pattern_cons == p
    d["patchy_either"] = (d.pattern_A == "patchy") | (d.pattern_B == "patchy")
    d["patchy_both"] = (d.pattern_A == "patchy") & (d.pattern_B == "patchy")
    cols = (["cons_pos", "any_pos", "cons_amb", "unusable_any", "det_pos", "tophat_pos", "local_ratio_pos",
             "mid_pos", "patchy_either", "patchy_both", "large_patch", "near_miss_intensity"]
            + [f"patA_{p}" for p in PATTERNS] + [f"patB_{p}" for p in PATTERNS])
    rows = []
    for (ds, grp), g in d.groupby(["dataset", "group"]):
        for st in ["all"] + STRATA:
            gg = g if st == "all" else g[g.time_stratum == st]
            for c in cols:
                e, lo, hi = boot_rate(gg, c, rng=rng)
                rows.append(dict(dataset=ds, group=grp, stratum=st, n=len(gg), metric=c, k=int(gg[c].sum()),
                                 est=e, lo=lo, hi=hi))
            if grp == "PolyY" and st == "all":  # design-weighted Y prevalence (well-level estimate)
                for c in ["cons_pos", "any_pos", "det_pos", "patchy_either", "large_patch"]:
                    e, lo, hi = boot_rate(gg, c, weight="design_weight", rng=rng)
                    rows.append(dict(dataset=ds, group=grp, stratum="all_design_weighted", n=len(gg), metric=c,
                                     k=int(gg[c].sum()), est=e, lo=lo, hi=hi))
    prev = pd.DataFrame(rows)
    prev.to_csv(safe(os.path.join(RES, "prevalence_by_group_stratum.csv")), index=False)

    # --- usable-only rates (exclude cells either annotator found unusable)
    rows = []
    for (ds, grp), g in d[~d.unusable_any].groupby(["dataset", "group"]):
        for c in ["cons_pos", "any_pos", "det_pos", "patchy_either", "patchy_both", "large_patch"]:
            e, lo, hi = boot_rate(g, c, rng=rng)
            rows.append(dict(dataset=ds, group=grp, n=len(g), metric=c, k=int(g[c].sum()), est=e, lo=lo, hi=hi))
    pd.DataFrame(rows).to_csv(safe(os.path.join(RES, "prevalence_usable_only.csv")), index=False)

    # --- Y minus control differences (patchy, any_pos, unusable) on usable cells
    rows = []
    u = d[~d.unusable_any]
    for ds in ["GFP", "RFP"]:
        gy = u[(u.dataset == ds) & (u.group == "PolyY")]
        for ctl in ["FP", "PolyH", "PolyW"]:
            gc = u[(u.dataset == ds) & (u.group == ctl)]
            for c in ["patchy_either", "patchy_both", "any_pos", "large_patch", "patA_diffuse_vacuolated",
                      "patB_diffuse_vacuolated", "patA_ring_or_rim"]:
                e, lo, hi = boot_diff(gy, gc, c, rng)
                rows.append(dict(dataset=ds, contrast=f"PolyY - {ctl}", metric=c, n_y=len(gy), n_ctl=len(gc),
                                 diff=e, lo=lo, hi=hi))
        gy = d[(d.dataset == ds) & (d.group == "PolyY")]
        for ctl in ["FP", "PolyH", "PolyW"]:
            gc = d[(d.dataset == ds) & (d.group == ctl)]
            e, lo, hi = boot_diff(gy, gc, "unusable_any", rng)
            rows.append(dict(dataset=ds, contrast=f"PolyY - {ctl}", metric="unusable_any (all cells)",
                             n_y=len(gy), n_ctl=len(gc), diff=e, lo=lo, hi=hi))
    pd.DataFrame(rows).to_csv(safe(os.path.join(RES, "y_vs_control_differences.csv")), index=False)

    # --- detector vs visual truth
    rows = []
    for (ds, grp), g in list(d.groupby(["dataset", "group"])) + [(("all", "all"), d)]:
        for det in ["det_pos", "tophat_pos", "local_ratio_pos", "mid_pos"]:
            pos, neg = g[g.cons == "pos"], g[g.cons == "neg"]
            rows.append(dict(dataset=ds, group=grp, detector=det.replace("_pos", "").replace("det", "dog"),
                             n_cons_pos=len(pos), recall_k=int(pos[det].sum()),
                             n_cons_neg=len(neg), fp_k=int(neg[det].sum()),
                             n_amb=int((g.cons == "amb").sum()), amb_det_k=int(g[g.cons == "amb"][det].sum()),
                             n_det=int(g[det].sum()),
                             det_in_unusable=int(g[g.unusable_any][det].sum())))
    dv = pd.DataFrame(rows)
    dv.to_csv(safe(os.path.join(RES, "detector_vs_visual.csv")), index=False)
    log("\n" + dv[dv.detector == "dog"].to_string())

    # --- per-cell table of all discordant / interesting cells
    keep = d[(d.det_pos | d.any_pos | ((d.group == "PolyY") & (d.tophat_pos | d.local_ratio_pos | d.mid_pos)))]
    cc = ["id", "dataset", "group", "well", "field", "timepoint", "time_h", "time_stratum", "log10_mean_bc",
          "n_foci", "tophat__n_foci", "local_ratio__n_foci", "mid__n_foci", "mid__sat_frac", "aggregation_index",
          "label_A", "confidence_A", "pattern_A", "note_A", "label_B", "confidence_B", "pattern_B", "note_B", "cons",
          "unusable_any", "large_patch", "fit_ring_p75_over_cell_p75", "fit_frac_px_below_3sigma"]
    keep[[c for c in cc if c in keep]].sort_values(["group", "dataset", "id"]).to_csv(
        safe(os.path.join(RES, "discordant_cells.csv")), index=False)

    # --- mask fit vs annotator 'unusable'
    if "fit_ring_p75_over_cell_p75" in d:
        mf = d.groupby("unusable_any")[["fit_ring_p75_over_cell_p75", "fit_frac_px_below_3sigma",
                                         "fit_cell_p75_over_frame_cell_median", "area_um2"]].median()
        mf.to_csv(safe(os.path.join(RES, "maskfit_vs_unusable.csv")))
        log("\n" + mf.to_string())
    d.drop(columns=[c for c in d if c.startswith("pat") and c[3] in "ABC" and "_" in c]).to_csv(
        safe(os.path.join(RES, "merged_cells.csv")), index=False)
    log("tables written")


# ----------------------------------------------------------------------------- figures
def tile(c, px_um, contours=False, cand=False):
    a = E.draw_scale_bar(S._tile(c["q"], c["mask"]), px_um)
    b = E.panel_fixed(c["j"], c["mask"], c["cyto_p75_low"])
    cc = S._tile(c["mid"], c["mask"])
    if cand:  # rejected candidate regions in magenta (drawn first)
        up = np.repeat(np.repeat(c["cand"], S.UPS, 0), S.UPS, 1)
        upf = np.repeat(np.repeat(c["fl"], S.UPS, 0), S.UPS, 1)
        for v in np.unique(up[up > 0]):
            r = up == v
            if (upf[r] > 0).any():
                continue
            for im in (a, b):
                im[ndi.binary_dilation(r) & ~r] = (1.0, 0.2, 0.9)
    if contours:
        a = E.focus_contours(a, c["fl"])
        b = E.focus_contours(b, c["fl"])
    T = a.shape[0]
    t = np.ones((T, 3 * T + 2 * E.GAP, 3), np.float32)
    t[:, :T], t[:, T + E.GAP:2 * T + E.GAP], t[:, 2 * T + 2 * E.GAP:] = a, b, cc
    return t


def grid(path, items, title, px_um, cols=2):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = int(np.ceil(len(items) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(cols * 5.6, rows * 2.25 + 0.5), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for ax, (im, cap) in zip(axes.ravel(), items):
        ax.imshow(im, interpolation="nearest")
        ax.set_title(cap, fontsize=7, loc="left")
    fig.suptitle(title, fontsize=9, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(safe(path), dpi=130)
    plt.close(fig)


def stage_figures(cfg, args):
    os.makedirs(safe(FIG), exist_ok=True)
    px_um = float(cfg["pixel_size_um"])
    with open(CACHE, "rb") as fh:
        cells = pickle.load(fh)
    d = load_merged().set_index("id")

    def cap(i):
        r = d.loc[i]
        return (f"{i} {r.dataset} {r.group} {r.time_h:.1f} h log10 {r.log10_mean_bc:.2f} | DoG n={int(r.n_foci)} "
                f"th={int(r.tophat__n_foci)} lr={int(r.local_ratio__n_foci)} mid={int(r.mid__n_foci)} | "
                f"A={int(r.label_A)}/{r.pattern_A} B={int(r.label_B)}/{r.pattern_B}")
    sets = {
        "fig1_visual_positives": (["P024", "P135", "P019", "P137", "P193", "P194"],
                                  "Consensus-positive cells (both annotators label 1): 5 PolyW, 1 PolyY (P194, RFP)"),
        "fig2_polyY_discordant": (["P194", "P060", "P174", "P133", "P217", "P027", "P066", "P120"],
                                  "PolyY: visual-only spots (P060, P174) and detector-only foci (P133, P217, P027, "
                                  "P066, P120)"),
        "fig3_patterns_matched": (None, "Non-punctate patterns at matched expression (rows 1-2 GFP, rows 3-5 RFP)"),
    }
    # fig3 (chosen after unblinding): GFP Y diffuse / patchy + matched H / FP; RFP Y patchy and
    # "small dot on broad central glow" cells (large low-contrast DoG regions) + the FP / H / W matches of P125
    pick = ["P071", "P010", "P221", "P156", "P028", "P213", "P125", "P086", "P164", "P222"]
    sets["fig3_patterns_matched"] = (pick, sets["fig3_patterns_matched"][1])
    for name, (ids, title) in sets.items():
        ids = [i for i in ids if i in cells]
        for suffix, kw in [("plain", {}), ("contours", dict(contours=True, cand=True))]:
            items = [(tile(cells[i], px_um, **kw), cap(i)) for i in ids]
            t = title + ("" if suffix == "plain" else
                         "\ncyan = current DoG foci, magenta = candidate regions rejected by select()")
            grid(os.path.join(FIG, f"{name}_{suffix}.png"), items, t, px_um)
        log(f"{name}: {ids}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["all", "frames", "tables", "figures"])
    args = ap.parse_args()
    cfg = common.load_config()
    for st in (["frames", "tables", "figures"] if args.stage == "all" else [args.stage]):
        globals()[f"stage_{st}"](cfg, args)


if __name__ == "__main__":
    main()
