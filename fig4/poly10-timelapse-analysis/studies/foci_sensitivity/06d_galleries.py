#!/usr/bin/env python
"""06d_galleries.py — before/after overlay galleries for the chosen dog parameter set (06c_select.py).

Run (analysis env, ~2-4 min, < 1.5 GB):  python 06d_galleries.py

Each cell = 3 panels of the fl_low crop (56 x 56 px, x3 nearest; stretch as the annotation sheets):
  [fl_low + yellow cell outline] [+ CURRENT foci contours, cyan] [+ CHOSEN foci contours, magenta]
Foci are recomputed here with foci.detect() (current = config foci.dog_previous / 06c CURRENT; chosen =
06c chosen_set.json), exactly as 04_extract_features.py does (same per-cell background), and compared
with the post-hoc engine's prediction (gallery_check.csv; a mismatch would mean foci.py and the sweep differ).

Galleries (selection/galleries/):
  A_missed_positives_*.png   all consensus positives (A = B = 1) without a current focus
  B_fp_control_new_*.png     FP-control cells (call-eligible FP-only, FP frames) with a focus only under the
                             chosen set (random 40: 20 GFP + 20 RFP, seed 20261006)
  C_random_*.png             random call-eligible cells of the processed frames (40, seed 20261006)
  D_changed_annotated_*.png  annotated cells whose call changes: positives lost, consensus negatives gained
"""
import os
import sys
import json
import importlib.util

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(HERE, "..", "..", "scripts"))  # repository scripts/
sys.path.insert(0, SCRIPTS)
import common  # noqa: E402
import foci  # noqa: E402

spec = importlib.util.spec_from_file_location("s06b", os.path.join(HERE, "06b_foci_sensitivity.py"))
S = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S)
spec2 = importlib.util.spec_from_file_location("s06c", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                    "06c_select.py"))
C = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(C)

CFG = C.CFG
OUT = os.path.join(C.OUT, "galleries")
os.makedirs(OUT, exist_ok=True)
SEED = 20261006
PER_PAGE, COLS = 24, 4
FILTERS = ["k_sigma", "min_contrast", "min_peak_over_cyto", "max_area_px", "min_edge_dist_px", "min_area_px",
           "large_max_area_px", "large_min_contrast"]


def _num(v, default):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return default
    return v if np.isfinite(v) else default


def params_of(row, base):
    """foci.detect params dict (dog) for a 06c parameter row."""
    p = dict(base)
    p["sigma2_px"] = float(row["sigma2_px"])
    p["region_peak_fraction"] = float(row["region_peak_fraction"])
    for k in FILTERS[:6]:
        p[k] = float(row[k])
    lm = _num(row["large_max_area_px"], 0)
    p["large_max_area_px"] = int(lm) if lm > float(p["max_area_px"]) else 0
    p["large_min_contrast"] = _num(row["large_min_contrast"], None) if p["large_max_area_px"] else None
    return p


def engine_calls(cells, regs, row):
    """Post-hoc engine n_foci per extract cell for parameter row (06c posthoc_keep_ext)."""
    ci = regs.ci.to_numpy(np.int64)
    rmid = cells.mid_sat.to_numpy(bool)[ci]
    vm = S._variant_rows(regs.vcode.to_numpy(), rmid, row["channel"], float(row["sigma2_px"]),
                         float(row["region_peak_fraction"]))
    r = regs[vm]
    f = {k: row[k] for k in FILTERS}
    f["large_max_area_px"] = _num(f["large_max_area_px"], 0)
    keep = C.posthoc_keep_ext(r.peak_r.to_numpy(), r.sig.to_numpy(), r.ref.to_numpy(), r.peak_js.to_numpy(),
                              r.cyto.to_numpy(), r.area.to_numpy(), r.elong.to_numpy(), r.peak_dist.to_numpy(), f,
                              float(CFG["foci"]["dog"]["max_elongation"]))
    return np.bincount(ci[vm][keep], minlength=len(cells))


def contour(mask_up):
    from scipy import ndimage as ndi
    return ndi.binary_dilation(mask_up) & ~mask_up


def render_tile(Q, L, lab, fl_cur, fl_new, cy, cx):
    c = S._crop(Q, cy, cx)
    m = S._crop((L == lab).astype(np.float32), cy, cx) > 0.5
    base = S._tile(c, m)
    out = []
    for fl, col in ((None, None), (fl_cur, (0.0, 0.9, 1.0)), (fl_new, (1.0, 0.2, 0.9))):
        rgb = base.copy()
        if fl is not None:
            fc = S._crop(np.where(L == lab, fl, 0).astype(np.float32), cy, cx)
            fc = np.nan_to_num(fc, nan=0).astype(np.int32)
            up = np.repeat(np.repeat(fc, S.UPS, 0), S.UPS, 1)
            for v in np.unique(up[up > 0]):
                rgb[contour(up == v)] = col
        out.append(rgb)
    sep = np.ones((base.shape[0], 4, 3))
    return np.concatenate([out[0], sep, out[1], sep, out[2]], 1)


def gallery(df, name, title, p_cur, p_new):
    """df rows: dataset, well, field, timepoint, label, caption. Renders pages; returns per-cell check rows."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if not len(df):
        return []
    df = df.sort_values(["dataset", "well", "field", "timepoint", "label"]).reset_index(drop=True)
    tiles, checks = [], []
    for (ds, well, field, tp), g in df.groupby(["dataset", "well", "field", "timepoint"], sort=False):
        feats = S.read_feats(CFG, ds, well, int(field))
        L, Q, M, bg_lo, bg_mi, labels = S.frame_inputs(CFG, ds, well, int(field), int(tp),
                                                       feats[feats.timepoint == tp])
        pr = foci.prepare(Q, L, bg_lo, p_cur)
        fl_cur = foci.detect(Q, L, bg_lo, "dog", p_cur, prep=pr)
        fl_new = foci.detect(Q, L, bg_lo, "dog", p_new, prep=pr)
        from scipy import ndimage as ndi
        cms = ndi.center_of_mass(np.ones_like(L), L, g.label.to_numpy())
        for (_, r), (cy, cx) in zip(g.iterrows(), cms):
            lab = int(r.label)
            n_cur = len(np.unique(fl_cur[(L == lab) & (fl_cur > 0)]))
            n_new = len(np.unique(fl_new[(L == lab) & (fl_new > 0)]))
            checks.append(dict(gallery=name, dataset=ds, well=well, field=int(field), timepoint=int(tp), label=lab,
                               n_cur_detect=n_cur, n_new_detect=n_new,
                               n_cur_engine=r.get("n_cur_engine", np.nan), n_new_engine=r.get("n_new_engine", np.nan)))
            tiles.append((render_tile(Q, L, lab, fl_cur, fl_new, int(round(cy)), int(round(cx))),
                          f"{r.caption}  foci {n_cur}->{n_new}"))
        del L, Q, M
    pages = [tiles[i:i + PER_PAGE] for i in range(0, len(tiles), PER_PAGE)]
    for pi, pg in enumerate(pages, 1):
        rows = int(np.ceil(len(pg) / COLS))
        fig, axs = plt.subplots(rows, COLS, figsize=(COLS * 4.6, rows * 1.85 + 0.6), dpi=110, squeeze=False)
        for ax in axs.ravel():
            ax.axis("off")
        for ax, (im, cap) in zip(axs.ravel(), pg):
            ax.imshow(im, interpolation="nearest")
            ax.set_title(cap, fontsize=7)
        fig.suptitle(f"{title} (page {pi}/{len(pages)}) -- panels: fl_low | current foci (cyan) | "
                     f"chosen foci (magenta); yellow = cell outline", fontsize=9)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        fig.savefig(os.path.join(OUT, f"{name}_{pi:02d}.png"))
        plt.close(fig)
    return checks


def main():
    js = json.load(open(os.path.join(C.OUT, "chosen_set.json")))
    cur_row, new_row = js["current"], js["chosen"]
    base = S.dog_params(CFG) if "dog_previous" not in CFG["foci"] else dict(CFG["foci"]["dog_previous"])
    p_cur = params_of(cur_row, base)
    p_new = params_of(new_row, base)
    print("current params:", {k: p_cur[k] for k in FILTERS + ["sigma2_px", "region_peak_fraction"]})
    print("chosen params: ", {k: p_new[k] for k in FILTERS + ["sigma2_px", "region_peak_fraction"]})
    lab = pd.read_csv(os.path.join(C.OUT, "labels_merged.csv"))
    cells, regs, spk, sregs, tim = S.load_extract(CFG)
    del spk, sregs
    cells["n_cur_engine"] = engine_calls(cells, regs, cur_row)
    cells["n_new_engine"] = engine_calls(cells, regs, new_row)
    del regs
    key = ["dataset", "well", "field", "timepoint", "label"]
    cells = cells.drop(columns=[c for c in cells.columns if c in ("anon_id",)])
    lab2 = lab.merge(cells[key + ["n_cur_engine", "n_new_engine"]], on=key, how="left")
    rng = np.random.default_rng(SEED)
    checks = []
    # A: consensus positives missed by the current detector
    a = lab2[(lab2.truth == 1) & ~lab2.det.astype(bool)].copy()
    a["caption"] = a.id + " " + a.well + " t" + a.timepoint.astype(str) + " | " + a.note_A.str.slice(0, 30)
    checks += gallery(a, "A_missed_positives", f"Consensus positives missed by the current detector (n={len(a)})",
                      p_cur, p_new)
    # B: FP-control cells newly detected
    role = cells.sample_role.astype(str).to_numpy()
    fpm = cells.call_eligible.to_numpy(bool) & (role == "fp_only_control") & (cells.timepoint.to_numpy() % S.FP_TP_STEP == 0)
    newfp = cells[fpm & (cells.n_new_engine > 0) & (cells.n_cur_engine == 0)]
    lostfp = cells[fpm & (cells.n_new_engine == 0) & (cells.n_cur_engine > 0)]
    print(f"FP-control cells: {int(fpm.sum())}; focus current {int((cells.n_cur_engine[fpm] > 0).sum())}, "
          f"chosen {int((cells.n_new_engine[fpm] > 0).sum())}; new {len(newfp)}, lost {len(lostfp)}")
    pick = []
    for d in ("GFP", "RFP"):
        s_ = newfp[newfp.dataset == d]
        pick.append(s_.iloc[rng.choice(len(s_), min(20, len(s_)), replace=False)] if len(s_) else s_)
    b = pd.concat(pick)
    b["caption"] = b.dataset + " " + b.well + " t" + b.timepoint.astype(str) + " #" + b.label.astype(str) + \
        " log10 " + b.log10_mean_bc.round(2).astype(str)
    checks += gallery(b, "B_fp_control_new", f"FP-control cells detected only by the chosen set "
                                             f"(random {len(b)} of {len(newfp)})", p_cur, p_new)
    # C: random eligible cells of the processed main frames
    el = cells[cells.call_eligible.to_numpy(bool)]
    c = el.iloc[rng.choice(len(el), 40, replace=False)].copy()
    c["caption"] = c.dataset + " " + c.well + " " + c["sample"].astype(str) + " t" + c.timepoint.astype(str) + \
        " #" + c.label.astype(str)
    checks += gallery(c, "C_random", "Random call-eligible cells (processed frames)", p_cur, p_new)
    # D: annotated cells whose call changes
    lab2["has_cur"], lab2["has_new"] = lab2.n_cur_engine > 0, lab2.n_new_engine > 0
    d1 = lab2[(lab2.truth == 1) & lab2.has_cur & ~lab2.has_new].assign(kind="POS lost")
    d2 = lab2[(lab2.truth == 0) & ~lab2.has_cur & lab2.has_new].assign(kind="NEG gained")
    d3 = lab2[(lab2.truth == 0) & lab2.has_cur & ~lab2.has_new].assign(kind="NEG removed")
    d = pd.concat([d1, d2, d3])
    d["caption"] = d.kind + " " + d.id + " " + d.well + " | " + d.note_A.str.slice(0, 26)
    checks += gallery(d, "D_changed_annotated", f"Annotated cells whose call changes (pos lost {len(d1)}, "
                                                f"neg gained {len(d2)}, neg removed {len(d3)})", p_cur, p_new)
    ck = pd.DataFrame(checks)
    ck["mismatch_cur"] = ck.n_cur_detect != ck.n_cur_engine
    ck["mismatch_new"] = ck.n_new_detect != ck.n_new_engine
    ck.to_csv(os.path.join(OUT, "gallery_check.csv"), index=False)
    print(f"gallery cells {len(ck)}; foci.detect vs engine mismatches: current {int(ck.mismatch_cur.sum())}, "
          f"chosen {int(ck.mismatch_new.sum())}")
    print(f"annotated: positives lost {len(d1)}, negatives gained {len(d2)}, negatives removed {len(d3)}; "
          f"current-missed positives now detected {int((a.n_new_engine > 0).sum())}/{len(a)}")


if __name__ == "__main__":
    main()
