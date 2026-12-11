#!/usr/bin/env python
"""03_track_cells.py -- single-cell tracking of cellpose masks (PIPELINE_SPEC.md section 3.2).

Per (dataset, well, field), over all timepoints of that field:
  0. Frame list. Frames that are unusable (blank Harmony placeholders), have no
     mask, cannot be read, or are flagged as segmentation failures (sudden
     cell-count collapse relative to neighbouring frames) are treated as gaps.
  1. Drift. Integer translation between consecutive available frames by phase
     cross-correlation of the binary masks (BF fallback for (near-)empty
     frames). A shift is accepted only if it does not reduce the mask Dice
     overlap and is below tracking.drift_max_px.
  2. Linking t-1 -> t. Drift-corrected label-pair overlap (bincount of paired
     label codes) -> IoU. Hungarian assignment (linear_sum_assignment) on
     1-IoU, gated by IoU >= tracking.min_iou_link and drift-corrected centroid
     displacement <= tracking.max_centroid_disp_px.
  3. Gap closing. Tracks whose last cell was not linked stay "open" for up to
     tracking.gap_closing_frames missing/unsegmented timepoints. Their last
     masks (drift-corrected) enter the SAME Hungarian problem as the t-1 cells
     (cost + tracking.gap_cost_per_frame per skipped frame), so a cell that
     cellpose merged into a neighbour for 1-2 frames can reclaim its identity
     when the objects separate again (link_type 'gap'). Links across missing
     frames use their own IoU gate tracking.min_iou_gap_link (they are the
     least reliable links in the fluorescence-continuity check, see --fl-check).
  4. Remaining unmatched cells:
       split : >= split_min_overlap_fraction of the new object lies inside a
               t-1 object whose track continued (cellpose separated mother+bud
               that it previously segmented as one object) -> new track,
               candidate parent = that track;
       bud   : new object touching (<= bud_contact_px) a linked cell that is
               larger (area ratio < bud_max_area_ratio) -> new track, candidate
               parent = neighbour with the longest contact;
       start : everything else (first frame, entered the field, re-appeared
               after a long gap, or missed).
     parent_track_id is only a CANDIDATE; parent_confidence in [0, 1] and its
     components are stored in the events table.
  5. No forced links: any cell that fails the gates starts a new track.
  6. Segmentation reliable window (flag only, tracks are not cut): in_reliable_window = timepoint <
     first_unreliable_tp of 10_segmentation_qc.py (fallback: qc.confluency_flag latched 2-of-3). Tracks /
     events / frameqc carry the flag, track_summary has in_window_n_obs / in_window_span_frames /
     continues_after_window, and the QC row has *_in_window metrics (tracks truncated at the window end).
     Downstream analyses should keep rows with in_reliable_window == True. A re-run without --overwrite
     re-annotates (no re-tracking) when the segmentation-QC window or the QC keys changed.
  Fragmentation note (pilot review): short median track lengths come from segmentation flicker (normal-size
  cells missing from a mask for >= 1 frame, merges / re-separations in clusters) and one-frame objects;
  most cell-frames in the window belong to tracks >= 10 frames (frac_cell_frames_in_tracks_ge10_in_window).

Outputs (03_tracking/):
  {DS}/{well}_f{FF}_tracks.parquet         one row per cell per frame (spec columns + extras)
  {DS}/{well}_f{FF}_events.parquet         start / split / bud / gap / end events
  {DS}/{well}_f{FF}_track_summary.parquet  one row per track incl. child (division-like) event counts
  {DS}/{well}_f{FF}_frameqc.csv            per-frame QC (drift, linked fraction, confluency, events)
  {DS}/{well}_f{FF}_meta.json              provenance (inputs signature, config hash) + QC row
  tracking_qc_{DS}.csv                     per well-field QC (rebuilt from all meta files)
  tracking_frame_qc_{DS}.csv               all per-frame QC rows of the dataset
  tracking_vs_confluency.csv               linked fraction / event rates by confluency bin
  tracking_fl_identity.csv                 (--fl-check) fluorescence-continuity check: intensity-jump rate of
                                           links vs nearest-neighbour decoys -> upper bound on wrong links
QC figures in 10_qc/tracking/.

Usage:
  python 03_track_cells.py --pilot                       # pilot wells, fields 1 and 5
  python 03_track_cells.py --datasets GFP --wells B1 --fields 1 [--overwrite]
  python 03_track_cells.py --qc-only                      # rebuild QC tables/figures only
  python 03_track_cells.py --qc-only --fl-check           # + fluorescence-continuity validation of links
Development/tuning options: --set tracking.key=value, --out-root DIR, --drop-tps 40,41
"""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from collections import deque

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402

SCRIPT = "03_track_cells"
VERSION = "1.2"   # 1.1: per-frame low_continuity flag + frame_linked_fraction column; version in skip check
#                   1.2: segmentation reliable-window flag (in_reliable_window) on tracks/events/summary/frameqc,
#                        in-window QC metrics, QC refresh without re-tracking, fix crash on 0 usable frames
BIG = 1e6
PILOT_WELLS = {"GFP": ["B1", "B7", "B17", "B18", "B20", "B22"],
               "RFP": ["C1", "C7", "C17", "C18", "C20", "C22"]}
PILOT_FIELDS = [1, 5]
LINK_CODES = {0: "start", 1: "continue", 2: "split", 3: "bud", 4: "gap"}
# config keys that do not change tracking results (excluded from the config hash)
NON_ALGO_KEYS = {"n_workers", "qc_overlays", "overlay_crop_px", "overlay_n_frames",
                 "qc_confluency_bins", "qc_long_track_frames", "qc_area_jump_ratio",
                 "gallery_n_per_class", "gallery_crop_px", "gallery_seed", "flcheck",
                 # reliable-window keys only annotate (flag columns + QC); they are in the QC signature instead
                 "reliable_window_source", "reliable_window_fallback_k", "reliable_window_fallback_w"}
# config keys that change only the annotation / QC row (a change re-annotates saved tables, no re-tracking)
QC_KEYS = ("qc_long_track_frames", "qc_area_jump_ratio", "reliable_window_source",
           "reliable_window_fallback_k", "reliable_window_fallback_w")
# per-frame QC columns (non-ok frames and well-fields with 0 usable frames get NaN)
FQC_COLS = ["timepoint", "time_min", "status", "n_cells", "confluency", "confluent", "drift_y", "drift_x",
            "cum_drift_y", "cum_drift_x", "drift_source", "dice_zero", "dice_shift", "linked_fraction",
            "low_continuity", "n_continue", "n_gap", "n_split", "n_bud", "n_start", "n_unlinked_prev", "runtime_s"]


# ----------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------
def fkey(well, field):
    return f"{well}_f{int(field):02d}"


def track_id_str(ds, well, field, n):
    return f"{ds}_{well}_f{int(field):02d}_T{int(n):05d}"


def atomic_parquet(df, path):
    tmp = path + ".tmp"
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def atomic_csv(df, path):
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def atomic_json(obj, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=float)
    os.replace(tmp, path)


def shift_int(a, dy, dx):
    """Integer translation with zero fill: out[y, x] = a[y - dy, x - dx]."""
    dy, dx = int(dy), int(dx)
    if dy == 0 and dx == 0:
        return a
    H, W = a.shape[:2]
    out = np.zeros_like(a)
    if abs(dy) >= H or abs(dx) >= W:
        return out
    out[max(dy, 0):H + min(dy, 0), max(dx, 0):W + min(dx, 0)] = \
        a[max(-dy, 0):H + min(-dy, 0), max(-dx, 0):W + min(-dx, 0)]
    return out


_COORDS = {}


def _coords(H, W):
    k = (H, W)
    if k not in _COORDS:
        _COORDS[k] = (np.repeat(np.arange(H, dtype=np.float64), W),
                      np.tile(np.arange(W, dtype=np.float64), H))
    return _COORDS[k]


def dice(a, b):
    s = a.sum() + b.sum()
    return float(2.0 * np.logical_and(a, b).sum() / s) if s else np.nan


def tracking_cfg_hash(tc):
    d = {k: v for k, v in tc.items() if k not in NON_ALGO_KEYS}
    return hashlib.md5(json.dumps(d, sort_keys=True, default=str).encode()).hexdigest()[:10]


# ----------------------------------------------------------------------------
# per-frame object properties
# ----------------------------------------------------------------------------
class Frame:
    """Label image + per-label properties (arrays indexed by label)."""

    def __init__(self, tp, lab, edge_margin, time_min=np.nan):
        self.tp = int(tp)
        self.time_min = float(time_min)
        self.lab = lab
        H, W = lab.shape
        n = int(lab.max())
        self.n = n
        flat = lab.ravel()
        self.area = np.bincount(flat, minlength=n + 1).astype(np.int64)
        self.confluency = 1.0 - self.area[0] / flat.size
        self.area[0] = 0
        yy, xx = _coords(H, W)
        with np.errstate(invalid="ignore", divide="ignore"):
            self.cy = np.bincount(flat, weights=yy, minlength=n + 1) / self.area
            self.cx = np.bincount(flat, weights=xx, minlength=n + 1) / self.area
        self.present = np.nonzero(self.area > 0)[0]
        m = max(int(edge_margin), 1)
        border = np.concatenate([lab[:m].ravel(), lab[-m:].ravel(), lab[:, :m].ravel(), lab[:, -m:].ravel()])
        self.edge = np.zeros(n + 1, bool)
        self.edge[border] = True
        self.edge[0] = False
        self.track = np.full(n + 1, -1, np.int64)   # track index of each label
        self.cum = np.zeros(2)                        # cumulative drift (content position) vs first frame
        self._objs = None

    @property
    def n_cells(self):
        return int(len(self.present))

    def objs(self):
        if self._objs is None:
            self._objs = ndi.find_objects(self.lab)
        return self._objs

    def binary(self):
        return self.lab > 0


def overlap_pairs(A, B, nA, nB):
    """Label-pair overlap counts of two aligned label images.
    Returns (la, lb, n_pixels) for every pair with a non-zero overlap."""
    both = np.logical_and(A > 0, B > 0)
    if not both.any():
        e = np.zeros(0, np.int64)
        return e, e, e
    code = A[both].astype(np.int64) * (nB + 1) + B[both].astype(np.int64)
    size = (nA + 1) * (nB + 1)
    if size <= 4_000_000:                          # bincount on the paired code (fast, <= 32 MB)
        cnt = np.bincount(code, minlength=size)
        u = np.nonzero(cnt)[0]
        c = cnt[u]
    else:                                          # very many labels: sort-based unique
        u, c = np.unique(code, return_counts=True)
    return u // (nB + 1), u % (nB + 1), c.astype(np.int64)


def hungarian(rows, cols, iou, dist, min_iou, max_disp, cost=None):
    """Gated one-to-one assignment on cost (default 1 - IoU). Returns index array into the inputs."""
    ok = np.nonzero((iou >= min_iou) & (dist <= max_disp))[0]
    if ok.size == 0:
        return ok
    ur, ir = np.unique(rows[ok], return_inverse=True)
    uc, ic = np.unique(cols[ok], return_inverse=True)
    pair_cost = (1.0 - iou[ok]) if cost is None else cost[ok]
    cost = np.full((len(ur), len(uc)), BIG)
    cost[ir, ic] = pair_cost
    r, c = linear_sum_assignment(cost)
    keep = cost[r, c] < BIG / 2
    lut = np.full((len(ur), len(uc)), -1, np.int64)
    lut[ir, ic] = ok
    return lut[r[keep], c[keep]]


# ----------------------------------------------------------------------------
# drift
# ----------------------------------------------------------------------------
def _bf_for_pcc(cfg, ds, well, field, tp):
    im = common.read_channel(cfg, ds, well, field, "bf", tp).astype(np.float32)
    return im - np.float32(im.mean())


def estimate_drift(cfg, tc, ds, well, field, P, C, bf_cache):
    """Content displacement (dy, dx) from frame P to frame C (integer px).
    Returns (d, source, dice_zero, dice_shift)."""
    from skimage.registration import phase_cross_correlation
    method = tc.get("drift_method", "mask")
    nmin = min(P.n_cells, C.n_cells)
    use_bf = method == "bf" or (nmin < int(tc["drift_min_cells"]) and bool(tc.get("drift_bf_fallback", True)))
    if not use_bf and nmin < int(tc["drift_min_cells"]):
        return np.zeros(2, int), "none_few_cells", np.nan, np.nan
    try:
        if use_bf:
            for tp in (P.tp, C.tp):
                if tp not in bf_cache:
                    bf_cache[tp] = _bf_for_pcc(cfg, ds, well, field, tp)
            ref, mov, src = bf_cache[P.tp], bf_cache[C.tp], "bf"
            for k in list(bf_cache):
                if k not in (P.tp, C.tp):
                    del bf_cache[k]
        else:
            ref, mov, src = P.binary().astype(np.float32), C.binary().astype(np.float32), "mask"
        s, _, _ = phase_cross_correlation(ref, mov)
        d = -np.round(np.asarray(s)).astype(int)     # skimage returns the shift that registers C onto P
    except Exception as e:                            # noqa: BLE001  (e.g. BF file missing)
        return np.zeros(2, int), f"failed:{type(e).__name__}", np.nan, np.nan
    if np.hypot(*d) > float(tc["drift_max_px"]):
        return np.zeros(2, int), src + "_rejected_large", np.nan, np.nan
    d0 = d1 = np.nan
    if nmin >= 1:
        pb, cb = P.binary(), C.binary()
        d0 = dice(pb, cb)
        d1 = dice(shift_int(pb, *d), cb) if (d != 0).any() else d0
        if d1 < d0 + float(tc["drift_min_dice_gain"]):
            return np.zeros(2, int), src + "_rejected_dice", d0, d0
    return d, src, d0, d1


# ----------------------------------------------------------------------------
# neighbour contacts (for bud / split confidence)
# ----------------------------------------------------------------------------
def contacts(C, c, r):
    """Pixels of each other label within r px (city-block) of label c.
    Returns (dict label->n_px, n_ring_px, minor/major axis ratio of c)."""
    sl = C.objs()[c - 1]
    H, W = C.lab.shape
    y0, y1 = max(sl[0].start - r - 1, 0), min(sl[0].stop + r + 1, H)
    x0, x1 = max(sl[1].start - r - 1, 0), min(sl[1].stop + r + 1, W)
    sub = C.lab[y0:y1, x0:x1]
    me = sub == c
    yy, xx = np.nonzero(me)
    if len(yy) >= 3:
        ev = np.linalg.eigvalsh(np.cov(np.vstack([yy, xx]).astype(float)) + np.eye(2) / 12.0)  # +1/12: pixel extent
        axis_ratio = float(np.sqrt(max(ev[0], 0) / ev[1]))
    else:
        axis_ratio = 0.0
    ring = ndi.binary_dilation(me, iterations=int(r)) & ~me
    vals = sub[ring]
    n_ring = int(ring.sum())
    vals = vals[vals > 0]
    if vals.size == 0:
        return {}, n_ring, axis_ratio
    u, k = np.unique(vals, return_counts=True)
    return dict(zip(u.tolist(), k.tolist())), n_ring, axis_ratio


# ----------------------------------------------------------------------------
# frame list
# ----------------------------------------------------------------------------
def frame_plan(cfg, ds, well, field, drop_tps=()):
    ft = common.load_frame_times(cfg, ds)
    ft = ft[(ft.well == well) & (ft.field == int(field))].sort_values("timepoint")
    rows = []
    for r in ft.itertuples():
        p = common.mask_path(cfg, ds, well, field, r.timepoint)
        usable = bool(r.frame_usable) and int(r.timepoint) not in drop_tps
        rows.append(dict(timepoint=int(r.timepoint), time_min=float(r.time_min),
                         usable=usable, has_mask=os.path.exists(p),
                         dropped=int(r.timepoint) in drop_tps))
    return pd.DataFrame(rows)


def flag_bad_frames(counts, tc):
    """counts: array of n_cells per available frame (time order).
    A frame is a segmentation failure if n < bad_frame_rel_cells * median of its
    neighbours (+-bad_frame_window available frames) and that median >= bad_frame_min_cells."""
    w = int(tc["bad_frame_window"])
    bad = np.zeros(len(counts), bool)
    for i in range(len(counts)):
        nb = np.r_[counts[max(0, i - w):i], counts[i + 1:i + 1 + w]]
        if nb.size == 0:
            continue
        med = np.median(nb)
        if med >= float(tc["bad_frame_min_cells"]) and counts[i] < float(tc["bad_frame_rel_cells"]) * med:
            bad[i] = True
    return bad


# ----------------------------------------------------------------------------
# core tracker for one well-field
# ----------------------------------------------------------------------------
def track_field(cfg, ds, well, field, plan, logger=None):
    tc = cfg["tracking"]
    G = int(tc["gap_closing_frames"])
    min_iou = float(tc["min_iou_link"])
    min_iou_gap = float(tc["min_iou_gap_link"]) if tc.get("min_iou_gap_link") is not None else min_iou
    max_disp = float(tc["max_centroid_disp_px"])
    split_frac = float(tc["split_min_overlap_fraction"])
    r_contact = int(tc["bud_contact_px"])
    bud_ratio = float(tc["bud_max_area_ratio"])
    gap_cost = float(tc["gap_cost_per_frame"])
    bud_full_ratio = float(tc["bud_full_score_area_ratio"])
    bud_full_contact = float(tc["bud_full_score_contact_frac"])
    bud_min_axr = float(tc["bud_min_axis_ratio"])
    edge_margin = int(cfg["qc"]["edge_margin_px"])
    conf_flag = float(cfg["qc"]["confluency_flag"])

    # ---- pass 1: availability + segmentation-failure frames ------------------
    status = {}
    avail = []
    counts = []
    for r in plan.itertuples():
        if not r.usable:
            status[r.timepoint] = "dropped_test" if r.dropped else "unusable"
            continue
        if not r.has_mask:
            status[r.timepoint] = "no_mask"
            continue
        try:
            lab = common.read_mask(cfg, ds, well, field, r.timepoint)
        except Exception as e:  # noqa: BLE001
            status[r.timepoint] = f"read_error:{type(e).__name__}"
            continue
        n = int(np.count_nonzero(np.bincount(lab.ravel())[1:]))
        avail.append(r.timepoint)
        counts.append(n)
    counts = np.asarray(counts)
    bad = flag_bad_frames(counts, tc) if len(counts) else np.zeros(0, bool)
    use_tps = [t for t, b in zip(avail, bad) if not b]
    for t, b in zip(avail, bad):
        status[t] = "excluded_seg_failure" if b else "ok"
    tmin = dict(zip(plan.timepoint, plan.time_min))
    last_tp = use_tps[-1] if use_tps else -1

    # ---- tracker state ---------------------------------------------------------
    tracks = []          # dicts
    tails = {}           # track index -> dict(frame=Frame, label=int, reason=str)
    events = []
    rows = []
    fqc = []
    buf = deque()
    bf_cache = {}

    def new_track(tp, start_type, parent=-1, conf=np.nan):
        tracks.append(dict(num=len(tracks) + 1, parent=parent, start_type=start_type, parent_conf=conf,
                           first_tp=tp, last_tp=tp, n_obs=0, n_gap=0, areas=[], children=[]))
        return len(tracks) - 1

    def end_track(ti, info):
        tr = tracks[ti]
        events.append(dict(track=ti, parent=-1, timepoint=tr["last_tp"], event_type="end",
                           detail=info["reason"], parent_confidence=np.nan))

    for tp in use_tps:
        t0 = time.time()
        C = Frame(tp, common.read_mask(cfg, ds, well, field, tp).astype(np.int32), edge_margin, tmin.get(tp))
        P = buf[-1] if buf else None
        link_ok = P is not None and (C.tp - P.tp - 1) <= G
        n1 = C.n + 1
        ltype = np.zeros(n1, np.int8)
        liou = np.full(n1, np.nan)
        ldisp = np.full(n1, np.nan)
        lgap = np.zeros(n1, np.int16)
        matched = np.zeros(n1, bool)
        drift = np.zeros(2, int)
        dsrc, d0, d1 = ("first_frame" if P is None else "reset_long_gap"), np.nan, np.nan
        cnt = dict(n_continue=0, n_gap=0, n_split=0, n_bud=0, n_start=0, n_unlinked_prev=0)

        if link_ok:
            drift, dsrc, d0, d1 = estimate_drift(cfg, tc, ds, well, field, P, C, bf_cache)
            C.cum = P.cum + drift
            # ---- 2+3. ONE joint gated Hungarian assignment of
            #   rows = cells of P (previous available frame; gap = timepoints missing in between)
            #        + open tails of older frames (cells unsegmented for 1..G frames: gap closing)
            #   cols = cells of C;  cost = 1 - IoU + gap_cost_per_frame * gap.
            # Joint (not sequential) so that when cellpose merges two cells for a frame and
            # separates them again, each piece can return to the track whose pre-merge mask
            # it overlaps best, instead of the merged object's track claiming it first.
            Ps = shift_int(P.lab, *drift)
            pl, cl, inter = overlap_pairs(Ps, C.lab, P.n, C.n)
            iou = inter / (P.area[pl] + C.area[cl] - inter)
            dist = np.hypot(C.cy[cl] - (P.cy[pl] + drift[0]), C.cx[cl] - (P.cx[pl] + drift[1]))
            gapP = C.tp - P.tp - 1
            R, Cc, I, D, GF = [pl.astype(np.int64)], [cl], [iou], [dist], [np.full(len(pl), gapP)]
            tail_ids = []                                  # row P.n + 1 + j  <->  track tail_ids[j]
            if G > 0:
                for F in [F for F in buf if F is not P and (C.tp - F.tp - 1) <= G]:
                    tl = [(ti, t["label"]) for ti, t in tails.items() if t["frame"] is F]
                    if not tl:
                        continue
                    is_tail = np.zeros(F.n + 1, bool)
                    is_tail[[x[1] for x in tl]] = True
                    rel = np.round(C.cum - F.cum).astype(int)
                    Fs = shift_int(F.lab, *rel)
                    fl, cl2, in2 = overlap_pairs(np.where(is_tail[Fs], Fs, 0), C.lab, F.n, C.n)
                    if not len(fl):
                        continue
                    row_of = {}
                    for ti, lab_ in tl:
                        row_of[lab_] = P.n + 1 + len(tail_ids)
                        tail_ids.append(ti)
                    R.append(np.array([row_of[x] for x in fl], np.int64))
                    Cc.append(cl2)
                    I.append(in2 / (F.area[fl] + C.area[cl2] - in2))
                    D.append(np.hypot(C.cy[cl2] - (F.cy[fl] + rel[0]), C.cx[cl2] - (F.cx[fl] + rel[1])))
                    GF.append(np.full(len(fl), C.tp - F.tp - 1))
            R, Cc, I, D, GF = map(np.concatenate, (R, Cc, I, D, GF))
            gate = np.where(GF > 0, min_iou_gap, min_iou)      # links across missing frames: own (stricter) IoU gate
            sel = hungarian(R, Cc, I, D, gate, max_disp, cost=1.0 - I + gap_cost * GF)
            linkedP = np.zeros(P.n + 1, bool)
            sib = np.zeros(P.n + 1, np.int64)            # C label that continued each P label
            for k in sel:
                r, c, g = int(R[k]), int(Cc[k]), int(GF[k])
                if r <= P.n:
                    ti = int(P.track[r])
                    linkedP[r] = True
                    sib[r] = c
                    detail = f"{g}_missing_frames"
                else:
                    ti = tail_ids[r - P.n - 1]
                    del tails[ti]
                    detail = f"{g}_frames_unsegmented_or_missing"
                C.track[c] = ti
                matched[c] = True
                ltype[c] = 1 if g == 0 else 4
                liou[c], ldisp[c], lgap[c] = I[k], D[k], g
                if g:
                    events.append(dict(track=ti, parent=-1, timepoint=C.tp, event_type="gap",
                                       detail=detail, parent_confidence=np.nan))
            cnt["n_continue"] = int((ltype == 1).sum())
            cnt["n_gap"] = int((ltype == 4).sum())
            # unlinked P cells become open tails; guess the reason now
            absorbed = np.zeros(P.n + 1, np.int64)
            if len(pl):
                okc = matched[cl]
                np.add.at(absorbed, pl[okc], inter[okc])
            for p in P.present[~linkedP[P.present]]:
                ti = P.track[p]
                if P.edge[p]:
                    reason = "edge"
                elif absorbed[p] >= split_frac * P.area[p]:
                    reason = "merged_into_neighbour"
                else:
                    reason = "lost"
                tails[ti] = dict(frame=P, label=int(p), reason=reason)
            cnt["n_unlinked_prev"] = int((~linkedP[P.present]).sum())

            # ---- 4. classify still-unmatched cells ----------------------------------
            best_p = np.zeros(n1, np.int64)
            best_ov = np.zeros(n1)
            tot_ov = np.zeros(n1)
            if len(pl):
                np.add.at(tot_ov, cl, inter)
                order = np.lexsort((-inter, cl))
                first = np.r_[True, cl[order][1:] != cl[order][:-1]]
                bo = order[first]
                best_p[cl[bo]] = pl[bo]
                best_ov[cl[bo]] = inter[bo]
            with np.errstate(invalid="ignore", divide="ignore"):
                best_ov = best_ov / np.maximum(C.area, 1)
                tot_ov = tot_ov / np.maximum(C.area, 1)
            was_linked = matched.copy()                   # parents must be cells linked before this step
            for c in C.present[~matched[C.present]]:
                c = int(c)
                p = int(best_p[c])
                if p and best_ov[c] >= split_frac and linkedP[p]:
                    # ---- split: new object inside a previous object whose track continued
                    ti_par = int(P.track[p])
                    s = int(sib[p])
                    a_new = C.area[c] + C.area[s]
                    conservation = min(P.area[p], a_new) / max(P.area[p], a_new)
                    ct, nring, _ = contacts(C, c, r_contact)
                    tot = sum(v for k_, v in ct.items() if k_ != c)
                    sib_excl = ct.get(s, 0) / tot if tot else 0.0
                    conf = float(min(best_ov[c], 1.0) * conservation)
                    ti = new_track(C.tp, "split", ti_par, conf)
                    tracks[ti_par]["children"].append(ti)
                    ltype[c] = 2
                    events.append(dict(track=ti, parent=ti_par, timepoint=C.tp, event_type="split",
                                       detail="", parent_confidence=conf, overlap_frac=float(best_ov[c]),
                                       area_ratio=float(C.area[c] / max(C.area[s], 1)),
                                       conservation=float(conservation), contact_excl=float(sib_excl),
                                       novelty=float(1 - min(tot_ov[c], 1)), n_candidates=1))
                    cnt["n_split"] += 1
                else:
                    ct, nring, axr = contacts(C, c, r_contact)
                    cand = {k_: v for k_, v in ct.items()
                            if was_linked[k_] and C.area[c] < bud_ratio * C.area[k_]}
                    compact = axr >= bud_min_axr
                    if cand and compact:
                        # ---- bud: small, compact new object touching a larger linked cell
                        par = max(cand, key=lambda k_: (cand[k_], C.area[k_]))
                        tot = sum(ct.values())
                        excl = cand[par] / tot if tot else 0.0            # contacts that belong to the parent
                        ratio = C.area[c] / C.area[par]
                        novelty = 1.0 - min(tot_ov[c], 1.0)                # area that was background at t-1
                        size_score = float(np.clip((bud_ratio - ratio) / (bud_ratio - bud_full_ratio), 0, 1))
                        cfrac = cand[par] / nring if nring else 0.0        # fraction of its rim on the parent
                        contact_score = float(min(1.0, cfrac / bud_full_contact))
                        conf = float(excl * novelty * size_score * contact_score)
                        ti_par = int(C.track[par])
                        ti = new_track(C.tp, "bud", ti_par, conf)
                        tracks[ti_par]["children"].append(ti)
                        ltype[c] = 3
                        events.append(dict(track=ti, parent=ti_par, timepoint=C.tp, event_type="bud",
                                           detail="", parent_confidence=conf, overlap_frac=float(tot_ov[c]),
                                           area_ratio=float(ratio), conservation=np.nan,
                                           contact_excl=float(excl), novelty=float(novelty),
                                           contact_frac=float(cfrac), size_score=size_score,
                                           axis_ratio=float(axr), n_candidates=len(cand)))
                        cnt["n_bud"] += 1
                    else:
                        ti = new_track(C.tp, "start")
                        det = "edge" if C.edge[c] else ("elongated_object" if (cand and not compact) else "appeared")
                        events.append(dict(track=ti, parent=-1, timepoint=C.tp, event_type="start",
                                           detail=det, parent_confidence=np.nan, overlap_frac=float(tot_ov[c]),
                                           axis_ratio=float(axr)))
                        cnt["n_start"] += 1
                C.track[c] = ti
        else:
            if P is not None:
                C.cum = P.cum.copy()
                for p in P.present:                       # every P cell is now a closed tail
                    ti = P.track[p]
                    tails[ti] = dict(frame=P, label=int(p), reason="edge" if P.edge[p] else "lost")
            for c in C.present:
                ti = new_track(C.tp, "start")
                C.track[c] = ti
                events.append(dict(track=ti, parent=-1, timepoint=C.tp, event_type="start",
                                   detail="first_frame" if P is None else "after_long_gap",
                                   parent_confidence=np.nan))
            cnt["n_start"] = int(C.n_cells)

        # ---- expire tails that can no longer be gap-closed -------------------------
        for ti in [ti for ti, t in tails.items() if C.tp - t["frame"].tp > G or not link_ok]:
            end_track(ti, tails.pop(ti))

        # ---- rows --------------------------------------------------------------------
        nl = cnt["n_continue"] + cnt["n_gap"]
        lfrac = nl / C.n_cells if (link_ok and C.n_cells) else np.nan
        pres = C.present
        for c in pres:
            tr = tracks[C.track[c]]
            tr["last_tp"] = C.tp
            tr["n_obs"] += 1
            tr["areas"].append(int(C.area[c]))
            if ltype[c] == 4:
                tr["n_gap"] += 1
        rows.append(pd.DataFrame(dict(
            timepoint=C.tp, label=pres.astype(np.int32), track=C.track[pres],
            link_code=ltype[pres], link_iou=liou[pres], disp_px=ldisp[pres],
            gap_frames=lgap[pres], drift_y=int(drift[0]), drift_x=int(drift[1]),
            cum_drift_y=float(C.cum[0]), cum_drift_x=float(C.cum[1]),
            centroid_y=C.cy[pres], centroid_x=C.cx[pres], area_px=C.area[pres].astype(np.int32),
            frame_confluency=float(C.confluency), frame_linked_fraction=float(lfrac))))
        fqc.append(dict(timepoint=C.tp, time_min=C.time_min, status="ok", n_cells=C.n_cells,
                        confluency=C.confluency, confluent=bool(C.confluency > conf_flag),
                        drift_y=int(drift[0]), drift_x=int(drift[1]), cum_drift_y=float(C.cum[0]),
                        cum_drift_x=float(C.cum[1]), drift_source=dsrc, dice_zero=d0, dice_shift=d1,
                        linked_fraction=lfrac,
                        # frames where cellpose re-segmented many cells differently (missed / merged cells in
                        # multilayer areas): mask confluency alone does not reveal them (missed cells lower it)
                        low_continuity=bool(C.n_cells >= int(tc["qc_low_continuity_min_cells"])
                                            and np.isfinite(lfrac) and lfrac < float(tc["qc_low_linked_fraction"])),
                        **cnt, runtime_s=round(time.time() - t0, 3)))

        buf.append(C)
        C._objs = None
        while buf and C.tp - buf[0].tp > G:
            buf.popleft()

    # tracks still open at the end of the movie
    for ti, t in list(tails.items()):
        if tracks[ti]["last_tp"] < last_tp:
            end_track(ti, t)
    tails.clear()

    # add non-ok frames to the per-frame QC
    for tp, st in status.items():
        if st != "ok":
            fqc.append(dict(timepoint=tp, time_min=tmin.get(tp, np.nan), status=st))
    fqc = pd.DataFrame(fqc)
    fqc = fqc.reindex(columns=FQC_COLS + [c for c in fqc.columns if c not in FQC_COLS])  # 0 usable frames: all cols
    fqc = fqc.sort_values("timepoint").reset_index(drop=True)
    return tracks, rows, events, fqc


# ----------------------------------------------------------------------------
# assemble outputs
# ----------------------------------------------------------------------------
def assemble(cfg, ds, well, field, tracks, rows, events, fqc):
    tc = cfg["tracking"]
    tid = np.array([track_id_str(ds, well, field, t["num"]) for t in tracks] + [None], dtype=object)
    par = np.array([t["parent"] for t in tracks] + [-1], dtype=np.int64)

    def pid(idx):
        idx = np.asarray(idx, np.int64)
        out = np.full(idx.shape, None, dtype=object)
        ok = idx >= 0
        out[ok] = tid[idx[ok]]
        return out

    if rows:
        tr = pd.concat(rows, ignore_index=True)
    else:
        tr = pd.DataFrame(columns=["timepoint", "label", "track", "link_code", "link_iou", "disp_px",
                                   "gap_frames", "drift_y", "drift_x", "cum_drift_y", "cum_drift_x",
                                   "centroid_y", "centroid_x", "area_px", "frame_confluency",
                                   "frame_linked_fraction"])
    tr.insert(0, "field", int(field))
    tr.insert(0, "well", well)
    tr.insert(0, "dataset", ds)
    ti = tr.pop("track").to_numpy(np.int64)
    tr.insert(5, "track_id", tid[ti] if len(ti) else np.array([], object))
    tr.insert(6, "parent_track_id", pid(par[ti]) if len(ti) else np.array([], object))
    tr.insert(7, "link_type", pd.Series(tr.pop("link_code")).map(LINK_CODES).astype(str))
    tr["confluent"] = tr["frame_confluency"] > float(cfg["qc"]["confluency_flag"])
    lc = dict(zip(fqc.timepoint, fqc["low_continuity"])) if "low_continuity" in fqc else {}
    tr["frame_low_continuity"] = tr["timepoint"].map(lc).eq(True).to_numpy(bool)

    ev = pd.DataFrame(events)
    ecols = ["track_id", "parent_track_id", "timepoint", "event_type", "parent_confidence",
             "dataset", "well", "field", "detail", "overlap_frac", "area_ratio", "conservation",
             "contact_excl", "contact_frac", "novelty", "size_score", "axis_ratio", "n_candidates"]
    if len(ev):
        ev["track_id"] = tid[ev["track"].to_numpy(np.int64)]
        ev["parent_track_id"] = pid(ev["parent"].to_numpy(np.int64))
        ev["dataset"], ev["well"], ev["field"] = ds, well, int(field)
        for c in ecols:
            if c not in ev:
                ev[c] = np.nan
        ev = ev[ecols].sort_values(["timepoint", "event_type", "track_id"]).reset_index(drop=True)
    else:
        ev = pd.DataFrame(columns=ecols)

    # ---- per-track summary incl. division-like child events ---------------------
    tmin = dict(zip(fqc.timepoint, fqc.time_min))
    last_tp = int(fqc.loc[fqc.status == "ok", "timepoint"].max()) if (fqc.status == "ok").any() else -1
    end_reason = {}
    if len(ev):
        e_end = ev[ev.event_type == "end"]
        end_reason = dict(zip(e_end.track_id, e_end.detail))
    kmin = int(tc["division_min_child_track_len"])
    cmin = float(tc["division_min_parent_confidence"])
    summ = []
    for i, t in enumerate(tracks):
        conf_children = [c for c in t["children"]
                         if tracks[c]["n_obs"] >= kmin and np.nan_to_num(tracks[c]["parent_conf"]) >= cmin]
        obs_h = (tmin.get(t["last_tp"], np.nan) - tmin.get(t["first_tp"], np.nan)) / 60.0
        summ.append(dict(
            dataset=ds, well=well, field=int(field), track_id=tid[i],
            parent_track_id=tid[t["parent"]] if t["parent"] >= 0 else None,
            start_type=t["start_type"], parent_confidence=t["parent_conf"],
            first_tp=t["first_tp"], last_tp=t["last_tp"], span_frames=t["last_tp"] - t["first_tp"] + 1,
            n_obs=t["n_obs"], n_gap_links=t["n_gap"],
            end_type="censored_last_frame" if t["last_tp"] == last_tp else end_reason.get(tid[i], "lost"),
            observed_h=obs_h, mean_area_px=float(np.mean(t["areas"])) if t["areas"] else np.nan,
            n_children_split=sum(tracks[c]["start_type"] == "split" for c in t["children"]),
            n_children_bud=sum(tracks[c]["start_type"] == "bud" for c in t["children"]),
            n_children_confirmed=len(conf_children),
            child_events_per_h=(len(conf_children) / obs_h) if obs_h and obs_h > 0 else np.nan))
    ts = pd.DataFrame(summ)
    return tr, ev, ts


def _count_growth(ok, min_cells):
    """OLS slope of ln(n_cells) vs time (1/h) over frames BEFORE the first confluent or low-continuity
    frame (latched: in multilayer areas cellpose misses cells, so later counts are biased low)."""
    if not len(ok):
        return np.nan
    ok = ok.sort_values("timepoint")
    fail = ok.confluent.astype(bool) | ok.low_continuity.astype(bool)
    if fail.any():
        ok = ok[ok.timepoint < ok.loc[fail, "timepoint"].min()]
    g = ok[ok.n_cells >= min_cells]
    if len(g) < 5 or g.time_min.nunique() < 5:
        return np.nan
    return float(np.polyfit(g.time_min.to_numpy(float) / 60.0, np.log(g.n_cells.to_numpy(float)), 1)[0])


def qc_row(cfg, ds, well, field, tr, ev, ts, fqc, runtime_s, complete, plan):
    tc = cfg["tracking"]
    klong = int(tc["qc_long_track_frames"])
    jump = float(tc["qc_area_jump_ratio"])
    ok = fqc[fqc.status == "ok"]
    first_tp = ok.timepoint.min() if len(ok) else np.nan
    later = tr[tr.timepoint > first_tp] if len(tr) else tr
    linked = later.link_type.isin(["continue", "gap"]) if len(later) else pd.Series(dtype=bool)
    n_end = int((ev.event_type == "end").sum()) if len(ev) else 0
    # area-jump fraction among continue/gap links (proxy for questionable links)
    fj = np.nan
    if len(tr):
        s = tr.sort_values(["track_id", "timepoint"])
        prev_area = s.groupby("track_id").area_px.shift(1)
        lk = s.link_type.isin(["continue", "gap"])
        rr = (s.area_px / prev_area)[lk]
        fj = float(((rr > jump) | (rr < 1 / jump)).mean()) if len(rr) else np.nan
    cf = ok.confluent.astype(bool) if len(ok) else pd.Series(dtype=bool)
    lf = ok.linked_fraction

    def wlf(mask):
        m = mask & lf.notna()
        if not m.any():
            return np.nan
        n_lk = (ok.n_continue[m] + ok.n_gap[m]).sum()
        return float(n_lk / ok.n_cells[m].sum()) if ok.n_cells[m].sum() else np.nan

    span = ts.span_frames if len(ts) else pd.Series(dtype=float)
    cell_h = 0.0
    if len(ts):
        cell_h = float(np.nansum(ts.observed_h))
    n_conf = int(ts.n_children_confirmed.sum()) if len(ts) else 0
    drift_norm = np.hypot(ok.drift_y, ok.drift_x) if len(ok) else pd.Series(dtype=float)
    cum_norm = np.hypot(ok.cum_drift_y, ok.cum_drift_x) if len(ok) else pd.Series(dtype=float)
    return dict(
        dataset=ds, well=well, field=int(field),
        n_frames_expected=int(len(plan)), n_frames_used=int(len(ok)),
        n_frames_gap=int(len(plan) - len(ok)),
        n_frames_excluded_seg_failure=int((fqc.status == "excluded_seg_failure").sum()),
        complete=bool(complete), n_cell_frames=int(len(tr)),
        n_tracks=int(len(ts)),
        median_track_len=float(span.median()) if len(span) else np.nan,
        mean_track_len=float(span.mean()) if len(span) else np.nan,
        **{f"frac_tracks_len_ge{klong}": float((span >= klong).mean()) if len(span) else np.nan},
        **{f"frac_cell_frames_in_tracks_ge{klong}": float(tr.track_id.map(ts.set_index("track_id").span_frames).ge(klong).mean())
        if len(tr) else np.nan},
        linked_cell_fraction=float(linked.mean()) if len(linked) else np.nan,
        track_loss_rate=float(n_end / len(tr)) if len(tr) else np.nan,
        n_split=int((ev.event_type == "split").sum()) if len(ev) else 0,
        n_bud=int((ev.event_type == "bud").sum()) if len(ev) else 0,
        n_start_after_first=int(((ev.event_type == "start") & (ev.timepoint > first_tp)).sum()) if len(ev) else 0,
        n_gap_links=int((ev.event_type == "gap").sum()) if len(ev) else 0,
        n_end_before_last=n_end,
        median_disp_px=float(tr.loc[tr.link_type == "continue", "disp_px"].median()) if len(tr) else np.nan,
        p95_disp_px=float(tr.loc[tr.link_type == "continue", "disp_px"].quantile(0.95)) if len(tr) else np.nan,
        median_link_iou=float(tr.loc[tr.link_type == "continue", "link_iou"].median()) if len(tr) else np.nan,
        max_abs_drift_px=float(drift_norm.max()) if len(ok) else np.nan,
        max_cum_drift_px=float(cum_norm.max()) if len(ok) else np.nan,
        frac_links_area_jump=fj,
        max_confluency=float(ok.confluency.max()) if len(ok) else np.nan,
        frac_frames_confluent=float(cf.mean()) if len(cf) else np.nan,
        frac_frames_low_continuity=float(ok.low_continuity.astype(bool).mean()) if len(ok) else np.nan,
        first_low_continuity_h=(float(ok.loc[ok.low_continuity.astype(bool), "time_min"].min() / 60)
                                if len(ok) and ok.low_continuity.astype(bool).any() else np.nan),
        linked_fraction_nonconfluent=wlf(~cf) if len(cf) else np.nan,
        linked_fraction_confluent=wlf(cf) if len(cf) else np.nan,
        n_child_events_confirmed=n_conf,
        child_events_per_cell_h=float(n_conf / cell_h) if cell_h > 0 else np.nan,
        child_events_all_per_cell_h=(float((ts.start_type.isin(["split", "bud"])).sum() / cell_h)
                                     if cell_h > 0 else np.nan),
        # plausibility of the division-like event counts: exponential growth rate of the cell count
        # (OLS of ln n_cells on time) over frames that are not confluent / low-continuity
        count_growth_rate_per_h=_count_growth(ok, int(tc["qc_low_continuity_min_cells"])),
        runtime_s=round(runtime_s, 2),
        s_per_frame=round(runtime_s / max(len(ok), 1), 3),
        tracking_cfg_hash=tracking_cfg_hash(tc))


# ----------------------------------------------------------------------------
# segmentation reliable window (FLAG only: tracks run through the whole movie and are not cut;
# downstream keeps rows with in_reliable_window == True)
# ----------------------------------------------------------------------------
_CACHE = {}


def _segqc_table(cfg):
    """Per-frame segmentation reliability. Preferred source: 10_qc/segmentation/frame_reliability_{DS}.csv
    (10_segmentation_qc.py --reliability-only, covers ALL complete well-fields); fallback: the pilot-scope
    10_qc/segmentation_qc_summary.csv. Both carry the same window columns."""
    rel = [os.path.join(cfg["output_dir"], "10_qc", "segmentation", f"frame_reliability_{ds}.csv")
           for ds in cfg["datasets"]]
    paths = [p for p in rel if os.path.exists(p)]
    if not paths:
        p = os.path.join(cfg["output_dir"], "10_qc", "segmentation_qc_summary.csv")
        paths = [p] if os.path.exists(p) else []
    if not paths:
        return None
    key = ("segqc",) + tuple((p, os.path.getmtime(p)) for p in paths)
    if key not in _CACHE:
        for k in [k for k in _CACHE if k[0] == "segqc"]:
            del _CACHE[k]
        try:
            cols = ["dataset", "well", "field", "timepoint", "frame_usable",
                    "mask_exists", "first_unreliable_tp", "first_unreliable_reason"]
            _CACHE[key] = pd.concat([pd.read_csv(p, usecols=cols, keep_default_na=False,
                                                 na_values=[""]) for p in paths], ignore_index=True)
        except Exception:  # noqa: BLE001  (older / partial table without the window columns)
            _CACHE[key] = None
    return _CACHE[key]


def _is_true(s):
    return s.astype(str).str.lower().eq("true")


def reliable_window(cfg, ds, well, field, fqc):
    """End of the segmentation reliable window of one well-field as first_unreliable_tp: frames with
    timepoint < first_unreliable_tp are inside (NaN = the window never ends).
    Source 1 ("segqc"): the latched window of 10_segmentation_qc.py (10_qc/segmentation_qc_summary.csv),
      used only if that table evaluated every frame the tracker used (else it may be stale / partial).
    Source 2 (fallback): the first used frame that starts a run of >= reliable_window_fallback_k of
      reliable_window_fallback_w consecutive used frames with mask confluency > qc.confluency_flag
      (the same latching rule as segqc); image-verified empty wells (sample_role empty_well) have no window."""
    tc = cfg["tracking"]
    ok = fqc[fqc.status == "ok"].sort_values("timepoint")
    used = set(ok.timepoint.astype(int))
    note = ""
    if str(tc.get("reliable_window_source", "segqc")) == "segqc":
        sq = _segqc_table(cfg)
        if sq is None:
            note = "segqc_table_missing->"
        else:
            g = sq[(sq.dataset == ds) & (sq.well == well) & (sq.field == int(field))]
            evald = set(g.loc[_is_true(g.frame_usable) & _is_true(g.mask_exists), "timepoint"].astype(int))
            if len(g) and used <= evald:
                f = g.first_unreliable_tp.dropna()
                why = g.first_unreliable_reason.dropna()
                return dict(first_unreliable_tp=float(f.iloc[0]) if len(f) else np.nan, source="segqc",
                            reason=str(why.iloc[0]) if (len(f) and len(why)) else "")
            note = "segqc_well_field_missing->" if not len(g) else "segqc_incomplete->"
    if "samples" not in _CACHE:
        _CACHE["samples"] = common.load_samples(cfg)
    s = _CACHE["samples"]
    r = s[(s.dataset == ds) & (s.well == well)]
    if len(r) and (r.sample_role == "empty_well").all():
        return dict(first_unreliable_tp=float(ok.timepoint.min()) if len(ok) else 0.0,
                    source=note + "confluency_fallback", reason="empty_well")
    k, w = int(tc["reliable_window_fallback_k"]), int(tc["reliable_window_fallback_w"])
    b = (ok.confluency.astype(float) > float(cfg["qc"]["confluency_flag"])).to_numpy()
    hit = [i for i in range(len(b)) if b[i] and b[i:i + w].sum() >= k]
    return dict(first_unreliable_tp=float(ok.timepoint.iloc[hit[0]]) if hit else np.nan,
                source=note + "confluency_fallback", reason="confluency" if hit else "")


def apply_window(tr, ev, ts, fqc, win):
    """Add / overwrite the reliable-window flag columns (in place, idempotent)."""
    f = win["first_unreliable_tp"]

    def inw(t):
        t = np.asarray(t, float)
        return np.ones(t.shape, bool) if not np.isfinite(f) else t < f

    tr["in_reliable_window"] = inw(tr.timepoint) if len(tr) else np.zeros(0, bool)
    ev["in_reliable_window"] = inw(ev.timepoint) if len(ev) else np.zeros(0, bool)
    fqc["in_reliable_window"] = (fqc.status == "ok").to_numpy() & inw(fqc.timepoint)
    okw = fqc.loc[fqc.in_reliable_window, "timepoint"]
    last_in = int(okw.max()) if len(okw) else -1          # last used frame inside the window
    if len(ts):
        n_in = tr[tr.in_reliable_window].groupby("track_id").size() if len(tr) else pd.Series(dtype=int)
        ts["in_window_n_obs"] = ts.track_id.map(n_in).fillna(0).astype(int).to_numpy()
        ts["in_window_span_frames"] = np.clip(np.minimum(ts.last_tp, last_in) - ts.first_tp + 1, 0, None).astype(int)
        ts["continues_after_window"] = (ts.first_tp <= last_in) & (ts.last_tp > last_in) & bool(np.isfinite(f))
    else:
        for c in ("in_window_n_obs", "in_window_span_frames", "continues_after_window"):
            ts[c] = pd.Series(dtype=bool if c == "continues_after_window" else int)
    return last_in


def window_qc(cfg, tr, ev, ts, fqc, win):
    """Spec QC metrics restricted to the reliable window (tracks truncated at the window end)."""
    klong = int(cfg["tracking"]["qc_long_track_frames"])
    f = win["first_unreliable_tp"]
    okw = fqc[fqc.in_reliable_window.astype(bool)]
    tmin = dict(zip(fqc.timepoint, fqc.time_min))
    out = dict(window_source=win["source"], window_reason=win["reason"], window_first_unreliable_tp=f,
               window_first_unreliable_h=(float(tmin.get(f, np.nan)) / 60.0) if np.isfinite(f) else np.nan,
               n_frames_in_window=int(len(okw)))
    nan_keys = ["n_cell_frames_in_window", "n_tracks_in_window", "median_track_len_in_window",
                "mean_track_len_in_window", f"frac_tracks_len_ge{klong}_in_window",
                f"frac_cell_frames_in_tracks_ge{klong}_in_window", "linked_cell_fraction_in_window",
                "track_loss_rate_in_window", "n_split_in_window", "n_bud_in_window", "n_gap_links_in_window",
                "n_start_after_first_in_window", "median_disp_px_in_window"]
    if not len(okw) or not len(tr) or not len(ts):
        out.update({k: (0 if k.startswith("n_") else np.nan) for k in nan_keys})
        return out
    first_tp, last_in = int(okw.timepoint.min()), int(okw.timepoint.max())
    wtr = tr[tr.in_reliable_window.astype(bool)]
    wts = ts[ts.in_window_span_frames > 0]
    span = wts.in_window_span_frames
    later = wtr[wtr.timepoint > first_tp]
    wev = ev[ev.in_reliable_window.astype(bool)] if len(ev) else ev
    et = wev.event_type if len(wev) else pd.Series(dtype=str)
    n_end = int(((et == "end") & (wev.timepoint < last_in)).sum()) if len(wev) else 0
    sp_row = wtr.track_id.map(ts.set_index("track_id").in_window_span_frames)
    out.update({
        "n_cell_frames_in_window": int(len(wtr)), "n_tracks_in_window": int(len(wts)),
        "median_track_len_in_window": float(span.median()) if len(span) else np.nan,
        "mean_track_len_in_window": float(span.mean()) if len(span) else np.nan,
        f"frac_tracks_len_ge{klong}_in_window": float((span >= klong).mean()) if len(span) else np.nan,
        f"frac_cell_frames_in_tracks_ge{klong}_in_window": float((sp_row >= klong).mean()) if len(wtr) else np.nan,
        "linked_cell_fraction_in_window": (float(later.link_type.isin(["continue", "gap"]).mean())
                                           if len(later) else np.nan),
        "track_loss_rate_in_window": float(n_end / len(wtr)) if len(wtr) else np.nan,
        "n_split_in_window": int((et == "split").sum()), "n_bud_in_window": int((et == "bud").sum()),
        "n_gap_links_in_window": int((et == "gap").sum()),
        "n_start_after_first_in_window": int(((et == "start") & (wev.timepoint > first_tp)).sum()) if len(wev) else 0,
        "median_disp_px_in_window": float(wtr.loc[wtr.link_type == "continue", "disp_px"].median())})
    return out


def qc_signature(cfg, win):
    tc = cfg["tracking"]
    d = dict(version=VERSION, window=win, keys={k: tc.get(k) for k in QC_KEYS},
             confluency_flag=cfg["qc"]["confluency_flag"])
    return hashlib.md5(json.dumps(d, sort_keys=True, default=str).encode()).hexdigest()[:10]


# ----------------------------------------------------------------------------
# job wrapper (skip / resume logic)
# ----------------------------------------------------------------------------
def out_dir(cfg, ds, root=None):
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    p = os.path.join(base, ds)
    os.makedirs(p, exist_ok=True)
    return p


def plan_signature(plan, cfg=None, ds=None, well=None, field=None):
    """Hash of the used timepoints (+ size and mtime of each mask when cfg is given, so that re-written
    masks trigger re-tracking)."""
    ok = plan[plan.usable & plan.has_mask].timepoint.tolist()
    key = [int(t) for t in ok]
    if cfg is not None:
        st = [os.stat(common.mask_path(cfg, ds, well, field, t)) for t in ok]
        key = [key, [x.st_size for x in st], [int(x.st_mtime) for x in st]]
    return hashlib.md5(json.dumps(key).encode()).hexdigest()[:10], len(ok)


def _finish(cfg, ds, well, field, tr, ev, ts, fqc, runtime_s, complete, plan, paths, win, meta):
    """Annotate the reliable window, compute the QC row and write all per-well-field outputs atomically
    (meta.json last, so an interrupted write is redone on the next run)."""
    apply_window(tr, ev, ts, fqc, win)
    q = qc_row(cfg, ds, well, field, tr, ev, ts, fqc, runtime_s, complete, plan)
    q.update(window_qc(cfg, tr, ev, ts, fqc, win))
    atomic_parquet(tr, paths["tracks.parquet"])
    atomic_parquet(ev, paths["events.parquet"])
    atomic_parquet(ts, paths["track_summary.parquet"])
    atomic_csv(fqc, paths["frameqc.csv"])
    meta = dict(meta, window=win, qc_signature=qc_signature(cfg, win), qc=q,
                annotated=time.strftime("%Y-%m-%d %H:%M:%S"))
    atomic_json(meta, paths["meta.json"])
    return q


def run_one(args):
    cfg, ds, well, field, opts = args
    lg = common.get_logger(SCRIPT, cfg) if not opts.get("out_root") else common.get_logger(SCRIPT + "_dev")
    od = out_dir(cfg, ds, opts.get("out_root"))
    k = fkey(well, field)
    paths = {x: os.path.join(od, f"{k}_{x}") for x in
             ("tracks.parquet", "events.parquet", "track_summary.parquet", "frameqc.csv", "meta.json")}
    try:
        plan = frame_plan(cfg, ds, well, field, opts.get("drop_tps", ()))
        if not len(plan):
            lg.warning(f"{ds} {k}: no frames in frame_times")
            return None
        incomplete = int((plan.usable & ~plan.has_mask).sum())
        if incomplete and not opts.get("allow_incomplete"):
            lg.info(f"{ds} {k}: SKIP, {incomplete} usable frames still without mask (use --allow-incomplete)")
            return None
        sig, n_ok = plan_signature(plan, cfg, ds, well, field)
        h = tracking_cfg_hash(cfg["tracking"])
        meta = None
        if os.path.exists(paths["meta.json"]) and not opts.get("overwrite"):
            with open(paths["meta.json"]) as f:
                meta = json.load(f)
            if meta.get("mask_signature") == sig and meta.get("tracking_cfg_hash") == h \
                    and meta.get("script_version") == VERSION \
                    and all(os.path.exists(p) for p in paths.values()):
                fqc = pd.read_csv(paths["frameqc.csv"])
                win = reliable_window(cfg, ds, well, field, fqc)
                if meta.get("qc_signature") == qc_signature(cfg, win):
                    lg.info(f"{ds} {k}: up to date, skip")
                    return meta.get("qc")
                # tracking unchanged, only the reliable window / QC keys changed: re-annotate, no re-tracking
                tr = pd.read_parquet(paths["tracks.parquet"])
                ev = pd.read_parquet(paths["events.parquet"])
                ts = pd.read_parquet(paths["track_summary.parquet"])
                q = _finish(cfg, ds, well, field, tr, ev, ts, fqc, float(meta["qc"]["runtime_s"]),
                            bool(meta["qc"]["complete"]), plan, paths, win, meta)
                lg.info(f"{ds} {k}: tracking up to date; reliable window / QC refreshed "
                        f"(window end tp {win['first_unreliable_tp']}, {win['source']})")
                return q
        t0 = time.time()
        tracks, rows, events, fqc = track_field(cfg, ds, well, field, plan, lg)
        tr, ev, ts = assemble(cfg, ds, well, field, tracks, rows, events, fqc)
        rt = time.time() - t0
        fqc.insert(0, "field", int(field))
        fqc.insert(0, "well", well)
        fqc.insert(0, "dataset", ds)
        win = reliable_window(cfg, ds, well, field, fqc)
        meta = dict(dataset=ds, well=well, field=int(field), script_version=VERSION,
                    mask_signature=sig, n_masks=n_ok, tracking_cfg_hash=h,
                    tracking_cfg=cfg["tracking"], drop_tps=list(opts.get("drop_tps", ())),
                    created=time.strftime("%Y-%m-%d %H:%M:%S"))
        q = _finish(cfg, ds, well, field, tr, ev, ts, fqc, rt, incomplete == 0, plan, paths, win, meta)
        lg.info(f"{ds} {k}: {q['n_frames_used']} frames, {q['n_tracks']} tracks, linked={q['linked_cell_fraction']:.3f}, "
                f"med_len={q['median_track_len']:.0f}, split={q['n_split']}, bud={q['n_bud']}, gap={q['n_gap_links']}; "
                f"window<{win['first_unreliable_tp']} ({win['source']}): {q['n_tracks_in_window']} tracks, "
                f"med_len={q['median_track_len_in_window']:.0f}, linked={q['linked_cell_fraction_in_window']:.3f}; "
                f"{q['s_per_frame']:.2f} s/frame")
        return q
    except Exception as e:  # noqa: BLE001
        lg.error(f"{ds} {k}: FAILED {type(e).__name__}: {e}\n{traceback.format_exc()}")
        return None


# ----------------------------------------------------------------------------
# QC tables and figures
# ----------------------------------------------------------------------------
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=7)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


SEGQC_COLS = ["in_reliable_window", "unseg_texture_frac"]


def _add_segqc(cfg, ds, fr, q):
    """Join segmentation-QC columns (10_segmentation_qc.py, optional) onto the per-frame tracking QC and
    summarise tracking continuity inside / after the reliable window per well-field. Since v1.2 the
    frameqc files carry their own in_reliable_window (segqc window or confluency fallback, see
    reliable_window); only older files take it from the segmentation-QC table."""
    own = "in_reliable_window" in fr and fr["in_reliable_window"].notna().any()
    cols = ["unseg_texture_frac"] if own else SEGQC_COLS
    fr = fr.drop(columns=[c for c in cols if c in fr], errors="ignore")
    p = os.path.join(cfg["output_dir"], "10_qc", "segmentation", f"frame_reliability_{ds}.csv")
    if not os.path.exists(p):
        p = os.path.join(cfg["output_dir"], "10_qc", "segmentation_qc_summary.csv")
    if os.path.exists(p):
        try:
            sq = pd.read_csv(p, usecols=["dataset", "well", "field", "timepoint"] + cols)
            sq = sq[sq.dataset == ds].drop_duplicates(["well", "field", "timepoint"]).drop(columns="dataset")
            fr = fr.merge(sq, on=["well", "field", "timepoint"], how="left")
        except Exception:  # noqa: BLE001  (older / partial segmentation QC table)
            pass
    if "in_reliable_window" not in fr:
        return fr, q
    ok = fr[(fr.status == "ok") & fr.linked_fraction.notna() & fr.in_reliable_window.notna()].copy()
    ok["in_reliable_window"] = _is_true(ok.in_reliable_window)
    rows = []
    for (w, f), g in ok.groupby(["well", "field"]):
        r = dict(well=w, field=int(f))
        for name, m in (("seg_window", g.in_reliable_window), ("after_seg_window", ~g.in_reliable_window)):
            x = g[m]
            r[f"n_frames_{name}"] = int(len(x))
            r[f"linked_fraction_{name}"] = float((x.n_continue + x.n_gap).sum() / x.n_cells.sum()) if len(x) else np.nan
        rows.append(r)
    if rows:
        q = q.drop(columns=[c for c in rows[0] if c not in ("well", "field") and c in q]).merge(
            pd.DataFrame(rows), on=["well", "field"], how="left")
    return fr, q


def rebuild_tables(cfg, datasets, root=None):
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    out = {}
    for ds in datasets:
        d = os.path.join(base, ds)
        if not os.path.isdir(d):
            continue
        qrows, frames = [], []
        for fn in sorted(os.listdir(d)):
            if fn.endswith("_meta.json"):
                with open(os.path.join(d, fn)) as f:
                    m = json.load(f)
                if m.get("qc"):
                    qrows.append(m["qc"])
                fq = os.path.join(d, fn.replace("_meta.json", "_frameqc.csv"))
                if os.path.exists(fq):
                    frames.append(pd.read_csv(fq))
        if not qrows:
            continue
        q = pd.DataFrame(qrows)
        q["_c"] = q.well.str[1:].astype(int)
        q = q.sort_values(["_c", "field"]).drop(columns="_c")
        fr = pd.concat(frames, ignore_index=True)
        fr, q = _add_segqc(cfg, ds, fr, q)
        atomic_csv(q, os.path.join(base, f"tracking_qc_{ds}.csv"))
        atomic_csv(fr, os.path.join(base, f"tracking_frame_qc_{ds}.csv"))
        out[ds] = (q, fr)
    # linked fraction / event rates by confluency bin (all datasets)
    if out:
        bins = list(cfg["tracking"]["qc_confluency_bins"])
        allf = pd.concat([fr for _, fr in out.values()], ignore_index=True)
        allf = allf[(allf.status == "ok") & allf.linked_fraction.notna()].copy()
        allf["confluency_bin"] = pd.cut(allf.confluency, bins, include_lowest=True).astype(str)
        g = allf.groupby(["dataset", "confluency_bin"], observed=True)
        tab = g.apply(lambda x: pd.Series(dict(
            n_frames=len(x), n_cells=int(x.n_cells.sum()),
            linked_fraction=(x.n_continue + x.n_gap).sum() / x.n_cells.sum(),
            continue_fraction=x.n_continue.sum() / x.n_cells.sum(),
            gap_link_fraction=x.n_gap.sum() / x.n_cells.sum(),
            start_per_100_cells=100 * x.n_start.sum() / x.n_cells.sum(),
            split_per_100_cells=100 * x.n_split.sum() / x.n_cells.sum(),
            bud_per_100_cells=100 * x.n_bud.sum() / x.n_cells.sum(),
            frac_frames_low_continuity=(x.low_continuity.astype(bool).mean() if "low_continuity" in x else np.nan),
            median_s_per_frame=x.runtime_s.median())), include_groups=False).reset_index()
        atomic_csv(tab, os.path.join(base, "tracking_vs_confluency.csv"))
    return out


def _panel_grid(n, ncol=3):
    import matplotlib.pyplot as plt
    ncol = min(ncol, n)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 2.5 * nrow), squeeze=False)
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    return fig, axs.ravel()


def _field_series(fields):
    """<= 3 fields: categorical slots in fixed order; more: neutral lines."""
    if len(fields) <= 3:
        return {f: dict(color=PALETTE[i], lw=1.4, alpha=1.0, label=f"f{f:02d}") for i, f in enumerate(fields)}
    return {f: dict(color="#8a8984", lw=0.8, alpha=0.7, label=None) for f in fields}


def make_figures(cfg, tables, root=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qdir = common.out_path(cfg, "10_qc", "tracking") if not root else os.path.join(root, "qc")
    os.makedirs(qdir, exist_ok=True)
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    samples = common.load_samples(cfg).set_index(["dataset", "well"])["sample"].to_dict()
    conf_flag = float(cfg["qc"]["confluency_flag"])
    lc_thr = float(cfg["tracking"]["qc_low_linked_fraction"])
    written = []
    for ds, (q, fr) in tables.items():
        fr = fr[fr.status == "ok"].copy()
        fr["time_h"] = fr.time_min / 60
        wells = sorted(fr.well.unique(), key=lambda w: int(w[1:]))
        # ---- 1. track-length histogram -----------------------------------------------
        fig, axs = _panel_grid(len(wells))
        for ax, w in zip(axs, wells):
            fields = sorted(fr[fr.well == w].field.unique())
            st = _field_series(fields)
            for f in fields:
                p = os.path.join(base, ds, f"{fkey(w, f)}_track_summary.parquet")
                if not os.path.exists(p):
                    continue
                ts = pd.read_parquet(p, columns=["span_frames"])
                mx = int(fr[(fr.well == w) & (fr.field == f)].shape[0])
                ax.hist(ts.span_frames, bins=np.arange(0.5, max(mx, 2) + 1.5, 2), histtype="step",
                        color=st[f]["color"], lw=st[f]["lw"], alpha=st[f]["alpha"], label=st[f]["label"])
            ax.set_yscale("log")
            _style(ax)
            ax.set_title(f"{ds} {w} ({samples.get((ds, w), '?')})", fontsize=8, color=INK)
            ax.set_xlabel("track length (frames)", fontsize=7, color=INK2)
            if len(fields) <= 3:
                ax.legend(fontsize=6, frameon=False)
        fig.suptitle(f"{ds}: track-length distribution per well-field (log count). Right-most bin = full movie",
                     fontsize=9, color=INK)
        fig.tight_layout()
        p = os.path.join(qdir, f"track_length_hist_{ds}.png"); fig.savefig(p, dpi=110); plt.close(fig); written.append(p)

        # ---- 2. linked fraction vs time -------------------------------------------------
        fig, axs = _panel_grid(len(wells))
        for ax, w in zip(axs, wells):
            fields = sorted(fr[fr.well == w].field.unique())
            st = _field_series(fields)
            for f in fields:
                d = fr[(fr.well == w) & (fr.field == f)]
                ax.plot(d.time_h, d.linked_fraction, color=st[f]["color"], lw=st[f]["lw"],
                        alpha=st[f]["alpha"], label=st[f]["label"])
                c = d[d.confluent.astype(bool)]
                if len(c):
                    ax.scatter(c.time_h, c.linked_fraction, s=8, color=st[f]["color"], marker="x")
            ax.set_ylim(0.5, 1.0)
            ax.axhline(lc_thr, color=INK2, lw=0.8, ls="--")
            _style(ax)
            ax.set_title(f"{ds} {w} ({samples.get((ds, w), '?')})", fontsize=8, color=INK)
            ax.set_xlabel("time (h)", fontsize=7, color=INK2)
            ax.set_ylabel("linked fraction", fontsize=7, color=INK2)
            if len(fields) <= 3:
                ax.legend(fontsize=6, frameon=False, loc="lower left")
        fig.suptitle(f"{ds}: fraction of cells continuing a track (continue+gap) per frame; "
                     f"x = frames with confluency > {conf_flag}; dashed = low-continuity threshold {lc_thr}",
                     fontsize=9, color=INK)
        fig.tight_layout()
        p = os.path.join(qdir, f"linked_fraction_vs_time_{ds}.png"); fig.savefig(p, dpi=110); plt.close(fig); written.append(p)

        # ---- 3. drift traces (cumulative y / x per well-field) -----------------------------
        wf = fr[["well", "field"]].drop_duplicates().values.tolist()
        wf.sort(key=lambda x: (int(x[0][1:]), x[1]))
        fig, axs = _panel_grid(len(wf), ncol=4)
        for ax, (w, f) in zip(axs, wf):
            d = fr[(fr.well == w) & (fr.field == f)]
            ax.plot(d.time_h, d.cum_drift_y, color=PALETTE[0], lw=1.4, label="cum. y")
            ax.plot(d.time_h, d.cum_drift_x, color=PALETTE[1], lw=1.4, label="cum. x")
            ax.vlines(d.time_h, 0, np.hypot(d.drift_y, d.drift_x), color="#8a8984", lw=0.8, label="|per-frame|")
            _style(ax)
            ax.set_title(f"{ds} {w} f{f:02d}", fontsize=8, color=INK)
            ax.set_xlabel("time (h)", fontsize=7, color=INK2)
            ax.set_ylabel("drift (px)", fontsize=7, color=INK2)
            ax.legend(fontsize=6, frameon=False)
        fig.suptitle(f"{ds}: stage/content drift from mask phase correlation (1 px = 0.19 um)", fontsize=9, color=INK)
        fig.tight_layout()
        p = os.path.join(qdir, f"drift_traces_{ds}.png"); fig.savefig(p, dpi=110); plt.close(fig); written.append(p)

        # ---- 4. split / bud counts vs time --------------------------------------------------
        fig, axs = _panel_grid(len(wells))
        for ax, w in zip(axs, wells):
            d = fr[fr.well == w].groupby("timepoint").agg(time_h=("time_h", "mean"), n_split=("n_split", "sum"),
                                                          n_bud=("n_bud", "sum"), n_cells=("n_cells", "sum"),
                                                          n_start=("n_start", "sum"))
            d = d.iloc[1:]
            with np.errstate(invalid="ignore", divide="ignore"):
                ax.plot(d.time_h, 100 * d.n_split / d.n_cells, color=PALETTE[0], lw=1.2, label="split")
                ax.plot(d.time_h, 100 * d.n_bud / d.n_cells, color=PALETTE[1], lw=1.2, label="bud")
                ax.plot(d.time_h, 100 * d.n_start / d.n_cells, color=PALETTE[2], lw=1.0, label="start")
            _style(ax)
            ax.set_title(f"{ds} {w} ({samples.get((ds, w), '?')}) - fields summed", fontsize=8, color=INK)
            ax.set_xlabel("time (h)", fontsize=7, color=INK2)
            ax.set_ylabel("events per 100 cells", fontsize=7, color=INK2)
            ax.legend(fontsize=6, frameon=False)
        fig.suptitle(f"{ds}: new-track events per frame (split/bud = candidate division-like events)", fontsize=9, color=INK)
        fig.tight_layout()
        p = os.path.join(qdir, f"split_bud_vs_time_{ds}.png"); fig.savefig(p, dpi=110); plt.close(fig); written.append(p)

    # ---- 5. linked fraction vs confluency (all datasets) --------------------------------------
    if tables:
        fig, axs = plt.subplots(1, 3, figsize=(15, 3.8))
        bins = np.array(cfg["tracking"]["qc_confluency_bins"], float)
        tex_bins = np.array([0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 1.0])
        for i, (ds, (q, fr)) in enumerate(tables.items()):
            fr = fr[(fr.status == "ok") & fr.linked_fraction.notna()]
            if "unseg_texture_frac" in fr and fr.unseg_texture_frac.notna().any():
                # missed-cell proxy from 10_segmentation_qc.py: textured BF far from any mask
                ft = fr[fr.unseg_texture_frac.notna()]
                axs[2].scatter(ft.unseg_texture_frac, ft.linked_fraction, s=6, alpha=0.35, color=PALETTE[i],
                               edgecolors="none", label=ds)
                tm, tl = [], []
                for a, b in zip(tex_bins[:-1], tex_bins[1:]):
                    x = ft[(ft.unseg_texture_frac > a) & (ft.unseg_texture_frac <= b)] if a > 0 else \
                        ft[ft.unseg_texture_frac <= b]
                    if len(x) >= 3:
                        tm.append(np.sqrt(max(a, 0.003) * b))
                        tl.append((x.n_continue + x.n_gap).sum() / x.n_cells.sum())
                axs[2].plot(tm, tl, color=PALETTE[i], lw=2, marker="o", ms=5)
            axs[0].scatter(fr.confluency, fr.linked_fraction, s=6, alpha=0.35, color=PALETTE[i], label=ds,
                           edgecolors="none")
            mids, med, sr = [], [], []
            for a, b in zip(bins[:-1], bins[1:]):
                x = fr[(fr.confluency > a) & (fr.confluency <= b)]
                if len(x) >= 3:
                    mids.append((a + b) / 2)
                    med.append((x.n_continue + x.n_gap).sum() / x.n_cells.sum())
                    sr.append(100 * (x.n_start.sum()) / x.n_cells.sum())
            axs[0].plot(mids, med, color=PALETTE[i], lw=2, marker="o", ms=5)
            axs[1].plot(mids, sr, color=PALETTE[i], lw=2, marker="o", ms=5, label=ds)
        for ax in axs[:2]:
            ax.axvline(conf_flag, color=INK2, lw=0.8, ls="--")
            ax.set_xlabel("frame confluency (mask-covered fraction)", fontsize=8, color=INK2)
        for ax in axs:
            _style(ax)
            ax.legend(fontsize=7, frameon=False)
        axs[2].set_xscale("symlog", linthresh=0.01)
        axs[2].set_xlabel("unsegmented BF texture fraction (segmentation QC missed-cell proxy)", fontsize=8, color=INK2)
        axs[2].set_ylabel("linked fraction", fontsize=8, color=INK2)
        axs[2].set_title("continuity vs missed cells (not seen by mask confluency)", fontsize=9, color=INK)
        axs[0].set_ylabel("linked fraction (dots = frames, line = pooled bin)", fontsize=8, color=INK2)
        axs[1].set_ylabel("unexplained starts per 100 cells", fontsize=8, color=INK2)
        axs[0].set_title("tracking continuity vs confluency", fontsize=9, color=INK)
        axs[1].set_title("track-start rate vs confluency (pooled bins)", fontsize=9, color=INK)
        fig.tight_layout()
        p = os.path.join(qdir, "linked_fraction_vs_confluency.png"); fig.savefig(p, dpi=110); plt.close(fig)
        written.append(p)
    return written


def _track_color(n):
    import colorsys
    h = (n * 0.61803398875) % 1.0
    return colorsys.hsv_to_rgb(h, 0.85, 1.0)


def make_overlay(cfg, ds, well, field, t_start, root=None, crop=None):
    """BF + mask outlines coloured by track + track number, for consecutive frames."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from skimage.segmentation import find_boundaries
    tc = cfg["tracking"]
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    p = os.path.join(base, ds, f"{fkey(well, field)}_tracks.parquet")
    if not os.path.exists(p):
        return None
    tr = pd.read_parquet(p, columns=["timepoint", "label", "track_id", "link_type", "centroid_y", "centroid_x"])
    tps = sorted(tr.timepoint.unique())
    if t_start not in tps:
        t_start = min(tps, key=lambda t: abs(t - t_start))
    i0 = tps.index(t_start)
    nfr = int(tc["overlay_n_frames"])
    sel = tps[i0:i0 + nfr]
    if len(sel) < nfr:
        sel = tps[-nfr:]
    S = int(tc["overlay_crop_px"])
    H = int(cfg["image_size_px"])
    if crop is None:   # densest S x S window (on the first frame), stepping S/4
        d0 = tr[tr.timepoint == sel[0]]
        best, crop = -1, (0, 0)
        for y in range(0, H - S + 1, S // 4):
            for x in range(0, H - S + 1, S // 4):
                n = ((d0.centroid_y >= y) & (d0.centroid_y < y + S) & (d0.centroid_x >= x) & (d0.centroid_x < x + S)).sum()
                if n > best:
                    best, crop = n, (y, x)
    y0, x0 = crop
    fig, axs = plt.subplots(1, len(sel), figsize=(6.2 * len(sel), 6.6))
    axs = np.atleast_1d(axs)
    for ax, t in zip(axs, sel):
        bf = common.read_channel(cfg, ds, well, field, "bf", t).astype(np.float32)[y0:y0 + S, x0:x0 + S]
        m = common.read_mask(cfg, ds, well, field, t)[y0:y0 + S, x0:x0 + S]
        lo, hi = np.percentile(bf, [1, 99.5])
        rgb = np.clip((bf - lo) / max(hi - lo, 1), 0, 1)[..., None].repeat(3, 2) * 0.85
        d = tr[tr.timepoint == t].set_index("label")
        b = find_boundaries(m, mode="inner")
        lb = m[b]
        cols = np.zeros((len(lb), 3))
        for l in np.unique(lb):
            if l in d.index:
                cols[lb == l] = _track_color(int(d.at[l, "track_id"][-5:]))
        rgb[b] = cols
        ax.imshow(rgb, interpolation="nearest")
        dd = d[(d.centroid_y >= y0) & (d.centroid_y < y0 + S) & (d.centroid_x >= x0) & (d.centroid_x < x0 + S)]
        for l, r in dd.iterrows():
            n = int(r.track_id[-5:])
            new = r.link_type in ("start", "bud", "split")
            pre = {"start": "+", "bud": "b", "split": "s", "gap": "g"}.get(r.link_type, "")
            ax.text(r.centroid_x - x0, r.centroid_y - y0, f"{pre}{n}", fontsize=6.5, ha="center", va="center",
                    color="black" if new else "white", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.1", fc=_track_color(n) if new else "none", ec="none",
                              alpha=0.85 if new else 0))
        ax.set_title(f"{ds} {well} f{int(field):02d}  t={t}  (crop y{y0}:{y0 + S}, x{x0}:{x0 + S})", fontsize=9)
        ax.axis("off")
    fig.suptitle("Track numbers (T#####) on BF; outline colour = track. Filled label = new track this frame "
                 "(+ start, b bud, s split); g = gap-closed link", fontsize=9)
    fig.tight_layout()
    qdir = common.out_path(cfg, "10_qc", "tracking") if not root else os.path.join(root, "qc")
    os.makedirs(qdir, exist_ok=True)
    out = os.path.join(qdir, f"overlay_{ds}_{well}_f{int(field):02d}_t{sel[0]:03d}-{sel[-1]:03d}.png")
    fig.savefig(out, dpi=100)
    plt.close(fig)
    return out


def make_event_gallery(cfg, ds, well, field, root=None):
    """Random (seeded) split / bud events, high vs low parent_confidence:
    crops at t-1, t, t+1 with the candidate parent (yellow) and child (cyan)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from skimage.segmentation import find_boundaries
    tc = cfg["tracking"]
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    k = fkey(well, field)
    pe, pt = (os.path.join(base, ds, f"{k}_{x}.parquet") for x in ("events", "tracks"))
    if not (os.path.exists(pe) and os.path.exists(pt)):
        return None
    ev = pd.read_parquet(pe)
    tr = pd.read_parquet(pt, columns=["timepoint", "label", "track_id"])
    tps = sorted(tr.timepoint.unique())
    cmin = float(tc["division_min_parent_confidence"])
    npc = int(tc["gallery_n_per_class"])
    rng = np.random.default_rng(int(tc["gallery_seed"]))
    classes = []
    for et in ("split", "bud"):
        e = ev[(ev.event_type == et) & ev.parent_track_id.notna()]
        for name, sub in ((f"{et} conf>={cmin}", e[e.parent_confidence >= cmin]),
                          (f"{et} conf<{cmin}", e[e.parent_confidence < cmin])):
            if len(sub):
                classes.append((name, sub.iloc[rng.choice(len(sub), min(npc, len(sub)), replace=False)]))
    if not classes:
        return None
    S = int(tc["gallery_crop_px"])
    H = int(cfg["image_size_px"])
    nrow = sum(len(s) for _, s in classes)
    fig, axs = plt.subplots(nrow, 3, figsize=(6.3, 2.15 * nrow), squeeze=False)
    cache = {}

    def get(t, what):
        if (t, what) not in cache:
            cache[(t, what)] = (common.read_mask(cfg, ds, well, field, t) if what == "m"
                                else common.read_channel(cfg, ds, well, field, "bf", t).astype(np.float32))
            if len(cache) > 12:
                cache.pop(next(iter(cache)))
        return cache[(t, what)]

    row = 0
    for name, sub in classes:
        for e in sub.itertuples():
            i = tps.index(e.timepoint)
            show = [tps[j] if 0 <= j < len(tps) else None for j in (i - 1, i, i + 1)]
            ch = tr[(tr.track_id == e.track_id) & (tr.timepoint == e.timepoint)].iloc[0]
            m0 = get(e.timepoint, "m")
            cy, cx = ndi.center_of_mass(m0 == ch.label)
            y0 = int(np.clip(cy - S / 2, 0, H - S)); x0 = int(np.clip(cx - S / 2, 0, H - S))
            for j, t in enumerate(show):
                ax = axs[row, j]
                ax.axis("off")
                if t is None:
                    continue
                bf = get(t, "b")[y0:y0 + S, x0:x0 + S]
                m = get(t, "m")[y0:y0 + S, x0:x0 + S]
                lo, hi = np.percentile(bf, [1, 99.5])
                rgb = np.clip((bf - lo) / max(hi - lo, 1), 0, 1)[..., None].repeat(3, 2) * 0.85
                d = tr[tr.timepoint == t]
                lab_of = dict(zip(d.track_id, d.label))
                rgb[find_boundaries(m, mode="inner")] = (0.55, 0.55, 0.55)
                for tid_, col in ((e.parent_track_id, (1.0, 0.85, 0.0)), (e.track_id, (0.0, 0.9, 1.0))):
                    if tid_ in lab_of:
                        rgb[find_boundaries(m == lab_of[tid_], mode="inner")] = col
                ax.imshow(rgb, interpolation="nearest")
                ax.set_title(f"t={t}" + (f"  {name}  conf={e.parent_confidence:.2f}" if j == 1 else ""),
                             fontsize=6.5)
            row += 1
    fig.suptitle(f"{ds} {well} f{int(field):02d}: candidate parent (yellow) and new child track (cyan)",
                 fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_figheight()))   # keep the title clear of row 1
    qdir = common.out_path(cfg, "10_qc", "tracking") if not root else os.path.join(root, "qc")
    os.makedirs(qdir, exist_ok=True)
    out = os.path.join(qdir, f"event_gallery_{ds}_{well}_f{int(field):02d}.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    return out


# ----------------------------------------------------------------------------
# fluorescence-continuity validation of links (QC only, --fl-check)
# ----------------------------------------------------------------------------
# Expression of the FP reporter differs strongly between neighbouring cells (mixed
# expressing / non-expressing populations) but changes little within one cell in
# 15 min, so a link that jumps to another cell often shows a > fold-change in mean
# background-corrected fluorescence. For every continue / gap link whose t-1 cell is
# clearly expressing we compare its intensity ratio with that of a DECOY: the nearest
# other cell at t to the drift-corrected t-1 position (what a wrong link would most
# likely pick). If a fraction w of links were wrong (behaving like decoys) and true
# links jumped with rate j0 >= 0, jump_link = (1-w) j0 + w jump_decoy, so
# w <= jump_link / jump_decoy (upper bound; true-cell changes are counted as errors).
def frame_intensities(cfg, ds, well, field, tps):
    """Per (timepoint, label): mean background-corrected quant-channel intensity and frame noise SD."""
    fc = cfg["tracking"]["flcheck"]
    dil = int(fc["bg_exclude_dilation_px"])
    role = cfg["quant_channel_role"]
    out = []
    for t in tps:
        lab = common.read_mask(cfg, ds, well, field, t)
        im = common.read_channel(cfg, ds, well, field, role, t).astype(np.float32)
        near = ndi.binary_dilation(lab > 0, iterations=dil) if dil > 0 else lab > 0
        bgpx = im[~near]
        if bgpx.size < int(fc["min_bg_pixels"]):
            continue
        bg = float(np.median(bgpx))
        sd = float(1.4826 * np.median(np.abs(bgpx - bg)))
        flat = lab.ravel().astype(np.int64)
        n = int(flat.max())
        area = np.bincount(flat, minlength=n + 1)
        tot = np.bincount(flat, weights=im.ravel().astype(np.float64), minlength=n + 1)
        labs = np.nonzero(area[1:])[0] + 1
        out.append(pd.DataFrame(dict(timepoint=int(t), label=labs.astype(np.int32),
                                     mean_bc=tot[labs] / area[labs] - bg, noise_sd=max(sd, 1e-6))))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["timepoint", "label", "mean_bc", "noise_sd"])


def fl_identity_pairs(cfg, ds, well, field, root=None, intens=None):
    """Returns (pairs DataFrame, intensity table). pairs: one row per tested link."""
    from scipy.spatial import cKDTree
    fc = cfg["tracking"]["flcheck"]
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    p = os.path.join(base, ds, f"{fkey(well, field)}_tracks.parquet")
    if not os.path.exists(p):
        return None, intens
    import pyarrow.parquet as pq
    want = ["timepoint", "label", "track_id", "link_type", "link_iou", "disp_px", "centroid_y", "centroid_x",
            "cum_drift_y", "cum_drift_x", "frame_confluency", "frame_low_continuity"]
    have = set(pq.read_schema(p).names)
    tr = pd.read_parquet(p, columns=[c for c in want if c in have])
    if "frame_low_continuity" not in tr:                  # outputs of script version < 1.1
        tr["frame_low_continuity"] = False
    if intens is None:
        intens = frame_intensities(cfg, ds, well, field, sorted(tr.timepoint.unique()))
    tr = tr.merge(intens, on=["timepoint", "label"], how="left")
    s = tr.sort_values(["track_id", "timepoint"]).reset_index(drop=True)
    prev = s.groupby("track_id")[["timepoint", "label", "centroid_y", "centroid_x", "cum_drift_y", "cum_drift_x",
                                  "mean_bc", "noise_sd"]].shift(1)
    lk = s.link_type.isin(["continue", "gap"]).to_numpy() & prev.timepoint.notna().to_numpy()
    a, b = prev[lk].reset_index(drop=True), s[lk].reset_index(drop=True)
    tested = (a.mean_bc > float(fc["min_snr"]) * a.noise_sd).to_numpy()
    a, b = a[tested].reset_index(drop=True), b[tested].reset_index(drop=True)
    if not len(a):
        return pd.DataFrame(), intens
    py = (a.centroid_y + (b.cum_drift_y - a.cum_drift_y)).to_numpy()
    px = (a.centroid_x + (b.cum_drift_x - a.cum_drift_x)).to_numpy()
    dec = np.full(len(a), np.nan)
    ddist = np.full(len(a), np.nan)
    by_t = {t: g for t, g in tr.groupby("timepoint")}
    for t, idx in pd.Series(np.arange(len(b))).groupby(b.timepoint.to_numpy()):
        g = by_t[t]
        if len(g) < 2:
            continue
        tree = cKDTree(np.c_[g.centroid_y.to_numpy(), g.centroid_x.to_numpy()])
        ii = idx.to_numpy()
        dd, jj = tree.query(np.c_[py[ii], px[ii]], k=2)
        glab = g.label.to_numpy()
        gm = g.mean_bc.to_numpy()
        pick = np.where(glab[jj[:, 0]] == b.label.to_numpy()[ii], 1, 0)       # nearest cell that is NOT the linked one
        dec[ii] = gm[jj[np.arange(len(ii)), pick]]
        ddist[ii] = dd[np.arange(len(ii)), pick]
    floor = a.noise_sd.to_numpy()
    ref = a.mean_bc.to_numpy()
    lr_link = np.log2(np.maximum(b.mean_bc.to_numpy(), floor) / ref)
    lr_dec = np.log2(np.maximum(dec, floor) / ref)
    thr = np.log2(float(fc["fold"]))
    return pd.DataFrame(dict(
        dataset=ds, well=well, field=int(field), timepoint=b.timepoint.to_numpy(), link_type=b.link_type.to_numpy(),
        link_iou=b.link_iou.to_numpy(), disp_px=b.disp_px.to_numpy(), confluency=b.frame_confluency.to_numpy(), low_continuity=b.frame_low_continuity.to_numpy(),
        ref_snr=ref / floor, log2_ratio_link=lr_link, log2_ratio_decoy=lr_dec, decoy_dist_px=ddist,
        jump_link=np.abs(lr_link) > thr, jump_decoy=np.abs(lr_dec) > thr)), intens


def fl_identity_summary(pairs, conf_bins):
    """Long table: jump rates of links vs decoys and the wrong-link upper bound per subset."""
    rows = []

    def add(key, sub, name):
        d = sub[np.isfinite(sub.log2_ratio_decoy)]
        if not len(d):
            return
        jl, jd = float(d.jump_link.mean()), float(d.jump_decoy.mean())
        rows.append(dict(**key, subset=name, n_links_tested=int(len(d)), jump_rate_link=jl, jump_rate_decoy=jd,
                         median_abs_log2_link=float(np.median(np.abs(d.log2_ratio_link))),
                         median_abs_log2_decoy=float(np.median(np.abs(d.log2_ratio_decoy))),
                         wrong_link_upper_bound=(min(1.0, jl / jd) if jd > 0 else np.nan)))

    for (ds, w, f), g in pairs.groupby(["dataset", "well", "field"], sort=False):
        key = dict(dataset=ds, well=w, field=int(f))
        add(key, g, "all")
        for lt in ("continue", "gap"):
            add(key, g[g.link_type == lt], lt)
        for lo, hi in zip(conf_bins[:-1], conf_bins[1:]):
            add(key, g[(g.confluency > lo) & (g.confluency <= hi)], f"confluency_{lo:g}-{hi:g}")
        add(key, g[g.low_continuity.astype(bool)], "low_continuity_frames")
    for ds, g in pairs.groupby("dataset", sort=False):
        key = dict(dataset=ds, well="pooled", field=0)
        add(key, g, "all")
        for lt in ("continue", "gap"):
            add(key, g[g.link_type == lt], lt)
        for lo, hi in zip(conf_bins[:-1], conf_bins[1:]):
            add(key, g[(g.confluency > lo) & (g.confluency <= hi)], f"confluency_{lo:g}-{hi:g}")
        add(key, g[g.low_continuity.astype(bool)], "low_continuity_frames")
    return pd.DataFrame(rows)


def run_fl_check(cfg, datasets, root=None, wells=None, fields=None, logger=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fc = cfg["tracking"]["flcheck"]
    base = root or os.path.join(cfg["output_dir"], "03_tracking")
    allp = []
    for ds in datasets:
        for w in fc["wells"].get(ds, []):
            if wells and w not in wells:
                continue
            for f in fc["fields"]:
                if fields and int(f) not in fields:
                    continue
                t0 = time.time()
                pr, _ = fl_identity_pairs(cfg, ds, w, int(f), root)
                if pr is None or not len(pr):
                    continue
                allp.append(pr)
                if logger:
                    logger.info(f"fl-check {ds} {fkey(w, f)}: {len(pr)} tested links, jump link "
                                f"{pr.jump_link.mean():.3f} vs decoy {pr.jump_decoy.mean():.3f} ({time.time() - t0:.1f} s)")
    if not allp:
        return None
    pairs = pd.concat(allp, ignore_index=True)
    conf_bins = [float(x) for x in fc["confluency_bins"]]
    summ = fl_identity_summary(pairs, conf_bins)
    atomic_csv(summ, os.path.join(base, "tracking_fl_identity.csv"))
    # ---- figure ---------------------------------------------------------------------
    qdir = common.out_path(cfg, "10_qc", "tracking") if not root else os.path.join(root, "qc")
    os.makedirs(qdir, exist_ok=True)
    dss = list(pairs.dataset.unique())
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    bins = np.linspace(-4, 4, 81)
    for i, ds in enumerate(dss):
        d = pairs[pairs.dataset == ds]
        axs[0].hist(d.log2_ratio_link, bins=bins, histtype="step", color=PALETTE[i], lw=1.6, density=True,
                    label=f"{ds} links (n={len(d)})")
        axs[0].hist(d.log2_ratio_decoy.dropna(), bins=bins, histtype="step", color=PALETTE[i], lw=1.0, ls="--",
                    density=True, label=f"{ds} nearest-neighbour decoys")
        s = summ[(summ.dataset == ds) & (summ.well != "pooled")]
        for j, sub in enumerate(("continue", "gap")):
            x = s[s.subset == sub]
            axs[1].scatter(np.arange(len(x)) + 0.15 * j + 0.3 * i, x.wrong_link_upper_bound, s=16,
                           color=PALETTE[i], marker="o" if sub == "continue" else "^",
                           label=f"{ds} {sub}")
        pc = summ[(summ.dataset == ds) & (summ.well == "pooled") & summ.subset.str.startswith("confluency_")]
        mids = [np.mean([float(v) for v in x.split("_")[1].split("-")]) for x in pc.subset]
        axs[2].plot(mids, pc.jump_rate_link, color=PALETTE[i], marker="o", lw=1.6, label=f"{ds} links")
        axs[2].plot(mids, pc.jump_rate_decoy, color=PALETTE[i], marker="s", lw=1.0, ls="--", label=f"{ds} decoys")
    thr = np.log2(float(fc["fold"]))
    axs[0].axvline(-thr, color=INK2, lw=0.8, ls=":")
    axs[0].axvline(thr, color=INK2, lw=0.8, ls=":")
    axs[0].set_xlabel("log2(mean_bc at t / mean_bc at t-1)", fontsize=8, color=INK2)
    axs[0].set_title("intensity continuity: linked cell vs decoy", fontsize=9, color=INK)
    axs[1].set_xlabel("well-field (flcheck wells x fields, in config order)", fontsize=8, color=INK2)
    axs[1].set_ylabel("wrong-link upper bound (jump_link / jump_decoy)", fontsize=8, color=INK2)
    axs[1].set_title("per well-field upper bound on wrong links", fontsize=9, color=INK)
    axs[2].axvline(float(cfg["qc"]["confluency_flag"]), color=INK2, lw=0.8, ls="--")
    axs[2].set_xlabel("frame confluency (bin centre)", fontsize=8, color=INK2)
    axs[2].set_ylabel(f"fraction |fold change| > {float(fc['fold']):g}", fontsize=8, color=INK2)
    axs[2].set_title("intensity jumps vs confluency (pooled)", fontsize=9, color=INK)
    for ax in axs:
        _style(ax)
        ax.legend(fontsize=6, frameon=False)
    fig.suptitle(f"Fluorescence-continuity check of links (t-1 cell mean_bc > {fc['min_snr']} x bg noise; "
                 f"quant channel {cfg['quant_channel_role']})", fontsize=9, color=INK)
    fig.tight_layout()
    out = os.path.join(qdir, "fl_identity_check.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    if logger:
        logger.info(f"fl-check table {os.path.join(base, 'tracking_fl_identity.csv')}; figure {out}")
    return summ


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def _apply_sets(cfg, sets):
    for s in sets or []:
        k, v = s.split("=", 1)
        d = cfg
        ks = k.split(".")
        for kk in ks[:-1]:
            d = d[kk]
        import yaml
        d[ks[-1]] = yaml.safe_load(v)
    return cfg


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--datasets", nargs="+", default=None)
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--pilot", action="store_true", help="pilot wells, fields 1 and 5")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="track well-fields whose masks are not all present (missing = gaps)")
    ap.add_argument("--workers", type=int, default=None, help="processes (default config tracking.n_workers)")
    ap.add_argument("--qc-only", action="store_true", help="only rebuild QC tables and figures")
    ap.add_argument("--no-figures", action="store_true")
    ap.add_argument("--fl-check", action="store_true",
                    help="fluorescence-continuity validation of links for tracking.flcheck wells (QC only)")
    ap.add_argument("--overlays", nargs="*", default=None,
                    help="DS:WELL:FIELD:T entries (default config tracking.qc_overlays)")
    ap.add_argument("--set", nargs="*", default=None, help="dev: override config, e.g. tracking.min_iou_link=0.3")
    ap.add_argument("--out-root", default=None, help="dev: write tracking outputs + QC here instead of OUTPUT_DIR")
    ap.add_argument("--drop-tps", default="", help="dev: comma list of timepoints treated as missing (gap test)")
    a = ap.parse_args()

    cfg = _apply_sets(common.load_config(a.config), a.set)
    lg = common.get_logger(SCRIPT, cfg) if not a.out_root else common.get_logger(SCRIPT + "_dev")
    tc = cfg["tracking"]
    datasets = a.datasets or ["GFP", "RFP"]
    opts = dict(overwrite=a.overwrite, allow_incomplete=a.allow_incomplete, out_root=a.out_root,
                drop_tps=tuple(int(x) for x in a.drop_tps.split(",") if x.strip()))
    jobs = []
    if not a.qc_only:
        for ds in datasets:
            if a.wells:
                wells = [w for w in a.wells if w[0] == common.ROW_LETTERS[cfg["datasets"][ds]["plate_row"] - 1]]
            elif a.pilot:
                wells = PILOT_WELLS[ds]
            else:
                wells = [common.well_name(cfg["datasets"][ds]["plate_row"], c) for c in range(1, 25)]
            fields = a.fields or (PILOT_FIELDS if a.pilot else list(range(1, 10)))
            for w in wells:
                for f in fields:
                    jobs.append((cfg, ds, w, f, opts))
        lg.info(f"{len(jobs)} well-field jobs; config hash {tracking_cfg_hash(tc)}; "
                f"G={tc['gap_closing_frames']} min_iou={tc['min_iou_link']} max_disp={tc['max_centroid_disp_px']}")
        nw = int(a.workers or tc.get("n_workers", 1))
        if nw > 1 and len(jobs) > 1:
            import multiprocessing as mp
            with mp.get_context("spawn").Pool(nw, maxtasksperchild=4) as pool:
                for _ in pool.imap_unordered(run_one, jobs):
                    pass
        else:
            for j in jobs:
                run_one(j)
    tables = rebuild_tables(cfg, datasets, a.out_root)
    for ds, (q, _) in tables.items():
        lg.info(f"tracking_qc_{ds}.csv: {len(q)} well-fields")
    if not a.no_figures and tables:
        for p in make_figures(cfg, tables, a.out_root):
            lg.info(f"figure {p}")
        ov = a.overlays if a.overlays is not None else tc.get("qc_overlays", [])
        for s in ov:
            ds, w, f, t = s.split(":")
            if ds not in datasets:
                continue
            p = make_overlay(cfg, ds, w, int(f), int(t), a.out_root)
            lg.info(f"overlay {p}" if p else f"overlay {s}: no tracks yet")
            p = make_event_gallery(cfg, ds, w, int(f), a.out_root)
            lg.info(f"event gallery {p}" if p else f"event gallery {s}: no events")
    if a.fl_check:
        run_fl_check(cfg, datasets, a.out_root, a.wells, a.fields, lg)


if __name__ == "__main__":
    main()
