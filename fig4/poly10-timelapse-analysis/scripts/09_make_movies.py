#!/usr/bin/env python
"""09_make_movies.py — QC / representative time-lapse movies (PIPELINE_SPEC.md §5.4).

For each selection (dataset, well, field, crop) renders an MP4 (H.264, yuv420p) over all usable
timepoints of that field.  Each movie frame = header + 3 side-by-side panels of the same crop:
  (1) raw quant fluorescence (fl_low role), FIXED display range per movie (percentiles of the crop
      pooled over sampled frames; optional gamma) -> intensity changes over time stay visible;
  (2) the same + cell outlines (02_segmentation masks), track IDs at cell centroids (03_tracking;
      outline/ID colour hashed from track_id) and focus/punctum contours (foci.detect with
      cfg foci.primary_method and cfg foci[method] params);
  (3) bright-field (bf role) + outlines.
Header: dataset, well, sample, field, timepoint, time (h), n cells, reliable-window flag; frames
outside the segmentation reliable window get a RED header "OUTSIDE reliable segmentation window".

DISPLAY ONLY: foci here use a simple field background (median of non-cell px farther than
background.ring_outer_px from any cell) instead of the per-cell annulus of 04_extract_features,
so contours can differ slightly from the quantitative foci features.

Selections: --selection CSV, else 09_movies/movie_selection.csv (columns dataset, well, field,
crop_y, crop_x, crop_size, category, reason; empty crop_y/crop_x -> automatic crop), else
cfg movies.default_selection with the automatic crop rule (cfg movies comments), recorded in
09_movies/movie_selection_default.csv.

Outputs (09_movies/):
  {category}__{DS}_{well}_f{FF}_y{Y}_x{X}_s{S}.mp4   movie
  {same}.md                                           caption (what is shown + selection reason)
  stills/{same}_panel2_{n}tp.png, _panel1_{n}tp.png   montages of n evenly spaced timepoints
  movies_index.csv                                    one row per rendered movie (merged, atomic)

Usage (analysis env):
  python 09_make_movies.py                               # all selections, skip finished movies
  python 09_make_movies.py --wells B17 --max-frames 6 --out-dir path/to/movies_test
  python 09_make_movies.py --selection my_picks.csv --overwrite
"""
import os
import sys
import time
import argparse
import colorsys

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402
import foci  # noqa: E402

os.environ.setdefault("OPENCV_LOG_LEVEL", "ERROR")
import cv2  # noqa: E402

SCRIPT = "09_make_movies"
SEL_COLS = ["dataset", "well", "field", "crop_y", "crop_x", "crop_size", "category", "reason"]
FONT = cv2.FONT_HERSHEY_SIMPLEX


# ----------------------------------------------------------------------------- small helpers
def atomic_write_text(path, text):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def atomic_write_csv(df, path):
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def atomic_write_png(path, rgb):
    tmp = path[:-4] + ".tmp.png"
    if not cv2.imwrite(tmp, cv2.cvtColor(rgb, cv2.COLOR_RGB2BGR)):
        raise IOError(f"cv2.imwrite failed: {tmp}")
    os.replace(tmp, path)


def sample_display(cfg, ds, well):
    s = ac.sample_table(cfg)
    r = s[(s.dataset == ds) & (s.well == well)]
    if r.empty:
        return "?"
    name, role = r["sample"].iloc[0], r["sample_role"].iloc[0]
    return f"Poly10{name}" if role == "polyX" else name


def track_num(tid):
    try:
        return int(str(tid).rsplit("T", 1)[1])
    except (IndexError, ValueError):
        return None


def track_color(n):
    """Deterministic colour per track number; hues restricted to yellow..blue so that it never
    looks like the magenta foci contours or the red warning header."""
    h = 0.12 + 0.50 * ((n * 0.6180339887) % 1.0)
    s = 0.55 + 0.45 * (((n * 0.37) % 1.0))
    r, g, b = colorsys.hsv_to_rgb(h, s, 1.0)
    return (int(r * 255), int(g * 255), int(b * 255))


def to_display(a, lo, hi, gamma):
    x = (np.asarray(a, np.float32) - lo) / max(hi - lo, 1e-6)
    np.clip(x, 0, 1, out=x)
    if gamma != 1.0:
        x **= gamma
    g = (x * 255 + 0.5).astype(np.uint8)
    return np.dstack([g, g, g])


def upscale(a, s):
    if s == 1:
        return a
    return np.repeat(np.repeat(a, s, axis=0), s, axis=1)


def inner_boundary(L):
    """Pixels of a label image whose 4-neighbour has a different label (inside labels only)."""
    b = np.zeros(L.shape, bool)
    d = L[:-1, :] != L[1:, :]
    b[:-1, :] |= d
    b[1:, :] |= d
    d = L[:, :-1] != L[:, 1:]
    b[:, :-1] |= d
    b[:, 1:] |= d
    return b & (L > 0)


def outer_ring(F, width=1):
    """Ring of `width` px just OUTSIDE foreground F (4-connected), so the bright spot itself stays visible."""
    fg = F > 0
    if not fg.any():
        return fg
    return ndi.binary_dilation(fg, iterations=max(1, int(width))) & ~fg


def put_text(img, text, org, scale, color, thick=1, outline=True):
    if outline:
        cv2.putText(img, text, org, FONT, scale, (0, 0, 0), thick + 2, cv2.LINE_AA)
    cv2.putText(img, text, org, FONT, scale, color, thick, cv2.LINE_AA)


# ----------------------------------------------------------------------------- data access
_FT = {}


def frame_table(cfg, ds, well, field):
    if ds not in _FT:
        _FT[ds] = common.load_frame_times(cfg, ds)
    ft = _FT[ds]
    ft = ft[(ft.well == well) & (ft.field == int(field)) & ft.frame_usable]
    return ft.sort_values("timepoint")[["timepoint", "time_min"]].reset_index(drop=True)


def read_tracks(cfg, ds, well, field):
    p = os.path.join(cfg["output_dir"], "03_tracking", ds, f"{well}_f{int(field):02d}_tracks.parquet")
    if not os.path.exists(p):
        return None
    import pyarrow.parquet as pq
    have = pq.ParquetFile(p).schema_arrow.names
    cols = [c for c in ["timepoint", "label", "track_id", "centroid_y", "centroid_x", "in_reliable_window"]
            if c in have]
    return pd.read_parquet(p, columns=cols)


_REL = {}


def reliability_map(cfg, ds, well, field, tracks):
    """timepoint -> True/False (in segmentation reliable window); missing -> absent."""
    rel = {}
    if ds not in _REL:
        _REL[ds] = ac._reliability(cfg, ds)
    r = _REL[ds]
    if r is not None:
        r = r[(r.well == well) & (r.field == int(field))]
        rel.update({int(t): bool(v) for t, v in zip(r.timepoint, r.in_reliable_window)})
    if tracks is not None and "in_reliable_window" in tracks:
        g = tracks.dropna(subset=["in_reliable_window"]).groupby("timepoint")["in_reliable_window"].first()
        rel.update({int(t): bool(v) for t, v in g.items()})  # tracks table takes precedence
    return rel


def centroids_at(cfg, ds, well, field, tp, tracks):
    if tracks is not None and "centroid_y" in tracks:
        t = tracks[tracks.timepoint == tp]
        if len(t):
            return t["centroid_y"].to_numpy(), t["centroid_x"].to_numpy()
    m = common.read_mask(cfg, ds, well, field, tp)
    n = int(m.max()) + 1
    cnt = np.bincount(m.ravel(), minlength=n)
    yy, xx = np.indices(m.shape)
    cy = np.bincount(m.ravel(), yy.ravel(), n) / np.maximum(cnt, 1)
    cx = np.bincount(m.ravel(), xx.ravel(), n) / np.maximum(cnt, 1)
    keep = cnt > 0
    keep[0] = False
    return cy[keep], cx[keep]


def auto_crop(cfg, ds, well, field, crop_size, tracks, tps, rel, step):
    """Rule: middle reliable-window frame (median reliable timepoint; all usable frames if no window);
    crop_size window (step-px grid, inside the image) with the most cell centroids; ties -> nearest
    to the image centre.  Returns (crop_y, crop_x, timepoint_used, n_cells_in_crop)."""
    size = int(cfg["image_size_px"])
    rt = [t for t in tps if rel.get(int(t)) is True] or list(tps)
    tp = int(rt[len(rt) // 2])
    cy, cx = centroids_at(cfg, ds, well, field, tp, tracks)
    H = np.zeros((size + 1, size + 1), np.int64)
    iy = np.clip(np.floor(cy).astype(int), 0, size - 1)
    ix = np.clip(np.floor(cx).astype(int), 0, size - 1)
    np.add.at(H, (iy + 1, ix + 1), 1)
    S = H.cumsum(0).cumsum(1)
    pos = np.arange(0, size - crop_size + 1, step)
    if pos[-1] != size - crop_size:
        pos = np.append(pos, size - crop_size)
    Y, X = np.meshgrid(pos, pos, indexing="ij")
    cnt = S[Y + crop_size, X + crop_size] - S[Y, X + crop_size] - S[Y + crop_size, X] + S[Y, X]
    c0 = (size - crop_size) / 2.0
    dist = (Y - c0) ** 2 + (X - c0) ** 2
    best = np.lexsort((dist.ravel(), -cnt.ravel()))[0]
    return int(Y.ravel()[best]), int(X.ravel()[best]), tp, int(cnt.ravel()[best])


def field_background(fl, mask, cfg, prev):
    mcfg, bcfg = cfg["movies"], cfg["background"]
    dist = ndi.distance_transform_edt(mask == 0)
    for r in (bcfg["ring_outer_px"], bcfg["exclude_dilation_px"]):
        sel = dist > r
        if sel.sum() >= mcfg["foci_min_bg_pixels"]:
            return float(np.median(fl[sel])), f">{r}px"
    if prev is not None:
        return prev, "prev_frame"
    return float(np.percentile(fl, 1)), "p1_frame"


def detect_foci_crop(fl, mask, bg, crop_sl, method, params, margin):
    """foci.detect on the bbox of all cells touching the crop (+ margin). Returns focus labels of the crop."""
    ys, xs = crop_sl
    labs = np.unique(mask[ys, xs])
    labs = labs[labs > 0]
    if labs.size == 0:
        return np.zeros((ys.stop - ys.start, xs.stop - xs.start), np.int32)
    objs = ndi.find_objects(mask)
    y0, x0, y1, x1 = ys.start, xs.start, ys.stop, xs.stop
    for lb in labs:
        o = objs[lb - 1]
        if o is None:
            continue
        y0, y1 = min(y0, o[0].start), max(y1, o[0].stop)
        x0, x1 = min(x0, o[1].start), max(x1, o[1].stop)
    H, W = mask.shape
    y0, x0 = max(0, y0 - margin), max(0, x0 - margin)
    y1, x1 = min(H, y1 + margin), min(W, x1 + margin)
    sub_m = mask[y0:y1, x0:x1]
    sub_i = fl[y0:y1, x0:x1].astype(np.float32)
    bgv = np.full(int(sub_m.max()) + 1, bg, np.float64)
    F = foci.detect(sub_i, sub_m, bgv, method, params)
    return np.asarray(F)[ys.start - y0:ys.stop - y0, xs.start - x0:xs.stop - x0]


# ----------------------------------------------------------------------------- selections
def load_selection(cfg, args, log, movie_dir):
    # the data-driven selection always lives in OUTPUT_DIR/09_movies (also when --out-dir redirects outputs)
    path = args.selection or os.path.join(common.out_path(cfg, "09_movies"), "movie_selection.csv")
    if os.path.exists(path):
        sel = pd.read_csv(path, keep_default_na=True)
        missing = [c for c in ["dataset", "well", "field"] if c not in sel]
        if missing:
            raise SystemExit(f"selection {path} lacks columns {missing}")
        for c in SEL_COLS:
            if c not in sel:
                sel[c] = np.nan
        sel["category"] = sel["category"].fillna("selected").astype(str)
        sel["reason"] = sel["reason"].fillna("").astype(str)
        log.info(f"selection: {len(sel)} rows from {path}")
        return sel[SEL_COLS].copy(), path, False
    rows = [dict(r) for r in cfg["movies"]["default_selection"]]
    sel = pd.DataFrame(rows)
    for c in SEL_COLS:
        if c not in sel:
            sel[c] = np.nan
    log.info(f"selection: {path} not found -> {len(sel)} default pilot selections (movies.default_selection)")
    return sel[SEL_COLS].copy(), None, True


# ----------------------------------------------------------------------------- rendering
class Layout:
    def __init__(self, cfg, crop_h, crop_w):
        m = cfg["movies"]
        self.s = int(m["panel_scale"])
        self.pw, self.ph = crop_w * self.s, crop_h * self.s
        self.gap, self.hh, self.th = int(m["panel_gap_px"]), int(m["header_height_px"]), int(m["title_height_px"])
        w = 3 * self.pw + 2 * self.gap
        h = self.hh + self.th + self.ph
        self.W, self.H = int(np.ceil(w / 16) * 16), int(np.ceil(h / 16) * 16)  # yuv420p / macro blocks

    def x0(self, i):
        return i * (self.pw + self.gap)


def render_frame(lay, cfg, info, panels, titles):
    m = cfg["movies"]
    fr = np.full((lay.H, lay.W, 3), 24, np.uint8)
    rel = info["reliable"]
    if rel is False:
        fr[:lay.hh] = (150, 0, 0)
    elif rel is None:
        fr[:lay.hh] = (70, 70, 70)
    else:
        fr[:lay.hh] = (40, 40, 40)
    hs = float(m["header_font_scale"])
    put_text(fr, info["line1"], (8, int(lay.hh * 0.42)), hs, (255, 255, 255), 1, outline=False)
    put_text(fr, info["line2"], (8, int(lay.hh * 0.86)), hs, (255, 255, 255) if rel is not False else (255, 230, 120),
             1, outline=False)
    for i, (p, t) in enumerate(zip(panels, titles)):
        x = lay.x0(i)
        fr[lay.hh + lay.th:lay.hh + lay.th + lay.ph, x:x + lay.pw] = p
        put_text(fr, t, (x + 4, lay.hh + lay.th - 6), hs * 0.8, (220, 220, 220), 1, outline=False)
    return fr


def montage(tiles, labels, flags, title, cfg, ncol=3):
    """tiles: list of HxWx3 uint8; flags True/False/None = in reliable window."""
    m = cfg["movies"]
    hs = float(m["header_font_scale"])
    th, gap, top = 26, 6, 34
    h, w = tiles[0].shape[:2]
    nrow = int(np.ceil(len(tiles) / ncol))
    out = np.full((top + nrow * (th + h) + (nrow - 1) * gap, ncol * w + (ncol - 1) * gap, 3), 255, np.uint8)
    put_text(out, title, (6, top - 10), hs, (0, 0, 0), 1, outline=False)
    for k, (t, lab, fl) in enumerate(zip(tiles, labels, flags)):
        r, c = divmod(k, ncol)
        y, x = top + r * (th + h + gap), c * (w + gap)
        col = (0, 0, 0) if fl is not False else (200, 0, 0)
        put_text(out, lab + ("  [outside reliable window]" if fl is False else ""), (x + 2, y + th - 8),
                 hs * 0.85, col, 1, outline=False)
        out[y + th:y + th + h, x:x + w] = t
    return out


def render_movie(cfg, log, row, movie_dir, args):
    t_start = time.time()
    mc = cfg["movies"]
    ds, well, field = str(row["dataset"]), str(row["well"]), int(row["field"])
    size = int(cfg["image_size_px"])
    cs = int(row["crop_size"]) if pd.notna(row["crop_size"]) else int(mc["crop_size_px"])
    cs = min(cs, size)
    ft = frame_table(cfg, ds, well, field)
    if ft.empty:
        log.warning(f"{ds} {well} f{field}: no usable frames -> skipped")
        return None
    tracks = read_tracks(cfg, ds, well, field)
    if tracks is None:
        log.warning(f"{ds} {well} f{field}: no tracks parquet -> no track IDs / reliable flag from segqc only")
    tps_all = ft["timepoint"].astype(int).tolist()
    rel = reliability_map(cfg, ds, well, field, tracks)
    crop_rule = "given in selection"
    if pd.isna(row["crop_y"]) or pd.isna(row["crop_x"]):
        cy, cx, tp_c, n_c = auto_crop(cfg, ds, well, field, cs, tracks, tps_all, rel, int(mc["crop_search_step_px"]))
        crop_rule = (f"automatic: window with the most cell centroids ({n_c}) at timepoint {tp_c} "
                     f"(middle of the reliable segmentation window), 8-px grid, ties -> nearest image centre")
        row["crop_y"], row["crop_x"] = cy, cx
        log.info(f"{ds} {well} f{field}: auto crop y={cy} x={cx} size={cs} ({n_c} cells at tp {tp_c})")
    cy = int(np.clip(int(row["crop_y"]), 0, size - cs))
    cx = int(np.clip(int(row["crop_x"]), 0, size - cs))
    row["crop_y"], row["crop_x"], row["crop_size"] = cy, cx, cs
    crop_sl = (slice(cy, cy + cs), slice(cx, cx + cs))

    tps = tps_all
    if args.max_frames and args.max_frames < len(tps_all):
        idx = np.unique(np.linspace(0, len(tps_all) - 1, args.max_frames).round().astype(int))
        tps = [tps_all[i] for i in idx]
    tmin = dict(zip(ft["timepoint"].astype(int), ft["time_min"].astype(float)))

    cat = str(row["category"]).strip().replace(" ", "_") or "selected"
    stem = f"{cat}__{ds}_{well}_f{field:02d}_y{cy:04d}_x{cx:04d}_s{cs}"
    if args.max_frames:
        stem += f"_test{len(tps)}fr"
    n_st = int(mc["n_stills"])
    still_dir = os.path.join(movie_dir, "stills")
    os.makedirs(still_dir, exist_ok=True)
    f_mp4 = os.path.join(movie_dir, stem + ".mp4")
    f_md = os.path.join(movie_dir, stem + ".md")
    f_s2 = os.path.join(still_dir, f"{stem}_panel2_{n_st}tp.png")
    f_s1 = os.path.join(still_dir, f"{stem}_panel1_{n_st}tp.png")
    if not args.overwrite and all(os.path.exists(p) for p in (f_mp4, f_md, f_s2, f_s1)):
        log.info(f"skip (exists): {stem}.mp4")
        return {"movie": os.path.basename(f_mp4), "status": "exists"}

    # --- fixed display ranges from pooled crop pixels of evenly spaced frames
    ns = min(int(mc["range_sample_frames"]), len(tps))
    samp = [tps[i] for i in np.unique(np.linspace(0, len(tps) - 1, ns).round().astype(int))]
    flp, bfp = [], []
    sub = max(1, cs // 180)  # pixel subsampling keeps the pool small (<= ~32k px per frame)
    for t in samp:
        flp.append(common.read_channel(cfg, ds, well, field, "fl_low", t)[crop_sl][::sub, ::sub].ravel())
        bfp.append(common.read_channel(cfg, ds, well, field, "bf", t)[crop_sl][::sub, ::sub].ravel())
    flp, bfp = np.concatenate(flp), np.concatenate(bfp)
    fl_lo, fl_hi = [float(v) for v in np.percentile(flp, mc["fl_percentiles"])]
    bf_lo, bf_hi = [float(v) for v in np.percentile(bfp, mc["bf_percentiles"])]
    del flp, bfp
    fg, bg_g = float(mc["fl_gamma"]), float(mc["bf_gamma"])

    method = cfg["foci"]["primary_method"]
    fparams = cfg["foci"][method]
    lay = Layout(cfg, cs, cs)
    s = lay.s
    samp_name = sample_display(cfg, ds, well)
    fixed_col = tuple(int(v) for v in mc["outline_color"])
    foci_col = np.array(mc["foci_color"], np.uint8)
    fsc = float(mc["font_scale"])
    ch_fl = common.channel_id(cfg, ds, "fl_low")
    ch_bf = common.channel_id(cfg, ds, "bf")
    titles = [f"(1) fl_low ch{ch_fl} raw, fixed range {fl_lo:.0f}-{fl_hi:.0f}, gamma {fg:g}",
              f"(2) + outlines, track IDs, foci ({method})",
              f"(3) bright-field ch{ch_bf} + outlines"]

    # stills timepoints
    rel_r = [t for t in tps if rel.get(t) is True]
    pool = rel_r if (mc["stills_within_reliable_window"] and len(rel_r) >= n_st) else tps
    st_tps = [pool[i] for i in np.unique(np.linspace(0, len(pool) - 1, min(n_st, len(pool))).round().astype(int))]
    still1, still2, still_lab, still_fl = {}, {}, {}, {}

    import imageio_ffmpeg
    tmp_mp4 = os.path.join(movie_dir, stem + ".tmp.mp4")
    if os.path.exists(tmp_mp4):
        os.remove(tmp_mp4)
    writer = imageio_ffmpeg.write_frames(
        tmp_mp4, (lay.W, lay.H), fps=float(mc["fps"]), codec=mc["codec"], pix_fmt_out=mc["pix_fmt"],
        quality=None, macro_block_size=16, ffmpeg_log_level="error",
        output_params=["-crf", str(mc["crf"]), "-preset", str(mc["preset"]), "-movflags", "+faststart"])
    writer.send(None)
    trk_by_t = {int(t): g for t, g in tracks.groupby("timepoint")} if tracks is not None else {}
    prev_bg = None
    n_out = n_nomask = 0
    stats = []
    sb_px = int(round(float(mc["scale_bar_um"]) / float(cfg["pixel_size_um"]) * s))
    try:
        for k, t in enumerate(tps):
            fl = common.read_channel(cfg, ds, well, field, "fl_low", t)
            bf = common.read_channel(cfg, ds, well, field, "bf", t)
            mp = common.mask_path(cfg, ds, well, field, t)
            mask = common.read_mask(cfg, ds, well, field, t) if os.path.exists(mp) else None
            p1 = upscale(to_display(fl[crop_sl], fl_lo, fl_hi, fg), s)
            p3 = upscale(to_display(bf[crop_sl], bf_lo, bf_hi, bg_g), s)
            p2 = p1.copy()
            y_sb = lay.ph - 14
            cv2.rectangle(p1, (12, y_sb), (12 + sb_px, y_sb + 5), (255, 255, 255), -1)
            put_text(p1, f"{mc['scale_bar_um']:g} um", (12, y_sb - 6), fsc, (255, 255, 255))
            n_crop = n_field = n_foci = 0
            bg_src = ""
            if mask is not None:
                n_field = int((np.bincount(mask.ravel()) > 0)[1:].sum())
                bgv, bg_src = field_background(fl, mask, cfg, prev_bg)
                prev_bg = bgv
                F = detect_foci_crop(fl, mask, bgv, crop_sl, method, fparams, int(mc["foci_margin_px"]))
                Lc = mask[crop_sl]
                labs = np.unique(Lc)
                labs = labs[labs > 0]
                n_crop = int(labs.size)
                n_foci = int(np.unique(F[F > 0]).size)
                Lu, Fu = upscale(Lc, s), upscale(F, s)
                bnd = inner_boundary(Lu)
                # colour LUT per label: track colour (or white = no track at this frame)
                lut = np.zeros((int(mask.max()) + 1, 3), np.uint8)
                lut[:] = (255, 255, 255)
                tr = trk_by_t.get(int(t))
                texts = []
                if tr is not None and len(tr):
                    lb = tr["label"].to_numpy().astype(int)
                    nums = [track_num(x) for x in tr["track_id"]]
                    for l_, n_, yy, xx in zip(lb, nums, tr["centroid_y"], tr["centroid_x"]):
                        if n_ is None or l_ >= lut.shape[0]:
                            continue
                        colr = track_color(n_) if mc["outline_color_mode"] == "track" else fixed_col
                        lut[l_] = colr
                        if cy <= yy < cy + cs and cx <= xx < cx + cs:
                            texts.append((str(n_), int((xx - cx) * s), int((yy - cy) * s), colr))
                p2[bnd] = lut[Lu[bnd]]
                p2[outer_ring(Fu, mc.get("foci_contour_px", 1))] = foci_col
                p3[bnd] = fixed_col
                for txt, x_, y_, colr in texts:
                    (tw, th_), _ = cv2.getTextSize(txt, FONT, fsc, 1)
                    put_text(p2, txt, (x_ - tw // 2, y_ + th_ // 2), fsc, colr)
            else:
                n_nomask += 1
            r_ = rel.get(int(t))
            if r_ is False:
                n_out += 1
            th = tmin.get(int(t), np.nan) / 60.0
            line1 = (f"{ds} {well}  {samp_name}  field {field}  |  t = {t:03d}  |  {th:6.2f} h  |  "
                     f"crop y{cy} x{cx} {cs}px ({cs * float(cfg['pixel_size_um']):.0f} um)")
            wtxt = {True: "reliable seg window: yes", None: "reliable seg window: n/a",
                    False: "OUTSIDE reliable segmentation window"}[r_]
            line2 = (f"cells: {n_crop} in crop / {n_field} in field  |  foci ({method}): {n_foci} in crop  |  {wtxt}"
                     + ("  |  NO MASK" if mask is None else ""))
            frame = render_frame(lay, cfg, {"reliable": r_, "line1": line1, "line2": line2}, [p1, p2, p3], titles)
            writer.send(np.ascontiguousarray(frame))
            if t in st_tps:
                still1[t], still2[t], still_fl[t] = p1, p2, r_
                still_lab[t] = f"t{t:03d}  {th:.2f} h  n={n_crop}"
            stats.append((t, n_crop, n_field, n_foci, bg_src))
            if (k + 1) % 20 == 0:
                log.info(f"  {stem}: {k + 1}/{len(tps)} frames ({time.time() - t_start:.0f} s)")
    except BaseException:
        writer.close()
        if os.path.exists(tmp_mp4):
            os.remove(tmp_mp4)
        raise
    writer.close()
    os.replace(tmp_mp4, f_mp4)

    # --- stills
    title = f"{ds} {well} {samp_name} field {field}  crop y{cy} x{cx} {cs}px"
    ks = sorted(still2)
    if ks:
        atomic_write_png(f_s2, montage([still2[t] for t in ks], [still_lab[t] for t in ks], [still_fl[t] for t in ks],
                                       title + f"  | outlines + track IDs + foci ({method})", cfg))
        atomic_write_png(f_s1, montage([still1[t] for t in ks], [still_lab[t] for t in ks], [still_fl[t] for t in ks],
                                       title + f"  | fl_low raw, range {fl_lo:.0f}-{fl_hi:.0f}, gamma {fg:g}", cfg))

    # --- caption
    rel_t = [t for t in tps_all if rel.get(t) is True]  # window of the field, not of a --max-frames subset
    t_h = lambda t: tmin.get(int(t), np.nan) / 60.0  # noqa: E731
    win = (f"timepoints {rel_t[0]}-{rel_t[-1]} ({t_h(rel_t[0]):.2f}-{t_h(rel_t[-1]):.2f} h)" if rel_t
           else "none / not available")
    st = pd.DataFrame(stats, columns=["timepoint", "n_crop", "n_field", "n_foci", "bg_src"])
    runtime = time.time() - t_start
    size_mb = os.path.getsize(f_mp4) / 1e6
    fp_txt = ", ".join(f"{k}={fparams[k]}" for k in ["sigma1_px", "sigma2_px", "sigma_mode", "k_sigma", "min_contrast",
                                                       "min_peak_over_cyto", "min_area_px", "max_area_px"]
                       if k in fparams)
    md = f"""# {stem}.mp4

**{ds} {well} ({samp_name}), field {field}** — crop y={cy}, x={cx}, {cs}x{cs} px
({cs * float(cfg['pixel_size_um']):.1f} um square; 0.190 um/px). Category: **{row['category']}**.

**Selection reason:** {row['reason'] or 'n/a'}
**Crop:** {crop_rule}.

**Frames:** {len(tps)} usable timepoints{' (TEST subset, --max-frames)' if args.max_frames else ''}
({t_h(tps[0]):.2f}-{t_h(tps[-1]):.2f} h, 15-min interval), {mc['fps']} fps
(1 s of movie = {float(mc['fps']) * 0.25:.2f} h). Segmentation reliable window: {win};
{n_out} frame(s) outside it are marked by a **red header** ("OUTSIDE reliable segmentation window").
{n_nomask} frame(s) without mask (no overlays, "NO MASK").

**Panels** (same crop, {s}x nearest-neighbour upscaled):
1. Raw quant fluorescence (fl_low role, ch{ch_fl}), raw camera counts (no background / flat-field correction),
   **fixed display range for the whole movie** {fl_lo:.0f}-{fl_hi:.0f} counts (percentiles
   {mc['fl_percentiles']} of crop pixels pooled over {len(samp)} evenly spaced frames), gamma {fg:g};
   changes in brightness over time are real intensity changes. Scale bar {mc['scale_bar_um']:g} um.
2. Same image + cell outlines (cellpose masks, 02_segmentation) + track IDs (numeric part of `track_id`,
   03_tracking) at cell centroids; outline and ID colour are derived from the track ID (white outline =
   cell not in a track at that frame). A number that changes on a cell means a new track (division/bud
   call, track start) or a tracking break. Magenta contours = foci/puncta detected by `foci.detect`
   (primary method **{method}**, cfg `foci.{method}`: {fp_txt}); contours are drawn just outside the
   focus so the bright spot stays visible.
3. Bright-field (bf role, ch{ch_bf}), fixed range {bf_lo:.0f}-{bf_hi:.0f} (percentiles {mc['bf_percentiles']}),
   + outlines.{' RFP bright-field contains mScarlet bleed-through that increases with expression.' if ds == 'RFP' else ''}

**Header:** dataset, well, sample, field, timepoint, time since the dataset's first image (h, from
frame times), cells touching the crop / cells in the whole field, foci in the crop, reliable-window flag.

**Display-only foci:** for speed and simplicity the background given to `foci.detect` is one field
value per frame (median of non-cell pixels farther than {cfg['background']['ring_outer_px']} px from any cell;
fallbacks: > {cfg['background']['exclude_dilation_px']} px, previous frame), and detection runs on the bbox of
the cells touching the crop (+{mc['foci_margin_px']} px). The quantitative foci features (04_single_cell_features)
use per-cell annulus backgrounds, so individual calls can differ slightly. Median foci in crop per frame:
{st['n_foci'].median():.0f} (max {st['n_foci'].max()}); cells in crop: median {st['n_crop'].median():.0f}.

**Interpretation:** fluorescence alone cannot prove physical aggregation; bright spots are described as
foci/puncta ("aggregation-like"). Late frames can be confluent/multilayered; use frames inside the reliable
window for quantitative statements.

Stills: `stills/{os.path.basename(f_s2)}` (panel 2) and `stills/{os.path.basename(f_s1)}` (panel 1),
timepoints {', '.join(str(t) for t in ks)}{' (within the reliable window)' if pool is rel_r else ''}.
Rendered by scripts/09_make_movies.py in {runtime:.0f} s; {size_mb:.1f} MB.
"""
    atomic_write_text(f_md, md)
    log.info(f"wrote {stem}.mp4: {len(tps)} frames, {lay.W}x{lay.H}, {size_mb:.1f} MB, {runtime:.0f} s "
             f"({runtime / len(tps):.2f} s/frame); outside window {n_out}, no mask {n_nomask}")
    return {"movie": os.path.basename(f_mp4), "status": "written", "dataset": ds, "well": well, "field": field,
            "sample": samp_name, "category": row["category"], "reason": row["reason"], "crop_y": cy, "crop_x": cx,
            "crop_size": cs, "n_frames": len(tps), "n_outside_window": n_out, "n_no_mask": n_nomask,
            "fl_range_lo": fl_lo, "fl_range_hi": fl_hi, "bf_range_lo": bf_lo, "bf_range_hi": bf_hi,
            "foci_method": method, "median_foci_in_crop": float(st["n_foci"].median()),
            "still_panel2": os.path.basename(f_s2), "still_panel1": os.path.basename(f_s1),
            "caption": os.path.basename(f_md), "size_mb": round(size_mb, 2), "runtime_s": round(runtime, 1),
            "test_subset": bool(args.max_frames)}


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None)
    ap.add_argument("--datasets", nargs="*")
    ap.add_argument("--wells", nargs="*")
    ap.add_argument("--fields", nargs="*", type=int)
    ap.add_argument("--selection", default=None, help="selection CSV (default 09_movies/movie_selection.csv)")
    ap.add_argument("--out-dir", default=None, help="output dir (default OUTPUT_DIR/09_movies; tests: dev scratch)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--max-frames", type=int, default=None,
                    help="TEST: render only N evenly spaced frames (file name gets _test{N}fr)")
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger(SCRIPT, cfg)
    movie_dir = os.path.abspath(args.out_dir) if args.out_dir else common.out_path(cfg, "09_movies")
    os.makedirs(movie_dir, exist_ok=True)
    log.info(f"start: out={movie_dir} args={vars(args)}")

    sel, sel_path, is_default = load_selection(cfg, args, log, movie_dir)
    if args.datasets:
        sel = sel[sel.dataset.isin(args.datasets)]
    if args.wells:
        sel = sel[sel.well.isin(args.wells)]
    if args.fields:
        sel = sel[sel.field.astype(int).isin(args.fields)]
    results, resolved = [], []
    for _, r in sel.iterrows():
        row = r.to_dict()
        try:
            res = render_movie(cfg, log, row, movie_dir, args)
        except Exception as e:  # one failing selection must not stop the others
            log.exception(f"{row['dataset']} {row['well']} f{row['field']}: FAILED: {e}")
            res = None
        resolved.append({c: row.get(c) for c in SEL_COLS})
        if res and res.get("status") == "written":
            results.append(res)
    if is_default and resolved:
        p = os.path.join(movie_dir, "movie_selection_default.csv")
        new = pd.DataFrame(resolved, columns=SEL_COLS)
        if os.path.exists(p):
            old = pd.read_csv(p)
            key = ["dataset", "well", "field"]
            old = old[~old.set_index(key).index.isin(new.set_index(key).index)]
            new = pd.concat([old, new], ignore_index=True)
        atomic_write_csv(new, p)
        log.info(f"default selection (resolved crops) -> {p}")
    if results:
        p = os.path.join(movie_dir, "movies_index.csv")
        new = pd.DataFrame(results).drop(columns=["status"])
        if os.path.exists(p):
            old = pd.read_csv(p)
            new = pd.concat([old[~old.movie.isin(new.movie)], new], ignore_index=True)
        atomic_write_csv(new, p)
    log.info(f"done: {len(results)} movie(s) written, {len(sel) - len(results)} skipped/failed")


if __name__ == "__main__":
    main()
