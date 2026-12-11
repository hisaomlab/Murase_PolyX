#!/usr/bin/env python
"""08_make_figures.py -- publication-style figures A-L (PIPELINE_SPEC.md §5.4).

DISPLAY ONLY: every number comes from the 05/06/07 output tables (or, where cell-level data are needed,
from the 05 per-field call files and raw images); no new biological definition is introduced here.
Shared definitions (analysis-grade, expressing, puncta_positive, aggregation_like, onsets, KM, bootstrap)
are those of analysis_common.py / config `analysis:`; figure parameters live in config `figures:`.
Sample display order everywhere = config figures.sample_order (analysis_common.polyx_order): FP, the 20 PolyX
alphabetically, Vector; empty wells (None) are not drawn. Poly10X labels are typeset with a subscript 10
(matplotlib mathtext "Poly$_{10}$X"; captions use the Unicode "Poly₁₀X").

Figures (one PNG per dataset unless stated; 08_figures/):
  A  fig_A_montage_{DS}.png        raw fl_low crops, 6 timepoints across the reliable window, rows = samples (FP first,
                                   Vector last), ONE fixed display range per dataset (gamma colour bar)
  B  fig_B_overlay_{DS}.png        consecutive frames with segmentation outlines (track colours), track IDs, display-only
                                   foci contours (primary foci method) on fl_low; outlines on bright-field
  C  fig_C_fluorescence_{DS}.png   mean_bc (log) vs time, small multiples per PolyX, median + IQR + CI, FP/Vector refs
  D  fig_D_aggregation_index_{DS}.png   mean aggregation-index proxies vs time (+ field-bootstrap CI), FP ref
  E  fig_E_fraction_positive_{DS}.png   fraction puncta-positive (FP/Vector refs) and aggregation-like (FP ref) vs time
  F  fig_F_area_{DS}.png           cell area vs time (06)
  G  fig_G_circularity_{DS}.png    circularity vs time (06), zoomed y axis shared by GFP and RFP
  H  fig_H_expression_vs_index_{DS}.png  single-cell log10 fluorescence vs aggregation index (hexbin) + binned
                                   median/mean/p90; track-level P(puncta) with the 05 logistic fit (increasing fits only)
  I  fig_I_onset_{DS}.png          KM cumulative incidence (puncta, aggregation-like) + histogram of observed onsets
  J  fig_J_heatmap_{DS}.png        time x phenotype heatmaps (rows = samples); + fig_J_heatmap_{DS}_{suffix}.png per
                                   config figures.fig_J_alt_orders (other row order)
  K  fig_K_trajectories_{DS}.png   representative single-cell trajectories (seeded, data-driven), FP column first
  L  fig_L_summary.png             aggregation vs morphological burden (GFP | RFP) + GFP-vs-RFP rank concordance
  figure_captions.md (+ .json)     caption per figure with n_cell_frames / n_tracks / n_fields / n_wells=1 /
                                   n_biological_replicates=1 and the definitions used
  movie_selection_preview.csv      data-driven movie picks; copied to 09_movies/movie_selection.csv ONLY with
                                   --write-movie-selection on full (non-pilot) data

Common display conventions (C-G, I-K): red dashed line = reliable-window end of the well's LAST field (not drawn
when that window lasted to the end of imaging). Optional (config figures.*, all off since 2026-10-07):
show_window_span = hatched band between the first and the last field's window end; mark_few_field_bins =
time bins with < figures.min_fields_solid contributing fields drawn thin with open circles (J: dot); show_grid =
light-grey grid lines; J no-data cells are plain light grey (hatched only with show_window_span).

Usage (analysis env):
  python 08_make_figures.py --pilot                        # pilot wells / fields, all figures
  python 08_make_figures.py --figures C D E --overwrite    # subset
  python 08_make_figures.py --write-movie-selection        # full data: also writes 09_movies/movie_selection.csv
"""
import os
import sys
import json
import time
import argparse
import importlib
import resource
import re
import textwrap

import numpy as np
import pandas as pd

os.environ.setdefault("OPENCV_LOG_LEVEL", "ERROR")
import matplotlib  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import colors as mcolors  # noqa: E402
from matplotlib import patheffects as pe  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.transforms import Bbox, blended_transform_factory  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402
import analysis_common as ac  # noqa: E402

SCRIPT = "08_make_figures"
VERSION = "1.1"
TIME_LABEL = "time since start of imaging (h)"
PX_FIG = "Poly$_{10}$X"          # figure text (mathtext subscript)
PX_CAP = "Poly₁₀X"               # caption text (Unicode subscript)
CI_NOTE = ("CI = field-cluster bootstrap 95% CI (fields resampled within the single well; technical/spatial "
           "variability only, not biological replication)")
N_NOTE = ("n_wells = 1 and n_biological_replicates = 1 per sample per dataset; fields are technical sub-samples; "
          "cells / cell-frames / tracks are observations, never replicates -> all between-sample comparisons are "
          "descriptive (no cell-level p-values).")
DS_COLOR = {"GFP": "#1a7f37", "RFP": "#b8336a"}
DS_IMG = {"GFP": "#5cff5c", "RFP": "#ff5ccf"}
AGG_COLOR = "#e08214"            # aggregation-like endpoint: same orange in E (bottom rows) and I (KM + histogram)
TRACK2_COLOR = "#6a3d9a"         # K: second onset track (purple; never orange = aggregation-like elsewhere)
IQR_COLOR = "#b3b3b3"            # IQR band (neutral grey; CI band = dataset colour)
WIN_COLOR = "#c0392b"            # reliable-window end line
WIN_HATCH = "#cf8b84"            # hatch colour of the first..last field window band
# display switches, set from config figures.{mark_few_field_bins, show_window_span, show_grid} in build_ctx
DISPLAY = {"few": True, "span": True, "grid": True, "compact": False}
FSCALE = 1.0  # font scale; config figures.compact_font_scale when figures.compact is on (build_ctx)
SHORT_TITLE = {"C": "fluorescence intensity", "D": "aggregation index", "E": "puncta-positive and aggregation-like cells",
               "F": "cell area", "G": "elongation ratio", "Gs": "circularity"}
SHORT_LEG = {"95% CI (field bootstrap, technical; band in the colour of its line)": "95% CI",
             "fraction aggregation-like (orange)": "fraction aggregation-like",
             "2nd onset track (purple)": "2nd onset track", "▼ + dotted line: that track's puncta onset": "puncta onset (▼)",
             "object without a track (grey, dashed)": "untracked object"}


COMPACT_BLOCK = {("C", 0): dict(ref_labels={"Vector": "Vector (≤ 1, at axis floor)"}),
                 ("D", 0): dict(heading="DoG foci (primary)", ylabel="aggregation index (mean of cells)"),
                 ("D", 1): dict(heading="top-hat foci (alternative)", ylabel="aggregation index (mean of cells)"),
                 ("E", 0): dict(heading="puncta-positive cells", ylabel="Fraction of cells (with number of foci ≥ 1)",
                                ref_labels={"Vector": "Vector (≈ 0)"}),
                 ("E", 1): dict(heading="aggregation-like cells", ylabel="fraction of cells"),
                 ("G", 0): dict(heading="median elongation ratio", ylabel="elongation ratio (median of cells)"),
                 ("G", 1): dict(heading="fraction elongated (ratio ≥ {thr})", ylabel="fraction of cells"),
                 ("Gs", 0): dict(ystep=0.05, ylabel="circularity (median of cells)"),
                 ("F", 0): dict(ylabel="cell area (median of cells) [µm²]")}
SHORT_LEG.update({"fraction of tracks puncta-positive per bin (size ~ n tracks)":
                  "puncta-positive fraction per bin (size ∝ n tracks)",
                  "logistic fit (increasing, x50 in range)": "logistic fit (if increasing, x$_{50}$ in range)",
                  "x50 (P = 0.5)": "x$_{50}$ (P = 0.5)",
                  "95% CI at 6/12/18 h (field bootstrap)": "95% CI (6, 12, 18 h)",
                  "FP (reference KM, to FP's last at-risk time)": "FP"})


KEEP_LOWER = ("z-score", "log$", "log₁₀", "log10", "x$", "mean_bc", "p ", "p=", "n ", "µ", "pH", "ρ")


def cap1(t):
    """Sentence case for a figure label: first letter upper case, unless it starts with a lower-case symbol/term."""
    if not t or not t[0].isalpha() or not t[0].islower() or t.startswith(KEEP_LOWER):
        return t
    return t[0].upper() + t[1:]


def sentence_case_figure(fig):
    """Compact display: one capitalisation rule for every label, title, heading, colour-bar label and legend entry."""
    texts = []
    for a in fig.axes:
        texts += [a.xaxis.label, a.yaxis.label, a.title, a._left_title, a._right_title]
        lg = a.get_legend()
        if lg is not None:
            texts += list(lg.get_texts())
    for lg in fig.legends:
        texts += list(lg.get_texts())
    texts += list(fig.texts)
    for t in texts:
        t.set_text(cap1(t.get_text()))


def snug_title(fig, st, gap_in=0.1, extra=()):
    """Compact display: put the suptitle just above the highest axes element (bbox_inches='tight' crops the rest)."""
    if not DISPLAY["compact"]:
        return
    fig.canvas.draw()
    r_ = fig.canvas.get_renderer()
    H_ = fig.get_size_inches()[1]
    tops = [a.get_tightbbox(r_).y1 for a in fig.axes if a.axison and a.get_visible()]
    tops += [t.get_window_extent(r_).y1 for t in extra]
    st.set_va("bottom")
    st.set_y(min(0.999, max(tops) / fig.bbox.height + gap_in / H_))


def pfmt(pv):
    """p value with a typeset exponent (compact display)."""
    if not np.isfinite(pv):
        return ""
    if pv >= 0.001:
        return f"p = {pv:.2g}"
    e = int(np.floor(np.log10(pv)))
    return f"p = {pv / 10 ** e:.1f}×10$^{{{e}}}$"


def fz(x):
    """Font size scaled for the compact display (figures.compact)."""
    return x * FSCALE


def tl():
    return "time [h]" if DISPLAY["compact"] else TIME_LABEL


KEEP_LEG = set()  # compact labels chosen on purpose: never shortened further


def short_leg(k):
    """Compact legend label: known long labels shortened, long parentheticals dropped."""
    if k in KEEP_LEG:
        return k
    if k in SHORT_LEG:
        return SHORT_LEG[k]
    if k.startswith("reliable-window end of the LAST field"):
        return "end of reliable window"
    if k.startswith("cell outline, colour = track"):
        return "cell outline (colour = track)"
    if k.startswith("focus contour"):
        return "focus contour"
    k = k.replace(">=", "≥")
    k2 = re.sub(r"\s*\((?=[^)]{13,}\))[^)]*\)", "", k)
    return re.sub(r"\s*:\s*$", "", k2).strip() or k
REF_STYLE = {"FP": dict(color="#2b2b2b", ls="--", lw=1.1), "Vector": dict(color="#2f6db5", ls=":", lw=1.5)}
FOCI_COLOR = {"GFP": "#ff2bd6", "RFP": "#39ff7a"}   # B: focus contours (contrast to the green / magenta signal)
# B: track outline colours - high-contrast, no green (GFP signal) and no magenta (foci); touching tracks differ
TRACK_PALETTE = ["#ffb000", "#56b4e9", "#ff5a1f", "#b39dff", "#f5f500"]  # no white: it reads as "untracked"
ALL_FIGS = list("ABCDEFGHIJKL")
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6,
                     "ytick.labelsize": 6, "legend.fontsize": 6.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.6, "figure.facecolor": "white",
                     "hatch.linewidth": 0.5, "mathtext.default": "regular"})


# ----------------------------------------------------------------------------- IO helpers
def atomic_write_text(path, text):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(tmp, path)


def atomic_write_csv(df, path):
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def read_csv(cfg, *parts):
    p = os.path.join(cfg["output_dir"], *parts)
    return pd.read_csv(p, keep_default_na=False, na_values=[""]) if os.path.exists(p) else pd.DataFrame()


def movies_mod():
    return importlib.import_module("09_make_movies")


class Ctx:
    pass


def fmt_n(x):
    try:
        return f"{int(x):,}"
    except (TypeError, ValueError):
        return "NA"


def disp_name(sample, role):
    """Figure label: Poly10X with a subscript 10 (mathtext)."""
    return f"Poly$_{{10}}${sample}" if role == "polyX" else str(sample)


def cap_name(sample, role):
    """Caption label: Poly10X with a Unicode subscript 10."""
    return f"Poly₁₀{sample}" if role == "polyX" else str(sample)


def is_true(s):
    return s.astype(str).str.lower().eq("true")


# ----------------------------------------------------------------------------- context
def build_ctx(cfg, args, log):
    c = Ctx()
    c.cfg, c.args, c.log, c.fc = cfg, args, log, cfg["figures"]
    c.out = args.out_dir or common.out_path(cfg, "08_figures")
    os.makedirs(c.out, exist_ok=True)
    c.order = ac.polyx_order(cfg)
    c.min_nf = int(c.fc.get("min_fields_solid", 3))
    global WIN_CAP, WIN_NOTE
    DISPLAY.update(few=bool(c.fc.get("mark_few_field_bins", True)), span=bool(c.fc.get("show_window_span", True)),
                   grid=bool(c.fc.get("show_grid", True)), compact=bool(c.fc.get("compact", False)))
    global FSCALE
    if DISPLAY["compact"]:  # larger text everywhere; explanatory notes stay in the captions only
        FSCALE = float(c.fc.get("compact_font_scale", 1.45))
        plt.rcParams.update({k: float(plt.rcParams[k]) * FSCALE for k in
                             ["font.size", "axes.titlesize", "axes.labelsize", "xtick.labelsize", "ytick.labelsize",
                              "legend.fontsize"]})
    if not DISPLAY["span"]:
        WIN_CAP, WIN_NOTE = WIN_CAP_NOSPAN, WIN_NOTE_NOSPAN
    st = ac.sample_table(cfg)
    c.datasets = args.datasets or list(cfg["datasets"])
    wells = set(args.wells) if args.wells else None
    if args.pilot:
        pw = cfg["segqc"]["pilot_wells"]
        pset = {(ds, w) for ds in pw for w in pw[ds]}
        st = st[[(d, w) in pset for d, w in zip(st.dataset, st.well)]]
        c.fields = [int(f) for f in cfg["segqc"]["pilot_fields"]]
    else:
        c.fields = args.fields
    if wells:
        st = st[st.well.isin(wells)]
    st = st[st.dataset.isin(c.datasets)]
    c.samples = st.reset_index(drop=True)
    keep = set(zip(st.dataset, st.well))

    def filt(df):
        if df.empty or "dataset" not in df or "well" not in df:
            return df
        return df[[(d, w) in keep for d, w in zip(df.dataset, df.well)]].reset_index(drop=True)

    sts = read_csv(cfg, "07_summary", "sample_time_summary.csv")
    if not sts.empty:
        sts = sts[sts.subset == c.fc["time_series_subset"]]
    c.sts_all = sts  # both datasets (shared y ranges across GFP / RFP figures)
    c.sts = filt(sts)
    c.ss = filt(read_csv(cfg, "07_summary", "sample_summary.csv"))
    c.conc = read_csv(cfg, "07_summary", "gfp_rfp_concordance.csv")
    mtc = read_csv(cfg, "06_morphology", "morphology_time_course.csv")
    c.mtc_all = mtc[mtc.subset == "analysis_grade"] if not mtc.empty else mtc
    c.mtc = filt(c.mtc_all) if not mtc.empty else mtc
    c.km = filt(read_csv(cfg, "05_aggregation", "km_onset.csv"))
    c.kms = filt(read_csv(cfg, "05_aggregation", "km_onset_summary.csv"))
    c.dep = filt(read_csv(cfg, "05_aggregation", "expression_dependence.csv"))
    c.depb = filt(read_csv(cfg, "05_aggregation", "expression_dependence_bins.csv"))
    c.ws = filt(read_csv(cfg, "05_aggregation", "well_summary.csv"))
    c.fpth = read_csv(cfg, "05_aggregation", "fp_thresholds.csv")
    p = os.path.join(cfg["output_dir"], "05_aggregation", "track_onsets.parquet")
    c.onsets = filt(pd.read_parquet(p)) if os.path.exists(p) else pd.DataFrame()
    if c.fields and not c.onsets.empty:
        c.onsets = c.onsets[c.onsets.field.isin(c.fields)]
    c.captions = {}
    c.cache = {}
    return c


def ds_samples(c, ds, roles=None, source=None):
    """Samples of dataset ds in display order (figures.sample_order), restricted to those present in `source`.
    Empty wells are never returned unless their role is requested explicitly."""
    s = c.samples[c.samples.dataset == ds]
    if roles is not None:
        s = s[s.sample_role.isin(roles)]
    else:
        s = s[s.sample_role != "empty_well"]
    present = set(s["sample"])
    if source is not None and not source.empty:
        present &= set(source[source.dataset == ds]["sample"])
    order = [x for x in c.order if x in present] + sorted(x for x in present if x not in c.order)
    return order


def srow(c, ds, sample):
    r = c.samples[(c.samples.dataset == ds) & (c.samples["sample"] == sample)]
    return r.iloc[0] if len(r) else None


def ss_row(c, ds, sample):
    r = c.ss[(c.ss.dataset == ds) & (c.ss["sample"] == sample)] if not c.ss.empty else c.ss
    return r.iloc[0] if len(r) else None


def role_of(c, ds, s):
    r = srow(c, ds, s)
    return r["sample_role"] if r is not None else "polyX"


def well_of(c, ds, s):
    r = srow(c, ds, s)
    return r["well"] if r is not None else "?"


def name_of(c, ds, s, cap=False):
    return (cap_name if cap else disp_name)(s, role_of(c, ds, s))


def _fl(c, ds):
    """Fluorescent protein of dataset ds (config datasets.{ds}.fluorophore)."""
    return (c.cfg["datasets"].get(ds) or {}).get("fluorophore", ds)


def ds_title(c, ds, cap=False):
    """'GFP (moxGFP–Poly10X)' with the subscript in figures (mathtext) or captions (Unicode)."""
    fl = (c.cfg["datasets"].get(ds) or {}).get("fluorophore", ds)
    return f"{ds} ({fl}–{PX_CAP if cap else PX_FIG})"


def window_end(c, ds, sample):
    r = ss_row(c, ds, sample)
    return float(r["window_end_h"]) if r is not None and np.isfinite(r.get("window_end_h", np.nan)) else np.nan


def field_windows(c, ds):
    """sample -> (earliest, latest end of the per-field reliable segmentation window, lasted_to_end_of_imaging)
    from the 10_qc frame flags (h). lasted_to_end = the latest field window reaches the well's last frame."""
    key = ("win", ds)
    if key in c.cache:
        return c.cache[key]
    p = os.path.join(c.cfg["output_dir"], "10_qc", "segmentation", f"frame_reliability_{ds}.csv")
    out = {}
    if os.path.exists(p):
        r = pd.read_csv(p, usecols=["well", "field", "time_h", "in_reliable_window"], keep_default_na=False, na_values=[""])
        if c.fields:
            r = r[r.field.isin(c.fields)]
        last_frame = r.groupby("well").time_h.max()
        dt = r.groupby(["well", "field"]).time_h.agg(lambda v: np.median(np.diff(np.sort(v.to_numpy())))
                                                      if len(v) > 1 else np.nan)
        half_frame = 0.5 * float(np.nanmedian(dt)) if dt.notna().any() else 0.125
        rr = r[is_true(r.in_reliable_window)]
        e = rr.groupby(["well", "field"]).time_h.max().groupby("well").agg(["min", "max"])
        smp = c.samples[c.samples.dataset == ds]
        for s, w in zip(smp["sample"], smp.well):
            if w in e.index:
                lo, hi = float(e.loc[w, "min"]), float(e.loc[w, "max"])
                out[s] = (lo, hi, bool(hi >= float(last_frame.get(w, np.inf)) - half_frame - 1e-6))
    c.cache[key] = out
    return out


WIN_LABEL = "reliable-window end of the LAST field (no line: lasted to the end of imaging)"
WIN_SPAN_LABEL = "hatched: first..last field's window end (fields drop out)"
WIN_SPAN_MIN_H = 0.5  # display: hatched bands narrower than this are not drawn
WIN_CAP = ("red dashed line = end of the reliable segmentation window of this well's LAST field (10_qc frame flags; not "
           "drawn when that window lasted to the end of imaging); hatched band = between the first and the last "
           "field's window end (fields drop out there, so fewer fields contribute; bands < 0.5 h wide are not drawn). NOTE: the 07 sample_summary / "
           "analysis_report tables give the field-MEDIAN window end (window_end_h), which is earlier than the red line "
           "for wells whose fields end at different times")
WIN_NOTE = ("Red dashed line = reliable-window end of the well's LAST field (no line: window lasted to the end of "
            "imaging); hatched = between the first and the last field's window end (not drawn when < 0.5 h wide). The 07 / report tables quote the "
            "field-MEDIAN window end, which is earlier. Bins are drawn at their centre; the last bin is clipped to the "
            "red line.")
WIN_CAP_NOSPAN = ("red dashed line = end of the reliable segmentation window of this well's LAST field (10_qc frame flags; "
                  "not drawn when that window lasted to the end of imaging; fields whose window ended earlier drop out "
                  "before it, so fewer fields contribute near the line). NOTE: the 07 sample_summary / analysis_report "
                  "tables give the field-MEDIAN window end (window_end_h), which is earlier than the red line for wells "
                  "whose fields end at different times")
WIN_NOTE_NOSPAN = ("Red dashed line = reliable-window end of the well's LAST field (no line: window lasted to the end of "
                   "imaging). The 07 / report tables quote the field-MEDIAN window end, which is earlier. Bins are drawn "
                   "at their centre; the last bin is clipped to the red line.")


def few_cap(c, refs=False):
    """Caption clause for the few-field marking ('' when figures.mark_few_field_bins is off)."""
    if not DISPLAY["few"]:  # caption only (no marking in the figure): explain where the CI band stops
        return ("; all drawn bins look alike, but fields drop out near the window end and the CI band is absent in "
                "bins to which only one field contributes (no field bootstrap possible)")
    return (f"; bins with < {c.min_nf} contributing fields drawn thin with open circles"
            + (" (references: faint)" if refs else ""))


def _grid(ax, **kw):
    if DISPLAY["grid"]:
        ax.grid(True, **kw)


def mark_window(ax, c, ds, s):
    """Draw the window marks for sample s; returns {legend label: handle}."""
    w = field_windows(c, ds).get(s)
    hs = {}
    if w is None:
        return hs
    if DISPLAY["span"] and w[1] - w[0] >= WIN_SPAN_MIN_H:  # narrower bands would read as a line (display only)
        ax.axvspan(w[0], w[1], facecolor=mcolors.to_rgba(WIN_HATCH, 0.14), edgecolor=WIN_HATCH, hatch="////", lw=0,
                   zorder=0)
        hs[WIN_SPAN_LABEL] = Patch(facecolor=mcolors.to_rgba(WIN_HATCH, 0.14), edgecolor=WIN_HATCH, hatch="////", lw=0)
    if not w[2]:
        hs[WIN_LABEL] = ax.axvline(w[1], color=WIN_COLOR, lw=0.8, ls=(0, (2.5, 1.5)), zorder=5)
    return hs


def few_label(c):
    return f"bins with < {c.min_nf} contributing fields: thin line + open circles"


def plot_series(ax, x, y, few, color, lw=1.6, ls="-", label=None, zorder=4, markers=True, alpha=1.0):
    """Thick line through bins with >= min contributing fields; thin faint line (+ open circles) through the others."""
    x, y, few = np.asarray(x, float), np.asarray(y, float), np.asarray(few, bool)
    if not DISPLAY["few"]:  # one line through all drawn bins
        h, = ax.plot(x, y, color=color, lw=lw, ls=ls, zorder=zorder + 0.1, label=label, alpha=alpha)
        return h
    ax.plot(x, y, color=color, lw=lw * 0.45, ls=ls, alpha=0.7 * alpha, zorder=zorder)
    h, = ax.plot(x, np.where(few, np.nan, y), color=color, lw=lw, ls=ls, zorder=zorder + 0.1, label=label, alpha=alpha)
    if markers and few.any():
        ax.plot(x[few], y[few], ls="none", marker="o", ms=2.4, mfc="white", mec=color, mew=0.7, zorder=zorder + 0.2)
    return h


def add_footer(fig, handles, notes, ncol=3, y=0.0, fontsize=None, width_chars=None):
    """Legend (centred) whose top is at figure fraction y, the wrapped notes directly below it.
    Compact display (figures.compact): shortened legend labels, no notes (they stay in figure_captions.md)."""
    fontsize = fz(6.2) if fontsize is None else fontsize
    if DISPLAY["compact"]:
        notes = []
        hh = {}
        for k_, v_ in (handles or {}).items():
            hh.setdefault(short_leg(k_), v_)
        handles = hh
    W, H = fig.get_size_inches()
    r = fig.canvas.get_renderer()
    low = [a.get_tightbbox(r).y0 for a in fig.axes if a.axison and a.get_visible()]
    if low:  # never on top of the x labels of the bottom row
        y = min(y, min(low) / fig.bbox.height - 0.04 / H)
    if handles:
        leg = fig.legend(list(handles.values()), list(handles.keys()), loc="upper center", ncol=ncol, frameon=False,
                         bbox_to_anchor=(0.5, y), fontsize=fontsize, handlelength=2.4, columnspacing=1.8,
                         handler_map={tuple: HandlerTuple(ndivide=None, pad=0.15)})
        bb = leg.get_window_extent(r)
        y = bb.y0 / fig.bbox.height - 0.03 / H
    if notes:
        wc = width_chars or max(60, int(W * 19))
        txt = "\n".join(textwrap.fill(n, wc, subsequent_indent="  ") for n in notes)
        fig.text(0.5, y, txt, ha="center", va="top", ma="left", fontsize=fontsize - 0.2, color="#333333",
                 linespacing=1.35)


def n_lines(c, ds, nt, cf_desc, tr_desc, f_desc="fields contributing", vec_desc=None):
    """Caption n lines from the same numbers as the panel headers (nt: sample -> (cf, tr, f))."""
    out = []
    for s, (cf, tr, nf) in nt.items():
        d_ = vec_desc if (vec_desc and role_of(c, ds, s) == "no_fp_control") else cf_desc
        out.append(f"{name_of(c, ds, s, cap=True)} ({well_of(c, ds, s)}): n_cell_frames ({d_}) = {fmt_n(cf)}, "
                   f"n_tracks ({tr_desc}) = {fmt_n(tr)}, n_fields ({f_desc}) = {fmt_n(nf)}, n_wells = 1, "
                   f"n_biological_replicates = 1")
    return out


def n_lines_ss(c, ds, samples, cf_col="n_cell_frames"):
    out = []
    for s in samples:
        r = ss_row(c, ds, s)
        if r is None:
            continue
        col, desc = cf_col, ("call-eligible" if cf_col == "n_cell_frames_call_eligible" else "analysis-grade")
        if r["sample_role"] == "no_fp_control" and cf_col == "n_cell_frames_call_eligible":
            col, desc = "n_cell_frames", "all analysis-grade cells = the plotted Vector reference population"
        out.append(f"{cap_name(s, r['sample_role'])} ({r['well']}): n_cell_frames ({desc}) = {fmt_n(r[col])}, "
                   f"n_tracks (>= {c.cfg['analysis']['min_track_frames']} analysis-grade frames, 07 track_summary) = "
                   f"{fmt_n(r['n_unique_tracks'])}, n_fields = {fmt_n(r['n_fields'])}, n_wells = 1, "
                   f"n_biological_replicates = 1")
    return out


def save_fig(c, fig, name, caption_title, caption_lines, extra=None):
    if DISPLAY["compact"]:  # the panels no longer print n / notes: caption wording for the compact display
        subs_ = [("Panel header: ", "Per-sample n (listed below; not printed on the panels in the compact display): "),
                 ("extrapolated x50 are not drawn (status printed).",
                  "extrapolated x50 are not drawn (compact display: only fitted x50 values are printed)."),
                 ("Lower-panel text 'max P' = the highest bin value of that panel (display aid; same 05 table).",
                  "(The non-compact display also prints 'max P' = the highest bin value of each lower panel.)"),
                 ("counted in the panel text", "listed per sample below"),
                 ("onset times to 0.01 h in the legends", "onset times to 0.01 h in the track list below"),
                 ("mean_bc axes with < 3 labelled decades carry 1-2-5 ticks",
                  "mean_bc axes label decades (1-2-5 ticks only when the range spans < 1 decade)"),
                 ("(listed in the panel;", "(listed here;")]
        out_ = []
        for l_ in caption_lines:
            if isinstance(l_, str):
                for a_, b_ in subs_:
                    l_ = l_.replace(a_, b_)
            out_.append(l_)
        caption_lines = out_
    if DISPLAY["compact"]:
        sentence_case_figure(fig)
    path = os.path.join(c.out, name)
    tmp = path[:-4] + ".tmp.png"
    if extra is not None:  # explicit list replaces matplotlib's default artist set -> add all default artists back
        extra = list(fig.get_default_bbox_extra_artists()) + list(extra)
    fig.savefig(tmp, dpi=int(c.fc["dpi"]), bbox_inches="tight", pad_inches=0.08, facecolor="white",
                bbox_extra_artists=extra)
    plt.close(fig)
    os.replace(tmp, path)
    c.captions[name] = dict(title=caption_title, lines=caption_lines, generated=time.strftime("%Y-%m-%d %H:%M"),
                            scope=run_scope(c))
    c.log.info(f"wrote {name}")


def run_scope(c):
    """Data scope of this run (pilot / well / field filters) - a figure made for another scope is never reused."""
    a = c.args
    return json.dumps(dict(pilot=bool(a.pilot), wells=sorted(a.wells) if a.wells else None,
                           fields=sorted(int(f) for f in c.fields) if c.fields else None), sort_keys=True)


INPUT_FILES = [("07_summary", "sample_time_summary.csv"), ("07_summary", "sample_summary.csv"),
               ("07_summary", "gfp_rfp_concordance.csv"), ("06_morphology", "morphology_time_course.csv"),
               ("05_aggregation", "km_onset.csv"), ("05_aggregation", "km_onset_summary.csv"),
               ("05_aggregation", "expression_dependence.csv"), ("05_aggregation", "expression_dependence_bins.csv"),
               ("05_aggregation", "well_summary.csv"), ("05_aggregation", "track_onsets.parquet"),
               ("05_aggregation", "calls", "GFP"), ("05_aggregation", "calls", "RFP")]


def inputs_mtime(c):
    if "inputs_mtime" not in c.cache:
        ts = [os.path.getmtime(p) for p in (os.path.join(c.cfg["output_dir"], *q) for q in INPUT_FILES) if os.path.exists(p)]
        c.cache["inputs_mtime"] = max(ts) if ts else 0.0
    return c.cache["inputs_mtime"]


def want(c, name):
    if c.args.overwrite:
        return True
    p = os.path.join(c.out, name)
    if os.path.exists(p) and name in c.old_captions:
        old = c.old_captions[name]
        if old.get("scope") != run_scope(c) or os.path.getmtime(p) < inputs_mtime(c):
            c.log.info(f"redo {name} (made for another data scope or older than the 05/06/07 inputs)")
            return True
        c.captions[name] = old
        c.log.info(f"skip {name} (exists, same scope, newer than inputs; --overwrite to redo)")
        return False
    return True


def stacked_axes(fig, heights, gaps, ncol, left, right, top, bottom, wgap):
    """Grid of axes with explicit row heights / gaps in inches (gaps[i] = space below row i). Returns [rows, ncol]."""
    W, H = fig.get_size_inches()
    ratios, idx = [], []
    for i, h in enumerate(heights):
        idx.append(len(ratios))
        ratios.append(h)
        if i < len(heights) - 1:
            ratios.append(gaps[i])
    pw = (W - left - right - wgap * (ncol - 1)) / ncol
    gs = fig.add_gridspec(len(ratios), ncol, height_ratios=ratios, left=left / W, right=1 - right / W, top=1 - top / H,
                          bottom=bottom / H, hspace=0, wspace=wgap / pw)
    axes = np.empty((len(heights), ncol), object)
    for r_, gi in enumerate(idx):
        for j in range(ncol):
            axes[r_, j] = fig.add_subplot(gs[gi, j])
    return axes


# ----------------------------------------------------------------------------- small-multiple time series
def shared_ylim(df_all, cols, lown=None, lo0=True, pad=0.04):
    """y range over BOTH datasets (all drawn samples) so GFP and RFP figures share the axis."""
    if df_all is None or df_all.empty:
        return None
    d = df_all[df_all.sample_role != "empty_well"] if "sample_role" in df_all else df_all
    if lown and lown in d:
        d = d[~is_true(d[lown])]
    v = pd.concat([d[x].astype(float) for x in cols if x in d]) if any(x in d for x in cols) else pd.Series(dtype=float)
    v = v.replace([np.inf, -np.inf], np.nan).dropna()
    if v.empty:
        return None
    lo = 0.0 if lo0 else float(v.min())
    hi = float(v.max())
    span = max(hi - lo, 1e-9)
    return (lo if lo0 else lo - pad * span, hi + pad * span)


def ts_figure(c, ds, name, blocks, title, caption_title, caption_lines, notes=(), xmax=None):
    """blocks: list of dict(df, col, iqr=(lo,hi)|None, ci=(lo,hi)|None, ylabel, log, lown col|None, refs=[...],
    nf_col (contributing fields per bin), ntext {sample: header str}, line_label, color, ylim)."""
    panels = ds_samples(c, ds, roles=["polyX"], source=blocks[0]["df"])
    if not panels:  # no PolyX (e.g. control-only filter): show the controls themselves
        panels = ds_samples(c, ds, source=blocks[0]["df"])
    if not panels:
        c.log.warning(f"{name}: no data for {ds}")
        return
    ncol = max(1, min(int(c.fc["panel_cols"]), len(panels)))
    nrow_b = int(np.ceil(len(panels) / ncol))
    W, H = 1.9 * ncol + 0.6, 1.5 * nrow_b * len(blocks) + 0.75
    fig, axes = plt.subplots(nrow_b * len(blocks), ncol, figsize=(W, H), squeeze=False)
    if xmax is None:
        xmax = max([b["df"][b["df"].dataset == ds]["time_bin_h"].max() for b in blocks if not b["df"].empty] + [1]) + 0.5
    floor = float(c.fc["fluor_floor_counts"])
    fw = field_windows(c, ds)
    handles = {}
    ci_cols = []
    CI_LEG = "95% CI (field bootstrap, technical; band in the colour of its line)"
    letter = name.split("_")[1]
    thr_ = float(c.cfg["analysis"]["elongated_aspect_ratio"])
    cbo = [({k_: (v_.format(thr=f"{thr_:g}") if isinstance(v_, str) else v_)
             for k_, v_ in COMPACT_BLOCK.get((letter, bi), {}).items()} if DISPLAY["compact"] else {})
           for bi in range(len(blocks))]
    for bi, b in enumerate(blocks):
        col = b.get("color", DS_COLOR[ds])
        df = b["df"][b["df"].dataset == ds]
        if c.fc["drop_low_n"] and b.get("lown") and b["lown"] in df:
            df = df[~is_true(df[b["lown"]])]
        nfc = b.get("nf_col", "n_fields")
        refs = b.get("refs", list(c.fc["reference_samples"]))

        def yv(v):
            v = np.asarray(v, float)
            return np.clip(v, floor, None) if b.get("log") else v

        def xf(g, smp):  # bin centres, the last one clipped to that sample's last-field window end
            x = g.time_bin_h.to_numpy(float)
            w = fw.get(smp)
            if w is not None:
                x = np.minimum(x, w[1])
            few = (g[nfc].to_numpy(float) < c.min_nf) if nfc in g else np.zeros(len(g), bool)
            return x, few
        for k in range(nrow_b * ncol):
            ax = axes[bi * nrow_b + k // ncol, k % ncol]
            if k >= len(panels):
                ax.axis("off")
                continue
            s = panels[k]
            g = df[df["sample"] == s].sort_values("time_bin_h")
            for ref in refs:
                if ref == s:
                    continue
                r = df[df["sample"] == ref].sort_values("time_bin_h")
                if len(r) and np.isfinite(r[b["col"]].astype(float)).any():
                    xr, fr = xf(r, ref)
                    st = REF_STYLE.get(ref, dict(color="grey", lw=1, ls="-"))
                    h = plot_series(ax, xr, yv(r[b["col"]]), fr, st["color"], lw=st["lw"], ls=st["ls"], zorder=2,
                                    markers=False, label=f"{ref} (reference)")
                    handles[f"{ref} (reference; faint where < {c.min_nf} fields)" if DISPLAY["few"]
                            else cbo[bi].get("ref_labels", {}).get(ref, f"{ref} (reference)")] = h
                    KEEP_LEG.update(cbo[bi].get("ref_labels", {}).values())
            if len(g):
                x, few = xf(g, s)
                if b.get("iqr") and b["iqr"][0] in g:
                    handles["IQR of cells (cell-to-cell spread)"] = ax.fill_between(
                        x, yv(g[b["iqr"][0]]), yv(g[b["iqr"][1]]), color=IQR_COLOR, alpha=0.45, lw=0, zorder=1)
                if b.get("ci") and b["ci"][0] in g:
                    ax.fill_between(x, yv(g[b["ci"][0]]), yv(g[b["ci"][1]]), color=col, alpha=0.4, lw=0, zorder=3)
                    if col not in ci_cols:
                        ci_cols.append(col)
                    handles[CI_LEG] = tuple(Patch(facecolor=k, alpha=0.4, lw=0) for k in ci_cols)
                handles[b["line_label"]] = plot_series(ax, x, yv(g[b["col"]]), few, col, lw=1.6, label=b["line_label"])
                if few.any() and DISPLAY["few"]:
                    handles[few_label(c)] = Line2D([], [], color=DS_COLOR[ds], lw=0.7, marker="o", ms=2.4,
                                                   mfc="white", mec=DS_COLOR[ds], mew=0.7)
            if b.get("hline") is not None:
                handles[b.get("hline_label", f"y = {b['hline']}")] = ax.axhline(
                    float(b["hline"]), color="#6f6f6f", lw=0.8, ls=(0, (4, 2)), zorder=1.5)
            handles.update(mark_window(ax, c, ds, s))
            nn = b.get("ntext", {}).get(s)
            ax.set_title(name_of(c, ds, s) if DISPLAY["compact"] else
                         f"{name_of(c, ds, s)} ({well_of(c, ds, s)})" + (f"\n{nn}" if nn else ""), pad=2, fontsize=fz(6.8))
            if b.get("log"):
                ax.set_yscale("log")
            ax.set_xlim(0, xmax)
            if k % ncol == 0:  # compact: one y label per block (on its first row, centred on the block below)
                ax.set_ylabel(cbo[bi].get("ylabel", b["ylabel"]).replace("\n", " ").replace(">=", "≥") if k == 0 else "") \
                    if DISPLAY["compact"] else ax.set_ylabel(b["ylabel"])
            if k // ncol == nrow_b - 1 or k + ncol >= len(panels):
                ax.set_xlabel(tl() if bi == len(blocks) - 1 and (not DISPLAY["compact"] or k % ncol == ncol // 2) else "")
            _grid(ax, lw=0.3, color="#e6e6e6", zorder=0)
        blk = axes[bi * nrow_b:(bi + 1) * nrow_b].ravel()
        if b.get("ylim"):
            for a in blk:
                if a.axison:
                    a.set_ylim(*b["ylim"])
        else:  # shared y within a block (comparability across PolyX panels)
            lo = [a.get_ylim()[0] for a in blk if a.axison]
            hi = [a.get_ylim()[1] for a in blk if a.axison]
            if lo:
                for a in blk:
                    if a.axison:
                        a.set_ylim(min(lo), max(hi))
                        if not b.get("log") and b.get("ymin0", True):
                            a.set_ylim(bottom=0)
        if cbo[bi].get("ystep"):
            for a in blk:
                if a.axison:
                    a.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(cbo[bi]["ystep"]))
    if DISPLAY["compact"]:
        title = f"{ds_title(c, ds)}: {SHORT_TITLE.get(name.split('_')[1], '')}".rstrip(": ")
    st = fig.suptitle(title, x=0.01, y=1 - 0.1 / H, ha="left", va="top", fontsize=fz(8.5))
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.32 * FSCALE / H), h_pad=0.6)
    heads_txt = []
    if DISPLAY["compact"] and any(cb_.get("heading") for cb_ in cbo):
        # one heading band above every block: grow the figure and move the upper blocks up (positions in inches)
        gap_in = 0.34 * FSCALE
        W_, H_ = fig.get_size_inches()
        nb = len(blocks)
        H2 = H_ + gap_in * nb
        pos = {}
        for bi in range(nb):
            for q in range(nrow_b):
                for jj in range(ncol):
                    a = axes[bi * nrow_b + q, jj]
                    p_ = a.get_position()
                    pos[a] = (p_.x0, (p_.y0 * H_ + gap_in * (nb - 1 - bi)) / H2, p_.width, p_.height * H_ / H2)
        fig.set_size_inches(W_, H2)
        for a, (x0_, y0_, w_, h_) in pos.items():
            a.set_position([x0_, y0_, w_, h_])
        H = H2
        fig.canvas.draw()
        r_ = fig.canvas.get_renderer()
        for bi in range(nb):
            if not cbo[bi].get("heading"):
                continue
            row0 = [axes[bi * nrow_b, jj] for jj in range(ncol) if axes[bi * nrow_b, jj].axison]
            ytop_ = max(a.get_tightbbox(r_).y1 for a in row0) / fig.bbox.height
            heads_txt.append(fig.text(row0[0].get_position().x0, ytop_ + 0.06 / H, cbo[bi]["heading"], ha="left",
                                      va="bottom", fontsize=fz(7.6), fontweight="bold"))
    if DISPLAY["compact"]:
        fig.canvas.draw()  # axis-label positions are only final after a draw
        r_ = fig.canvas.get_renderer()
        for bi in range(len(blocks)):  # centre each block's single y label on the block
            col0 = [axes[bi * nrow_b + q, 0] for q in range(nrow_b) if axes[bi * nrow_b + q, 0].axison]
            if not col0:
                continue
            a0 = col0[0]
            p0, p1 = a0.get_position(), col0[-1].get_position()
            yc = (p0.y1 + p1.y0) / 2
            bb = a0.yaxis.label.get_window_extent(r_)
            xr_ = (bb.x1 - p0.x0 * fig.bbox.width) / (p0.width * fig.bbox.width)
            a0.yaxis.set_label_coords(xr_, (yc - p0.y0) / p0.height)
        ytop = max([a.get_tightbbox(r_).y1 for a in fig.axes if a.axison]
                   + [t.get_window_extent(r_).y1 for t in heads_txt]) / fig.bbox.height
        st.set_va("bottom")
        st.set_y(min(0.999, ytop + 0.12 / H))
    add_footer(fig, handles, [WIN_NOTE] + list(notes), ncol=3)
    save_fig(c, fig, name, caption_title, caption_lines)


def panel_ntext(c, ds, df, cf_col, nf_col):
    """sample -> (cell-frames, tracks >= min_track_frames (07 sample_summary), contributing fields)."""
    out = {}
    for s in ds_samples(c, ds, source=df):
        g = df[(df.dataset == ds) & (df["sample"] == s)]
        r = ss_row(c, ds, s)
        n = g[cf_col].sum() if cf_col in g else np.nan
        tr = r["n_unique_tracks"] if r is not None else np.nan
        nf = g[nf_col].max() if nf_col in g and len(g) else np.nan
        out[s] = (n, tr, nf)
    return out


def header_text(nt):
    return {s: f"{fmt_n(cf)} cf · {fmt_n(tr)} tr · {fmt_n(nf)} f" for s, (cf, tr, nf) in nt.items()}


def hdr_note(cf_def):
    return (f"Panel header: cf = {cf_def}; tr = tracks with >= 8 analysis-grade frames (07 sample_summary; the same "
            f"track definition in Figs C-G); f = fields contributing cell-frames to the plotted population.")


# ----------------------------------------------------------------------------- 05 call-file pass (C, D, E, H, J)
def calls_files(c, ds):
    d = os.path.join(c.cfg["output_dir"], "05_aggregation", "calls", ds)
    out = []
    if not os.path.isdir(d):
        return out
    wells = set(c.samples[c.samples.dataset == ds].well)
    for fn in sorted(os.listdir(d)):
        if not fn.endswith(".parquet"):
            continue
        well, f = fn[:-8].rsplit("_f", 1)
        if well not in wells or (c.fields and int(f) not in c.fields):
            continue
        out.append((well, int(f), os.path.join(d, fn)))
    return out


def calls_pass(c, ds):
    """One pass over the 05 call files of a dataset (column-pruned, field by field):
    per (well, field, time_bin) sums for the mean aggregation-index proxies (D, J), subsampled
    call-eligible cells + binned stats for H. Returns dict."""
    if ds in c.cache:
        return c.cache[ds]
    import pyarrow.parquet as pq
    fc = c.fc
    idx_cols = list(fc["agg_index_cols"])
    rng = np.random.default_rng(int(c.cfg["analysis"]["bootstrap_seed"]))
    edges = ac.expression_bins(c.cfg)
    files = calls_files(c, ds)
    nf_well = pd.Series([w for w, _, _ in files]).value_counts().to_dict()
    sums, scat, binned, hn = [], {}, {}, {}
    for well, f, p in files:
        have = pq.ParquetFile(p).schema_arrow.names
        cols = [x for x in ["sample", "sample_role", "track_id", "time_bin", "time_bin_h", "time_h", "analysis_grade",
                            "call_eligible", "log10_mean_bc"] + idx_cols if x in have]
        d = pd.read_parquet(p, columns=cols)
        if d.empty:
            continue
        sample, role = d["sample"].iloc[0], d["sample_role"].iloc[0]
        # fluorescence-based summaries over call-eligible (analysis-grade & expressing) cells; Vector (no FP) over
        # all analysis-grade cells = autofluorescence reference (same convention as 07 sample_time_summary)
        sel = d["analysis_grade"].astype(bool) if role == "no_fp_control" else d["call_eligible"].astype(bool)
        e = d[sel]
        if "time_bin_h" not in e:
            e = e.assign(time_bin_h=(e["time_bin"] + 0.5) * float(c.cfg["analysis"]["time_bin_h"]))
        for col in [x for x in idx_cols if x in e]:
            v = e[col].astype(float)
            g = pd.DataFrame({"time_bin": e["time_bin"], "time_bin_h": e["time_bin_h"], "v": v,
                              "ok": np.isfinite(v)}).groupby(["time_bin", "time_bin_h"])
            agg = g.agg(s=("v", lambda x: np.nansum(x)), n=("ok", "sum")).reset_index()
            agg["n_tracks"] = e.groupby("time_bin")["track_id"].nunique().reindex(agg.time_bin).to_numpy()
            agg = agg.assign(dataset=ds, sample=sample, sample_role=role, well=well, field=f, metric=col)
            sums.append(agg)
        if role != "no_fp_control" and "log10_mean_bc" in e and "aggregation_index" in e:
            x = e["log10_mean_bc"].to_numpy(np.float32)
            y = e["aggregation_index"].to_numpy(np.float32)
            ok = np.isfinite(x) & np.isfinite(y)
            x, y, tid = x[ok], y[ok], e["track_id"].to_numpy()[ok]
            cap = int(np.ceil(int(fc["scatter_max_points"]) / max(1, nf_well.get(well, 1))))
            pick = rng.choice(len(x), size=min(cap, len(x)), replace=False) if len(x) else np.array([], int)
            scat.setdefault(sample, []).append((x[pick], y[pick]))
            b = np.clip(np.digitize(x, edges) - 1, 0, len(edges) - 2).astype(np.int16)
            binned.setdefault(sample, []).append((b, y))
            h = hn.setdefault(sample, dict(n_cell_frames=0, tracks=set(), fields=set(), well=well))
            h["n_cell_frames"] += int(len(x))
            h["tracks"].update(pd.unique(tid))
            if len(x):  # a field counts only if it contributes >= 1 call-eligible cell-frame (display count)
                h["fields"].add(f)
        del d, e
    out = dict(sums=pd.concat(sums, ignore_index=True) if sums else pd.DataFrame())
    out["scatter"] = {s: (np.concatenate([a for a, _ in v]), np.concatenate([b for _, b in v])) for s, v in scat.items()}
    bstats = {}
    for s, v in binned.items():
        b = np.concatenate([a for a, _ in v])
        y = np.concatenate([q for _, q in v])
        rows = []
        for k in np.unique(b):
            yy = y[b == k]
            if len(yy) >= int(fc["binned_min_cells"]):
                rows.append(dict(x=(edges[k] + edges[k + 1]) / 2, median=float(np.median(yy)), mean=float(yy.mean()),
                                 q90=float(np.quantile(yy, 0.9)), n=len(yy)))
        bstats[s] = pd.DataFrame(rows)
    out["binned"] = bstats
    out["hn"] = {s: dict(n_cell_frames=h["n_cell_frames"], n_tracks=len(h["tracks"]), n_fields=len(h["fields"]),
                         well=h["well"]) for s, h in hn.items()}
    # field-bootstrap CI of the pooled mean (sum / n over resampled fields) per well x time bin
    mean_rows = []
    sm = out["sums"]
    min_n = int(c.cfg["timeseries_analysis"]["min_cells_per_time_bin"])
    if not sm.empty:
        for col, g in sm.groupby("metric"):
            bt = ac.field_bootstrap(g, lambda x: float(x["s"].sum() / x["n"].sum()) if x["n"].sum() > 0 else np.nan,
                                    c.cfg, by=("dataset", "sample", "well", "time_bin"),
                                    n_boot=int(fc["fig_n_boot"]))
            nn = g.groupby(["dataset", "sample", "well", "time_bin"]).agg(n_cell_frames=("n", "sum"),
                                                                           n_tracks=("n_tracks", "sum"),
                                                                           time_bin_h=("time_bin_h", "first"),
                                                                           sample_role=("sample_role", "first"))
            bt = bt.merge(nn.reset_index(), on=["dataset", "sample", "well", "time_bin"])
            bt["metric"] = col
            bt["low_n"] = bt["n_cell_frames"] < min_n
            mean_rows.append(bt)
    out["means"] = pd.concat(mean_rows, ignore_index=True) if mean_rows else pd.DataFrame()
    c.cache[ds] = out
    return out


def metric_wide(means, metric):
    m = means[means.metric == metric].rename(columns={"estimate": "mean", "ci_lo": "mean_ci_lo", "ci_hi": "mean_ci_hi"})
    return m


def sts_ff(c, ds):
    """07 sample_time_summary rows of ds + n_fields_fluor = fields with >= 1 cell-frame of the plotted fluorescence
    population (call-eligible; Vector: analysis-grade) per time bin, counted from the 05 call files."""
    key = ("stsff", ds)
    if key in c.cache:
        return c.cache[key]
    s = c.sts[c.sts.dataset == ds].copy()
    sm = calls_pass(c, ds)["sums"]
    if sm.empty:
        s["n_fields_fluor"] = s["n_fields"]
    else:
        m = sm[(sm.metric == list(c.fc["agg_index_cols"])[0]) & (sm.n > 0)]
        ff = m.groupby(["sample", "time_bin"]).field.nunique().rename("n_fields_fluor").reset_index()
        s = s.merge(ff, on=["sample", "time_bin"], how="left")
        s["n_fields_fluor"] = s["n_fields_fluor"].fillna(0)
    c.cache[key] = s
    return s


# ----------------------------------------------------------------------------- A: montage
def img_cmap(ds):
    return mcolors.LinearSegmentedColormap.from_list(f"k2{ds}", ["#000000", DS_IMG[ds]])


def field_for(c, ds, well):
    files = ac.feature_files(c.cfg, [ds], [well], c.fields)
    have = sorted({f for _, _, f, _ in files})
    for f in c.fc["montage_field_preference"]:
        if int(f) in have:
            return int(f)
    return have[0] if have else None


def gamma_ticks(lo, hi, gamma, min_sep=0.075):
    """Round count values for a gamma-compressed colour bar, spaced >= min_sep apart in display units."""
    out, last = [], -1.0
    for v in sorted({m * 10 ** e for e in range(0, 7) for m in (1, 2, 3, 5)}):
        if not (lo < v < hi):
            continue
        p = ((v - lo) / (hi - lo)) ** gamma
        if p - last >= min_sep and 0.02 < p < 0.96:
            out.append(v)
            last = p
    return out


def fig_A(c, ds):
    name = f"fig_A_montage_{ds}.png"
    if not want(c, name):
        return
    mm = movies_mod()
    cfg, fc = c.cfg, c.fc
    AF = float(fc.get("compact_font_scale_A", 1.7)) if DISPLAY["compact"] else 1.0  # large canvas: extra text scale
    samples = ds_samples(c, ds, source=c.ss) or ds_samples(c, ds)
    if fc.get("montage_include_none", False):
        samples += [s for s in ds_samples(c, ds, roles=["empty_well"]) if s not in samples]
    fw = field_windows(c, ds)
    ends = [fw[s][1] for s in samples if s in fw]
    t_end = float(np.max(ends)) if ends else None
    ft_all = common.load_frame_times(cfg, ds)
    crop = int(fc["montage_crop_px"])
    rows = []
    for s in samples:
        r = srow(c, ds, s)
        f = field_for(c, ds, r["well"])
        if f is None:
            continue
        ft = ft_all[(ft_all.well == r["well"]) & (ft_all.field == f) & ft_all.frame_usable].sort_values("timepoint")
        if ft.empty:
            continue
        tracks = mm.read_tracks(cfg, ds, r["well"], f)
        rel = mm.reliability_map(cfg, ds, r["well"], f, tracks)
        tps = ft.timepoint.to_numpy()
        cy, cx, _, _ = mm.auto_crop(cfg, ds, r["well"], f, crop, tracks, tps, rel, int(cfg["movies"]["crop_search_step_px"]))
        te = t_end if t_end else ft.time_min.max() / 60
        targets = np.linspace(0, te, int(fc["montage_n_timepoints"]))
        th = ft.time_min.to_numpy() / 60
        picks = [int(tps[np.argmin(np.abs(th - t))]) for t in targets]
        tiles = []
        for tp in picks:
            im = common.read_channel(cfg, ds, r["well"], f, cfg["quant_channel_role"], tp)[cy:cy + crop, cx:cx + crop]
            tiles.append((tp, float(th[tps == tp][0]), im.astype(np.float32), rel.get(tp)))
        if r["sample_role"] == "empty_well":  # no cells -> no segmentation window by construction; do not flag
            tiles = [(a_, b_, c_, None) for a_, b_, c_, _ in tiles]
        rows.append(dict(sample=s, role=r["sample_role"], well=r["well"], field=f, crop=(cy, cx), tiles=tiles))
    if not rows:
        return
    pool = np.concatenate([t[2].ravel()[::7] for r in rows for t in r["tiles"]])
    lo, hi = np.percentile(pool, fc["montage_percentiles"])
    gam = float(fc["montage_gamma"])
    norm = mcolors.PowerNorm(gamma=gam, vmin=lo, vmax=hi, clip=True)
    ncol = int(fc["montage_n_timepoints"])
    # two side-by-side blocks of rows (display order runs down the left block, then down the right block)
    nblk = 2 if len(rows) > 12 else 1
    nr = int(np.ceil(len(rows) / nblk))
    tile, left, gap, top, bot = 1.25, 1.0, 1.0, 0.62, 1.3
    bw = tile * ncol
    W, H = left + nblk * bw + (nblk - 1) * gap + 0.1, tile * nr + top + bot
    fig = plt.figure(figsize=(W, H))
    axes = np.empty((len(rows), ncol), dtype=object)
    for i in range(len(rows)):
        b_, ii = divmod(i, nr)
        x0 = left + b_ * (bw + gap)
        for j in range(ncol):
            axes[i, j] = fig.add_axes([(x0 + j * tile + 0.025) / W, (H - top - (ii + 1) * tile + 0.025) / H,
                                       (tile - 0.05) / W, (tile - 0.05) / H])
    cmap = img_cmap(ds)
    px_um = float(cfg["pixel_size_um"])
    box = dict(boxstyle="square,pad=0.18", fc="black", ec="none", alpha=0.62)
    role_txt = {"fp_only_control": "\n(FP only)", "no_fp_control": "\n(no FP)"}
    for i, r in enumerate(rows):
        for j, (tp, t_h, im, inwin) in enumerate(r["tiles"]):
            ax = axes[i, j]
            mi = ax.imshow(im, cmap=cmap, norm=norm, interpolation="nearest")
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_color("#d62728" if inwin is False else "#bbbbbb")
                sp.set_linewidth(1.6 if inwin is False else 0.5)
            ax.text(4, 4, f"{t_h:.1f} h" + (" (outside window)" if inwin is False and not DISPLAY["compact"] else ""),
                    color="white",
                    fontsize=AF * fz(5.6), va="top", ha="left", bbox=box)
            if j == 0:
                ax.set_ylabel(f"{disp_name(r['sample'], r['role'])}" if DISPLAY["compact"] else
                              f"{disp_name(r['sample'], r['role'])}{role_txt.get(r['role'], '')}\n{r['well']} "
                              f"f{r['field']:02d}", fontsize=AF * fz(6.6), rotation=0, ha="right", va="center", labelpad=4)
            if i == 0 and j == 0:
                L = float(fc["scale_bar_um"]) / px_um
                if DISPLAY["compact"]:  # larger label: the dark box is sized from the label's extent
                    t_ = ax.text(0, 0, f"{fc['scale_bar_um']:g} µm", color="white", fontsize=AF * fz(5.6),
                                 ha="center", va="bottom", zorder=4)
                    bb_ = t_.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transData.inverted())
                    tw_, th_ = abs(bb_.x1 - bb_.x0), abs(bb_.y1 - bb_.y0)
                    wbox = max(L, tw_) + 14
                    xc_, yb_ = crop - 6 - wbox / 2, crop - 10
                    t_.set_position((xc_, yb_ - 5))
                    ax.add_patch(Rectangle((xc_ - wbox / 2, yb_ - 5 - th_ - 6), wbox, th_ + 17, facecolor="black",
                                           alpha=0.62, lw=0, zorder=3))
                    ax.plot([xc_ - L / 2, xc_ + L / 2], [yb_, yb_], color="white", lw=2, zorder=4)
                else:
                    ax.add_patch(Rectangle((crop - 14 - L, crop - 30), L + 10, 26, facecolor="black", alpha=0.62, lw=0))
                    ax.plot([crop - 9 - L, crop - 9], [crop - 10, crop - 10], color="white", lw=2)
                    ax.text(crop - 9 - L / 2, crop - 14, f"{fc['scale_bar_um']:g} µm", color="white", fontsize=AF * fz(5.6),
                            ha="center", va="bottom")
    cax = fig.add_axes([left / W, 0.86 / H, 1 - (left + 0.1) / W, 0.11 / H])
    cb = fig.colorbar(mi, cax=cax, orientation="horizontal")
    tv = gamma_ticks(lo, hi, gam)
    cb.set_ticks(tv)
    cb.set_ticklabels([f"{v:,.0f}" for v in tv])
    cb.ax.tick_params(labelsize=AF * fz(6))
    cb.set_label("fluorescence intensity [raw counts]", fontsize=AF * fz(6.3)) if DISPLAY["compact"] else \
    cb.set_label(f"raw {ds} fl_low counts (not background-corrected; display range {lo:,.0f}–{hi:,.0f}, the same for all "
                 f"rows)\ngamma {gam:g} display (square-root-like): equal steps along the bar are NOT equal steps in "
                 f"counts\ndark tile ≠ no cells: non- / low-expressing cells are near background at this range (e.g. "
                 f"{dark_example(c, ds, PX_FIG)}; Vector has no FP)", fontsize=AF * fz(6.3))
    st = fig.suptitle(f"{ds_title(c, ds)}: time-lapse examples" if DISPLAY["compact"] else
                 f"A  {ds_title(c, ds)}: representative time-lapse crops ({crop} px = {crop * px_um:.0f} µm), "
                 f"{TIME_LABEL}", x=0.01, y=1 - 0.16 / H, ha="left", va="top", fontsize=AF * fz(8.5))
    if DISPLAY["compact"]:
        snug_title(fig, st)
        fig.legend([Patch(facecolor="none", edgecolor="#d62728", lw=1.6)], ["outside reliable window"], loc="lower right",
                   bbox_to_anchor=(0.995, st.get_position()[1]), frameon=False, fontsize=AF * fz(6.6), handlelength=1.4)
    lines = [f"Raw quantification channel ({cfg['quant_channel_role']}) of one field per sample (rows in the display "
             f"order FP, {PX_CAP} A..Y, Vector, running down the left block and then down the right block; empty wells are "
             f"not shown); crop chosen by the 09 auto-crop rule (window "
             f"of {crop} px with the most tracked cell centroids at the middle frame of the reliable segmentation "
             f"window). {len(rows[0]['tiles'])} timepoints evenly spaced between 0 h and "
             f"{t_end if t_end else float('nan'):.1f} h (the latest reliable-window end among this dataset's samples); "
             f"nearest usable frame per well (actual time printed in each tile). Red frame = frame outside that "
             f"well's reliable segmentation window (image itself is still valid; quantification there is excluded).",
             f"Display: ONE fixed range for the whole dataset = {fc['montage_percentiles']} percentiles of all montage "
             f"pixels ({lo:.0f}-{hi:.0f} counts), power-law gamma {gam:g} (colour-bar ticks at round count values; "
             f"their uneven spacing shows the square-root-like scale) -> brightness is comparable between rows of this "
             f"figure but NOT between GFP and RFP figures (different fluorophores / exposures).",
             "A (nearly) black tile does NOT mean that no cells are present: non-expressing or weakly expressing cells "
             "are close to background at this fixed range (Vector has no FP at all; low-expressing wells such as "
             f"{dark_example(c, ds, PX_CAP)} look dark). Cell presence is shown by the bright-field/masks in Fig B and the cell counts in "
             "the captions of Figs F/G.",
             "Puncta visible here are image phenotypes ('puncta/foci', 'aggregation-like'); fluorescence alone cannot "
             "prove physical aggregation. RFP bright-field contains mScarlet bleed-through (RFP masks partly "
             "fluorescence-driven).", N_NOTE]
    lines += [f"{cap_name(r['sample'], r['role'])} ({r['well']}): field {r['field']}, crop y={r['crop'][0]} "
              f"x={r['crop'][1]}, timepoints {[t[0] for t in r['tiles']]}; n_fields shown = 1, n_wells = 1, "
              f"n_biological_replicates = 1" for r in rows]
    save_fig(c, fig, name, f"Figure A ({ds_title(c, ds, cap=True)}) - representative time-lapse montage", lines)


def dark_example(c, ds, px):
    """Display text: wells that look dark in the fig A montage of this dataset (checked by eye)."""
    ex = {"GFP": ["F"], "RFP": ["P", "K"]}.get(ds, [])
    have = set(ds_samples(c, ds))
    return f"{ds} " + ", ".join(f"{px.replace('X', '')}{s} ({well_of(c, ds, s)})" for s in ex if s in have)


# ----------------------------------------------------------------------------- B: overlay
def overlay_sample(c, ds):
    want_s = c.fc.get("overlay_sample", "auto")
    px = ds_samples(c, ds, roles=["polyX"], source=c.ss)
    if want_s != "auto" and want_s in ds_samples(c, ds):
        return want_s
    if px:
        sub = c.ss[(c.ss.dataset == ds) & c.ss["sample"].isin(px)]
        v = sub["late_frac_puncta_positive_rel_fp"].astype(float)
        if v.notna().any():
            return sub.loc[v.idxmax(), "sample"]
        return px[0]
    allx = ds_samples(c, ds)
    return allx[0] if allx else None


def touching_pairs(m, reach=2):
    """Label pairs whose masks are <= reach px apart (shift test)."""
    pairs = set()
    Hh, Ww = m.shape
    for dy in range(0, reach + 1):
        for dx in range(-reach, reach + 1):
            if (dy == 0 and dx <= 0) or dy * dy + dx * dx > reach * reach:
                continue
            a = m[0:Hh - dy, max(0, -dx):Ww - max(0, dx)]
            b = m[dy:Hh, max(0, dx):Ww - max(0, -dx)]
            ok = (a > 0) & (b > 0) & (a != b)
            if ok.any():
                pairs |= set(zip(a[ok].tolist(), b[ok].tolist()))
    return pairs


def colour_tracks(masks, lab2tids, palette):
    """Greedy graph colouring: tracks whose masks touch in any shown frame get different palette colours."""
    adj = {}
    for m, l2t in zip(masks, lab2tids):
        for t in l2t.values():
            adj.setdefault(t, set())
        for a, b in touching_pairs(m):
            ta, tb = l2t.get(int(a)), l2t.get(int(b))
            if ta is not None and tb is not None and ta != tb:
                adj[ta].add(tb)
                adj[tb].add(ta)
    col = {}
    for t in sorted(adj, key=lambda t_: (-len(adj[t_]), str(t_))):
        used = {col[n] for n in adj[t] if n in col}
        k = next(i for i in range(len(palette) + len(adj[t]) + 1) if i not in used)
        col[t] = k
    return {t: palette[k % len(palette)] for t, k in col.items()}


def fig_B(c, ds):
    name = f"fig_B_overlay_{ds}.png"
    if not want(c, name):
        return
    mm = movies_mod()
    from scipy import ndimage as ndi
    from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
    import matplotlib.font_manager as fm
    cfg, fc = c.cfg, c.fc
    s = overlay_sample(c, ds)
    if s is None:
        return
    r = srow(c, ds, s)
    f = field_for(c, ds, r["well"])
    if f is None:
        return
    ft = common.load_frame_times(cfg, ds)
    ft = ft[(ft.well == r["well"]) & (ft.field == f) & ft.frame_usable].sort_values("timepoint")
    tracks = mm.read_tracks(cfg, ds, r["well"], f)
    rel = mm.reliability_map(cfg, ds, r["well"], f, tracks)
    tps = ft.timepoint.to_numpy()
    crop = int(fc["overlay_crop_px"])
    cy, cx, tmid, _ = mm.auto_crop(cfg, ds, r["well"], f, crop, tracks, tps, rel, int(cfg["movies"]["crop_search_step_px"]))
    n = int(fc["overlay_n_frames"])
    i0 = max(0, min(len(tps) - n, int(np.searchsorted(tps, tmid)) - n // 2))
    picks = [int(t) for t in tps[i0:i0 + n]]
    th = dict(zip(ft.timepoint, ft.time_min / 60))
    sl = (slice(cy, cy + crop), slice(cx, cx + crop))
    method = cfg["foci"]["primary_method"]
    fparams = cfg["foci"][method]
    margin = int(cfg["movies"]["foci_margin_px"])
    fls, bfs, masks, focs, areas = [], [], [], [], []
    prev_bg = None
    for tp in picks:
        fl_full = common.read_channel(cfg, ds, r["well"], f, cfg["quant_channel_role"], tp).astype(np.float32)
        m_full = common.read_mask(cfg, ds, r["well"], f, tp)
        bgv, _ = mm.field_background(fl_full, m_full, cfg, prev_bg)  # display-only simple field background
        prev_bg = bgv
        focs.append(np.asarray(mm.detect_foci_crop(fl_full, m_full, bgv, sl, method, fparams, margin)))
        areas.append(np.bincount(m_full.ravel()))
        fls.append(fl_full[sl])
        bfs.append(common.read_channel(cfg, ds, r["well"], f, "bf", tp)[sl].astype(np.float32))
        masks.append(m_full[sl])
    # 05 puncta-positive calls of these cell-frames (quantitative pipeline) -> '+' after the track ID
    pos = set()
    pcall = os.path.join(cfg["output_dir"], "05_aggregation", "calls", ds, f"{r['well']}_f{f:02d}.parquet")
    if os.path.exists(pcall):
        d = pd.read_parquet(pcall, columns=["timepoint", "label", "call_eligible", "puncta_positive"])
        d = d[d.timepoint.isin(picks) & d.call_eligible.astype(bool) & d.puncta_positive.fillna(False).astype(bool)]
        pos = set(zip(d.timepoint.astype(int), d.label.astype(int)))
    flo, fhi = np.percentile(np.concatenate([x.ravel() for x in fls]), cfg["movies"]["fl_percentiles"])
    blo, bhi = np.percentile(np.concatenate([x.ravel() for x in bfs]), cfg["movies"]["bf_percentiles"])
    tr = tracks if tracks is not None else pd.DataFrame(columns=["timepoint", "label", "track_id"])
    l2ts = []
    for tp in picks:
        t = tr[tr.timepoint == tp]
        l2ts.append({int(a): b for a, b in zip(t.label, t.track_id)})
    tcol = colour_tracks(masks, l2ts, TRACK_PALETTE)
    W, H = 2.3 * n + 0.5, 4.95
    fig, axes = plt.subplots(2, n, figsize=(W, H), squeeze=False)
    stroke = [pe.Stroke(linewidth=1.9, foreground="black"), pe.Normal()]
    n_obj, tids, n_foc, n_pos = 0, set(), 0, 0
    edge = 16 if DISPLAY["compact"] else 7
    has_untracked = False
    for j, tp in enumerate(picks):
        m, l2t, F = masks[j], l2ts[j], focs[j]
        labs = np.unique(m[m > 0])
        for row, (im, lo, hi, gam) in enumerate([(fls[j], flo, fhi, cfg["movies"]["fl_gamma"]),
                                                 (bfs[j], blo, bhi, cfg["movies"]["bf_gamma"])]):
            rgb = mm.to_display(im, lo, hi, float(gam)).astype(np.float32) / 255
            if row == 0:
                rgb = rgb * np.array(mcolors.to_rgb(DS_IMG[ds]))[None, None, :]
            ax = axes[row, j]
            ax.imshow(rgb, interpolation="nearest")
            for L in labs:
                tid = l2t.get(int(L))
                has_untracked |= tid is None
                colr = tcol.get(tid, "#9e9e9e") if tid is not None else "#9e9e9e"
                cs = ax.contour((m == L).astype(np.float32), levels=[0.5], colors=[colr],
                                linewidths=0.8 if tid is not None else 0.6,
                                linestyles="solid" if tid is not None else (0, (2.0, 1.6)))
                cs.set_path_effects(stroke)
            if row == 0:
                Fd = ndi.binary_dilation(F > 0)  # ring just outside each focus -> the spot itself stays visible
                if Fd.any():
                    cs = ax.contour(Fd.astype(np.float32), levels=[0.5], colors=[FOCI_COLOR[ds]], linewidths=0.75)
                    cs.set_path_effects([pe.Stroke(linewidth=1.5, foreground="black"), pe.Normal()])
                n_foc += int(np.unique(F[F > 0]).size)
                n_obj += len(labs)
                for L in labs:
                    tid = l2t.get(int(L))
                    if tid is None:
                        continue
                    tids.add(tid)
                    yy, xx = np.nonzero(m == L)
                    ym, xm = yy.mean(), xx.mean()
                    full = areas[j][int(L)] if int(L) < len(areas[j]) else len(yy)
                    if len(yy) < 0.5 * full or min(ym, xm, crop - 1 - ym, crop - 1 - xm) < edge:
                        continue  # cell cut by the crop edge: no ID (it would be clipped)
                    isp = (int(tp), int(L)) in pos
                    n_pos += int(isp)
                    (axes[1, j] if DISPLAY["compact"] else ax).text(
                        xm, ym, f"{mm.track_num(tid)}" + ("+" if isp else ""), color=tcol.get(tid, "white"),
                            fontsize=fz(5.2), ha="center", va="center", fontweight="bold", clip_on=True,
                            path_effects=[pe.withStroke(linewidth=1.6, foreground="black")])
                inw = rel.get(tp)
                ax.set_title(f"{th[tp]:.1f} h" if DISPLAY["compact"] else
                             f"t{tp:03d}  {th[tp]:.2f} h" + ("  [outside window]" if inw is False else ""), pad=2,
                             color="#d62728" if inw is False else "black")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_xlim(-0.5, crop - 0.5)
            ax.set_ylim(crop - 0.5, -0.5)
    axes[0, 0].set_ylabel("fluorescence" if DISPLAY["compact"] else
                          f"{ds} fl_low + outlines + foci\n(number = track ID, + = 05 puncta call)", fontsize=fz(6.5))
    axes[1, 0].set_ylabel("bright field" if DISPLAY["compact"] else "bright-field + outlines", fontsize=fz(6.5))
    L = float(fc["scale_bar_um"]) / float(cfg["pixel_size_um"])
    sb = AnchoredSizeBar(axes[1, 0].transData, L, f"{fc['scale_bar_um']:g} µm", "lower left", pad=0.3, borderpad=0.25,
                         sep=2, color="white", frameon=True, size_vertical=1.6, fontproperties=fm.FontProperties(size=fz(5.8)))
    sb.patch.set_facecolor("black")
    sb.patch.set_alpha(0.7)
    sb.patch.set_edgecolor("none")
    axes[1, 0].add_artist(sb)
    st = fig.suptitle(f"{ds} ({_fl(c, ds)}–{disp_name(s, r['sample_role'])}): segmentation and tracking" if DISPLAY["compact"] else
                 f"B  {ds_title(c, ds)} {disp_name(s, r['sample_role'])} ({r['well']} f{f:02d}): segmentation (cellpose) + "
                 f"tracking + foci ({method}), {n} consecutive frames (15 min)", x=0.01, y=1 - 0.08 / H, ha="left",
                 va="top", fontsize=fz(8.5))
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.3 / H), w_pad=0.4, h_pad=0.3)
    snug_title(fig, st)
    handles = {"cell outline, colour = track (orange/blue/red/lavender/yellow; touching tracks differ)":
                   tuple(Line2D([], [], color=k, lw=1.2, path_effects=stroke) for k in TRACK_PALETTE),
               "object without a track (grey, dashed)": Line2D([], [], color="#9e9e9e", lw=0.8, ls=(0, (2.0, 1.6)),
                                                               path_effects=stroke),
               f"focus contour ({method}, display-only re-detection)": Line2D([], [], color=FOCI_COLOR[ds], lw=1.0,
                                                                            path_effects=stroke)}
    if DISPLAY["compact"]:
        if not has_untracked:
            handles.pop("object without a track (grey, dashed)")
        handles["12+ (bright field) = track ID, + = puncta-positive"] = Line2D([], [], ls="none")
        KEEP_LEG.add("12+ (bright field) = track ID, + = puncta-positive")
    add_footer(fig, handles, [
        "Number = 03 track ID (same colour as its outline); '+' after the ID = that cell-frame is puncta-positive in the "
        "05 call file (quantitative pipeline, per-cell annulus background). Focus contours are a display-only "
        f"re-detection with foci.detect ({method}, cfg foci.{method}) and ONE simple field background (as in 09 movies), "
        "so they can differ slightly from the 05 calls. IDs of cells cut by the crop edge are omitted."], ncol=3)
    lines = [f"Crop {crop} px ({crop * float(cfg['pixel_size_um']):.0f} µm) of {r['well']} field {f} (09 auto-crop rule), "
             f"frames {picks} centred on the middle of the reliable segmentation window. Outline colour = 03 track "
             f"(high-contrast palette assigned so that touching tracks get different colours; dashed grey = object without a "
             f"track); number = track ID, '+' = 05 puncta-positive call of that cell-frame. Top: fl_low (display range "
             f"{cfg['movies']['fl_percentiles']} percentiles of these crops, gamma {cfg['movies']['fl_gamma']}) with "
             f"focus contours (drawn just outside each focus); bottom: bright-field with the same outlines.",
             f"Focus contours: DISPLAY ONLY - foci.detect with the primary method '{method}' and cfg foci.{method} "
             f"parameters, run on the cells touching the crop with one simple field background (median of non-cell "
             f"pixels far from cells; 09 movies convention). The quantitative 04/05 foci features use per-cell annulus "
             f"backgrounds, so single contours can differ from the 05 calls ('+'). Shown: {n_foc} focus contours, "
             f"{n_pos} labelled cell-frames with a 05 puncta-positive call.",
             f"Sample choice: {fc.get('overlay_sample', 'auto')} ('auto' = {PX_CAP} with the highest late-window "
             f"puncta-positive fraction relative to FP, 07 sample_summary).",
             "Caveats: in dense regions some out-of-focus / second-layer cells are not masked even inside the reliable "
             "window; RFP bright-field contains mScarlet bleed-through (RFP masks partly fluorescence-driven); "
             "bud/split links are candidate events (include segmentation flicker).",
             f"Shown: {n_obj} object-frames, {len(tids)} tracks, n_fields = 1, n_wells = 1, n_biological_replicates = 1.",
             N_NOTE]
    save_fig(c, fig, name, f"Figure B ({ds_title(c, ds, cap=True)}) - segmentation and tracking overlay", lines)


# ----------------------------------------------------------------------------- C-G time series
def vector_range_text(c, ds, col):
    v = c.sts[(c.sts.dataset == ds) & (c.sts.sample_role == "no_fp_control")]
    if "low_n_fluor" in v:
        v = v[~is_true(v.low_n_fluor)]
    v = v[col].astype(float).dropna() if col in v else pd.Series(dtype=float)
    return (float(v.min()), float(v.max())) if len(v) else None


def fig_C(c, ds):
    name = f"fig_C_fluorescence_{ds}.png"
    if c.sts.empty or not want(c, name):
        return
    df = sts_ff(c, ds)
    nt = panel_ntext(c, ds, df, "n_cell_frames_fluor", "n_fields_fluor")
    blocks = [dict(df=df, col="mean_bc_median", iqr=("mean_bc_q25", "mean_bc_q75"),
                   ci=("mean_bc_median_ci_lo", "mean_bc_median_ci_hi"), ylabel="fluorescence intensity (median of cells) [a.u.]" if DISPLAY["compact"] else f"mean_bc ({ds}, counts)", log=True,
                   lown="low_n_fluor", line_label="median of cells", nf_col="n_fields_fluor", ntext=header_text(nt))]
    vr = vector_range_text(c, ds, "mean_bc_median")
    vtxt = f" (actual medians {vr[0]:.2f}-{vr[1]:.2f} counts)" if vr else ""
    notes = [hdr_note("call-eligible cell-frames (analysis-grade & expressing)"),
             f"Vector (no FP): all analysis-grade cells = autofluorescence reference; values <= 1 count are drawn at the "
             f"1-count display floor of the log axis{vtxt}. Absolute intensities are NOT comparable between GFP and RFP."]
    lines = ["Per-cell background-corrected mean intensity (mean_bc, quant channel) per 1-h time bin: median line, "
             "IQR band (grey; cell-to-cell spread) and " + CI_NOTE + " of the median (band in the dataset colour). "
             f"{PX_CAP} and FP: call-eligible cells (analysis-grade AND expressing = mean_bc > 99th pct of Vector cells, "
             "same dataset & time bin); Vector: all analysis-grade cells (autofluorescence reference; values <= 1 count "
             f"drawn at the 1-count floor{vtxt}). FP (black dashed) and Vector (blue dotted) medians are repeated in every "
             f"panel. Panels in the display order {PX_CAP} A..Y. Analysis-grade = segmentation_qc ok, not saturated, "
             "inside the latched reliable segmentation window (" + WIN_CAP + "; no data beyond it). Bins are drawn at "
             "their centre, the last bin clipped to the red line. Bins with < 20 cells are not drawn"
             + few_cap(c, refs=True) + ". Absolute intensities are NOT comparable between GFP and RFP.",
             "Panel header: cf = call-eligible cell-frames; tr = unique tracks with >= 8 analysis-grade frames (07 "
             "sample_summary; same track definition in Figs C-G); f = fields contributing call-eligible cell-frames.",
             N_NOTE]
    lines += n_lines(c, ds, nt, "call-eligible; Vector: all analysis-grade", ">= 8 analysis-grade frames, 07 track_summary")
    ts_figure(c, ds, name, blocks, f"C  {ds_title(c, ds)}: fluorescence (mean_bc, log scale) vs time",
              f"Figure C ({ds_title(c, ds, cap=True)}) - fluorescence vs time", lines, notes=notes)


def median_nonzero_text(c, ds):
    """Samples of ds whose per-bin median aggregation_index is > 0 in some bins (07 sample_time_summary)."""
    s = c.sts[(c.sts.dataset == ds)]
    if "aggregation_index_median" not in s:
        return ""
    if "low_n_fluor" in s:
        s = s[~is_true(s.low_n_fluor)]
    nz = s[s.aggregation_index_median.astype(float) > 0].groupby("sample").size()
    nb = s.groupby("sample").size()
    if nz.empty:
        return "the median is 0 in every bin of every well"
    parts = [f"{name_of(c, ds, x, cap=True)} {int(nz[x])}/{int(nb[x])} bins" for x in ds_samples(c, ds) if x in nz.index]
    return "the median is 0 in all other wells / bins; exceptions with median > 0: " + ", ".join(parts)


def fig_D(c, ds):
    name = f"fig_D_aggregation_index_{ds}.png"
    if not want(c, name):
        return
    cp = calls_pass(c, ds)
    if cp["means"].empty:
        return
    blocks, nt0 = [], None
    for col in c.fc["agg_index_cols"]:
        m = metric_wide(cp["means"], col)
        if m.empty:
            continue
        nt = panel_ntext(c, ds, m, "n_cell_frames", "n_fields")
        nt0 = nt0 or nt
        lab = ("mean aggregation index" if DISPLAY["compact"] else "mean aggregation index\n(DoG foci, primary)") \
            if col == "aggregation_index" else \
            f"{col.split('__')[0]} variant: mean fraction\nof fluorescence in foci"
        blocks.append(dict(df=m, col="mean", ci=("mean_ci_lo", "mean_ci_hi"), ylabel=lab, log=False, refs=["FP"],
                           lown="low_n", line_label="mean of cells", nf_col="n_fields", ntext=header_text(nt)))
    if not blocks:
        return
    vec = []
    for b in blocks:
        v = b["df"][(b["df"].dataset == ds) & (b["df"].sample_role == "no_fp_control") & ~b["df"].low_n.astype(bool)]
        if len(v):
            vec.append(f"{'primary' if b['col'] == 'mean' and b is blocks[0] else 'variant'} {v['mean'].median():.4f}")
    mz = median_nonzero_text(c, ds)
    notes = [hdr_note("call-eligible cell-frames (analysis-grade & expressing)"),
             "Vector (no FP) is not drawn: its autofluorescence-noise mean (" + ", ".join(vec) + "; median over bins) "
             "coincides with the FP line at this scale. Means, not medians, are shown: most cells have no detected focus "
             "(per-bin median = 0 in most wells)."]
    lines = ["Mean per time bin of the fraction of cell fluorescence inside detected foci ('aggregation index'; top rows: "
             "primary foci method; bottom rows: " + ", ".join(c.fc["agg_index_cols"][1:]) + " = the same quantity with "
             "the tophat foci variant). Means, not medians, are shown because most cells have no detected focus: "
             + mz + " (07 sample_time_summary). " + f"{PX_CAP} and FP: call-eligible cells (analysis-grade & expressing). "
             + CI_NOTE + f" of the pooled mean (n_boot = {c.fc['fig_n_boot']}, seed analysis.bootstrap_seed; computed here "
             "from the 05 call files). FP (black dashed) in every panel. Vector (no FP; all analysis-grade cells = noise "
             "reference) is NOT drawn because it coincides with FP at this scale: median over bins " + ", ".join(vec)
             + ". " + WIN_CAP + ". Bins with < 20 cells not drawn" + few_cap(c) + ".",
             "tophat__ = 05 provisional most-robust proxy (proxy_robustness.md: no proxy clearly better; low between-track "
             "ICC). Foci detection misses puncta dimmer than ~1x the cytoplasm -> 'no bright puncta' != 'no "
             "aggregation'; values are aggregation-LIKE image phenotypes.",
             "Panel header: cf = call-eligible cell-frames (05 call files); tr = unique tracks with >= 8 analysis-grade "
             "frames (07 sample_summary; same definition as in Figs C, E-G); f = fields contributing call-eligible "
             "cell-frames.", N_NOTE]
    lines += n_lines(c, ds, nt0, "call-eligible, 05 call files", ">= 8 analysis-grade frames, 07 track_summary",
                     vec_desc="all analysis-grade; not drawn")
    ts_figure(c, ds, name, blocks, f"D  {ds_title(c, ds)}: aggregation-index proxies vs time (mean over cells)",
              f"Figure D ({ds_title(c, ds, cap=True)}) - aggregation index vs time", lines, notes=notes)


def agg_threshold_text(c, ds):
    t = c.fpth
    if t.empty:
        return ""
    q = float(c.cfg["analysis"]["aggregation_like_quantile"])
    t = t[(t.dataset == ds) & (t.proxy == "aggregation_index") & np.isclose(t["quantile"].astype(float), q)]
    t = t[~is_true(t.extrapolated)]
    p = t[t.threshold.astype(float) > 0]
    if p.empty:
        return ""
    return (f"{p.threshold.min():.2f}-{p.threshold.max():.2f} between log10 expression {p.bin_lo.min():.2f} and "
            f"{p.bin_hi.max():.2f}, 0 outside")


def fig_E(c, ds):
    name = f"fig_E_fraction_positive_{ds}.png"
    if c.sts.empty or not want(c, name):
        return
    df = sts_ff(c, ds)
    nt = panel_ntext(c, ds, df, "n_cell_frames_fluor", "n_fields_fluor")
    yl = shared_ylim(c.sts_all, ["frac_puncta_positive", "frac_puncta_positive_ci_hi", "frac_aggregation_like",
                                 "frac_aggregation_like_ci_hi"], lown="low_n_fluor") or (0.0, 1.0)
    blocks = [dict(df=df, col="frac_puncta_positive", ci=("frac_puncta_positive_ci_lo", "frac_puncta_positive_ci_hi"),
                   ylabel="fraction of cells\npuncta-positive", lown="low_n_fluor", refs=["FP", "Vector"],
                   line_label="fraction puncta-positive", nf_col="n_fields_fluor", ntext=header_text(nt), ylim=yl),
              dict(df=df, col="frac_aggregation_like", ci=("frac_aggregation_like_ci_lo", "frac_aggregation_like_ci_hi"),
                   ylabel="fraction of cells\naggregation-like", lown="low_n_fluor", refs=["FP"], color=AGG_COLOR,
                   line_label="fraction aggregation-like (orange)", nf_col="n_fields_fluor", ntext=header_text(nt),
                   ylim=yl)]
    thr = agg_threshold_text(c, ds)
    notes = [hdr_note("call-eligible cell-frames (analysis-grade & expressing)"),
             "Bottom rows (orange): aggregation-like = aggregation_index > FP-control p99 at matched log10 expression; "
             f"this threshold varies strongly with expression ({thr}), so part of a change over time can come from cells "
             "moving between expression bins (compare Fig C). No Vector line in the bottom rows (Vector cells fall in the "
             "threshold-0 bin, so there aggregation-like = puncta-positive). Same y axis in all rows and in the GFP and "
             "RFP figures."]
    lines = ["Top rows: fraction of cells puncta-positive (n_foci >= 1, primary foci method 'dog'; dataset colour). "
             "Bottom rows: fraction aggregation-like (orange; aggregation_index > 99th percentile of expressing FP-control "
             f"cells at matched log10 expression, 0.25-log10 bins; threshold {thr} in this dataset, 05 fp_thresholds.csv). "
             "Denominator = call-eligible cells (analysis-grade & expressing) per 1-h bin; Vector = all analysis-grade "
             "cells (false-positive / noise reference, top rows only: in the bottom rows its value equals the top-row "
             "value because Vector cells fall in the threshold-0 expression bin). " + CI_NOTE + ". FP black dashed, "
             "Vector blue dotted; " + WIN_CAP + "; bins with < 20 cells not drawn" + few_cap(c) + ". One y range for "
             "all panels of the GFP and RFP figures "
             f"(0-{yl[1]:.2f}).",
             "These are image phenotypes ('puncta/foci', 'aggregation-like'); foci detection misses dim puncta "
             "(< ~1x cytoplasm brightness) -> 'no bright puncta' != 'no aggregation'.",
             "Panel header: cf = call-eligible cell-frames; tr = unique tracks with >= 8 analysis-grade frames (07 "
             "sample_summary; same definition in Figs C-G); f = fields contributing call-eligible cell-frames.", N_NOTE]
    lines += n_lines(c, ds, nt, "call-eligible; Vector: all analysis-grade = its plotted denominator",
                     ">= 8 analysis-grade frames, 07 track_summary")
    ts_figure(c, ds, name, blocks, f"E  {ds_title(c, ds)}: fraction puncta-positive (top) and aggregation-like (bottom) "
              "vs time", f"Figure E ({ds_title(c, ds, cap=True)}) - fraction positive vs time", lines, notes=notes)


def fig_elong(c, ds):
    """Fig G: elongation ratio = MajorAxisLength / MinorAxisLength (moment-equivalent ellipse; identical to
    skimage regionprops / CellProfiler MeasureObjectSizeShape) vs time, and the fraction of cells with ratio >=
    analysis.elongated_aspect_ratio (1.5, criterion of the lab's Poly10 manuscript). Display only: values come from
    06 morphology_time_course (subset analysis_grade: aspect_ratio_median/q25/q75/ci, frac_elongated + ci)."""
    name = f"fig_G_elongation_{ds}.png"
    if c.mtc.empty or not want(c, name):
        return
    thr = float(ac.acfg(c.cfg)["elongated_aspect_ratio"])
    nt = panel_ntext(c, ds, c.mtc, "n_cell_frames", "n_fields")
    yl1 = shared_ylim(c.mtc_all, ["aspect_ratio_median", "aspect_ratio_q25", "aspect_ratio_q75", "aspect_ratio_ci_lo",
                                  "aspect_ratio_ci_hi"], lown="low_n", lo0=False) or (1.0, 1.6)
    yl1 = (min(yl1[0], 1.0), max(yl1[1], thr + 0.05))
    yl2 = shared_ylim(c.mtc_all, ["frac_elongated", "frac_elongated_ci_hi"], lown="low_n", lo0=True) or (0.0, 0.5)
    blocks = [dict(df=c.mtc, col="aspect_ratio_median", iqr=("aspect_ratio_q25", "aspect_ratio_q75"),
                   ci=("aspect_ratio_ci_lo", "aspect_ratio_ci_hi"), ylabel="elongation ratio\n(major / minor axis)",
                   lown="low_n", line_label="median of cells", nf_col="n_fields", ntext=header_text(nt), ylim=yl1,
                   hline=thr, hline_label=f"elongation ratio = {thr:g} (abnormal-shape criterion, lab Poly$_{{10}}$ manuscript)"),
              dict(df=c.mtc, col="frac_elongated", iqr=None, ci=("frac_elongated_ci_lo", "frac_elongated_ci_hi"),
                   ylabel=f"fraction elongated\n(ratio >= {thr:g})", lown="low_n",
                   line_label=f"fraction of cells with ratio >= {thr:g}", nf_col="n_fields", ylim=yl2)]
    notes = [hdr_note("analysis-grade cell-frames (all cells, expressing or not)"),
             "Elongation ratio = MajorAxisLength / MinorAxisLength of the ellipse with the same second moments as the "
             "cell mask (as in CellProfiler MeasureObjectSizeShape); 1 = round, >= 1.5 = elongated. Unlike circularity "
             "(Fig Gs) it is almost independent of cell crowding (within-well Spearman vs cells/field: GFP +0.05, RFP +0.09)."]
    lines = [f"Elongation ratio (MajorAxisLength / MinorAxisLength of the moment-equivalent ellipse of each cellpose mask; "
             f"identical to skimage regionprops and CellProfiler MeasureObjectSizeShape, as used in the lab's Poly₁₀ manuscript) "
             f"of analysis-grade cells (all cells, expressing or not; 06 morphology_time_course subset analysis_grade) per "
             f"1-h bin. Upper rows: median line, IQR band (grey) and " + CI_NOTE + f" of the median; grey dashed line = {thr:g}. "
             f"Lower rows: fraction of cells with elongation ratio >= {thr:g} (manuscript criterion for abnormal morphology) "
             f"with " + CI_NOTE + ". FP black dashed, Vector blue dotted (reference) in every panel; " + WIN_CAP +
             "; bins with < 20 cells not drawn" + few_cap(c) + ". "
             f"y axes shared by the GFP and RFP figures (upper {yl1[0]:.2f}-{yl1[1]:.2f}, lower {yl2[0]:.2f}-{yl2[1]:.2f}). "
             "A mother cell and an unseparated bud segmented as ONE mask give a high ratio (peanut shape); separately "
             "segmented buds are measured on their own (as in the manuscript scheme). RFP masks are partly "
             "fluorescence-driven (bright-field bleed-through). The ratio is nearly independent of crowding (within-well "
             "Spearman vs cells per field: median GFP +0.05, RFP +0.09; circularity: GFP -0.96, RFP -0.55).",
             "Panel header: cf = analysis-grade cell-frames (06); tr = unique tracks with >= 8 analysis-grade frames (07 "
             "sample_summary; same definition in Figs C-G); f = fields contributing analysis-grade cell-frames.", N_NOTE]
    lines += n_lines(c, ds, nt, "analysis-grade, 06", ">= 8 analysis-grade frames, 07 track_summary")
    ts_figure(c, ds, name, blocks, f"G  {ds_title(c, ds)}: elongation ratio (major / minor axis) vs time",
              f"Figure G ({ds_title(c, ds, cap=True)}) - elongation ratio vs time", lines, notes=notes)


def fig_morph(c, ds, metric, letter, ylabel):
    name = f"fig_{letter}_{'area' if metric == 'area_um2' else metric}_{ds}.png"
    if c.mtc.empty or not want(c, name):
        return
    nt = panel_ntext(c, ds, c.mtc, "n_cell_frames", "n_fields")
    area = metric == "area_um2"
    yl = shared_ylim(c.mtc_all, [f"{metric}_median", f"{metric}_q25", f"{metric}_q75", f"{metric}_ci_lo",
                                 f"{metric}_ci_hi"] if not area else [f"{metric}_median", f"{metric}_q75",
                                                                      f"{metric}_ci_hi"], lown="low_n", lo0=area) \
        or (0.0, 1.0)
    blocks = [dict(df=c.mtc, col=f"{metric}_median", iqr=(f"{metric}_q25", f"{metric}_q75"),
                   ci=(f"{metric}_ci_lo", f"{metric}_ci_hi"), ylabel=ylabel if area else f"{ylabel}\n(zoomed y axis)",
                   lown="low_n", line_label="median of cells", nf_col="n_fields", ntext=header_text(nt), ylim=yl)]
    notes = [hdr_note("analysis-grade cell-frames (all cells, expressing or not)"),
             ("Same y axis (from 0) in the GFP and RFP figures. Because the axis starts at 0, differences of 10-30 % "
              "between samples look small; compare the Vector-relative values in sample_summary / Fig L." if area else
              f"The y axis is ZOOMED to the data range ({yl[0]:.3f}-{yl[1]:.3f}; it does not start at 0), the same in the "
              "GFP and RFP figures: differences of a few % look large. SUPPLEMENTARY: circularity falls with crowding "
              "(packed cells become polygonal; within-well Spearman vs cells/field GFP -0.96, RFP -0.55) - use Fig G "
              "(elongation ratio) for cell shape.")]
    lines = [f"{metric} of analysis-grade cells (all cells, expressing or not; 06 morphology_time_course subset "
             f"analysis_grade) per 1-h bin: median line, IQR band (grey) and " + CI_NOTE + " of the median (band in the "
             "dataset colour). FP black dashed, Vector blue dotted (reference medians) in every panel; " + WIN_CAP +
             "; bins with < 20 cells not drawn" + few_cap(c, refs=True) + ". " + (f"y axis 0-{yl[1]:.1f} µm², shared by the GFP and RFP figures. " if area
                                               else f"y axis zoomed to {yl[0]:.3f}-{yl[1]:.3f} (not from 0), shared by "
                                               "the GFP and RFP figures. ") +
             "Area / shape from cellpose masks (RFP masks partly fluorescence-driven via bright-field bleed-through; "
             "late dense frames contain unmasked out-of-focus cells).",
             "Panel header: cf = analysis-grade cell-frames (06); tr = unique tracks with >= 8 analysis-grade frames (07 "
             "sample_summary; same definition in Figs C-G); f = fields contributing analysis-grade cell-frames.", N_NOTE]
    lines += n_lines(c, ds, nt, "analysis-grade, 06", ">= 8 analysis-grade frames, 07 track_summary")
    ts_figure(c, ds, name, blocks, f"{letter}  {ds_title(c, ds)}: {ylabel} vs time",
              f"Figure {letter} ({ds_title(c, ds, cap=True)}) - {metric} vs time", lines, notes=notes)


# ----------------------------------------------------------------------------- H: expression vs index
def short_status(status):
    s = str(status)
    if s.startswith("ok; non-increasing"):
        return "logistic fit non-increasing\n(x50 undefined; curve not drawn)"
    if s.startswith("ok; x50 outside"):
        return "x50 outside the observed range\n(extrapolated; curve not drawn)"
    if s.startswith("insufficient classes"):
        return "\n".join(textwrap.wrap(s.replace("insufficient classes", "too few classes for a fit"), 34)[:3])
    return "\n".join(textwrap.wrap(s, 34)[:3])


def fit_drawable(status):
    """05 logistic fits drawn only when 05 called them 'ok' AND increasing with x50 inside the observed range."""
    s = str(status).strip().lower()
    return s.startswith("ok") and not any(k in s for k in ("non-increasing", "extrapolat", "outside"))


def fig_H(c, ds):
    name = f"fig_H_expression_vs_index_{ds}.png"
    if not want(c, name):
        return
    cp = calls_pass(c, ds)
    # samples without any call-eligible (expressing) cell-frame have nothing to plot (e.g. empty wells, a non-expressing
    # well); they are listed in the caption instead of drawing an empty panel
    has = {s for s, (xx, _) in cp["scatter"].items() if len(xx)}
    panels = [s for s in ds_samples(c, ds, roles=["polyX", "fp_only_control"]) if s in has]
    if not panels:
        c.log.warning(f"{name}: no call-eligible cell-frames in any PolyX/FP sample of {ds}")
        return
    ncol = max(1, min(int(c.fc.get("panel_cols_with_fp", c.fc["panel_cols"])), len(panels)))
    nrow = int(np.ceil(len(panels) / ncol))
    pw, ph, left, right, top, bot, wgap = 1.75, 1.12, 0.62, 0.75, 0.72, 0.1, 0.3
    heights, gaps = [], []
    for i in range(nrow):
        heights += [ph, ph]
        gaps += [0.07, 0.78]
    gaps = gaps[:len(heights) - 1]
    W = left + right + pw * ncol + wgap * (ncol - 1)
    H = top + bot + sum(heights) + sum(gaps)
    fig = plt.figure(figsize=(W, H))
    axes = stacked_axes(fig, heights, gaps, ncol, left, right, top, bot, wgap)
    allx = np.concatenate([cp["scatter"][s][0] for s in panels])
    xr = (np.floor(np.nanpercentile(allx, 0.2) * 4) / 4, np.ceil(np.nanpercentile(allx, 99.8) * 4) / 4)
    ymax = max(0.05, float(np.nanpercentile(np.concatenate([cp["scatter"][s][1] for s in panels]), 99.9)))
    ysc = float(c.fc["index_asinh_scale"])  # display transform asinh(y / ysc): linear near 0, log-like above

    def T(v):
        return np.arcsinh(np.asarray(v, float) / ysc)
    pmax = 0.05
    if not c.depb.empty:
        q = c.depb[(c.depb.dataset == ds) & c.depb["sample"].isin(panels)]
        if len(q):
            pmax = max(pmax, float(q.p_puncta_positive.max()) * 1.25)
    pmax = min(1.02, pmax)
    handles = {}
    box = dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.75)
    n_drawn = []
    hb = None
    for k in range(nrow * ncol):
        ax, ax2 = axes[2 * (k // ncol), k % ncol], axes[2 * (k // ncol) + 1, k % ncol]
        if k >= len(panels):
            ax.axis("off")
            ax2.axis("off")
            continue
        s = panels[k]
        x, y = cp["scatter"][s]
        hb = ax.hexbin(x, T(y), gridsize=int(c.fc["hexbin_gridsize"]), bins="log", cmap="Greys", mincnt=1,
                       extent=(xr[0], xr[1], 0, T(ymax)), linewidths=0)
        bs = cp["binned"].get(s, pd.DataFrame())
        if len(bs):
            h, = ax.plot(bs.x, T(bs["median"]), color=DS_COLOR[ds], lw=1.4, marker="o", ms=2.5)
            handles["binned median (all call-eligible cells)"] = h
            h, = ax.plot(bs.x, T(bs["mean"]), color=DS_COLOR[ds], lw=1.0, ls="--")
            handles["binned mean (all call-eligible cells)"] = h
            h, = ax.plot(bs.x, T(bs["q90"]), color="#4d4d4d", lw=0.9, ls="-.")
            handles["binned 90th percentile (all call-eligible cells)"] = h
        d = c.dep[(c.dep.dataset == ds) & (c.dep["sample"] == s)] if not c.dep.empty else pd.DataFrame()
        hn = cp["hn"][s]
        rho_c = (d.iloc[0].get("spearman_log10expr_vs_aggregation_index") if len(d) else np.nan) \
            if DISPLAY["compact"] else np.nan
        ax.set_title((name_of(c, ds, s) + (f"   ρ = {rho_c:.2f}" if np.isfinite(rho_c) else "")) if DISPLAY["compact"] else
                     f"{name_of(c, ds, s)} ({well_of(c, ds, s)})\n{fmt_n(hn['n_cell_frames'])} cf · "
                     f"{fmt_n(hn['n_tracks'])} tr · {hn['n_fields']} f", pad=2.5, fontsize=fz(6.6), linespacing=1.15)
        ax.set_xlim(xr)
        ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(1.0 if DISPLAY["compact"] else 0.5))
        ax.set_ylim(-0.05, T(ymax) * 1.02)
        tk = [v for v in [0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0] if v <= ymax * 1.02]
        ax.set_yticks(T(tk))
        ax.set_yticklabels([f"{v:g}" for v in tk])
        ax.tick_params(labelbottom=False)
        if len(d):
            rho = d.iloc[0].get("spearman_log10expr_vs_aggregation_index")
            if np.isfinite(rho) and not DISPLAY["compact"]:  # compact: ρ is in the panel title
                ax.text(0.03, 0.96, f"ρ = {rho:.2f}", transform=ax.transAxes, fontsize=fz(5.8), va="top", color="#222222",
                        bbox=box)
        if k % ncol == 0:
            ax.set_ylabel("aggregation\nindex" if DISPLAY["compact"] else "aggregation_index\n(asinh axis)")
            ax2.set_ylabel("P(puncta-positive\ntrack)")
        if DISPLAY["compact"]:  # shared axes: tick labels / x label only on the outer panels
            if k % ncol:
                ax.tick_params(labelleft=False)
                ax2.tick_params(labelleft=False)
            if k + ncol < len(panels):
                ax2.tick_params(labelbottom=False)
            else:
                ax2.set_xlabel("log$_{10}$ fluorescence intensity", labelpad=1)
        else:
            ax2.set_xlabel(f"log10 mean_bc ({ds})", labelpad=1)
        # track-level P(puncta) + logistic fit (05 expression_dependence)
        bb = c.depb[(c.depb.dataset == ds) & (c.depb["sample"] == s)] if not c.depb.empty else pd.DataFrame()
        if len(bb):
            ok = ~is_true(bb.low_n) if DISPLAY["few"] else np.ones(len(bb), bool)  # few off: all bins alike
            xm = (bb.bin_lo + bb.bin_hi) / 2
            h = ax2.scatter(xm[ok], bb.p_puncta_positive[ok], s=np.clip(bb.n_tracks[ok] / 4, 3, 30), color=DS_COLOR[ds],
                            zorder=3)
            handles["fraction of tracks puncta-positive per bin (>= 5 tracks; size ~ n)" if DISPLAY["few"]
                    else "fraction of tracks puncta-positive per bin (size ~ n tracks)"] = h
            if DISPLAY["few"]:
                h = ax2.scatter(xm[~ok], bb.p_puncta_positive[~ok], s=4, facecolor="none", edgecolor=DS_COLOR[ds],
                                lw=0.5, zorder=3)
                handles["bins with < 5 tracks"] = h
        status = "no fit"
        if len(d):
            dd = d.iloc[0]
            a0, a1 = dd.get("logit_intercept"), dd.get("logit_slope_per_log10")
            st = str(dd.get("puncta_fit_status"))
            status = short_status(st)
            if np.isfinite(a0) and np.isfinite(a1) and fit_drawable(st):
                # draw the fit only over the expression range covered by the 05 track bins (no extrapolation)
                bq = bb[bb.n_tracks.astype(float) > 0] if len(bb) else bb
                x0, x1 = (float(bq.bin_lo.min()), float(bq.bin_hi.max())) if len(bq) else xr
                xx = np.linspace(max(xr[0], x0), min(xr[1], x1), 200)
                h, = ax2.plot(xx, 1 / (1 + np.exp(-(a0 + a1 * xx))), color="black", lw=1.1)
                handles["logistic fit (increasing, x50 in range)"] = h
                n_drawn.append(name_of(c, ds, s, cap=True))
                status = "logistic fit"
                if np.isfinite(dd.get("x50_log10", np.nan)) and str(dd.get("x50_in_data_range")).lower() == "true":
                    h = ax2.axvline(dd["x50_log10"], color="black", lw=0.6, ls=":")
                    handles["x50 (P = 0.5)"] = h
                    status = f"x50 = {dd['x50_log10']:.2f}\n(CI {dd.get('x50_ci_lo', np.nan):.2f}-{dd.get('x50_ci_hi', np.nan):.2f})"
        if len(bb) and np.isfinite(bb.p_puncta_positive.astype(float)).any():
            status += f"\nmax P = {bb.p_puncta_positive.astype(float).max():.2f}"
        if DISPLAY["compact"]:  # only the fitted x50 is printed
            status = status.split("\n")[0].replace("x50", "x$_{50}$") if status.startswith("x50 =") else ""
        if status:
            ax2.text(0.03, 0.95, status, transform=ax2.transAxes, fontsize=fz(5.5), va="top", color="#222222",
                     bbox=box, linespacing=1.15)
        ax2.set_xlim(xr)
        ax2.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(1.0 if DISPLAY["compact"] else 0.5))
        ax2.set_ylim(-0.01 * pmax, pmax)
        for a in (ax, ax2):
            _grid(a, lw=0.3, color="#e6e6e6")
    if hb is not None:
        y0 = axes[0, 0].get_position().y0
        y1 = axes[0, 0].get_position().y1
        cax = fig.add_axes([1 - (right - 0.12) / W, y0, 0.1 / W, y1 - y0])
        cbar = fig.colorbar(hb, cax=cax)
        cbar.set_label("cell-frames\nper hexagon" if DISPLAY["compact"] else "cell-frames per\nhexagon (log)", fontsize=fz(6))
        cbar.ax.tick_params(labelsize=fz(5.5))
    if DISPLAY["compact"]:
        handles["ρ = Spearman (one value per track)"] = Line2D([], [], ls="none")
        KEEP_LEG.add("ρ = Spearman (one value per track)")
    fig.suptitle(f"{ds_title(c, ds)}: expression vs aggregation index" if DISPLAY["compact"] else
                 f"H  {ds_title(c, ds)}: single-cell expression vs aggregation index (upper panels) and track-level "
                 f"P(puncta) (lower panels)", x=0.01, y=1 - 0.1 / H, ha="left", va="top", fontsize=fz(8.5))
    add_footer(fig, handles, [
        "Panel header: cf = call-eligible cell-frames (all used for the binned lines; <= "
        f"{int(c.fc['scatter_max_points']):,} random ones in the hexbin); tr = tracks with >= 1 call-eligible frame (any "
        "length); f = fields with >= 1 call-eligible cell-frame. ρ = Spearman (log10 expression vs aggregation index, one "
        "median value per track).",
        "Lower panels: the logistic curve is drawn only where an increasing curve with x50 inside the observed "
        "expression range was fitted; otherwise the fit status is printed, with max P = the highest bin value of the "
        "panel (the shared y axis makes values < 0.1 look like 0). Segmented-regression breakpoints are not drawn "
        f"(over-fitted; not evidence of a threshold). Upper y axis: asinh(y / {c.fc['index_asinh_scale']}) display "
        "transform (tick labels = untransformed values). Vector (no FP) has no panel: it has no call-eligible cells "
        "(it defines the expressing threshold)."], ncol=4, width_chars=int(W * 24))
    lines = [f"Upper panels: hexbin of call-eligible (analysis-grade & expressing) cell-frames, log10 mean_bc vs "
             f"aggregation_index (primary foci method), random subsample of <= {c.fc['scatter_max_points']} cell-frames "
             f"per sample (seed analysis.bootstrap_seed); binned median / mean over ALL call-eligible cell-frames in the "
             f"analysis expression bins (0.25 log10; bins with >= {c.fc['binned_min_cells']} cells) and the binned 90th "
             f"percentile. The median is 0 in most bins (most cells have no detected focus). y axis: asinh(y / "
             f"{c.fc['index_asinh_scale']}) display transform (linear near 0, log-like above; tick labels are "
             "untransformed values). ρ: 05 expression_dependence Spearman correlation on ONE value per track (median over "
             "its eligible frames). The 05 segmented-regression breakpoints are not drawn (a 1-breakpoint fit on track "
             "medians is easily over-fitted and is not evidence of an expression threshold).",
             "Lower panels: 05 track-level fraction puncta-positive (>= 50 % of eligible frames positive) per log10 "
             "expression bin (point size ~ n tracks" + ("; open = < 5 tracks" if DISPLAY["few"] else "") + ") and the 05 logistic fit ONLY where 05 status is "
             "'ok' with an increasing curve and x50 inside the observed expression range (drawn for: "
             + (", ".join(n_drawn) if n_drawn else "none") + "; x50 = expression at P = 0.5). Non-increasing fits and "
             "extrapolated x50 are not drawn (status printed). 05 fitting requires >= 10 positive and >= 10 negative "
             "tracks and a >= 1 log10 span. Cells are observations, not replicates: no between-sample tests.",
             "Vector (no-FP control) is not shown: it carries no fluorescent protein and defines the expressing "
             "threshold (its p99), so it has no call-eligible / eligible tracks. Lower-panel text 'max P' = the highest "
             "bin value of that panel (display aid; same 05 table).",
             f"Panels in the display order FP, {PX_CAP} A..Y (3 rows x 7). Panel header: cf = call-eligible cell-frames; "
             "tr = tracks with >= 1 call-eligible frame (any length); f = fields with >= 1 call-eligible cell-frame.",
             N_NOTE]
    lines += [f"{name_of(c, ds, s, cap=True)} ({cp['hn'][s]['well']}): n_cell_frames = {fmt_n(cp['hn'][s]['n_cell_frames'])} "
              f"(plotted <= {c.fc['scatter_max_points']}), n_tracks (any length, >= 1 call-eligible frame) = "
              f"{fmt_n(cp['hn'][s]['n_tracks'])}, n_fields = {cp['hn'][s]['n_fields']}, n_wells = 1, "
              f"n_biological_replicates = 1" for s in panels]
    nod = [name_of(c, ds, s, cap=True) for s in ds_samples(c, ds, roles=["polyX", "fp_only_control"]) if s not in has]
    if nod:
        lines.append("Not shown (0 call-eligible cell-frames in the selected fields): " + ", ".join(nod))
    save_fig(c, fig, name, f"Figure H ({ds_title(c, ds, cap=True)}) - single-cell expression vs aggregation index", lines)


# ----------------------------------------------------------------------------- I: onset
def fig_I(c, ds):
    name = f"fig_I_onset_{ds}.png"
    if c.km.empty or not want(c, name):
        return
    panels = ds_samples(c, ds, roles=["polyX", "fp_only_control"], source=c.kms) or ds_samples(c, ds, source=c.kms)
    if not panels:
        return
    ncol = max(1, min(int(c.fc.get("panel_cols_with_fp", c.fc["panel_cols"])), len(panels)))
    nrow = int(np.ceil(len(panels) / ncol))
    pw, ph, left, right, top, bot, wgap = 1.72, 0.98, 0.72, 0.12, 0.74, 0.1, 0.3
    if DISPLAY["compact"]:
        wgap, left = 0.5, 0.9  # per-panel histogram y ticks need room at the larger font
    heights, gaps = [], []
    for i in range(nrow):
        heights += [ph, ph, ph]
        gaps += [0.26, 0.16, 0.8]
    gaps = gaps[:len(heights) - 1]
    W = left + right + pw * ncol + wgap * (ncol - 1)
    H = top + bot + sum(heights) + sum(gaps)
    fig = plt.figure(figsize=(W, H))
    axes = stacked_axes(fig, heights, gaps, ncol, left, right, top, bot, wgap)
    ecol = {"puncta": DS_COLOR[ds], "aggregation_like": AGG_COLOR}
    ename = {"puncta": "puncta", "aggregation_like": "aggregation-like"}
    km = c.km[c.km.dataset == ds]
    kms = c.kms[c.kms.dataset == ds]
    on = c.onsets[c.onsets.dataset == ds] if not c.onsets.empty else pd.DataFrame()
    tend_all = kms.t_end_h.astype(float) if len(kms) else pd.Series(dtype=float)
    xmax = max(1.0, float(np.nanmax(tend_all))) + 0.5 if tend_all.notna().any() else 25
    handles = {}
    rep_t = [float(t) for t in c.cfg["aggregation_analysis"]["km_report_times_h"]]
    fp = ds_samples(c, ds, roles=["fp_only_control"], source=c.kms)
    km_hi = 0.05
    for k in range(nrow * ncol):
        axs = [axes[3 * (k // ncol) + q, k % ncol] for q in range(3)]
        if k >= len(panels):
            for a in axs:
                a.axis("off")
            continue
        s = panels[k]
        n_elig0 = None
        for q, ep in enumerate(["puncta", "aggregation_like"]):
            a = axs[q]
            for ref in fp:
                g = km[(km["sample"] == ref) & (km.endpoint == ep)].sort_values("time")
                smr = kms[(kms["sample"] == ref) & (kms.endpoint == ep)]
                if len(g) and ref != s:
                    te = float(smr.t_end_h.iloc[0]) if len(smr) else g.time.max()
                    h, = a.step(np.r_[0, g.time, te], np.r_[0, g.cum_incidence, g.cum_incidence.iloc[-1]], where="post",
                                **REF_STYLE["FP"])
                    handles["FP (reference KM, to FP's last at-risk time)"] = h
            g = km[(km["sample"] == s) & (km.endpoint == ep)].sort_values("time")
            sm = kms[(kms["sample"] == s) & (kms.endpoint == ep)]
            if len(g):
                tend = float(sm.t_end_h.iloc[0]) if len(sm) else g.time.max()
                h, = a.step(np.r_[0, g.time, tend], np.r_[0, g.cum_incidence, g.cum_incidence.iloc[-1]], where="post",
                            color=ecol[ep], lw=1.5)
                handles[f"KM cumulative incidence: {ename[ep]}"] = h
                km_hi = max(km_hi, float(g.cum_incidence.max()))
            ntx = ""
            if len(sm):
                sm = sm.iloc[0]
                for t in rep_t:
                    v, lo, hi = (sm.get(f"cum_incidence_at_{t:g}h"), sm.get(f"cum_incidence_at_{t:g}h_ci_lo"),
                                 sm.get(f"cum_incidence_at_{t:g}h_ci_hi"))
                    if np.isfinite(v) and np.isfinite(lo):
                        h = a.errorbar(t, v, yerr=[[max(0, v - lo)], [max(0, hi - v)]], fmt="o", ms=2.5, color=ecol[ep],
                                       elinewidth=0.8, capsize=1.5)
                        handles["95% CI at 6/12/18 h (field bootstrap)"] = h
                        km_hi = max(km_hi, float(hi))
                if q == 1 and sm.n_tracks_eligible == n_elig0:  # same eligible tracks as the puncta row
                    ntx = f"agg.-like: {fmt_n(sm.n_event)} ev., {fmt_n(sm.n_left_censored)} left-c."
                else:
                    ntx = (f"{ename[ep] if q == 0 else 'agg.-like'}: {fmt_n(sm.n_tracks_eligible)} tracks "
                           f"({fmt_n(sm.n_event)} ev., {fmt_n(sm.n_left_censored)} left-c.)")
                if q == 0:
                    n_elig0 = sm.n_tracks_eligible
            if DISPLAY["compact"]:
                if q == 0:
                    a.set_title(name_of(c, ds, s), pad=2.5, fontsize=fz(6.4))
            elif q == 0:
                a.set_title(f"{name_of(c, ds, s)} ({well_of(c, ds, s)})\n{ntx}", pad=2.5, fontsize=fz(6.4), linespacing=1.2)
            else:
                a.set_title(ntx, pad=2, fontsize=fz(5.6))
            handles.update(mark_window(a, c, ds, s))
            a.set_xlim(0, xmax)
            a.tick_params(labelbottom=False)
            if DISPLAY["compact"]:  # shared KM y axis: tick labels only in the first column; 3 ticks
                a.yaxis.set_major_locator(matplotlib.ticker.FixedLocator([0, 0.5, 1.0]))
                if k % ncol:
                    a.tick_params(labelleft=False)
            if k % ncol == 0:
                a.set_ylabel(("KM: puncta" if ep == "puncta" else "KM: agg.-like") if DISPLAY["compact"] else
                             f"KM cum. incidence\n{ename[ep]}")
            _grid(a, lw=0.3, color="#e6e6e6")
        a = axs[2]
        if len(on):
            o = on[on["sample"] == s]
            bins = np.arange(0, xmax + 1e-9, float(c.fc["onset_hist_bin_h"]))
            for ep in ["puncta", "aggregation_like"]:
                v = o.loc[o[f"{ep}_status"] == "event", f"{ep}_onset_h"].dropna()
                if len(v):
                    h = a.hist(v, bins=bins, histtype="step", color=ecol[ep], lw=1.1)[2][0]
                    handles[f"observed {ename[ep]} onsets (histogram)"] = h
        handles.update(mark_window(a, c, ds, s))
        a.set_xlim(0, xmax)
        a.set_ylim(bottom=0)
        a.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3 if DISPLAY["compact"] else 4, integer=True))
        if k % ncol == 0:
            a.set_ylabel("number of onsets" if DISPLAY["compact"] else "n tracks: observed\nonsets (own y scale)")
        a.set_xlabel(tl() if not DISPLAY["compact"] or k + ncol >= len(panels) else "", labelpad=1)
        _grid(a, lw=0.3, color="#e6e6e6")
    top_y = min(1.0, np.ceil(km_hi * 1.05 * 10) / 10)
    for q in range(2):  # the SAME y range for both KM rows (puncta and aggregation-like)
        for a in axes[q::3].ravel():
            if a.axison:
                a.set_ylim(0, top_y)
    if DISPLAY["compact"]:  # neutral CI handle, the same entry order in GFP and RFP
        if "95% CI at 6/12/18 h (field bootstrap)" in handles:
            handles["95% CI at 6/12/18 h (field bootstrap)"] = Line2D([], [], color="#555555", marker="o", ms=3, lw=1.0)
        order_ = [k_ for k_ in handles if k_.startswith("KM cumulative")] + \
                 [k_ for k_ in handles if k_.startswith("95% CI")] + [k_ for k_ in handles if k_.startswith("observed")] + \
                 [k_ for k_ in handles if k_.startswith("FP")] + [k_ for k_ in handles if k_.startswith("reliable")]
        handles = {k_: handles[k_] for k_ in order_ + [k_ for k_ in handles if k_ not in order_]}
    fig.suptitle(f"{ds_title(c, ds)}: aggregation onset" if DISPLAY["compact"] else
                 f"I  {ds_title(c, ds)}: aggregation-onset times (persistent onset; KM with delayed entry)", x=0.01,
                 y=1 - 0.1 / H, ha="left", va="top", fontsize=fz(8.5))
    add_footer(fig, handles, [
        WIN_NOTE.replace(" Bins are drawn at their centre; the last bin is clipped to the red line.", ""),
        "Rows per sample: KM puncta (dataset colour), KM aggregation-like (orange; the same y range as the puncta row), "
        "histogram of OBSERVED onsets (events only, 1-h bins; the y axis is scaled per panel - compare shapes, not "
        "heights, between panels). Panel text: eligible tracks (events, left-censored); the aggregation-like row "
        "('agg.-like') uses the same eligible tracks unless a track count is printed. Vector (no FP) has no panel: it "
        "has no expressing (eligible) tracks."], ncol=3)
    lines = ["Onset = first frame where the state (puncta-positive: n_foci >= 1; aggregation-like: aggregation_index > "
             "FP-matched p99) holds in >= 2 of 3 consecutive frames (analysis.persistence_k/w). Eligible tracks: >= 8 "
             "analysis-grade in-window frames AND a persistent expressing state; at-risk from the persistent expression "
             "onset (aggregation_analysis.onset_entry); tracks positive at entry are left-censored (excluded from KM, "
             "counted in the panel text); never-positive tracks are right-censored at their last frame. Kaplan-Meier "
             "with delayed entry on absolute time (05 km_onset.csv); points = cumulative incidence at 6/12/18 h with "
             + CI_NOTE + ". Colours are fixed per endpoint in every row: puncta = dataset colour, aggregation-like = "
             "orange (as in Fig E). Both KM rows share one y range (0-" + f"{top_y:.1f}). Bottom row of each sample: "
             "histogram of OBSERVED onset times (events only; 1-h bins); its y axis is scaled per panel (counts differ "
             "by > 10x between wells) and the histogram depends on how many tracks are at risk at each time, so read it "
             "together with the KM curve. cum_incidence at each well's own t_end is not comparable between wells "
             "(reliable windows differ). FP KM curves dashed, drawn to FP's last at-risk time (t_end), not only to its "
             f"last event. Panels in the display order FP, {PX_CAP} A..Y; " + WIN_CAP + ". Vector (no-FP control) is not "
             "shown: it carries no fluorescent protein and defines the expressing threshold (its p99), so it has no "
             "eligible tracks and is not a KM reference.", N_NOTE]
    order = {x: i for i, x in enumerate(panels)}
    for _, r in kms.sort_values(["sample", "endpoint"], key=lambda col: col.map(order) if col.name == "sample" else col).iterrows():
        lines.append(f"{name_of(c, ds, r['sample'], cap=True)} ({r['well']}) {r['endpoint']}: n_tracks_eligible = "
                     f"{fmt_n(r.n_tracks_eligible)}, n_cell_frames = {fmt_n(r.n_cell_frames)}, events = {fmt_n(r.n_event)}, "
                     f"left-censored = {fmt_n(r.n_left_censored)}, right-censored = {fmt_n(r.n_right_censored)}, "
                     f"n_fields = {fmt_n(r.n_fields)}, n_wells = 1, n_biological_replicates = 1")
    save_fig(c, fig, name, f"Figure I ({ds_title(c, ds, cap=True)}) - aggregation-onset time distributions", lines)


# ----------------------------------------------------------------------------- J: heatmaps
def trunc_cmap(name, lo, hi, n=256):
    base = plt.get_cmap(name)
    return mcolors.LinearSegmentedColormap.from_list(f"{name}_{lo}_{hi}", base(np.linspace(lo, hi, n)))


def fig_J(c, ds, collect=None, order=None, suffix="", labels=None, exclude=None, residue_labels=False,
          plain_title=False):
    """collect: dict -> only gather the finite heatmap values per panel column (pre-pass used to give the GFP and RFP
    figures ONE shared colour scale per panel, c.J_shared); no figure is drawn.
    order / suffix / labels: extra output fig_J_heatmap_{ds}_{suffix}.png with the rows in `order` (config
    figures.fig_J_alt_orders) and optional row labels {sample: label}; same data and colour limits as the main fig J.
    exclude: samples left out; residue_labels: row labels = residue letter only (no "Poly10"); plain_title: title
    without "Poly10X"."""
    name = f"fig_J_heatmap_{ds}" + (f"_{suffix}" if suffix else "") + ".png"
    if c.sts.empty or (collect is None and not want(c, name)):
        return
    rows = ds_samples(c, ds, source=c.sts)
    if not rows:
        return
    labels = labels or {}
    if order:
        extra = [x for x in rows if x not in order and x not in set(exclude or [])]
        if extra:
            c.log.warning(f"{name}: samples not in the custom order appended at the end: {extra}")
        rows = [x for x in order if x in rows] + extra
    if exclude:
        rows = [x for x in rows if x not in set(exclude)]
    sts = sts_ff(c, ds).copy()
    floor = float(c.fc["fluor_floor_counts"])
    sts.loc[is_true(sts.low_n_fluor), ["mean_bc_median", "frac_puncta_positive"]] = np.nan
    sts["log10_fl"] = np.log10(sts.mean_bc_median.clip(lower=floor))
    ref = sts[sts.sample_role != "no_fp_control"]["log10_fl"]
    mu, sd = ref.mean(), ref.std()
    sts["z_fl"] = (sts.log10_fl - mu) / sd if sd > 0 else np.nan
    cp = calls_pass(c, ds)
    mi = metric_wide(cp["means"], "aggregation_index") if not cp["means"].empty else pd.DataFrame()
    if len(mi):
        mi = mi[~mi.low_n]
    mt = c.mtc[c.mtc.dataset == ds].copy()
    mt.loc[is_true(mt.low_n), ["area_um2_median", "frac_elongated"]] = np.nan
    thr_el = float(c.cfg["analysis"]["elongated_aspect_ratio"])
    bin_h = float(c.cfg["analysis"]["time_bin_h"])
    tmax = max(sts.time_bin_h.max(), mt.time_bin_h.max() if len(mt) else 0) + bin_h / 2
    edges = np.arange(0, tmax + 1e-9, bin_h)
    # (column, table, title, colour-bar label, cmap, under, over, fixed limits | None, low-limit rule, n_fields column)
    specs = [("z_fl", sts, "log10 fluorescence\n(z-score within dataset)", "z-score (clipped at ±2.5)",
              trunc_cmap("RdBu_r", 0.08, 0.92), "#000000", "#3b0011", (-2.5, 2.5), None, "n_fields_fluor"),
             ("mean", mi, "mean aggregation_index", "mean aggregation_index", trunc_cmap("Blues", 0.0, 0.82), None,
              "#000000", None, "zero", "n_fields"),
             ("frac_puncta_positive", sts, "fraction puncta-positive", "fraction of cells",
              trunc_cmap("Blues", 0.0, 0.82), None, "#000000", None, "zero", "n_fields_fluor"),
             ("area_um2_median", mt, "median area (µm²)", "µm²", trunc_cmap("Blues", 0.0, 0.82), None, "#000000", None,
              "p2", "n_fields"),
             ("frac_elongated", mt, f"fraction elongated\n(ratio >= {thr_el:g})",
              f"fraction of cells with elongation ratio >= {thr_el:g}", trunc_cmap("Blues", 0.0, 0.82), None, "#000000",
              None, "zero", "n_fields")]
    drop = set(c.fc.get("fig_J_panels_exclude") or [])  # panels left out of every J version (config)
    specs = [sp for sp in specs if sp[0] not in drop]
    # compact display (config figures.fig_J_compact): larger text, no explanatory notes in the figure (the full
    # definitions stay in figure_captions.md) [2026-12-08]
    compact = bool(c.fc.get("fig_J_compact", False))
    FS = dict(title=14, panel=12.5, ylab=11.5, tick=10.5, xlab=11.5, cbtick=10.5, cblab=11, legend=11, na=9) if compact \
        else dict(title=8.5, panel=7.5, ylab=6.2, tick=6, xlab=7, cbtick=5.5, cblab=5.8, legend=6.2, na=5.3)
    if compact:
        short = {"z_fl": "z-score\n(log$_{10}$ median fluorescence intensity)", "frac_puncta_positive": "Fraction of cells\n(with number of foci ≥ 1)",
                 "area_um2_median": "cell area (median of cells) [µm²]", "frac_elongated": f"fraction elongated (ratio ≥ {thr_el:g})"}
        specs = [(sp[0], sp[1], short.get(sp[0], sp[2]), "") + tuple(sp[4:]) for sp in specs]
    has_mean = any(sp[0] == "mean" for sp in specs)
    pw = float(c.fc.get("fig_J_panel_width_in", 2.3))  # inches per heatmap panel (config)
    fig, axes = plt.subplots(1, len(specs), figsize=(pw * len(specs) + 1.0, 0.27 * len(rows) + 1.75), squeeze=False)
    fw = field_windows(c, ds)
    vec_rows = [i for i, s in enumerate(rows) if role_of(c, ds, s) == "no_fp_control"]
    lim_txt = []
    for j, (col, df, lab, cblab, cm, under, over, lim, lowrule, nfc) in enumerate(specs):
        ax = axes[0, j]
        M = np.full((len(rows), len(edges) - 1), np.nan)
        NF = np.full_like(M, np.nan)
        na_rows = []
        if len(df) and col in df:
            for i, s in enumerate(rows):
                # aggregation metrics are defined over expressing cells (spec 5.0); the no-FP Vector values are
                # autofluorescence noise of non-expressing cells -> 'not applicable' in the heatmap, see D/E for them
                if col in ("mean", "frac_puncta_positive") and i in vec_rows:
                    na_rows.append(i)
                    continue
                g = df[df["sample"] == s]
                ib = np.floor(g.time_bin_h.to_numpy() / bin_h).astype(int)
                ok = (ib >= 0) & (ib < M.shape[1])
                M[i, ib[ok]] = g[col].to_numpy(float)[ok]
                if nfc in g:
                    NF[i, ib[ok]] = g[nfc].to_numpy(float)[ok]
        fin = M[np.isfinite(M)]
        if collect is not None:
            collect.setdefault(col, []).append(fin)
            continue
        if lim is None and col in getattr(c, "J_shared", {}):
            lim = c.J_shared[col]
        if lim is None:
            if len(fin):
                lo_ = 0.0 if lowrule == "zero" else float(np.nanpercentile(fin, 2))
                lim = (lo_, float(np.nanpercentile(fin, 98)))
            else:
                lim = (0, 1)
        cm = cm.copy()
        cm.set_bad((0, 0, 0, 0))  # no data -> transparent -> hatched background shows
        if under:
            cm.set_under(under)
        if over:
            cm.set_over(over)
        ext_lo = bool(len(fin) and (fin < lim[0]).any())
        ext_hi = bool(len(fin) and (fin > lim[1]).any())
        extend = {(True, True): "both", (True, False): "min", (False, True): "max"}.get((ext_lo, ext_hi), "neither")
        ax.add_patch(Rectangle((0, 0), edges[-1], len(rows), facecolor="#f4f4f4" if DISPLAY["span"] else "#e3e3e3",
                               edgecolor="#bdbdbd", hatch="////" if DISPLAY["span"] else None, lw=0, zorder=0))
        im = ax.pcolormesh(edges, np.arange(len(rows) + 1), np.ma.masked_invalid(M), cmap=cm, vmin=lim[0], vmax=lim[1],
                           zorder=1)
        for i in na_rows:
            ax.add_patch(Rectangle((0, i), edges[-1], 1, facecolor="#8c8c8c", lw=0, zorder=2))
            if not compact:  # compact: explained once in the legend
                ax.text(edges[-1] / 2, i + 0.5, "not applicable (no FP)", ha="center", va="center", fontsize=FS["na"],
                        color="white", zorder=3)
        few = np.isfinite(M) & (NF < c.min_nf)
        if few.any() and DISPLAY["few"]:
            yy, xx = np.nonzero(few)
            ax.plot((edges[xx] + edges[xx + 1]) / 2, yy + 0.5, ls="none", marker="o", ms=1.7, mfc="white", mec="#333333",
                    mew=0.35, zorder=4)
        ax.set_xlim(0, edges[-1])
        ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5))  # 5-h ticks in every J version
        ax.set_ylim(len(rows), 0)
        ax.set_yticks(np.arange(len(rows)) + 0.5)
        ylab = [labels[s] if s in labels else str(s) if residue_labels else
                name_of(c, ds, s) + (" (no FP)" if role_of(c, ds, s) == "no_fp_control" else "") for s in rows]
        ax.set_yticklabels(ylab if j == 0 else [], fontsize=FS["ylab"])
        ax.tick_params(axis="y", length=0 if j else 2)
        ax.tick_params(axis="x", labelsize=FS["tick"])
        ax.set_xlabel("time [h]" if compact else TIME_LABEL, fontsize=FS["xlab"])
        ax.set_title(lab, pad=4 if compact else 3, fontsize=FS["panel"])
        for i, s in enumerate(rows):
            w = fw.get(s)
            if w is not None and not w[2] and i not in na_rows:
                ax.plot([w[1], w[1]], [i, i + 1], color=WIN_COLOR, lw=1.1, zorder=5)
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.16 if len(rows) < 8 else 0.075, fraction=0.05,
                          aspect=24, extend=extend, extendfrac=0.06)
        cb.ax.tick_params(labelsize=FS["cbtick"])
        if col == "area_um2_median":
            cb.ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
        if not compact:
            cb.set_label(cblab + ("\n(arrow = beyond the limit)" if extend != "neither" else ""), fontsize=FS["cblab"])
        if not compact and (col in getattr(c, "J_shared", {}) or lim == (-2.5, 2.5)):
            cb.ax.set_title("same colour scale in the GFP and RFP figures", fontsize=fz(5.2), pad=2, color="#444444")
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.4)
        lim_txt.append(f"{lab.splitlines()[0]}: {lim[0]:.3g}-{lim[1]:.3g}" + (f" (values beyond: {extend})"
                                                                               if extend != "neither" else ""))
    if collect is not None:
        plt.close(fig)
        return
    ttl = (f"{ds} ({(c.cfg['datasets'].get(ds) or {}).get('fluorophore', ds)})" if plain_title else ds_title(c, ds))
    st = fig.suptitle(ttl if compact else f"J  {ttl}: time × phenotype heatmaps (rows = samples)", x=0.01, ha="left",
                      va="top", y=0.995, fontsize=FS["title"])
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.32 / fig.get_size_inches()[1]), w_pad=0.6)
    r_ = fig.canvas.get_renderer()  # suptitle ~0.3 in above the panel titles (no empty band)
    ytop = max(a.get_tightbbox(r_).y1 for a in fig.axes) / fig.bbox.height
    st.set_y(min(0.995, ytop + 0.3 / fig.get_size_inches()[1]))
    vec_lab = ", ".join(labels.get(rows[i], str(rows[i])) for i in vec_rows) or "Vector"
    NA_LEG = f"not applicable: {vec_lab} has no FP"
    handles = {"no data (outside window / < 20 cells)": Patch(facecolor="#f4f4f4" if DISPLAY["span"] else "#e3e3e3",
                                                              edgecolor="#bdbdbd",
                                                              hatch="////" if DISPLAY["span"] else None, lw=0),
               NA_LEG: Patch(facecolor="#8c8c8c", lw=0),
               "black = beyond the DARK end of a colour bar (z-score panel: z < -2.5)": Patch(facecolor="#000000", lw=0),
               "very dark red = z > 2.5 (z-score panel)": Patch(facecolor="#3b0011", lw=0),
               f"bin with < {c.min_nf} contributing fields": Line2D([], [], ls="none", marker="o", ms=3, mfc="white",
                                                                    mec="#333333", mew=0.5),
               "reliable-window end of the LAST field (none: lasted to the end)": Line2D([], [], color=WIN_COLOR, lw=1.1)}
    if not DISPLAY["few"]:
        handles.pop(f"bin with < {c.min_nf} contributing fields")
    if not vec_rows:
        handles.pop(NA_LEG)
    if compact:  # short legend only; every definition stays in figure_captions.md
        nd = handles["no data (outside window / < 20 cells)"]
        handles = {"no data": nd}
        if vec_rows:
            handles[f"not applicable ({vec_lab}: no FP)"] = Patch(facecolor="#8c8c8c", lw=0)
            KEEP_LEG.add(f"not applicable ({vec_lab}: no FP)")
        handles["beyond colour-bar end (see arrow)"] = (Patch(facecolor="#000000", lw=0), Patch(facecolor="#3b0011", lw=0))
        handles["end of reliable window"] = Line2D([], [], color=WIN_COLOR, lw=1.6)
        add_footer(fig, handles, [], ncol=len(handles), fontsize=FS["legend"])
    else:
        add_footer(fig, handles, ["Colour limits per panel are SHARED by the GFP and RFP figures (same colour = same value): "
                              "2nd-98th percentile of the panel's values pooled over BOTH datasets (aggregation and "
                              "elongation panels from 0; z-score fixed at ±2.5, but z is relative to each dataset's own mean). Values beyond the DARK end of a colour bar are black (z-score "
                              "panel: z < -2.5 black, z > 2.5 very dark red); values beyond the LIGHT end keep the "
                              "lightest colour (light colour-bar arrow), so they look like the lightest in-range values. "
                              f"Fraction elongated = cells with elongation ratio (major / minor axis) >= {thr_el:g}, as in Fig G."],
               ncol=3)
    alt = bool(order or labels or exclude or residue_labels)
    row_txt = (f"rows in the {'custom' if order else 'display'} order " + ", ".join(labels.get(x, x) for x in rows) + " (config "
               "figures.fig_J_alt_orders; " + "; ".join(f"{v} = {k}" for k, v in labels.items())
               + (f"; letters = residue X of {PX_CAP}" if residue_labels else "")
               + (f"; not shown: {', '.join(exclude)}" if exclude else "") + ")") if alt else \
        f"rows in the display order FP, {PX_CAP} A..Y, Vector"
    lines = [f"1-h time bins; {row_txt}. log10 fluorescence = log10 of the per-bin "
             f"median mean_bc (call-eligible cells; Vector: all analysis-grade cells, floor 1 count), z-scored over all "
             f"{PX_CAP}/FP sample x bin entries of THIS dataset (mean {mu:.2f}, SD {sd:.2f} log10 units; Vector excluded "
             f"from the reference) -> colours are comparable within a dataset only, never GFP vs RFP. "
             + ("Mean aggregation_index: call-eligible cells (computed here from 05 call files). " if has_mean else
                "The mean aggregation_index panel is not drawn (config figures.fig_J_panels_exclude; see Fig D). ")
             + f"Fraction puncta-positive: 07 sample_time_summary. "
             + ("Vector (no FP) is drawn as 'not applicable' (solid grey) in the aggregation panel" + ("s" if has_mean else "")
                + ": aggregation "
                "metrics are defined over expressing cells only (its non-expressing-cell noise level is shown as a "
                "reference in D / E). " if vec_rows else "Vector (no FP) is not shown in this version. ")
             + f"Area and fraction elongated: 06 morphology_time_course (analysis-grade cells, "
             f"expressing or not; fraction elongated = cells with elongation ratio MajorAxisLength / MinorAxisLength >= "
             f"{thr_el:g}, the lab Poly₁₀ manuscript criterion, as in Fig G; it replaces median circularity, which depends "
             f"strongly on crowding).",
             "Display: " + ("hatched" if DISPLAY["span"] else "light grey") + " = no data (outside the reliable "
             "window or < 20 cells); colour limits are SHARED by the GFP "
             "and RFP figures: 2nd-98th percentile of each panel's values pooled over both datasets (aggregation and "
             "elongation panels from 0; z-score fixed at ±2.5 - z is relative to each dataset's own mean, absolute GFP and "
             "RFP intensities are never compared; aggregation fractions use the same definition in both datasets but the "
             "detection sensitivity differs between " + _fl(c, "GFP") + " and " + _fl(c, "RFP") + ", see 05 foci_method_comparison); cells beyond the DARK end of a colour "
             "bar are drawn in black (z-score panel: z < -2.5 black, z > 2.5 very dark red), cells beyond the LIGHT end "
             "keep the lightest colour, and the colour bar carries an arrow at each exceeded end; "
             + (f"small open dots = bins with < {c.min_nf} contributing fields (less reliable); " if DISPLAY["few"] else "")
             + "red tick = reliable-window end of the well's LAST field "
             "(not drawn when the window lasted to the end of imaging, nor on 'not applicable' rows; the 07 tables quote the field-median end, which "
             "is earlier). Limits used: " + "; ".join(lim_txt) + ".", N_NOTE]
    lines += n_lines_ss(c, ds, rows)
    save_fig(c, fig, name, f"Figure J ({ds_title(c, ds, cap=True)}) - time x phenotype heatmaps"
             + (f" ({suffix} version)" if suffix else ""), lines)


# ----------------------------------------------------------------------------- K: trajectories
def pick_tracks(c, ds, s):
    fc = c.fc
    on = c.onsets[(c.onsets.dataset == ds) & (c.onsets["sample"] == s)]
    if on.empty:
        return []
    rng = np.random.default_rng(int(c.cfg["analysis"]["bootstrap_seed"]) + sum(map(ord, ds + s)))
    out = []
    for mn in (int(fc["traj_min_frames"]), int(c.cfg["analysis"]["min_track_frames"])):
        ev = on[(on.puncta_status == "event") & (on.n_frames >= mn)].sort_values("track_id")
        lg = on[(on.puncta_status == "right_censored") & (on.n_frames >= mn)].sort_values("track_id")
        if len(ev) or mn == int(c.cfg["analysis"]["min_track_frames"]):
            a = ev.iloc[rng.choice(len(ev), size=min(len(ev), int(fc["traj_n_onset_tracks"])), replace=False)] if len(ev) else ev
            b = lg.iloc[rng.choice(len(lg), size=min(len(lg), int(fc["traj_n_long_tracks"])), replace=False)] if len(lg) else lg
            out = [(r.track_id, int(r.field), "onset", r.puncta_onset_h, mn) for r in a.itertuples()] + \
                  [(r.track_id, int(r.field), "never", np.nan, mn) for r in b.itertuples()]
            break
    return out


def readable_log_ticks(ax):
    """Log axes with < 3 labelled decades (or spanning < ~1.6 decades) get 1-2-5 ticks with plain labels."""
    lo, hi = ax.get_ylim()
    n_dec = int(np.floor(np.log10(hi)) - np.ceil(np.log10(lo)) + 1) if lo > 0 else 99
    if lo > 0 and (np.log10(hi / lo) < 1.6 or n_dec < 3):
        ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def fig_K(c, ds):
    name = f"fig_K_trajectories_{ds}.png"
    if c.onsets.empty or not want(c, name):
        return
    fc = c.fc
    px = ds_samples(c, ds, roles=["polyX"], source=c.kms)
    kp = c.kms[(c.kms.dataset == ds) & (c.kms.endpoint == "puncta") & c.kms["sample"].isin(px)].copy()
    kp["_v"] = kp["cum_incidence_at_6h"].astype(float).fillna(-1)
    chosen = kp.sort_values(["_v", "sample"], ascending=[False, True])["sample"].tolist()[:int(fc["traj_max_samples"])]
    chosen = [s for s in ds_samples(c, ds, roles=["fp_only_control"], source=c.kms)] + [s for s in px if s in chosen]
    if not chosen:
        return
    sel = {s: pick_tracks(c, ds, s) for s in chosen}
    chosen = [s for s in chosen if sel[s]]
    if not chosen:
        return
    fig, axes = plt.subplots(3, len(chosen), figsize=(2.2 * len(chosen) + 0.7, 6.2), squeeze=False, sharex=True)
    styles = {"onset": [dict(color=DS_COLOR[ds], ls="-"), dict(color=TRACK2_COLOR, ls="-")],
              "never": [dict(color="#7a7a7a", ls="--")]}
    kind_name = {"onset": ["1st onset track", "2nd onset track"], "never": ["no persistent onset"]}
    shown, legs = [], []
    xmax = 0
    whs = {}
    for j, s in enumerate(chosen):
        rr = srow(c, ds, s)
        cnt = {"onset": 0, "never": 0}
        for tid, f, kind, onset_h, mn in sel[s]:
            p = os.path.join(c.cfg["output_dir"], "05_aggregation", "calls", ds, f"{rr['well']}_f{f:02d}.parquet")
            if not os.path.exists(p):
                continue
            d = pd.read_parquet(p, columns=["track_id", "time_h", "mean_bc", "aggregation_index", "area_um2",
                                            "analysis_grade", "call_eligible", "puncta_positive"],
                                filters=[("track_id", "==", tid)]).sort_values("time_h")
            d = d[d.analysis_grade.astype(bool)]
            if d.empty:
                continue
            ki = min(cnt[kind], len(styles[kind]) - 1)
            stl = styles[kind][ki]
            cnt[kind] += 1
            short = tid.rsplit("_", 1)[-1]
            lab = f"{kind_name[kind][ki]}: {short} f{f:02d}" + (f", onset {onset_h:.2f} h" if kind == "onset" else "")
            ce = d.call_eligible.astype(bool)
            axes[0, j].plot(d.time_h, d.mean_bc.clip(lower=float(fc["fluor_floor_counts"])), lw=1.0, label=lab, **stl)
            axes[1, j].plot(d.time_h[ce], d.aggregation_index[ce], lw=0.9, **stl)
            pp = ce & d.puncta_positive.fillna(False).astype(bool)
            axes[1, j].plot(d.time_h[pp], d.aggregation_index[pp], "o", ms=2.2, color=stl["color"])
            axes[2, j].plot(d.time_h, d.area_um2, lw=1.0, **stl)
            if kind == "onset" and np.isfinite(onset_h):
                for q in range(3):
                    a = axes[q, j]
                    a.axvline(onset_h, color=stl["color"], lw=0.7, ls=(0, (1, 1.5)), zorder=1)
                    # stacked markers at the top: two equal onset times stay distinguishable
                    a.plot([onset_h], [0.985 - 0.085 * ki], marker="v", ms=4.2, color=stl["color"], mec="white", mew=0.4,
                           transform=blended_transform_factory(a.transData, a.transAxes), clip_on=False, zorder=6)
            xmax = max(xmax, d.time_h.max())
            shown.append(f"{name_of(c, ds, s, cap=True)} ({rr['well']}): {kind_name[kind][ki]} {tid} field {f}, {len(d)} "
                         f"analysis-grade frames, "
                         + (f"observed puncta onset {onset_h:.2f} h" if kind == "onset" else "no persistent puncta onset (right-censored; isolated positive frames possible)")
                         + f" [track length filter >= {mn} frames]")
        axes[0, j].set_title(name_of(c, ds, s) if DISPLAY["compact"] else f"{name_of(c, ds, s)} ({rr['well']})", pad=9)
        axes[0, j].set_yscale("log")
        if not DISPLAY["compact"]:  # compact: no per-column track legends (track IDs stay in the caption)
            hh, ll = axes[0, j].get_legend_handles_labels()
            leg = axes[2, j].legend(hh, ll, fontsize=fz(5.2), frameon=False, loc="upper left", bbox_to_anchor=(-0.04, -0.3),
                                    handlelength=1.8)
            leg.set_in_layout(False)
            legs.append(leg)
        for q in range(3):
            whs.update(mark_window(axes[q, j], c, ds, s))
            _grid(axes[q, j], lw=0.3, color="#e6e6e6")
        axes[2, j].set_xlabel(tl())
    axes[0, 0].set_ylabel("fluorescence\nintensity [a.u.]" if DISPLAY["compact"] else f"mean_bc ({ds}, log)")
    axes[1, 0].set_ylabel("aggregation index" if DISPLAY["compact"] else "aggregation_index\n(dots = puncta-positive)")
    axes[2, 0].set_ylabel("cell area [µm²]" if DISPLAY["compact"] else "area (µm²)")
    for a in axes.ravel():
        a.set_xlim(0, xmax + 0.5)
    for a in axes[0]:
        if DISPLAY["compact"]:  # decades only (same formatter in every column); 1-2-5 only below one decade
            lo_, hi_ = a.get_ylim()
            if lo_ > 0 and np.log10(hi_ / lo_) < 1.0:
                readable_log_ticks(a)
        else:
            readable_log_ticks(a)
    W, H = fig.get_size_inches()
    st = fig.suptitle(f"{ds_title(c, ds)}: single-cell trajectories" if DISPLAY["compact"] else
                 f"K  {ds_title(c, ds)}: representative single-cell trajectories (seeded random picks among tracks with "
                 f"an observed puncta onset, and a long track without a persistent onset)", x=0.01, y=1 - 0.08 / H,
                 ha="left", va="top", fontsize=fz(8.5))
    fig.tight_layout(rect=(0, 0 if DISPLAY["compact"] else 0.1, 1, 1 - 0.32 / H))
    snug_title(fig, st)
    r_ = fig.canvas.get_renderer()
    ybot = (min(lg.get_window_extent(r_).y0 for lg in legs) / fig.bbox.height - 0.05 / H) if legs else 0.0
    handles = {"1st onset track (dataset colour)": Line2D([], [], color=DS_COLOR[ds], lw=1.2),
               "2nd onset track (purple)": Line2D([], [], color=TRACK2_COLOR, lw=1.2),
               "track without a persistent onset": Line2D([], [], color="#7a7a7a", lw=1.0, ls="--"),
               "▼ + dotted line: that track's puncta onset": Line2D([], [], color="#555555", lw=0.7, ls=(0, (1, 1.5)),
                                                                     marker="v", ms=4)}
    if DISPLAY["compact"]:
        handles["puncta-positive frame"] = Line2D([], [], ls="none", marker="o", ms=3, color="#555555")
    handles.update(whs)
    add_footer(fig, handles, [
        "Colours identify tracks only within a column (they are NOT the aggregation-like orange of Figs E / I). Onset "
        "markers of the 1st and 2nd track are stacked at different heights so equal onset times stay visible. Each "
        "column has its own y axes (scaled per column; heights are not comparable between columns). Tracks follow 03 "
        "links; single trajectories are illustrations, not evidence."], ncol=3, y=ybot)
    lines = [f"Columns: the FP control first, then up to {fc['traj_max_samples']} {PX_CAP} with the highest KM puncta "
             f"cumulative incidence at 6 h (05), in the display order. Per sample, random (seed analysis.bootstrap_seed + "
             f"sample) picks among onset-eligible tracks (05 track_onsets) with >= {fc['traj_min_frames']} frames "
             f"(relaxed to analysis.min_track_frames if none): {fc['traj_n_onset_tracks']} with an OBSERVED persistent "
             f"puncta onset (1st = dataset colour, 2nd = purple; onset = dotted vertical line + triangle at the top, "
             f"triangles stacked so equal onsets stay visible; onset times to 0.01 h in the legends) and "
             f"{fc['traj_n_long_tracks']} track without a persistent puncta onset (grey dashed; right-censored; it may "
             f"contain isolated, non-persistent puncta-positive frames). Only analysis-grade frames are drawn; "
             f"aggregation_index only in call-eligible (expressing) frames. y axes are scaled per column (not comparable "
             f"between columns); mean_bc axes with < 3 labelled decades carry 1-2-5 ticks. Tracks follow 03 links (mother "
             f"identity continues through candidate bud events). " + WIN_CAP + ". Single trajectories are "
             f"illustrations, not evidence.", N_NOTE] + shown
    save_fig(c, fig, name, f"Figure K ({ds_title(c, ds, cap=True)}) - representative single-cell trajectories", lines,
             extra=legs)


# ----------------------------------------------------------------------------- L: summary
SHORT_COMPACT = {"agg_burden_mean_frac": "aggregation burden", "late_frac_puncta_positive_rel_fp": "late puncta-positive / FP",
                 "late_frac_elongated_rel_vector": "late elongated / Vector", "growth_rate_rel_vector": "growth rate / Vector",
                 "late_median_circularity_rel_vector": "late circularity / Vector"}
SHORT = {"agg_burden_mean_frac": "aggregation burden (mean frac. aggr.-like)",
         "late_frac_puncta_positive_rel_fp": "late puncta-positive / FP\n(late = last 4 h shared with FP; well-specific, "
                                             "see caption)",
         "late_frac_elongated_rel_vector": "late frac. elongated / Vector",
         "growth_rate_rel_vector": "growth rate / Vector",
         "late_median_circularity_rel_vector": "late circularity / Vector"}


def _ov(a, b):
    return max(0.0, min(a.x1, b.x1) - max(a.x0, b.x0)) * max(0.0, min(a.y1, b.y1) - max(a.y0, b.y0))


def place_labels(ax, xs, ys, texts, fontsize=fz(6.3), point_pt=3.6, color="#1a1a1a", extra_obstacles=()):
    """Simple label repulsion: each label (in the given order) takes the nearest candidate offset (8 directions x
    growing radii) whose text box overlaps no point marker, no earlier label and stays inside the axes; labels moved
    far from their point get a thin leader line. Call after the layout is final."""
    fig = ax.figure
    r = fig.canvas.get_renderer()
    k = fig.dpi / 72.0
    P = ax.transData.transform(np.c_[np.asarray(xs, float), np.asarray(ys, float)])
    rp = point_pt * k
    obst = [Bbox.from_extents(px - rp, py - rp, px + rp, py + rp) for px, py in P] + list(extra_obstacles)
    axbb = ax.get_window_extent(r)
    placed = []
    angles = [45, 0, 90, 315, 135, 180, 270, 225, 22, 67, 113, 158, 202, 248, 292, 338]
    for i, (t, (px, py)) in enumerate(zip(texts, P)):
        best = None
        for rad in (5, 8, 12, 17, 23, 30, 38):
            for a_ in angles:
                dx, dy = rad * np.cos(np.radians(a_)), rad * np.sin(np.radians(a_))
                ha = "left" if dx > 1.5 else ("right" if dx < -1.5 else "center")
                va = "bottom" if dy > 1.5 else ("top" if dy < -1.5 else "center")
                ann = ax.annotate(t, (xs[i], ys[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                                  fontsize=fontsize, color=color, zorder=6)
                bb = ann.get_window_extent(r).expanded(1.06, 1.12)
                cost = sum(_ov(bb, o) for o in obst) + sum(_ov(bb, o) for o in placed)
                if rad < 8 and len(P) > 1:  # no leader line -> the nearest marker must be its own
                    dd = [max(0.0, bb.x0 - qx, qx - bb.x1) ** 2 + max(0.0, bb.y0 - qy, qy - bb.y1) ** 2 for qx, qy in P]
                    own = dd[i]
                    dd[i] = np.inf
                    if min(dd) <= own * 1.44 + 1.0:
                        cost += 0.6 * bb.width * bb.height
                out = bb.width * bb.height - _ov(bb, axbb)
                cost += 3 * out
                if best is None or cost < best[0] - 1e-6:
                    if best is not None:
                        best[1].remove()
                    best = (cost, ann, bb, rad, dx, dy, ha, va)
                else:
                    ann.remove()
                if cost <= 0:
                    break
            if best[0] <= 0:
                break
        cost, ann, bb, rad, dx, dy, ha, va = best
        if rad >= 8:  # moved away from the point -> leader line
            ann.remove()
            ann = ax.annotate(t, (xs[i], ys[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                              fontsize=fontsize, color=color, zorder=6,
                              arrowprops=dict(arrowstyle="-", lw=0.45, color="#8c8c8c", shrinkA=0, shrinkB=point_pt))
        placed.append(bb)
    return placed


ZOOM_FRAC = 0.075  # fig L top panels: points with x <= this fraction of the panel's max x go into the zoom inset


def zoom_members(ax, xa, ya, ok, near_pt=12.0, frac=None):
    """Crowded low-burden points: x <= ZOOM_FRAC * max x with a neighbour < near_pt away (display), plus every point
    inside their bounding box."""
    if ok.sum() < 6:
        return np.zeros_like(ok)
    ax.set_xlim(ax.get_xlim())
    ax.set_ylim(ax.get_ylim())
    xs_, ys_ = np.where(ok, xa, 0.0), np.where(ok, ya, 0.0)
    D = ax.transData.transform(np.c_[xs_, ys_])
    dd = np.hypot(*(D[:, None, :] - D[None, :, :]).transpose(2, 0, 1))
    dd[~ok, :] = np.inf
    dd[:, ~ok] = np.inf
    np.fill_diagonal(dd, np.inf)
    crowd = ok & (xa <= (frac or ZOOM_FRAC) * np.nanmax(xa[ok])) & (dd.min(1) < near_pt * ax.figure.dpi / 72)
    if crowd.sum() < 6:
        return np.zeros_like(ok)
    x0, x1, y0, y1 = xa[crowd].min(), xa[crowd].max(), ya[crowd].min(), ya[crowd].max()
    return ok & (xa >= x0) & (xa <= x1) & (ya >= y0) & (ya <= y1)


def make_zoom_inset(ax, xa, ya, xe, ye, cl, info_box, m=0.045,
                    sizes=((0.5, 0.5), (0.44, 0.44), (0.5, 0.34), (0.38, 0.38), (0.44, 0.3), (0.42, 0.26), (0.36, 0.26))):
    """Inset axes over the emptiest part of ax (fewest markers / error-bar samples, not on the info text box)."""
    ax.set_xlim(ax.get_xlim())  # apply the pending autoscale and freeze it (transData must be final here)
    ax.set_ylim(ax.get_ylim())
    pad_x = 0.12 * (np.nanmax(xa[cl]) - np.nanmin(xa[cl])) + 1e-4
    lo_y = ya[cl] - (ye[0][cl] if ye is not None else 0)
    hi_y = ya[cl] + (ye[1][cl] if ye is not None else 0)
    zx = (np.nanmin(xa[cl]) - pad_x, np.nanmax(xa[cl]) + pad_x)
    zy = (np.nanmin(ya[cl]) - 0.08 * np.ptp(ya[cl]), np.nanmax(ya[cl]) + 0.08 * np.ptp(ya[cl]))
    pts = [np.c_[xa, ya]]
    if ye is not None:
        for f_ in np.linspace(0, 1, 6):
            pts.append(np.c_[xa, ya - ye[0] + f_ * (ye[0] + ye[1])])
    if xe is not None:
        for f_ in np.linspace(0, 1, 6):
            pts.append(np.c_[xa - xe[0] + f_ * (xe[0] + xe[1]), ya])
    P = np.vstack(pts)
    P = P[np.isfinite(P).all(1)]
    A = ax.transAxes.inverted().transform(ax.transData.transform(P))
    Z = ax.transAxes.inverted().transform(ax.transData.transform([[zx[0], zy[0]], [zx[1], zy[1]]]))
    best = None
    for w, h in sizes:  # the largest inset that covers no marker / error bar (+ label margin m)
        for x0 in np.arange(0.1, 1 - w - 0.01, 0.02):  # clear of the main y tick labels
            for y0 in np.arange(0.06, 1 - h - 0.01, 0.02):
                x1, y1 = x0 + w, y0 + h
                n = int(((A[:, 0] > x0 - m) & (A[:, 0] < x1 + m) & (A[:, 1] > y0 - m / 4) & (A[:, 1] < y1 + m / 4)).sum())
                n += 50 * int(x1 > info_box[0] and y0 < info_box[3])
                n += 50 * int(x0 < Z[1, 0] + 0.05 and x1 > Z[0, 0] - 0.05 and y0 < Z[1, 1] + 0.04 and y1 > Z[0, 1] - 0.04)
                if best is None or n < best[0]:
                    best = (n, x0, y0, w, h)
        if best[0] == 0:
            break
    ins = ax.inset_axes([best[1], best[2], best[3], best[4]])
    ins.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    ins.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ins.set_xlim(*zx)
    ins.set_ylim(*zy)
    return ins


def free_corner(ax, xa, ya, ok, w=0.56, h=0.25):
    """Axes-fraction corner region (x0, y0, x1, y1) of size w x h that contains no plotted point; tried in the order
    lower-right, upper-right, lower-left, upper-left (falls back to lower-right). Display helper for fig_L."""
    ax.autoscale_view()
    xy = np.c_[np.asarray(xa, float)[ok], np.asarray(ya, float)[ok]]
    xy = xy[np.isfinite(xy).all(axis=1)]
    pts = ax.transAxes.inverted().transform(ax.transData.transform(xy)) if len(xy) else np.zeros((0, 2))
    cands = [("lr", (1 - w, 0.0, 1.0, h)), ("ur", (1 - w, 1 - h, 1.0, 1.0)),
             ("ll", (0.0, 0.0, w, h)), ("ul", (0.0, 1 - h, w, 1.0))]
    for name, (x0, y0, x1, y1) in cands:
        inside = ((pts[:, 0] >= x0 - 0.03) & (pts[:, 0] <= x1 + 0.03) &
                  (pts[:, 1] >= y0 - 0.04) & (pts[:, 1] <= y1 + 0.04)).any() if len(pts) else False
        if not inside:
            return name, (x0, y0, x1, y1)
    return cands[0]


def place_info_box(ax, text, xa, ya, ok, xe=None, ye=None, **kw):
    """Draw the info text in the first corner (lower-right, upper-right, lower-left, upper-left) whose ACTUAL rendered
    box overlaps no marker and no error-bar end; returns (corner, (x0, y0, x1, y1) in axes fraction). Display helper for
    fig_L (the fixed-size estimate of free_corner missed long boxes: GFP Poly10P was covered, 2026-10-07)."""
    ax.autoscale_view()
    xa, ya = np.asarray(xa, float), np.asarray(ya, float)
    pts = [np.c_[xa, ya]]
    for e, horiz in ((xe, True), (ye, False)):
        if e is not None:
            lo, hi = np.asarray(e[0], float), np.asarray(e[1], float)
            pts += [np.c_[xa - lo, ya], np.c_[xa + hi, ya]] if horiz else [np.c_[xa, ya - lo], np.c_[xa, ya + hi]]
    xy = np.vstack([q[ok] for q in pts])
    xy = xy[np.isfinite(xy).all(axis=1)]
    P = ax.transAxes.inverted().transform(ax.transData.transform(xy)) if len(xy) else np.zeros((0, 2))
    r = ax.figure.canvas.get_renderer()
    spec = {"lr": (0.99, 0.015, "right", "bottom"), "ur": (0.99, 0.985, "right", "top"),
            "ll": (0.01, 0.015, "left", "bottom"), "ul": (0.01, 0.985, "left", "top")}
    first = None
    for corner, (tx, ty, ha, va) in spec.items():
        t = ax.text(tx, ty, text, transform=ax.transAxes, ha=ha, va=va, **kw)
        bb = t.get_window_extent(r).transformed(ax.transAxes.inverted())
        x0, y0, x1, y1 = bb.x0 - 0.01, bb.y0 - 0.015, bb.x1 + 0.01, bb.y1 + 0.015
        hit = len(P) and ((P[:, 0] >= x0) & (P[:, 0] <= x1) & (P[:, 1] >= y0) & (P[:, 1] <= y1)).any()
        if not hit:
            if first is not None:
                first[0].remove()
            return corner, (x0, y0, x1, y1)
        if first is None:
            first = (t, corner, (x0, y0, x1, y1))
        else:
            t.remove()
    # every corner overlaps something: keep lower-right and lower the y axis until the points under the box clear it
    _, corner, reg = first
    x0, y0, x1, y1 = reg
    under = (P[:, 0] >= x0) & (P[:, 0] <= x1) if len(P) else np.zeros(0, bool)
    if under.any():
        need = min(y1 + 0.02, 0.6)  # axes fraction the lowest point under the box must stay above
        yl0, yl1 = ax.get_ylim()
        ylow = ax.transData.inverted().transform(ax.transAxes.transform(P[under]))[:, 1].min()
        new0 = (ylow - need * yl1) / (1 - need)
        if new0 < yl0:
            ax.set_ylim(new0, yl1)
    return corner, reg


def fig_L(c):
    name = "fig_L_summary.png"
    if c.ss.empty or not want(c, name):
        return
    fc = c.fc
    xcol, ycol, ccol = fc["burden_x"], fc["burden_y"], fc["burden_colour"]
    mets = list(fc["concordance_metrics"])
    W, H = 10.4, 8.0
    fig = plt.figure(figsize=(W, H))
    ntop = max(4, len(mets))
    gs = fig.add_gridspec(2, ntop, height_ratios=[1.4, 1], hspace=0.42, wspace=0.42, left=0.07, right=0.885,
                          top=0.9, bottom=0.075)
    half = ntop // 2
    cvals = c.ss[c.ss.sample_role.isin(["polyX", "fp_only_control"])][ccol].astype(float)
    cnorm = mcolors.Normalize(vmin=min(0.0, np.nanmin(cvals)) if cvals.notna().any() else 0,
                              vmax=np.nanmax(cvals) if cvals.notna().any() else 1)
    cmap = plt.get_cmap("viridis")
    sc = None
    label_jobs = []
    zoom_txt = []
    top_axes = []
    for i, ds in enumerate(["GFP", "RFP"]):
        ax = fig.add_subplot(gs[0, i * half:(i + 1) * half])
        top_axes.append(ax)
        d = c.ss[(c.ss.dataset == ds) & c.ss.sample_role.isin(["polyX", "fp_only_control"])]
        if d.empty:
            ax.set_title(f"{ds}: no data", pad=2)
            ax.axis("off")
            continue
        order = {s: k for k, s in enumerate(c.order)}
        d = d.assign(_o=d["sample"].map(order).fillna(999)).sort_values("_o")
        x, y = d[xcol].astype(float), d[ycol].astype(float)
        xe = None
        if xcol == "agg_burden_mean_frac" and "agg_burden_auc_ci_lo" in d:
            span = (d.agg_burden_t1_h - d.agg_burden_t0_h).astype(float)
            xe = [np.clip(x - d.agg_burden_auc_ci_lo / span, 0, None), np.clip(d.agg_burden_auc_ci_hi / span - x, 0, None)]
        elif f"{xcol}_ci_lo" in d:
            xe = [np.clip(x - d[f"{xcol}_ci_lo"], 0, None), np.clip(d[f"{xcol}_ci_hi"] - x, 0, None)]
        ye = [np.clip(y - d[f"{ycol}_ci_lo"], 0, None), np.clip(d[f"{ycol}_ci_hi"] - y, 0, None)] if f"{ycol}_ci_lo" in d else None
        xe = None if xe is None else [np.asarray(v, float) for v in xe]
        ye = None if ye is None else [np.asarray(v, float) for v in ye]
        ax.errorbar(x.to_numpy(), y.to_numpy(), xerr=xe, yerr=ye, fmt="none", ecolor="#a8a8a8", elinewidth=0.6,
                    capsize=1.2, zorder=1)
        isfp = d.sample_role.eq("fp_only_control").to_numpy()
        cv = d[ccol].astype(float).to_numpy()
        nag = ~np.isfinite(cv)
        m1 = ~isfp & ~nag
        sc = ax.scatter(x[m1], y[m1], c=cv[m1], cmap=cmap, norm=cnorm, s=36, edgecolor="white", lw=0.6, zorder=3)
        ax.scatter(x[isfp & ~nag], y[isfp & ~nag], c=cv[isfp & ~nag], cmap=cmap, norm=cnorm, s=36, marker="s",
                   edgecolor="black", lw=0.7, zorder=2.6)  # below the PolyX markers it may cover
        ax.scatter(x[nag & ~isfp], y[nag & ~isfp], s=34, facecolor="white", edgecolor="black", lw=0.9, zorder=3)
        ax.scatter(x[nag & isfp], y[nag & isfp], s=40, marker="s", facecolor="white", edgecolor="black", lw=0.9, zorder=3)
        ok = np.isfinite(x.to_numpy()) & np.isfinite(y.to_numpy())
        xa, ya, names = x.to_numpy(float), y.to_numpy(float), d["sample"].to_numpy()
        fpv = d.loc[isfp, xcol].astype(float)
        if len(fpv) and np.isfinite(fpv.iloc[0]):
            ax.axvline(fpv.iloc[0], color="#2b2b2b", ls="--", lw=0.7)
        ax.axhline(1.0, color="#2f6db5", ls=":", lw=1.0)
        if DISPLAY["compact"]:
            ax.set_xlabel("aggregation burden" if xcol == "agg_burden_mean_frac" else xcol)
            ax.set_ylabel("late fraction elongated / Vector" if ycol == "late_frac_elongated_rel_vector" else ycol)
        else:
            ax.set_xlabel("aggregation burden: time-averaged fraction aggregation-like" if xcol == "agg_burden_mean_frac" else xcol)
            ax.set_ylabel("morphological burden: late fraction elongated / Vector" if ycol == "late_frac_elongated_rel_vector" else ycol)
        ax.set_title(ds_title(c, ds) if DISPLAY["compact"] else f"{ds_title(c, ds)} (one well per sample)", pad=3,
                     fontsize=fz(8))
        miss = [(s, "no late-window morphology value" if not np.isfinite(yy_) else "no aggregation burden")
                for s, xx_, yy_ in zip(d["sample"], x, y) if not (np.isfinite(xx_) and np.isfinite(yy_))]
        lw_ = d["late_window_vs_vector_h"].astype(str).value_counts() if "late_window_vs_vector_h" in d else pd.Series(dtype=int)
        info = []
        if len(lw_):
            info.append(f"late window (y): {lw_.index[0]} h for {int(lw_.iloc[0])} of {int(lw_.sum())} samples")
        if miss:
            info.append("not shown: " + "; ".join(f"{s} ({why})" for s, why in miss))
        if nag.any():
            info.append("open marker = growth rate not available: " + ", ".join(d["sample"].to_numpy()[nag]))
        info.append("square = FP; dashed = FP level (x); blue dotted = Vector level (y = 1)")
        info.append("y ranges differ between the GFP and RFP panels")
        # info box in the first corner that contains no data point (lower right, upper right, lower left, upper left),
        # so that it never hides a sample (e.g. RFP Poly10M sits in the lower-right corner)
        if DISPLAY["compact"]:  # no explanatory box in the compact display (caption only)
            corner, info_region = "lr", (1.0, 1.0, 1.0, 1.0)
        else:
            corner, info_region = place_info_box(ax, "\n".join(info), xa, ya, ok, xe, ye, fontsize=fz(5.6), color="#444444",
                                                 linespacing=1.3, zorder=7,
                                                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
        _grid(ax, lw=0.3, color="#e6e6e6")
        # zoom inset for the crowded low-burden cluster (display only: same points, markers and colours)
        cl = zoom_members(ax, xa, ya, ok, near_pt=12.0 * FSCALE)
        if DISPLAY["compact"] and cl.sum() < 6:  # larger labels: also zoom a looser low-burden cluster (GFP)
            cl = zoom_members(ax, xa, ya, ok, near_pt=12.0 * FSCALE, frac=0.25)
        if cl.sum() >= 6:
            ins = make_zoom_inset(ax, xa, ya, xe, ye, cl, info_box=info_region)
            ins.errorbar(xa[cl], ya[cl], xerr=None if xe is None else [v[cl] for v in xe],
                         yerr=None if ye is None else [v[cl] for v in ye], fmt="none", ecolor="#a8a8a8",
                         elinewidth=0.5, capsize=1.0, zorder=1)
            for msk, kw in [(cl & m1, dict(s=30, edgecolor="white", lw=0.5, zorder=3)),
                            (cl & isfp & ~nag, dict(s=30, marker="s", edgecolor="black", lw=0.7, zorder=2.6))]:
                if msk.any():
                    ins.scatter(xa[msk], ya[msk], c=cv[msk], cmap=cmap, norm=cnorm, **kw)
            for msk, mk in [(cl & nag & ~isfp, "o"), (cl & nag & isfp, "s")]:
                if msk.any():
                    ins.scatter(xa[msk], ya[msk], s=28, marker=mk, facecolor="white", edgecolor="black", lw=0.9, zorder=3)
            if len(fpv) and np.isfinite(fpv.iloc[0]):
                ins.axvline(fpv.iloc[0], color="#2b2b2b", ls="--", lw=0.6)
            ins.axhline(1.0, color="#2f6db5", ls=":", lw=0.9)
            ins.tick_params(labelsize=fz(5.0), length=2, pad=1)
            if DISPLAY["compact"]:
                ins.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
                ins.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
            _grid(ins, lw=0.3, color="#eeeeee")
            ax.indicate_inset_zoom(ins, edgecolor="#7a7a7a", lw=0.6, alpha=0.9)
            label_jobs.append((ins, xa[cl], ya[cl], list(names[cl]), 6.0, None))
            zx = ins.get_xlim(), ins.get_ylim()
            label_jobs.append((ax, xa[ok & ~cl], ya[ok & ~cl], list(names[ok & ~cl]), 6.4,
                               (lambda a_=ax, i_=ins, z_=zx: [i_.get_window_extent(), Bbox(a_.transData.transform(
                                   [[z_[0][0], z_[1][0]], [z_[0][1], z_[1][1]]]))])))
            zoom_txt.append(f"{ds}: inset = zoom into x <= {zx[0][1]:.3f} (samples {', '.join(names[cl])})")
        else:
            label_jobs.append((ax, xa[ok], ya[ok], list(names[ok]), 6.4, None))
    if sc is not None:
        p0, p1 = top_axes[0].get_position(), top_axes[-1].get_position()
        cax = fig.add_axes([p1.x1 + 0.012, p1.y0, 0.011, p1.height])
        cb = fig.colorbar(sc, cax=cax)
        cb.set_label(("growth rate / Vector" if ccol == "growth_rate_rel_vector" else ccol) if DISPLAY["compact"] else
                     ("growth rate / Vector (06)" if ccol == "growth_rate_rel_vector" else ccol) +
                     "\nONE colour scale shared by the GFP and RFP panels", fontsize=fz(6.3))
        cb.ax.tick_params(labelsize=fz(5.8))
    conc_lines = []
    for j, m in enumerate(mets):
        ax = fig.add_subplot(gs[1, j])
        g = c.ss[(c.ss.dataset == "GFP") & (c.ss.sample_role == "polyX")][["sample", m]].dropna()
        r = c.ss[(c.ss.dataset == "RFP") & (c.ss.sample_role == "polyX")][["sample", m]].dropna()
        mg = g.merge(r, on="sample", suffixes=("_gfp", "_rfp"))
        if len(mg):
            order = {s: k for k, s in enumerate(c.order)}
            mg = mg.assign(_o=mg["sample"].map(order).fillna(999)).sort_values("_o")
            rg, rr_ = mg[f"{m}_gfp"].rank(), mg[f"{m}_rfp"].rank()
            ax.scatter(rg, rr_, s=20, color="#444444", zorder=3)
            label_jobs.append((ax, rg.to_numpy(), rr_.to_numpy(), list(mg["sample"]), 5.8, None))
            ax.plot([0.5, len(mg) + 0.5], [0.5, len(mg) + 0.5], color="#bbbbbb", lw=0.7, ls="--")
            ax.set_xlim(0.5, len(mg) + 0.5)
            ax.set_ylim(0.5, len(mg) + 0.5)
        cr = c.conc[c.conc.metric == m] if not c.conc.empty else pd.DataFrame()
        if len(cr):
            rho, pv, npx = cr.spearman_rho.iloc[0], cr.p_value_across_polyx.iloc[0], cr.n_polyx.iloc[0]
        else:
            from scipy.stats import spearmanr
            npx = len(mg)
            rho, pv = (spearmanr(mg[f"{m}_gfp"], mg[f"{m}_rfp"]) if npx >= 3 else (np.nan, np.nan))
        nmin = int(c.cfg["timeseries_analysis"]["concordance_min_n"])
        if npx < nmin:
            pv = np.nan
        ptxt = f", p = {pv:.3g}" if np.isfinite(pv) else (f"\n(n < {nmin}: not interpretable)" if npx < nmin else "")
        ax.set_title((f"{SHORT_COMPACT.get(m, m)}\nρ = {rho:.2f}" + (f", {pfmt(pv)}" if np.isfinite(pv) else "")) if DISPLAY["compact"]
                     and np.isfinite(rho) else
                     f"{SHORT.get(m, m)}\nρ = {rho:.2f}, n = {int(npx)} {PX_FIG}{ptxt}" if np.isfinite(rho)
                     else f"{SHORT.get(m, m)}\nn = {int(npx)} {PX_FIG}", fontsize=fz(6.0), pad=3)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.set_xlabel("GFP rank")
        if j == 0:
            ax.set_ylabel("RFP rank")
        _grid(ax, lw=0.3, color="#e6e6e6")
        miss_ = sorted(set(c.ss[c.ss.sample_role == "polyX"]["sample"]) - set(mg["sample"]))
        conc_lines.append(f"{m}: Spearman rho = {rho:.3f} across n = {int(npx)} shared {PX_CAP}" + ptxt.replace("\n", " ")
                          + (f"; not ranked (missing in GFP or RFP): {', '.join(miss_)}" if miss_ else ""))
    fig.suptitle("Aggregation vs morphology, and GFP–RFP rank concordance" if DISPLAY["compact"] else
                 f"L  Summary: aggregation vs morphological burden (top) and GFP-vs-RFP rank concordance across {PX_FIG} "
                 f"(bottom)", x=0.01, y=0.985, ha="left", va="top", fontsize=fz(8.5))
    if DISPLAY["compact"]:  # short key for the reference lines / open marker (details in the caption)
        fig.legend([Line2D([], [], ls="none", marker="o", ms=6, mfc="white", mec="black"),
                    Line2D([], [], color="#2b2b2b", ls="--", lw=0.9), Line2D([], [], color="#2f6db5", ls=":", lw=1.2),
                    Line2D([], [], ls="none", marker="s", ms=6, mfc="#bbbbbb", mec="black")],
                   ["growth rate n/a", "FP level", "Vector level (= 1)", "FP"], loc="upper center", ncol=4,
                   bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=fz(6.5))
    if not DISPLAY["compact"]:
        fig.text(0.01, 0.948, f"Point labels = the residue X of {PX_FIG} (FP = FP-only control).", fontsize=fz(6.3),
             color="#444444", ha="left", va="top")
    for ax, xs, ys, tx, fs, ob in label_jobs:  # last: needs the final layout
        place_labels(ax, xs, ys, tx, fontsize=fz(fs), extra_obstacles=ob() if ob else ())
    # late windows (caption): y = late_window_vs_vector_h, late puncta-positive / FP = late_window_vs_fp_h
    lw_lines = []
    for ds in ["GFP", "RFP"]:
        d = c.ss[(c.ss.dataset == ds) & c.ss.sample_role.isin(["polyX", "fp_only_control"])]
        for col, what in [("late_window_vs_vector_h", "late window vs Vector (top y; late frac. elongated / Vector)"),
                          ("late_window_vs_fp_h", "late window vs FP (late puncta-positive / FP)")]:
            if col not in d:
                continue
            vc = d[col].astype(str).value_counts()
            if not len(vc):
                continue
            main = vc.index[0]
            oth = [f"{s} {w}" for s, w in zip(d["sample"], d[col].astype(str)) if w != main]
            lw_lines.append(f"{ds} {what}: {main} h for {int(vc.iloc[0])} of {len(d)} samples"
                            + (f"; others: {', '.join(oth)} h" if oth else ""))
    lines = [f"Top: one point per sample (07 sample_summary). x = {xcol} (AUC over time of the pooled fraction aggregation-"
             f"like, call-eligible cells, divided by the covered time; own reliable window); y = {ycol} (late window = last "
             f"4 h covered by both the sample and Vector, i.e. the middle of the imaging for most samples, see below); "
             f"colour = {ccol} (exponential growth rate in the pre-confluent window relative to Vector, 06), ONE colour "
             f"scale shared by both top panels (colour bar at the right). Open markers = growth rate not available "
             f"(drawn without colour). Samples without a value on x or y are not drawn (listed in the panel; e.g. GFP R "
             f"has no late-window morphology value because its reliable window ends at 0.4 h, but it appears in the "
             f"rank panels that use other metrics). Error bars: " + CI_NOTE + ". Values are within-dataset quantities; "
             "GFP and RFP panels share no intensity scale (never compare absolute GFP vs RFP); their y ranges differ. "
             "Inset (display only): the crowded low-burden samples redrawn with the same markers, colours and error "
             "bars on a zoomed axis (grey box = zoomed region); their labels are in the inset. " + "; ".join(zoom_txt)
             + ".",
             "Late windows used: " + " | ".join(lw_lines) + ".",
             f"Bottom: within-dataset ranks of each {PX_CAP} in GFP vs RFP (shared {PX_CAP} only); Spearman rho across "
             f"{PX_CAP} (07 gfp_rfp_concordance.csv; legitimate with n = number of {PX_CAP}, p reported only with >= "
             f"{c.cfg['timeseries_analysis']['concordance_min_n']} {PX_CAP}). Each {PX_CAP} is ONE well per dataset. "
             f"Point labels (= the residue X of {PX_CAP}) are placed by a simple repulsion rule (leader lines where moved), "
             "processed in the display order; every label moved away from its marker has a leader line.", N_NOTE]
    lines += conc_lines
    for ds in ["GFP", "RFP"]:
        lines += n_lines_ss(c, ds, ds_samples(c, ds, source=c.ss))
    save_fig(c, fig, name, "Figure L - summary: aggregation vs morphological burden, GFP-RFP concordance", lines)


# ----------------------------------------------------------------------------- movie selection
def movie_selection(c):
    fc = c.fc
    rows = []
    for ds in c.datasets:
        ss = c.ss[(c.ss.dataset == ds) & (c.ss.sample_role == "polyX")].copy()
        if ss.empty:
            continue
        ws = c.ws[c.ws.dataset == ds][["sample", "frac_expressing_of_grade"]] if not c.ws.empty else pd.DataFrame(columns=["sample"])
        ss = ss.merge(ws, on="sample", how="left")
        ss = ss[ss.frac_expressing_of_grade.fillna(0) >= float(fc["movie_min_frac_expressing"])]
        on = c.onsets[c.onsets.dataset == ds] if not c.onsets.empty else pd.DataFrame()
        used = set()

        def best_field(well, events=True):
            o = on[on.well == well]
            if o.empty:
                return field_for(c, ds, well)
            if events and (o.puncta_status == "event").any():
                return int(o[o.puncta_status == "event"].field.value_counts().idxmax())
            return int(o.field.value_counts().idxmax())

        def add(cat, r, reason, events):
            used.add(r["sample"])
            rows.append(dict(dataset=ds, well=r["well"], field=best_field(r["well"], events), crop_y=np.nan, crop_x=np.nan,
                             crop_size=np.nan, category=cat, reason=f"Poly10{r['sample']}: {reason}"))

        x, y = fc["burden_x"], fc["burden_y"]
        cand = ss.dropna(subset=[x])
        if len(cand):
            r = cand.sort_values(x, ascending=False).iloc[0]
            add("strong_aggregation_like", r, f"highest {x} = {r[x]:.4f} in {ds}", True)
        cand = ss[~ss["sample"].isin(used)].dropna(subset=[x])
        if len(cand):
            sc = cand[x].rank() + cand["late_frac_puncta_positive_rel_fp"].rank(na_option="bottom")
            r = cand.loc[sc.idxmin()]
            add("diffuse", r, f"lowest combined rank of {x} ({r[x]:.4f}) and late puncta-positive fraction / FP "
                f"({r['late_frac_puncta_positive_rel_fp']:.2f})", False)
        if len(on):
            ev = on[on.puncta_status == "event"].groupby("sample").puncta_onset_h.median()
            cand = ss[~ss["sample"].isin(used) & (ss.km_puncta_cum_incidence_end.astype(float) >=
                                                  float(fc["movie_gradual_min_cum_incidence"]))].copy()
            cand["med_onset"] = cand["sample"].map(ev)
            cand = cand.dropna(subset=["med_onset"])
            if len(cand):
                r = cand.sort_values("med_onset", ascending=False).iloc[0]
                add("gradual_puncta", r, f"KM puncta cum. incidence {r['km_puncta_cum_incidence_end']:.2f} with the latest "
                    f"median observed onset ({r['med_onset']:.1f} h)", True)
        cand = ss[~ss["sample"].isin(used)].dropna(subset=[y])
        if len(cand):
            r = cand.sort_values(y, ascending=False).iloc[0]
            add("strong_morphology", r, f"highest {y} = {r[y]:.2f} in {ds}", False)
    return pd.DataFrame(rows, columns=["dataset", "well", "field", "crop_y", "crop_x", "crop_size", "category", "reason"])


# ----------------------------------------------------------------------------- captions
def write_captions(c):
    pj = os.path.join(c.out, "figure_captions.json")
    allc = dict(c.old_captions)
    allc.update(c.captions)
    allc = {k: v for k, v in allc.items() if os.path.exists(os.path.join(c.out, k))}
    atomic_write_text(pj, json.dumps(allc, indent=1, ensure_ascii=False))
    order = sorted(allc, key=lambda k: (k.split("_")[1], k))
    md = ["# Figure captions (08_make_figures.py)", "",
          f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `scripts/08_make_figures.py` v{VERSION}"
          f"{' (run: --pilot; PILOT data only: fields 1 and 5 of the pilot wells)' if c.args.pilot else ''}. "
          "Spec §5.4; config `figures:`.", "",
          "**Statistical design (all figures).** " + N_NOTE + " " + CI_NOTE + ". GFP and RFP absolute intensities are "
          "never compared. Time axis = " + TIME_LABEL + " (aTc induction time is not in the metadata).", "",
          f"**Display conventions (all figures).** {PX_CAP} = the construct carrying a run of ten residues X ({_fl(c, 'GFP')}–{PX_CAP} = GFP "
          f"dataset, mScarlet-I–{PX_CAP} = RFP dataset). Samples are always shown in the order FP, {PX_CAP} "
          "A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y, Vector (config figures.sample_order; FP / Vector "
          "only where they are a row / panel / point of their own, otherwise reference lines); empty wells are not "
          "shown. Time-series figures: red dashed line = reliable-window end of the well's LAST field (absent when the "
          "window lasted to the end of imaging)" + (", hatched band = between the first and last field's window end"
          if DISPLAY["span"] else "; fields whose window ended earlier drop out before it") + "; the 07 "
          "sample_summary and the report quote the field-MEDIAN window end (window_end_h), which is earlier."
          + (f" Bins with < {c.min_nf} contributing fields are drawn thin with open circles (J: small dot)."
             if DISPLAY["few"] else "") + (" No grid lines." if not DISPLAY["grid"] else "")
          + (" Compact display (config figures.compact, 2026-12-08): larger text; panel headers show only the sample "
             "(well ids and the per-panel n of cell-frames / tracks / fields are listed in the captions below); short "
             "titles without the figure letter; shortened legends; the explanatory notes that used to be printed under "
             "the figures are given only in these captions." if DISPLAY["compact"] else ""), "",
          "**Caveats carried into every figure.** Fluorescence alone cannot prove physical aggregation (we say "
          "'puncta/foci', 'aggregation-like'); foci detection misses puncta dimmer than ~1x the cytoplasm ('no bright "
          "puncta' != 'no aggregation'); RFP bright-field contains mScarlet bleed-through (RFP masks partly "
          "fluorescence-driven); in dense regions some out-of-focus / second-layer cells are unmasked even inside the "
          "reliable window (sensitivity subset unseg_ok in 07 tables, frame_unseg_fluor_frac <= "
          f"{c.cfg['analysis']['max_unseg_fluor_frac_sensitivity']}); split/bud counts are candidate events (include "
          "segmentation flicker); reliable segmentation windows differ between wells (fast-growing wells become confluent "
          "earlier).", ""]
    for k in order:
        v = allc[k]
        md += [f"## {k}", "", f"**{v['title']}** (generated {v.get('generated', '')}; data scope "
                              f"{v.get('scope', 'unknown')})", ""]
        md += [f"* {ln}" for ln in v["lines"]]
        md += [""]
    atomic_write_text(os.path.join(c.out, "figure_captions.md"), "\n".join(md))


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+")
    ap.add_argument("--wells", nargs="+")
    ap.add_argument("--fields", nargs="+", type=int)
    ap.add_argument("--pilot", action="store_true", help="segqc.pilot_wells x segqc.pilot_fields")
    ap.add_argument("--figures", nargs="+", default=ALL_FIGS, help="subset of A..L")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--write-movie-selection", action="store_true",
                    help="write 09_movies/movie_selection.csv (refused on pilot / partial data)")
    ap.add_argument("--out-dir", help="redirect figure outputs (dev tests)")
    ap.add_argument("--config")
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger(SCRIPT, cfg)
    t0 = time.time()
    log.info(f"start v{VERSION} args={vars(args)}")
    c = build_ctx(cfg, args, log)
    pj = os.path.join(c.out, "figure_captions.json")
    try:
        c.old_captions = json.load(open(pj, encoding="utf-8")) if os.path.exists(pj) else {}
    except (ValueError, OSError):
        c.old_captions = {}
    figs = [f.upper() for f in args.figures]
    per_ds = {"A": fig_A, "B": fig_B, "C": fig_C, "D": fig_D, "E": fig_E,
              "F": lambda c_, ds: fig_morph(c_, ds, "area_um2", "F", "cell area (µm²)"),
              "G": lambda c_, ds: (fig_elong(c_, ds), fig_morph(c_, ds, "circularity", "Gs", "circularity")),
              "H": fig_H, "I": fig_I, "K": fig_K,
              "J": lambda c_, ds: (fig_J(c_, ds), [fig_J(c_, ds, order=list(a_.get("order") or []) or None, suffix=str(a_["suffix"]),
                                                         labels=dict(a_.get("labels") or {}),
                                                         exclude=list(a_.get("exclude") or []),
                                                         residue_labels=bool(a_.get("residue_labels", False)),
                                                         plain_title=bool(a_.get("plain_title", False)))
                                                   for a_ in (c_.fc.get("fig_J_alt_orders") or [])])}
    if "J" in figs:  # one colour scale per heatmap panel, shared by the GFP and RFP figures (pooled over BOTH datasets)
        coll = {}
        for ds_ in list(cfg["datasets"]):
            try:
                fig_J(c, ds_, collect=coll)
            except Exception as e:
                log.exception(f"figure J pre-pass {ds_} failed: {e}")
        c.J_shared = {}
        for col_, parts in coll.items():
            v = np.concatenate([p_ for p_ in parts if len(p_)]) if any(len(p_) for p_ in parts) else np.array([])
            if col_ == "z_fl" or not len(v):
                continue
            lo_ = 0.0 if col_ in ("mean", "frac_puncta_positive", "frac_elongated") else float(np.nanpercentile(v, 2))
            c.J_shared[col_] = (lo_, float(np.nanpercentile(v, 98)))
        log.info(f"Fig J shared colour limits (GFP+RFP pooled): {c.J_shared}")
    for ds in c.datasets:
        for L in ALL_FIGS:
            if L in figs and L in per_ds:
                try:
                    per_ds[L](c, ds)
                except Exception as e:  # one failing figure must not kill the others
                    log.exception(f"figure {L} {ds} failed: {e}")
        c.cache.pop(ds, None)
        c.cache.pop(("stsff", ds), None)
    if "L" in figs:
        try:
            fig_L(c)
        except Exception as e:
            log.exception(f"figure L failed: {e}")
    write_captions(c)
    sel = movie_selection(c)
    atomic_write_csv(sel, os.path.join(c.out, "movie_selection_preview.csv"))
    if args.write_movie_selection:
        npx = {ds: int(((c.ss.dataset == ds) & (c.ss.sample_role == "polyX")).sum()) for ds in c.datasets}
        full = (not args.pilot) and not args.wells and not args.fields and \
            all(npx.get(ds, 0) >= int(c.fc["movie_selection_min_polyx"]) for ds in cfg["datasets"])
        if full and len(sel):
            atomic_write_csv(sel, common.out_path(cfg, "09_movies", "movie_selection.csv"))
            log.info(f"wrote 09_movies/movie_selection.csv ({len(sel)} rows)")
        else:
            log.warning(f"--write-movie-selection refused: not full data (pilot={args.pilot}, PolyX per dataset {npx}, "
                        f"need >= {c.fc['movie_selection_min_polyx']}); preview only in 08_figures/")
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    log.info(f"done in {(time.time() - t0) / 60:.1f} min; peak RSS {rss:.0f} MB")


if __name__ == "__main__":
    main()
