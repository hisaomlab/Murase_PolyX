#!/usr/bin/env python
"""STEP 01b - empty-well background model and flat-field (illumination) profiles (spec 3.1).

Run with the analysis env:
  python 01b_preprocess_background.py                 # both datasets
  python 01b_preprocess_background.py --datasets GFP --timepoints 0-5 \
        --outdir /tmp/x --qcdir /tmp/x/qc                                                 # quick test

Stages (--stages, default all, in this order):
  bg        per timepoint and fluorescence role: per-pixel median over all usable frames of the
            empty ('None') wells -> 8x block mean -> Gaussian smoothing -> empty_bg_{DS}_{R}.npy (T,135,135);
            pooled pixel statistics -> background_timecourse_{DS}.csv; per-frame statistics ->
            background_frames_{DS}.csv; time-averaged full-res median -> empty_bg_static_{DS}_{R}.npy
  harmony   parse the Harmony FlatfieldProfile polynomials (00_inventory/flatfield_profiles_{DS}.json), evaluate
            all candidate term orderings / axis assignments and correlate Background*Mean with the
            time-averaged empty-well median image; if the dataset's export has no profile, a sibling
            measurement's profile (config flatfield.sibling_index_xml) is evaluated the same way (report only)
  empirical mask-free cell-pixel illumination profile from expressing wells (independent reference)
  maskval   optional cell-level checks with cellpose masks of the pilot expressing wells (only if masks
            exist): cell intensity vs flat-field / radial position, and the residual (I - empty_bg) far
            from any cell incl. the Vector well (does the medium-only model hold in wells with cells?)
  decide    choose the flat-field source per role (criteria in config preprocessing.flatfield),
            write flatfield_{DS}_{R}.npy (+ .json provenance)
  qc        QC PNGs in 10_qc/preprocessing/ + 01_preprocessing/preprocessing_report.md
Intermediate results are cached in 01_preprocessing/_work/ together with the selection
(wells/fields/timepoints) that produced them; a stage is skipped when its outputs exist for
the same selection unless --overwrite.
"""
import os
import sys
import json
import time
import argparse
import datetime

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import prepro  # noqa: E402

SCRIPT = "01b_preprocess_background"
STAGES = ["bg", "harmony", "empirical", "maskval", "decide", "qc"]
ROLE_COLORS = {"fl_low": "#2a78d6", "fl_mid": "#eb6834", "fl_high": "#1baf7a"}  # validated 3-slot categorical set
IMG = prepro.IMG


# ============================================================ IO helpers (atomic)

def robust_sd(d, clip=5.0):
    """SD of residuals after clipping at +-clip robust SDs (continuous, unlike MAD on integer data)."""
    d = np.asarray(d, np.float64)
    m = np.median(d)
    s0 = 1.4826 * np.median(np.abs(d - m))
    if not np.isfinite(s0) or s0 <= 0:
        s0 = np.std(d)
    k = np.abs(d - m) <= clip * max(s0, 0.5)
    return float(np.std(d[k]))


def save_npy(path, arr):
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        np.save(f, arr)
    os.replace(tmp, path)


def save_npz(path, **arrs):
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        np.savez(f, **arrs)
    os.replace(tmp, path)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(type(o))


def _clean_nan(o):
    if isinstance(o, dict):
        return {k: _clean_nan(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean_nan(v) for v in o]
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def save_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(_clean_nan(obj), f, indent=1, default=_json_default)
    os.replace(tmp, path)


def load_json(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def save_csv(path, df):
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def save_text(path, s):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(s)
    os.replace(tmp, path)


def save_fig(fig, path, dpi=110):
    import matplotlib.pyplot as plt
    tmp = path + ".tmp"
    fig.savefig(tmp, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    os.replace(tmp, path)


def parse_tp_spec(s):
    if s is None:
        return None
    out = set()
    for part in s.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return sorted(out)


# ============================================================ context

class Ctx:
    def __init__(self, cfg, args, lg):
        self.cfg = cfg
        self.args = args
        self.lg = lg
        self.pc = cfg["preprocessing"]
        self.outdir = args.outdir or prepro.pre_dir(cfg)
        self.qcdir = args.qcdir or os.path.join(cfg["output_dir"], "10_qc", "preprocessing")
        self.work = os.path.join(self.outdir, "_work")
        for d in (self.outdir, self.qcdir, self.work):
            os.makedirs(d, exist_ok=True)
        self.samples = common.load_samples(cfg)
        self._ft = {}

    def ft(self, ds):
        if ds not in self._ft:
            self._ft[ds] = common.load_frame_times(self.cfg, ds)
        return self._ft[ds]

    def n_timepoints(self, ds):
        return int(self.ft(ds).timepoint.max()) + 1

    def tp_time_min(self, ds):
        """nominal time per timepoint (median over all frames) for rows without empty-well frames."""
        return self.ft(ds).groupby("timepoint").time_min.median()

    def selected_frames(self, ds, wells):
        ft = self.ft(ds)
        fr = ft[ft.well.isin(wells) & ft.frame_usable]
        if self.args.fields:
            fr = fr[fr.field.isin(self.args.fields)]
        if self.args.timepoints is not None:
            fr = fr[fr.timepoint.isin(self.args.timepoints)]
        return fr

    def empty_wells(self, ds):
        s = self.samples[self.samples.dataset == ds]
        w = s[s["sample"] == self.pc["empty_well_sample"]].well.tolist()
        roles = s[s.well.isin(w)].sample_role.unique().tolist()
        if roles != ["empty_well"]:
            self.lg.warning(f"{ds}: empty wells {w} have sample_role {roles} (expected ['empty_well'])")
        if self.args.wells:
            w = [x for x in w if x in self.args.wells]
        return w

    def selection(self, ds, wells, extra=None):
        sel = dict(dataset=ds, wells=sorted(wells),
                   fields=sorted(self.args.fields) if self.args.fields else "all",
                   timepoints=self.args.timepoints if self.args.timepoints is not None else "all")
        if extra:
            sel.update(extra)
        return sel

    def roles(self):
        return self.args.roles or list(self.pc["roles"])


# ============================================================ stage: bg

def bg_paths(ctx, ds, role):
    return dict(grid=prepro.path_empty_bg(ctx.cfg, ds, role, base=ctx.outdir),
                static=prepro.path_empty_static(ctx.cfg, ds, role, base=ctx.outdir),
                halves=os.path.join(ctx.work, f"empty_static_halves_{ds}_{role}.npz"),
                tc=os.path.join(ctx.work, f"timecourse_{ds}_{role}.csv"),
                frames=os.path.join(ctx.work, f"frames_{ds}_{role}.csv"),
                meta=os.path.join(ctx.work, f"empty_bg_{ds}_{role}.meta.json"))


def stage_bg(ctx, ds):
    from scipy import ndimage as ndi
    cfg, pc, lg = ctx.cfg, ctx.pc, ctx.lg
    eb = pc["empty_bg"]
    f_ds = int(eb["downsample"])
    sigma = float(eb["gaussian_sigma_blocks"])
    min_fr = int(eb["min_frames_per_timepoint"])
    ss = int(eb["noise_subsample"])
    wells = ctx.empty_wells(ds)
    T = ctx.n_timepoints(ds)
    tpt = ctx.tp_time_min(ds)
    fr_all = ctx.selected_frames(ds, wells)
    lg.info(f"[bg] {ds}: empty wells {wells}; {len(fr_all)} usable frames over {fr_all.timepoint.nunique()} timepoints")
    for role in ctx.roles():
        P = bg_paths(ctx, ds, role)
        sel = ctx.selection(ds, wells, dict(role=role, downsample=f_ds, sigma=sigma, min_frames=min_fr))
        meta = load_json(P["meta"])
        if (not ctx.args.overwrite and meta is not None and meta.get("selection") == sel
                and all(os.path.exists(P[k]) for k in ("grid", "static", "halves", "tc", "frames"))):
            lg.info(f"[bg] {ds} {role}: done (same selection) - skip")
            continue
        t0 = time.time()
        G = IMG // f_ds
        grid = np.full((T, G, G), np.nan, np.float32)
        s_all = np.zeros((IMG, IMG), np.float64)
        s_half = np.zeros((2, IMG, IMG), np.float64)
        n_half = np.zeros(2, int)
        rows_tc, rows_fr = [], []
        for t in range(T):
            sub = fr_all[fr_all.timepoint == t].sort_values(["well", "field"])
            n = len(sub)
            base = dict(timepoint=t, role=role, n_frames=n, n_wells=int(sub.well.nunique()))
            if n < min_fr:
                rows_tc.append(dict(base, time_min=float(tpt.get(t, np.nan)), median=np.nan, p05=np.nan,
                                    p95=np.nan, mad=np.nan, mean=np.nan, p999=np.nan, noise_sd=np.nan))
                continue
            stack = np.empty((n, IMG, IMG), np.uint16)
            for i, (w, f) in enumerate(zip(sub.well, sub.field)):
                stack[i] = common.read_channel(cfg, ds, w, int(f), role, t)
            med = np.median(stack, axis=0).astype(np.float32)
            s_all += med
            s_half[t % 2] += med
            n_half[t % 2] += 1
            grid[t] = ndi.gaussian_filter(prepro.block_mean(med, f_ds), sigma, mode="nearest")
            pooled = np.zeros(65536, np.int64)
            med_sub = med.ravel()[::ss]
            noise = []
            for i, (w, f, tm) in enumerate(zip(sub.well, sub.field, sub.time_min)):
                c = np.bincount(stack[i].ravel(), minlength=65536)
                pooled += c
                st = prepro.hist_stats(c)
                d = stack[i].ravel()[::ss].astype(np.float32) - med_sub
                nsd = robust_sd(d, float(eb.get("noise_clip_sd", 5.0)))
                noise.append(nsd)
                rows_fr.append(dict(dataset=ds, well=w, field=int(f), timepoint=t, time_min=float(tm), role=role,
                                    median=st["median"], p05=st["p05"], p95=st["p95"], p999=st["p999"],
                                    mad=st["mad"], mean=st["mean"], noise_sd=nsd,
                                    median_minus_pixelmedian=float(np.median(d))))
            st = prepro.hist_stats(pooled)
            rows_tc.append(dict(base, time_min=float(sub.time_min.mean()), median=st["median"], p05=st["p05"],
                                p95=st["p95"], mad=st["mad"], mean=st["mean"], p999=st["p999"],
                                noise_sd=float(np.median(noise))))
            del stack
            if t % 10 == 0:
                lg.info(f"[bg] {ds} {role} t={t}/{T - 1} n={n} median={st['median']:.1f} ({time.time() - t0:.0f}s)")
        n_used = int(n_half.sum())
        if n_used == 0:
            lg.error(f"[bg] {ds} {role}: no usable empty-well timepoints - nothing written")
            continue
        static = (s_all / n_used).astype(np.float32)
        halves = np.stack([s_half[h] / max(n_half[h], 1) for h in (0, 1)]).astype(np.float32)
        save_npy(P["grid"], grid)
        save_npy(P["static"], static)
        save_npz(P["halves"], halves=halves, n_half=n_half)
        tc = pd.DataFrame(rows_tc)[["timepoint", "time_min", "role", "median", "p05", "p95", "mad", "mean",
                                    "p999", "noise_sd", "n_frames", "n_wells"]]
        save_csv(P["tc"], tc)
        save_csv(P["frames"], pd.DataFrame(rows_fr))
        save_json(P["meta"], dict(selection=sel, n_timepoints_used=n_used, T=T,
                                  written=datetime.datetime.now().isoformat(timespec="seconds"),
                                  seconds=round(time.time() - t0, 1)))
        lg.info(f"[bg] {ds} {role}: {n_used}/{T} timepoints, {len(rows_fr)} frames, {time.time() - t0:.0f}s")
    combine_bg_tables(ctx, ds)


def combine_bg_tables(ctx, ds):
    """merge per-role tables. Adds `bg_model_mean` = spatial mean of the smoothed per-timepoint empty_bg grid
    (i.e. of the per-pixel median image): a continuous level estimate. The pooled `median` of integer counts is
    quantised in 0.5-1 count steps, which is as large as the light-dependent drift of fl_low/fl_mid."""
    tcs, frs = [], []
    for role in ctx.pc["roles"]:
        P = bg_paths(ctx, ds, role)
        if os.path.exists(P["tc"]):
            t = pd.read_csv(P["tc"])
            if os.path.exists(P["grid"]):
                g = np.load(P["grid"])
                gm = np.full(len(g), np.nan)
                okr = np.isfinite(g[:, 0, 0])
                gm[okr] = g[okr].mean(axis=(1, 2))
                t["bg_model_mean"] = [gm[int(tp)] if 0 <= int(tp) < len(gm) else np.nan for tp in t.timepoint]
            tcs.append(t)
        if os.path.exists(P["frames"]):
            frs.append(pd.read_csv(P["frames"]))
    if tcs:
        save_csv(prepro.path_timecourse(ctx.cfg, ds, base=ctx.outdir), pd.concat(tcs, ignore_index=True))
    if frs:
        save_csv(os.path.join(ctx.outdir, f"background_frames_{ds}.csv"), pd.concat(frs, ignore_index=True))


def load_bg(ctx, ds, role):
    P = bg_paths(ctx, ds, role)
    if not (os.path.exists(P["grid"]) and os.path.exists(P["static"])):
        return None
    out = dict(grid=np.load(P["grid"]), static=np.load(P["static"]))
    if os.path.exists(P["halves"]):
        out["halves"] = np.load(P["halves"])["halves"]
    if os.path.exists(P["tc"]):
        out["tc"] = pd.read_csv(P["tc"])
    return out


def fullres_bg(bg, t, max_gap):
    """static full-res pattern + smooth per-timepoint deviation (same model as prepro.empty_bg_image_fullres)."""
    grid = bg["grid"]
    ti = prepro._resolve_tp(grid, t, max_gap)
    if ti is None:
        return None
    if "_mean_grid" not in bg:
        bg["_mean_grid"] = np.nanmean(grid, axis=0)
    return bg["static"] + prepro.upsample_grid(grid[ti] - bg["_mean_grid"])


# ============================================================ stage: harmony

def harmony_profiles(ctx, ds):
    p = common.out_path(ctx.cfg, "00_inventory", f"flatfield_profiles_{ds}.json", mkdir=False)
    js = load_json(p) or {}
    out = {}
    for role in ctx.pc["roles"]:
        ch = str(common.channel_id(ctx.cfg, ds, role))
        if ch in js:
            try:
                out[role] = prepro.parse_acapella(js[ch])
            except Exception as e:  # malformed string -> treat as absent
                ctx.lg.warning(f"[harmony] {ds} {role}: cannot parse profile ({e})")
    return out


def sibling_profiles(ctx, ds):
    """Harmony FlatfieldProfiles of a sibling measurement (preprocessing.flatfield.sibling_index_xml, path relative to
    input_root, read-only), mapped to this dataset's roles by channel name (case-insensitive; channel IDs differ between
    measurements). Returns ({role: parsed profile}, relative xml path or None)."""
    import re
    rel = (ctx.pc["flatfield"].get("sibling_index_xml") or {}).get(ds)
    if not rel:
        return {}, None
    path = os.path.join(ctx.cfg["input_root"], rel)
    if not os.path.exists(path):
        ctx.lg.warning(f"[harmony] {ds}: sibling Index.idx.xml not found: {path}")
        return {}, rel
    with open(path, encoding="utf-8", errors="replace") as f:
        txt = f.read()
    by_name = {}
    for m in re.finditer(r"<FlatfieldProfile>(.*?)</FlatfieldProfile>", txt, re.S):
        try:
            p = prepro.parse_acapella(m.group(1))
        except Exception:
            continue
        if isinstance(p, dict) and p.get("ChannelName"):
            by_name[str(p["ChannelName"]).strip().lower()] = p
    del txt
    ch = pd.read_csv(common.out_path(ctx.cfg, "00_inventory", f"channels_{ds}.csv", mkdir=False))
    out = {}
    for role in ctx.pc["roles"]:
        row = ch[ch.role == role]
        if len(row) and str(row.channel_name.iloc[0]).strip().lower() in by_name:
            out[role] = by_name[str(row.channel_name.iloc[0]).strip().lower()]
    return out, rel


def _poly_ok(hp):
    return (hp is not None and hp.get("Background", {}).get("Profile", {}).get("Type") == "Polynomial"
            and hp.get("Foreground", {}).get("Profile", {}).get("Type") == "Polynomial")


def wslope(x, y, w=None):
    """(weighted) least-squares slope of y on x, NaN-safe. For y = reference profile and x = candidate flat-field
    (both mean 1) the slope measures the relative AMPLITUDE of the spatial variation (1 = same depth of fall-off),
    which Pearson r ignores; noise in y does not bias it."""
    x = np.asarray(x, np.float64).ravel()
    y = np.asarray(y, np.float64).ravel()
    w = np.ones_like(x) if w is None else np.asarray(w, np.float64).ravel()
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
    if ok.sum() < 3:
        return float("nan")
    x, y, w = x[ok], y[ok], w[ok]
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    vx = np.sum(w * (x - mx) ** 2)
    return float(np.sum(w * (x - mx) * (y - my)) / vx) if vx > 0 else float("nan")


def surface_classes(surfs):
    """group candidate names whose evaluated surfaces are numerically identical."""
    names = list(surfs)
    cls, seen = {}, []
    for n in names:
        for i, rep in enumerate(seen):
            if np.allclose(surfs[n], surfs[rep], atol=1e-9, rtol=0):
                cls[n] = i
                break
        else:
            seen.append(n)
            cls[n] = len(seen) - 1
    return cls


def stage_harmony(ctx, ds):
    cfg, pc, lg = ctx.cfg, ctx.pc, ctx.lg
    fcfg = pc["flatfield"]
    f_cmp = int(fcfg["compare_downsample"])
    B = int(pc["empirical"]["block_px"])
    prof = harmony_profiles(ctx, ds)
    sib, sib_rel = ({}, None) if all(_poly_ok(prof.get(x)) for x in ctx.roles()) else sibling_profiles(ctx, ds)
    res = dict(dataset=ds, source_file=f"00_inventory/flatfield_profiles_{ds}.json", roles={})
    for role in ctx.roles():
        r = dict(has_harmony=False)
        hp = prof.get(role)
        bg = load_bg(ctx, ds, role)
        if not _poly_ok(hp):
            r["note"] = "no Harmony polynomial profile for this channel in the Index.idx.xml export" if hp is None \
                else "Harmony profile is not a polynomial"
            sp = sib.get(role)
            if _poly_ok(sp) and bg is not None:
                # report-only check of a sibling measurement's profile (config flatfield.sibling_use)
                st_b = prepro.block_mean(bg["static"], f_cmp)
                sb_s, rb = {}, {}
                for cand in prepro.CANDIDATES:
                    sb_s[cand["name"]] = prepro.eval_profile(sp["Background"]["Profile"], cand) * float(sp["Background"]["Mean"])
                    rb[cand["name"]] = prepro.pearson(prepro.block_mean(sb_s[cand["name"]], f_cmp), st_b)
                cls = surface_classes(sb_s)
                prim = prepro.PRIMARY_CANDIDATES
                bp = max(prim, key=lambda n: rb[n])
                oth = [n for n in prim if cls[n] != cls[bp]]
                mg = rb[bp] - max(rb[n] for n in oth) if oth else np.nan
                chosen = max(rb, key=lambda n: rb[n])
                fgs = {c["name"]: prepro.eval_profile(sp["Foreground"]["Profile"], c) for c in prepro.CANDIDATES}
                fgn = fgs[chosen] / fgs[chosen].mean()
                save_npz(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{role}.npz"),
                         **{n: prepro.block_mean(s / s.mean(), B).astype(np.float32) for n, s in fgs.items()})
                r["sibling"] = dict(xml=sib_rel, channel_name=sp.get("ChannelName"), use=fcfg.get("sibling_use"),
                                    bg_mean=float(sp["Background"].get("Mean", np.nan)), static_mean=float(bg["static"].mean()),
                                    r_bg_block=rb, best_primary=bp, chosen=chosen, primary_margin=float(mg),
                                    ordering_ok=bool(rb[bp] >= fcfg["min_r_background"]
                                                     and (np.isnan(mg) or mg >= fcfg["min_r_margin"])),
                                    fg_min=float(fgn.min()), fg_max=float(fgn.max()),
                                    fg_nonflatness=sp["Foreground"].get("NonFlatness"))
                del sb_s, fgs
                lg.info(f"[harmony] {ds} {role}: sibling profile '{sp.get('ChannelName')}' r(Background*Mean, empty median) = "
                        + ", ".join(f"{n}:{rb[n]:.3f}" for n in prim) + f" -> chosen {chosen}, margin {mg:.3f} (report only)")
            res["roles"][role] = r
            lg.info(f"[harmony] {ds} {role}: {r['note']}")
            continue
        if bg is None:
            r["note"] = "empty-well static image missing (run stage bg first)"
            res["roles"][role] = r
            continue
        r["has_harmony"] = True
        bgd, fgd = hp["Background"], hp["Foreground"]
        r.update(bg_mean=float(bgd.get("Mean", np.nan)), bg_noise_const=bgd.get("NoiseConst"),
                 bg_nonflatness=bgd.get("NonFlatness"), fg_nonflatness=fgd.get("NonFlatness"),
                 channel_name=hp.get("ChannelName"), version=hp.get("Version"))
        static = bg["static"]
        st_b = prepro.block_mean(static, f_cmp)
        surfs_bg, surfs_fg = {}, {}
        r_blk, r_full, fg_stats = {}, {}, {}
        for cand in prepro.CANDIDATES:
            sb = prepro.eval_profile(bgd["Profile"], cand) * r["bg_mean"]
            sf = prepro.eval_profile(fgd["Profile"], cand)
            surfs_bg[cand["name"]] = sb
            surfs_fg[cand["name"]] = sf
            r_blk[cand["name"]] = prepro.pearson(prepro.block_mean(sb, f_cmp), st_b)
            r_full[cand["name"]] = prepro.pearson(sb, static)
        cls = surface_classes(surfs_bg)
        prim = prepro.PRIMARY_CANDIDATES
        best_prim = max(prim, key=lambda n: r_blk[n])
        other_prim = [n for n in prim if cls[n] != cls[best_prim]]
        margin = r_blk[best_prim] - max(r_blk[n] for n in other_prim) if other_prim else np.nan
        # final convention = highest background r over all candidates (axis flips included); the
        # ordering/axis decision itself uses only the 4 named candidates and must be unambiguous (margin).
        chosen = max(r_blk, key=lambda n: r_blk[n])
        fg = surfs_fg[chosen]
        fgn = fg / fg.mean()
        r.update(r_bg_block=r_blk, r_bg_fullres=r_full, surface_class=cls, best_primary=best_prim,
                 chosen=chosen, primary_margin=float(margin),
                 ordering_ok=bool(r_blk[best_prim] >= fcfg["min_r_background"]
                                  and (np.isnan(margin) or margin >= fcfg["min_r_margin"])),
                 bg_surface_mean=float(surfs_bg[chosen].mean()),
                 static_mean=float(static.mean()),
                 fg_min=float(fgn.min()), fg_max=float(fgn.max()),
                 fg_p01=float(np.percentile(fgn, 1)), fg_p99=float(np.percentile(fgn, 99)),
                 fg_raw_mean=float(fg.mean()))
        # block-level foreground surfaces for all candidates (for comparison with empirical references)
        save_npz(os.path.join(ctx.work, f"harmony_fg_blocks_{ds}_{role}.npz"),
                 **{n: prepro.block_mean(s / s.mean(), B).astype(np.float32) for n, s in surfs_fg.items()})
        save_npy(os.path.join(ctx.work, f"harmony_bg_block8_{ds}_{role}.npy"),
                 np.stack([prepro.block_mean(surfs_bg[n], f_cmp) for n in prim]).astype(np.float32))
        res["roles"][role] = r
        lg.info(f"[harmony] {ds} {role}: r(Background*Mean, empty median) block8 = "
                + ", ".join(f"{n}:{r_blk[n]:.3f}" for n in prim)
                + "; flips: " + ", ".join(f"{n.split('+')[-1]}:{r_blk[n]:.3f}" for n in r_blk if n not in prim and n.startswith('xdk_yk'))
                + f" -> chosen {chosen}, margin {margin:.3f}, ordering_ok={r['ordering_ok']}")
    prev = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    prev_roles = prev.get("roles", {})
    prev_roles.update(res["roles"])
    res["roles"] = prev_roles
    save_json(os.path.join(ctx.work, f"harmony_{ds}.json"), res)


# ============================================================ stage: empirical (cell pixels)

def stage_empirical(ctx, ds):
    from scipy import ndimage as ndi
    cfg, pc, lg = ctx.cfg, ctx.pc, ctx.lg
    ec = pc["empirical"]
    B = int(ec["block_px"])
    G = IMG // B
    rb = int(ec["radial_bin_px"])
    stride = int(ctx.args.empirical_stride or ec["timepoint_stride"])
    s = ctx.samples[(ctx.samples.dataset == ds) & ctx.samples.sample_role.isin(ec["sample_roles"])]
    wells = sorted(s.well.tolist(), key=lambda w: common.parse_well(w)[1])
    if ctx.args.wells:
        wells = [w for w in wells if w in ctx.args.wells]
    T = ctx.n_timepoints(ds)
    tps = list(range(int(ec["timepoint_offset"]), T, stride))
    if ctx.args.timepoints is not None:
        tps = [t for t in tps if t in ctx.args.timepoints]
    rr, cc = np.mgrid[0:IMG, 0:IMG]
    rad = np.hypot(rr - (IMG - 1) / 2, cc - (IMG - 1) / 2)
    nrb = int(np.ceil(rad.max() / rb))
    rbin = np.minimum((rad / rb).astype(np.int64), nrb - 1).ravel()
    del rr, cc
    fr_all = ctx.selected_frames(ds, wells)
    fr_all = fr_all[fr_all.timepoint.isin(tps)]
    for role in [r for r in ctx.roles() if r in ec["roles"]]:
        outp = os.path.join(ctx.work, f"empirical_{ds}_{role}.npz")
        metap = outp.replace(".npz", ".meta.json")
        sel = ctx.selection(ds, wells, dict(role=role, stride=stride, tps=tps,
                                            k=ec["cell_threshold_noise_k"], block_px=B, clip=ec["norm_clip_max"],
                                            sat_frames=bool(ec["exclude_frames_with_saturation"]),
                                            sat=int(ec["saturation_exclude"]), minpx=int(ec["min_cell_px_per_frame"])))
        meta = load_json(metap)
        if not ctx.args.overwrite and meta is not None and meta.get("selection") == sel and os.path.exists(outp):
            lg.info(f"[empirical] {ds} {role}: done (same selection) - skip")
            continue
        bg = load_bg(ctx, ds, role)
        if bg is None:
            lg.warning(f"[empirical] {ds} {role}: empty-well background missing - skip")
            continue
        noise = bg["tc"].set_index("timepoint")["noise_sd"]
        noise_med = float(np.nanmedian(noise.values))
        S = np.zeros((2, G, G))
        C = np.zeros((2, G, G))
        RS = np.zeros((2, nrb))
        RC = np.zeros((2, nrb))
        n_frames = np.zeros(2, int)
        n_skip = 0
        n_sat = 0
        frame_meds = []
        t0 = time.time()
        half_of = {w: i % 2 for i, w in enumerate(wells)}
        for t in tps:
            sub = fr_all[fr_all.timepoint == t]
            if not len(sub):
                continue
            bgi = fullres_bg(bg, t, pc["empty_bg"]["max_fill_gap_timepoints"])
            if bgi is None:
                continue
            nz = noise.get(t, np.nan)
            thr = float(ec["cell_threshold_noise_k"]) * (nz if np.isfinite(nz) else noise_med)
            for w, f in zip(sub.well, sub.field):
                I = common.read_channel(cfg, ds, w, int(f), role, t)
                if ec["exclude_frames_with_saturation"] and int(I.max()) >= int(ec["saturation_exclude"]):
                    n_sat += 1  # position-dependent clipping would bias the profile (centre cells clip first)
                    continue
                R = I.astype(np.float32) - bgi
                cell = (R > thr) & (I < int(ec["saturation_exclude"]))
                if ec["opening_iterations"]:
                    cell = ndi.binary_opening(cell, iterations=int(ec["opening_iterations"]))
                n = int(cell.sum())
                if n < int(ec["min_cell_px_per_frame"]):
                    n_skip += 1
                    continue
                med = float(np.median(R[cell]))
                Rn = np.clip(R / med, 0, float(ec["norm_clip_max"]))
                Rn[~cell] = 0
                h = half_of[w]
                cf = cell.astype(np.float32)
                S[h] += prepro.block_sum(Rn, B)
                C[h] += prepro.block_sum(cf, B)
                RS[h] += np.bincount(rbin, Rn.ravel(), nrb)
                RC[h] += np.bincount(rbin, cf.ravel(), nrb)
                n_frames[h] += 1
                frame_meds.append(med)
            lg.info(f"[empirical] {ds} {role} t={t}: frames used {n_frames.sum()} skipped(few px) {n_skip} "
                    f"skipped(saturated) {n_sat} thr={thr:.1f} ({time.time() - t0:.0f}s)")
        save_npz(outp, S=S, C=C, RS=RS, RC=RC, n_frames=n_frames, radial_bin_px=rb, block_px=B,
                 frame_median_cell_signal=np.array(frame_meds, np.float32))
        save_json(metap, dict(selection=sel, wells_half0=[w for w in wells if half_of[w] == 0],
                              wells_half1=[w for w in wells if half_of[w] == 1],
                              n_frames=n_frames.tolist(), n_skipped=n_skip, n_skipped_saturated=n_sat,
                              seconds=round(time.time() - t0, 1)))
        lg.info(f"[empirical] {ds} {role}: {n_frames.sum()} frames ({n_skip} few-pixel, {n_sat} saturated skipped) "
                f"in {time.time() - t0:.0f}s")


def load_empirical(ctx, ds, role):
    p = os.path.join(ctx.work, f"empirical_{ds}_{role}.npz")
    if not os.path.exists(p):
        return None
    z = np.load(p)
    return {k: z[k] for k in z.files}


def spearman_brown(r):
    return float(2 * r / (1 + r)) if np.isfinite(r) and r > -1 else float("nan")


def empirical_summary(ctx, ds, role):
    """block profile (mean-normalised), split-half reliability and polynomial fit of the cell-pixel profile."""
    e = load_empirical(ctx, ds, role)
    if e is None:
        return None
    ec = ctx.pc["empirical"]
    B = int(e["block_px"])
    S, C = e["S"], e["C"]
    if int(np.sum(e["n_frames"])) == 0:
        return None
    minpx = float(ec["min_block_cell_px"])
    tot_c = C.sum(0)
    prof = np.where(tot_c >= minpx, S.sum(0) / np.maximum(tot_c, 1), np.nan)
    ok_h = (C[0] >= minpx) & (C[1] >= minpx)
    p0 = np.where(ok_h, S[0] / np.maximum(C[0], 1), np.nan)
    p1 = np.where(ok_h, S[1] / np.maximum(C[1], 1), np.nan)
    r_half = prepro.pearson(p0, p1)
    norm = np.nansum(prof * tot_c) / np.nansum(np.where(np.isfinite(prof), tot_c, 0))
    prof_n = prof / norm
    deg = int(ec["poly_degree"])
    fit, coef = prepro.fit_polynomial_profile(prof_n, np.where(np.isfinite(prof_n), tot_c, 0), B, deg)
    if fit is None:
        return None
    fits = []
    for h in (0, 1):
        ph = np.where(C[h] >= minpx, S[h] / np.maximum(C[h], 1), np.nan)
        fh, _ = prepro.fit_polynomial_profile(ph, np.where(np.isfinite(ph), C[h], 0), B, deg)
        fits.append(fh)
    r_fit_half = (prepro.pearson(prepro.block_mean(fits[0], 8), prepro.block_mean(fits[1], 8))
                  if fits[0] is not None and fits[1] is not None else float("nan"))
    rad = np.where(e["RC"].sum(0) > 0, e["RS"].sum(0) / np.maximum(e["RC"].sum(0), 1), np.nan)
    return dict(prof=prof_n, weights=tot_c, p0=p0, p1=p1, ok_half=ok_h, r_half=r_half,
                reliability=spearman_brown(r_half), fit=fit, fit_coef=coef, fit_halves=fits,
                r_fit_half=r_fit_half, radial=rad / np.nanmean(rad[:3]), radial_px=int(e["radial_bin_px"]),
                n_frames=int(e["n_frames"].sum()), block_px=B,
                fit_min=float(fit.min()), fit_max=float(fit.max()))


def light_component(ctx, ds, role):
    """empty-well light-dependent part: static(role) - static(dark proxy), block profile + split-half reliability."""
    dark = ctx.pc["light_component"]["dark_proxy_role"]
    if role == dark:
        return None
    a, b = load_bg(ctx, ds, role), load_bg(ctx, ds, dark)
    if a is None or b is None or "halves" not in a or "halves" not in b:
        return None
    B = int(ctx.pc["empirical"]["block_px"])
    L = prepro.block_mean(a["static"] - b["static"], B)
    Lh = [prepro.block_mean(a["halves"][h] - b["halves"][h], B) for h in (0, 1)]
    r_half = prepro.pearson(Lh[0], Lh[1])
    level = float(np.mean(L))
    return dict(prof=L / level if level > 0 else L * np.nan, level_counts=level, r_half=r_half,
                reliability=spearman_brown(r_half), halves=Lh,
                prof_min=float(np.min(L) / level) if level > 0 else np.nan,
                prof_max=float(np.max(L) / level) if level > 0 else np.nan)


# ============================================================ stage: maskval

def stage_maskval(ctx, ds):
    cfg, pc, lg = ctx.cfg, ctx.pc, ctx.lg
    mv = pc["mask_validation"]
    wells = ctx.args.mask_wells or list((mv.get("wells") or {}).get(ds, []))
    rowl = common.ROW_LETTERS[int(cfg["datasets"][ds]["plate_row"]) - 1]
    wells = [w for w in wells if w[0] == rowl]
    bg_wells = [w for w in (mv.get("bg_check_extra_wells") or {}).get(ds, []) if w[0] == rowl and w not in wells]
    far_px = int(mv["bg_far_px"])
    stride = int(mv["timepoint_stride"])
    cfg_fields = mv.get("fields")
    min_area = int(cfg["qc"]["min_cell_area_px"])
    max_area = int(cfg["qc"]["max_cell_area_px"])
    sat = int(cfg["saturation_value"])
    outp = os.path.join(ctx.work, f"maskval_cells_{ds}.csv")
    outr = os.path.join(ctx.work, f"maskval_bgresid_{ds}.csv")
    found = []
    for w in wells + bg_wells:
        wd = os.path.join(cfg["output_dir"], "02_segmentation", "masks", ds, w)
        if not os.path.isdir(wd):
            continue
        for fd in sorted(os.listdir(wd)):
            if not fd.startswith("f"):
                continue
            f = int(fd[1:])
            if ctx.args.fields and f not in ctx.args.fields:
                continue
            if cfg_fields and f not in cfg_fields:
                continue
            for fn in sorted(os.listdir(os.path.join(wd, fd))):
                if fn.startswith("t") and fn.endswith(".tif") and ".tmp" not in fn:
                    t = int(fn[1:4])
                    if t % stride == 0 and (ctx.args.timepoints is None or t in ctx.args.timepoints):
                        found.append((w, f, t))
    if not found:
        lg.info(f"[maskval] {ds}: no masks found for wells {wells} - cell-level validation not possible yet")
        save_json(os.path.join(ctx.work, f"maskval_{ds}.meta.json"),
                  dict(wells=wells, n_mask_frames=0, note="no masks present at run time"))
        return
    import hashlib
    sel = dict(frames=len(found), wells=wells, bg_wells=bg_wells, bg_far_px=far_px,
               key=hashlib.md5(repr(found).encode()).hexdigest(), roles=list(mv["roles"]))
    meta = load_json(os.path.join(ctx.work, f"maskval_{ds}.meta.json"))
    if not ctx.args.overwrite and meta is not None and meta.get("selection") == sel and os.path.exists(outp) \
            and os.path.exists(outr):
        lg.info(f"[maskval] {ds}: done (same mask set) - skip")
        return
    ft = ctx.ft(ds).set_index(["well", "field", "timepoint"])
    import cv2
    rows = []  # one DataFrame per (frame, role): compact numpy columns instead of per-cell tuples (RAM)
    resid = []  # per (frame, role): background residual far from any cell
    n_rows = 0
    kern = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * far_px + 1, 2 * far_px + 1))
    t0 = time.time()
    bgs = {role: load_bg(ctx, ds, role) for role in mv["roles"]}
    rr, cc = np.mgrid[0:IMG, 0:IMG]
    rr, cc = rr.ravel().astype(np.float64), cc.ravel().astype(np.float64)
    for (w, f, t) in found:
        try:
            if not bool(ft.loc[(w, f, t), "frame_usable"]):
                continue
        except KeyError:
            continue
        M2 = common.read_mask(cfg, ds, w, f, t)
        far = cv2.dilate((M2 > 0).astype(np.uint8), kern) == 0  # pixels > bg_far_px from every mask pixel
        M = M2.ravel().astype(np.int64)
        del M2
        nl = int(M.max()) + 1
        if nl <= 1:
            continue
        area = np.bincount(M, minlength=nl).astype(np.float64)
        cy = np.bincount(M, rr, nl) / np.maximum(area, 1)
        cx = np.bincount(M, cc, nl) / np.maximum(area, 1)
        for role in mv["roles"]:
            bg = bgs[role]
            if bg is None:
                continue
            bgi = fullres_bg(bg, t, pc["empty_bg"]["max_fill_gap_timepoints"])
            if bgi is None:
                continue
            I = common.read_channel(cfg, ds, w, f, role, t)
            nfar = int(far.sum())
            if nfar >= int(mv["bg_min_far_px"]):
                dres = (I.astype(np.float32) - bgi)[far]
                resid.append(dict(well=w, field=f, timepoint=t, role=role, n_cells=nl - 1, n_far_px=nfar,
                                  resid_median=float(np.median(dres)), resid_p25=float(np.percentile(dres, 25)),
                                  resid_p75=float(np.percentile(dres, 75))))
                del dres
            if w not in wells:
                continue
            nsat = np.bincount(M, (I.ravel() >= sat).astype(np.float64), nl)
            sm = np.bincount(M, (I.astype(np.float32) - bgi).ravel().astype(np.float64), nl)
            labs = np.arange(1, nl)
            good = (area[1:] >= min_area) & (area[1:] <= max_area) & (nsat[1:] == 0)
            if good.sum() < int(mv["min_cells_per_frame"]):
                continue
            mean_bc = sm[1:] / np.maximum(area[1:], 1)
            fn = np.median(mean_bc[good])
            ng = int(good.sum())
            rows.append(pd.DataFrame(dict(
                well=[w] * ng, field=np.full(ng, f, np.int16), timepoint=np.full(ng, t, np.int16), role=[role] * ng,
                label=labs[good].astype(np.int32), area_px=area[1:][good].astype(np.float32),
                cy=cy[1:][good].astype(np.float32), cx=cx[1:][good].astype(np.float32),
                mean_bc=mean_bc[good].astype(np.float32), frame_median_mean_bc=np.full(ng, fn, np.float32))))
            n_rows += ng
        if n_rows and len(found) > 20 and (found.index((w, f, t)) % 25 == 0):
            lg.info(f"[maskval] {ds} {w} f{f} t{t}: {n_rows} cell rows ({time.time() - t0:.0f}s)")
    cols = ["well", "field", "timepoint", "role", "label", "area_px", "cy", "cx", "mean_bc", "frame_median_mean_bc"]
    df = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
    del rows
    df["norm_int"] = df["mean_bc"] / df["frame_median_mean_bc"]
    rs = pd.DataFrame(resid, columns=["well", "field", "timepoint", "role", "n_cells", "n_far_px", "resid_median",
                                      "resid_p25", "resid_p75"])
    if len(rs):
        ftm = ctx.ft(ds).set_index(["well", "field", "timepoint"]).time_min
        rs["time_min"] = [float(ftm.get((a, b, c), np.nan)) for a, b, c in zip(rs.well, rs.field, rs.timepoint)]
        smp = ctx.samples[ctx.samples.dataset == ds].set_index("well")
        rs["sample"] = rs.well.map(smp["sample"])
        rs["sample_role"] = rs.well.map(smp["sample_role"])
    save_csv(outr, rs)
    save_csv(outp, df)
    save_json(os.path.join(ctx.work, f"maskval_{ds}.meta.json"),
              dict(selection=sel, wells=wells, bg_wells=bg_wells, n_mask_frames=len(found),
                   n_mask_frames_profile=sum(1 for x in found if x[0] in wells), n_cell_rows=len(df),
                   note=("wells used for mask validation: " + ",".join(sorted(df.well.unique()))) if len(df) else "no cells"))
    lg.info(f"[maskval] {ds}: {len(found)} mask frames, {len(df)} cell rows, {time.time() - t0:.0f}s")


def check_profile(ctx, ds, role, ff_final):
    """profile to test against masks: the final flat-field, else the Harmony FG (chosen ordering), else None."""
    if ff_final is not None:
        return ff_final, "final"
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    h = har["roles"].get(role, {})
    if h.get("has_harmony"):
        prof = harmony_profiles(ctx, ds)[role]
        fg = prepro.eval_profile(prof["Foreground"]["Profile"], prepro.candidate(h["chosen"]))
        return (fg / fg.mean()).astype(np.float32), "harmony_fg_rejected"
    ref = ctx.pc["empirical"]["reference_role_for_unmeasured"]
    if ref and ref != role:  # no own profile: test the reference role's final profile (same light path)
        fr = prepro._load_npy(prepro.path_flatfield(ctx.cfg, ds, ref, base=ctx.outdir))
        mr = load_json(prepro.path_flatfield_meta(ctx.cfg, ds, ref, base=ctx.outdir)) or {}
        if fr is not None and mr.get("source", "none") != "none":
            return fr, f"{ref}_final_proxy"
    return None, None


def _maskval_cells(ctx, ds, role):
    """selected cell rows of the mask check (cached per ctx): bright-enough, unsaturated cells of bright-enough frames,
    renormalised by the median of the SELECTED cells of their frame."""
    key = (ds, role)
    cache = ctx.__dict__.setdefault("_mv_cache", {})
    if key in cache:
        return cache[key]
    p = os.path.join(ctx.work, f"maskval_cells_{ds}.csv")
    if not os.path.exists(p):
        cache[key] = None
        return None
    mvc = ctx.pc["mask_validation"]
    df = pd.read_csv(p)
    df = df[(df.role == role) & (df.mean_bc >= float(mvc.get("min_cell_bc", 0)))].copy()
    fk = ["well", "field", "timepoint"]
    g = df.groupby(fk).mean_bc
    df["frame_med_sel"] = g.transform("median")
    df["n_sel"] = g.transform("size")
    df = df[(df.frame_med_sel >= float(mvc.get("min_frame_median_bc", 0)))
            & (df.n_sel >= int(mvc["min_cells_per_frame"]))].copy()
    df["ni"] = df.mean_bc / df.frame_med_sel
    df["rad"] = np.hypot(df.cy - (IMG - 1) / 2.0, df.cx - (IMG - 1) / 2.0)
    df["frame"] = df.groupby(fk).ngroup()
    cache[key] = df if len(df) >= int(mvc.get("min_cells_total", 200)) else None
    return cache[key]


def _fe_slope(x, y, grp):
    """slope of y on x after removing per-group means (frame fixed effects)."""
    s = pd.DataFrame(dict(x=x, y=y, g=grp))
    xd = s.x - s.groupby("g").x.transform("mean")
    yd = s.y - s.groupby("g").y.transform("mean")
    v = float((xd ** 2).sum())
    return float((xd * yd).sum() / v) if v > 0 else float("nan")


def maskval_eval(ctx, ds, role, ff):
    """Cell-level check with cellpose masks (report only). Each selected cell's mean (I - empty_bg), divided by the
    median of its frame, is compared with the flat-field value at its centroid:
      * loglog_slope: frame-fixed-effect slope of log(norm. intensity) on log(flat-field); 1 = cells follow the profile
        (per well as well, to show consistency), 0 = no dependence on the profile;
      * radial: median norm. intensity per radial bin vs the median flat-field value of the same cells (both normalised
        to r < radial_ref_px); rms_ff = rms difference, rms_flat = rms difference to a flat profile (no correction)."""
    df = _maskval_cells(ctx, ds, role)
    if ff is None or df is None:
        return None
    mvc = ctx.pc["mask_validation"]
    iy = np.clip(np.round(df.cy.values).astype(int), 0, IMG - 1)
    ix = np.clip(np.round(df.cx.values).astype(int), 0, IMG - 1)
    fv = ff[iy, ix].astype(np.float64)
    ni = df.ni.values.astype(np.float64)
    nb = int(mvc["fg_bins"])
    edges = np.unique(np.quantile(fv, np.linspace(0, 1, nb + 1)))
    b = np.clip(np.searchsorted(edges, fv, side="right") - 1, 0, len(edges) - 2)
    med_int = np.array([np.median(ni[b == i]) for i in range(len(edges) - 1)])
    med_ff = np.array([np.median(fv[b == i]) for i in range(len(edges) - 1)])
    n_b = np.array([(b == i).sum() for i in range(len(edges) - 1)])
    lx, ly = np.log(fv), np.log(ni)
    slope = _fe_slope(lx, ly, df.frame.values)
    per_well = {w: _fe_slope(lx[m], ly[m], df.frame.values[m]) for w in sorted(df.well.unique())
                for m in [df.well.values == w] if m.sum() >= int(mvc.get("min_cells_total", 200))}
    from scipy.stats import spearmanr
    rho = float(spearmanr(fv, ni).correlation)
    rb = int(mvc["radial_bin_px"])
    redges = np.arange(0, df.rad.max() + rb, rb)
    rbin = np.clip(np.digitize(df.rad.values, redges) - 1, 0, len(redges) - 2)
    inner = df.rad.values < float(mvc["radial_ref_px"])
    ref_i, ref_f = np.median(ni[inner]), np.median(fv[inner])
    rad_int, rad_ff, rad_n, rad_lo, rad_hi = [], [], [], [], []
    for k in range(len(redges) - 1):
        m = rbin == k
        rad_n.append(int(m.sum()))
        if m.sum() >= int(mvc["min_cells_per_radial_bin"]):
            rad_int.append(np.median(ni[m]) / ref_i)
            rad_ff.append(np.median(fv[m]) / ref_f)
            rad_lo.append(np.percentile(ni[m], 25) / ref_i)
            rad_hi.append(np.percentile(ni[m], 75) / ref_i)
        else:
            rad_int.append(np.nan), rad_ff.append(np.nan), rad_lo.append(np.nan), rad_hi.append(np.nan)
    rad_int, rad_ff = np.array(rad_int), np.array(rad_ff)
    okb = np.isfinite(rad_int)
    rms_ff = float(np.sqrt(np.mean((rad_int[okb] - rad_ff[okb]) ** 2))) if okb.any() else np.nan
    rms_flat = float(np.sqrt(np.mean((rad_int[okb] - 1.0) ** 2))) if okb.any() else np.nan
    return dict(n_cells=int(len(df)), n_frames=int(df.frame.nunique()), wells=sorted(df.well.unique().tolist()),
                bin_ff=med_ff, bin_int=med_int, bin_n=n_b, loglog_slope=slope, slope_per_well=per_well, spearman=rho,
                rad_mid=0.5 * (redges[1:] + redges[:-1]), rad_int=rad_int, rad_ff=rad_ff, rad_n=np.array(rad_n),
                rad_lo=np.array(rad_lo), rad_hi=np.array(rad_hi), rms_ff=rms_ff, rms_flat=rms_flat,
                ff_at_cells=fv, norm_int=ni)


def maskval_alternatives(ctx, ds, role, final_ff, final_source):
    """mask check for every available candidate profile of this role (final, Harmony FG, empirical fit, fl_low final)."""
    cands = {}
    if final_ff is not None:
        cands[f"final ({final_source})"] = final_ff
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    h = har["roles"].get(role, {})
    if h.get("has_harmony") and final_source != "harmony_foreground":
        fg = prepro.eval_profile(harmony_profiles(ctx, ds)[role]["Foreground"]["Profile"], prepro.candidate(h["chosen"]))
        cands["harmony_fg"] = (fg / fg.mean()).astype(np.float32)
    emp = empirical_summary(ctx, ds, role)
    if emp is not None and final_source != "empirical_cells":
        cands["empirical_fit"] = emp["fit"]
    if h.get("sibling"):
        sp = sibling_profiles(ctx, ds)[0].get(role)
        if _poly_ok(sp):
            fg = prepro.eval_profile(sp["Foreground"]["Profile"], prepro.candidate(h["sibling"]["chosen"]))
            cands["sibling_harmony_fg"] = (fg / fg.mean()).astype(np.float32)
    ref = ctx.pc["empirical"]["reference_role_for_unmeasured"]
    if ref and ref != role:
        fr = prepro._load_npy(prepro.path_flatfield(ctx.cfg, ds, ref, base=ctx.outdir))
        mr = load_json(prepro.path_flatfield_meta(ctx.cfg, ds, ref, base=ctx.outdir)) or {}
        if fr is not None and mr.get("source", "none") != "none":
            cands[f"{ref}_final"] = fr
    out = {}
    for n, ff in cands.items():
        mv = maskval_eval(ctx, ds, role, ff)
        if mv is not None:
            out[n] = dict(loglog_slope=mv["loglog_slope"], slope_per_well=mv["slope_per_well"], rms_ff=mv["rms_ff"],
                          rms_flat=mv["rms_flat"], n_cells=mv["n_cells"])
    return out


# ============================================================ stage: decide

def stage_decide(ctx, ds):
    cfg, pc, lg = ctx.cfg, ctx.pc, ctx.lg
    fc = pc["flatfield"]
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    decisions = load_json(os.path.join(ctx.work, f"decisions_{ds}.json")) or {}
    ref_role_unmeasured = pc["empirical"]["reference_role_for_unmeasured"]
    for role in ctx.roles():
        h = har["roles"].get(role, {"has_harmony": False})
        emp_own = empirical_summary(ctx, ds, role)
        light = light_component(ctx, ds, role)
        refs = {}
        min_rel = fc["min_empirical_reliability"]
        own_informative = bool(emp_own is not None and np.isfinite(emp_own["reliability"])
                               and emp_own["reliability"] >= min_rel)
        if emp_own is not None:
            refs["cells_same_role"] = dict(prof=emp_own["prof"], reliability=emp_own["reliability"],
                                           weights=emp_own["weights"])
        if ref_role_unmeasured and ref_role_unmeasured != role and not own_informative:
            e2 = empirical_summary(ctx, ds, ref_role_unmeasured)
            if e2 is not None:
                refs[f"cells_{ref_role_unmeasured}"] = dict(prof=e2["prof"], reliability=e2["reliability"],
                                                            weights=e2["weights"])
        if light is not None:
            refs["emptywell_light"] = dict(prof=light["prof"], reliability=light["reliability"], weights=None)
        dec_refs = list(fc["decision_references"])
        d = dict(role=role, channel_id=common.channel_id(cfg, ds, role), has_harmony=bool(h.get("has_harmony")),
                 criteria={k: fc[k] for k in ("min_r_background", "min_r_margin", "min_empirical_reliability",
                                              "min_r_fg_disattenuated", "accept_unverified_harmony", "fallback",
                                              "empirical_min_fit_split_r", "decision_references")},
                 references={}, flags=[])
        for name, rf in refs.items():
            kind = "cells" if name.startswith("cells") else name
            d["references"][name] = dict(reliability=rf["reliability"], used_in_decision=kind in dec_refs,
                                         informative=bool(kind in dec_refs and np.isfinite(rf["reliability"])
                                                          and rf["reliability"] >= min_rel))
        fg_final, source = None, "none"
        if d["has_harmony"]:
            blocks = np.load(os.path.join(ctx.work, f"harmony_fg_blocks_{ds}_{role}.npz"))
            d["ordering"] = dict(chosen=h["chosen"], best_primary=h["best_primary"], margin=h["primary_margin"],
                                 r_bg_block=h["r_bg_block"], ordering_ok=h["ordering_ok"])
            for name, rf in refs.items():
                rr_ = {c: prepro.pearson(blocks[c], rf["prof"]) for c in blocks.files}
                rc = rr_[h["chosen"]]
                rel = rf["reliability"]
                d["references"][name].update(
                    r_fg_by_candidate=rr_, r_fg=rc,
                    r_fg_disattenuated=float(rc / np.sqrt(rel)) if np.isfinite(rel) and rel > 0 else np.nan,
                    best_candidate_for_fg=max(rr_, key=lambda c: rr_[c]),
                    amp_slope=wslope(blocks[h["chosen"]], rf["prof"], rf["weights"]))
            informative = [n for n, v in d["references"].items() if v["informative"]]
            fg_checks = {n: bool(d["references"][n]["r_fg_disattenuated"] >= fc["min_r_fg_disattenuated"])
                         for n in informative}
            d["fg_checks"] = fg_checks
            if informative:
                fg_ok = all(fg_checks.values())
            else:
                fg_ok = bool(fc["accept_unverified_harmony"])
                d["flags"].append("harmony_fg_not_empirically_verified")
            d["harmony_accepted"] = bool(h["ordering_ok"] and fg_ok)
            if d["harmony_accepted"]:
                prof = harmony_profiles(ctx, ds)[role]
                fg = prepro.eval_profile(prof["Foreground"]["Profile"], prepro.candidate(h["chosen"]))
                fg_final = (fg / fg.mean()).astype(np.float32)
                source = "harmony_foreground"
            else:
                why = []
                if not h["ordering_ok"]:
                    why.append("term ordering not unambiguous")
                why += [f"Foreground disagrees with {n}" for n, ok in fg_checks.items() if not ok]
                d["harmony_rejected_because"] = why
        if fg_final is None and fc["fallback"] == "empirical_cells" and emp_own is not None:
            d["empirical_fit_split_r"] = emp_own["r_fit_half"]
            if np.isfinite(emp_own["r_fit_half"]) and emp_own["r_fit_half"] >= fc["empirical_min_fit_split_r"] \
                    and emp_own["reliability"] >= fc["min_empirical_reliability"]:
                fg_final = (emp_own["fit"] / emp_own["fit"].mean()).astype(np.float32)
                source = "empirical_cells"
                d["empirical_fit_coefficients"] = emp_own["fit_coef"]
        if emp_own is not None:
            d["empirical"] = dict(n_frames=emp_own["n_frames"], r_half=emp_own["r_half"],
                                  reliability=emp_own["reliability"], r_fit_half=emp_own["r_fit_half"],
                                  fit_min=emp_own["fit_min"], fit_max=emp_own["fit_max"])
            if d["has_harmony"]:
                prof = harmony_profiles(ctx, ds)[role]
                fgc = prepro.eval_profile(prof["Foreground"]["Profile"], prepro.candidate(h["chosen"]))
                d["empirical"]["r_fit_vs_harmony_fg"] = prepro.pearson(prepro.block_mean(emp_own["fit"], 8),
                                                                        prepro.block_mean(fgc / fgc.mean(), 8))
        if light is not None:
            d["emptywell_light"] = dict(level_counts=light["level_counts"], r_half=light["r_half"],
                                        reliability=light["reliability"], prof_min=light["prof_min"],
                                        prof_max=light["prof_max"])
            if emp_own is not None:
                d["emptywell_light"]["r_vs_empirical_cells"] = prepro.pearson(light["prof"], emp_own["prof"])
        if h.get("sibling"):  # report-only comparison of a sibling measurement's Harmony Foreground
            sb = h["sibling"]
            sblk = np.load(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{role}.npz"))
            chk = dict(channel_name=sb["channel_name"], xml=sb["xml"], use=sb.get("use"), chosen=sb["chosen"],
                       ordering_ok=sb["ordering_ok"], r_bg=sb["r_bg_block"][sb["chosen"]], margin=sb["primary_margin"],
                       fg_min=sb["fg_min"], fg_max=sb["fg_max"], references={})
            for name, rf in refs.items():
                rr_ = {c: prepro.pearson(sblk[c], rf["prof"]) for c in sblk.files}
                rel = rf["reliability"]
                rc = rr_[sb["chosen"]]
                chk["references"][name] = dict(
                    r_fg=rc, r_fg_disattenuated=float(rc / np.sqrt(rel)) if np.isfinite(rel) and rel > 0 else np.nan,
                    amp_slope=wslope(sblk[sb["chosen"]], rf["prof"], rf["weights"]),
                    best_candidate_for_fg=max(rr_, key=lambda c: rr_[c]), r_best=max(rr_.values()))
            if emp_own is not None:
                chk["r_vs_empirical_fit"] = prepro.pearson(sblk[sb["chosen"]], prepro.block_mean(emp_own["fit"], int(pc["empirical"]["block_px"])))
            d["sibling_check"] = chk
        if fg_final is None:
            d["flags"].append("no_flatfield")
        d["source"] = source
        if fg_final is not None:
            d["profile_min"] = float(fg_final.min())
            d["profile_max"] = float(fg_final.max())
            d["profile_p01"] = float(np.percentile(fg_final, 1))
            d["profile_p99"] = float(np.percentile(fg_final, 99))
            save_npy(prepro.path_flatfield(cfg, ds, role, base=ctx.outdir), fg_final)
        else:  # remove a profile left by an earlier run with a different decision (the .json below says "none")
            stale = prepro.path_flatfield(cfg, ds, role, base=ctx.outdir)
            if os.path.exists(stale):
                os.remove(stale)
                lg.info(f"[decide] {ds} {role}: removed stale {os.path.basename(stale)} (source now 'none')")
        ff_check, ff_check_name = check_profile(ctx, ds, role, fg_final)
        mv = maskval_eval(ctx, ds, role, ff_check)
        alts = maskval_alternatives(ctx, ds, role, fg_final, source) if role in pc["mask_validation"]["roles"] \
            and _maskval_cells(ctx, ds, role) is not None else {}
        if mv is not None:
            d["mask_validation"] = dict(profile_checked=ff_check_name, n_cells=mv["n_cells"], n_frames=mv["n_frames"],
                                        wells=mv["wells"], loglog_slope=mv["loglog_slope"],
                                        slope_per_well=mv["slope_per_well"], spearman=mv["spearman"],
                                        rms_ff=mv["rms_ff"], rms_flat=mv["rms_flat"], alternatives=alts)
        elif alts:
            d["mask_validation"] = dict(profile_checked=None, alternatives=alts)
        fin = [v for n, v in alts.items() if n.startswith("final")]
        oth = {n: v for n, v in alts.items() if not n.startswith("final") and np.isfinite(v["rms_ff"])}
        if fin and oth and np.isfinite(fin[0]["rms_ff"]):
            best = min(oth, key=lambda n: oth[n]["rms_ff"])
            if oth[best]["rms_ff"] < float(pc["mask_validation"].get("prefer_flag_ratio", 0)) * fin[0]["rms_ff"]:
                d["flags"].append(f"mask_check_prefers_{best}")
        d["written"] = datetime.datetime.now().isoformat(timespec="seconds")
        meta = dict(dataset=ds, role=role, source=source, usage="I_ff = (I - background) / flatfield",
                    convention="P(x,y)=sum C[d][k] X^(d-k) Y^k, X=(col-Ox)*Sx, Y=(row-Oy)*Sy (row 0 = top)"
                    if source == "harmony_foreground" else None, decision=d)
        save_json(prepro.path_flatfield_meta(cfg, ds, role, base=ctx.outdir), meta)
        decisions[role] = d
        lg.info(f"[decide] {ds} {role}: source={source} flags={d['flags']} refs=" + ", ".join(
            f"{n}(rel={v['reliability']:.2f}, r={v.get('r_fg', np.nan):.3f}, r_dis={v.get('r_fg_disattenuated', np.nan):.3f})"
            for n, v in d["references"].items()))
    save_json(os.path.join(ctx.work, f"decisions_{ds}.json"), decisions)


# ============================================================ stage: qc (figures + report)

def _level_col(tc):
    """continuous level column if present (bg_model_mean), else the (quantised) pooled median."""
    return "bg_model_mean" if "bg_model_mean" in tc.columns and tc["bg_model_mean"].notna().any() else "median"


def _drift_stats(tc, col=None, win_h=2.0):
    col = col or _level_col(tc)
    t = tc.dropna(subset=[col])
    if len(t) < 4:
        return {}
    h = t.time_min.values / 60.0
    m = t[col].values
    slope = float(np.polyfit(h, m, 1)[0])
    first = float(np.mean(m[h <= h.min() + win_h]))
    last = float(np.mean(m[h >= h.max() - win_h]))
    return dict(slope_counts_per_h=slope, first2h=first, last2h=last, change=last - first,
                change_pct=100 * (last - first) / first)


def fig_timecourse(ctx, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tc = pd.read_csv(prepro.path_timecourse(ctx.cfg, ds, base=ctx.outdir))
    frp = os.path.join(ctx.outdir, f"background_frames_{ds}.csv")
    fr = pd.read_csv(frp) if os.path.exists(frp) else None
    dark = ctx.pc["light_component"]["dark_proxy_role"]
    roles = [r for r in ctx.pc["roles"] if r in tc.role.unique()]
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    a = ax[0, 0]
    for r in roles:
        t = tc[tc.role == r]
        a.fill_between(t.time_min / 60, t.p05, t.p95, color=ROLE_COLORS[r], alpha=0.15, lw=0)
        a.plot(t.time_min / 60, t["median"], color=ROLE_COLORS[r], lw=2, label=f"{r} median (band p05-p95)")
        if fr is not None:
            for w, g in fr[fr.role == r].groupby("well"):
                gm = g.groupby("timepoint").agg(tm=("time_min", "mean"), m=("median", "median"))
                a.plot(gm.tm / 60, gm.m, color=ROLE_COLORS[r], lw=0.8, ls=":" if w == sorted(fr.well.unique())[0] else "--")
    a.set_xlabel("time (h)")
    a.set_ylabel("empty-well intensity (counts)")
    a.set_title(f"{ds}: empty-well pixel statistics\n(dotted/dashed = per-well medians)")
    a.legend(fontsize=8, frameon=False)
    lc = _level_col(tc)
    lc_lab = "mean of per-pixel-median image" if lc == "bg_model_mean" else "pooled median"
    a = ax[0, 1]
    for r in roles:
        t = tc[tc.role == r].dropna(subset=[lc])
        base = t[lc].values[:4].mean()
        a.plot(t.time_min / 60, t[lc] - base, color=ROLE_COLORS[r], lw=2, label=r)
    a.axhline(0, color="#8a8a86", lw=0.8)
    a.set_xlabel("time (h)")
    a.set_ylabel("level - level(first 4 timepoints) (counts)")
    a.set_title(f"absolute drift of the empty-well background\n(level = {lc_lab})")
    a.legend(fontsize=8, frameon=False)
    a = ax[1, 0]
    td = tc[tc.role == dark].set_index("timepoint")
    for r in roles:
        if r == dark:
            continue
        t = tc[tc.role == r].set_index("timepoint")
        light = (t[lc] - td[lc]).dropna()
        tm = t.loc[light.index, "time_min"] / 60
        base = light.values[:4].mean()
        a.plot(tm, 100 * light / base, color=ROLE_COLORS[r], lw=2,
               label=f"{r} - {dark} (initial {base:.1f} counts)")
    a.axhline(100, color="#8a8a86", lw=0.8)
    a.set_xlabel("time (h)")
    a.set_ylabel("% of initial value")
    a.set_title(f"light-dependent part of the empty-well background\n(level({{role}}) - level({dark}); "
                f"{dark} ~ camera offset)")
    a.legend(fontsize=8, frameon=False)
    a = ax[1, 1]
    for r in roles:
        t = tc[tc.role == r]
        a.plot(t.time_min / 60, t.noise_sd, color=ROLE_COLORS[r], lw=2, label=f"{r} pixel noise SD")
        a.plot(t.time_min / 60, 1.4826 * t.mad, color=ROLE_COLORS[r], lw=1, ls="--", label=f"{r} 1.4826*MAD (spatial+noise)")
    a.set_xlabel("time (h)")
    a.set_ylabel("counts")
    a.set_title("pixel noise (frame - per-pixel median) vs total spread")
    a.legend(fontsize=7, frameon=False, ncol=2)
    for a in ax.ravel():
        a.grid(True, color="#e6e6e3", lw=0.6)
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"background_timecourse_{ds}.png")
    save_fig(fig, p)
    return p


def fig_bg_maps(ctx, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    roles = [r for r in ctx.pc["roles"] if load_bg(ctx, ds, r) is not None]
    dark = ctx.pc["light_component"]["dark_proxy_role"]
    f8 = int(ctx.pc["empty_bg"]["downsample"])
    fig, ax = plt.subplots(2, len(roles) + 1, figsize=(4.2 * (len(roles) + 1), 7.6))
    bgs = {r: load_bg(ctx, ds, r) for r in roles}
    for i, r in enumerate(roles):
        s = prepro.block_mean(bgs[r]["static"], f8)
        im = ax[0, i].imshow(s, cmap="Blues_r")
        ax[0, i].set_title(f"{r}: time-avg empty-well median\n(8x block mean; mean {s.mean():.1f})", fontsize=9)
        plt.colorbar(im, ax=ax[0, i], fraction=0.046)
        g = bgs[r]["grid"]
        ok = np.where(np.isfinite(g[:, 0, 0]))[0]
        dlt = np.nanmean(g[ok[-3:]], 0) - np.nanmean(g[ok[:3]], 0)
        v = np.nanmax(np.abs(dlt))
        im = ax[1, i].imshow(dlt, cmap="RdBu_r", vmin=-v, vmax=v)
        ax[1, i].set_title(f"{r}: empty_bg last3 - first3 tps\n(mean {dlt.mean():+.1f} counts)", fontsize=9)
        plt.colorbar(im, ax=ax[1, i], fraction=0.046)
    hi = [r for r in roles if r != dark]
    if hi and dark in bgs:
        r = hi[-1]
        L = prepro.block_mean(bgs[r]["static"] - bgs[dark]["static"], f8)
        im = ax[0, -1].imshow(L, cmap="Blues_r")
        ax[0, -1].set_title(f"light component {r} - {dark}\n(mean {L.mean():.1f} counts)", fontsize=9)
        plt.colorbar(im, ax=ax[0, -1], fraction=0.046)
        full = bgs[dark]["static"]
        ax[1, -1].plot(full.mean(1), np.arange(IMG), color=ROLE_COLORS[dark], lw=1)
        ax[1, -1].invert_yaxis()
        ax[1, -1].set_xlabel("row mean (counts)")
        ax[1, -1].set_ylabel("image row")
        ax[1, -1].set_title(f"{dark} static: row means (full res)\nstructure near the sensor split (row 540)", fontsize=9)
    for a in ax[:, :len(roles)].ravel():
        a.set_xticks([])
        a.set_yticks([])
    ax[0, -1].set_xticks([])
    ax[0, -1].set_yticks([])
    fig.suptitle(f"{ds}: empty-well background (wells {', '.join(ctx.empty_wells(ds))})", fontsize=11)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"empty_bg_maps_{ds}.png")
    save_fig(fig, p)
    return p


def load_bgresid(ctx, ds):
    p = os.path.join(ctx.work, f"maskval_bgresid_{ds}.csv")
    if not os.path.exists(p):
        return None
    rs = pd.read_csv(p)
    return rs if len(rs) else None


def fig_bg_residual(ctx, ds):
    """median (I - empty_bg) far from any cell in wells with cells, vs time (per well; median over fields)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rs = load_bgresid(ctx, ds)
    if rs is None:
        return None
    roles = [r for r in ctx.pc["mask_validation"]["roles"] if r in rs.role.unique()]
    fig, ax = plt.subplots(1, len(roles), figsize=(6.2 * len(roles), 4.2), squeeze=False)
    wells = sorted(rs.well.unique(), key=lambda w: int(w[1:]))
    pal = ["#2a78d6", "#eb6834", "#1baf7a", "#8a5cd6", "#d6a12a", "#52514e"]
    for j, r in enumerate(roles):
        a = ax[0, j]
        for i, w in enumerate(wells):
            g = rs[(rs.role == r) & (rs.well == w)].groupby("timepoint").agg(tm=("time_min", "median"),
                                                                             m=("resid_median", "median"))
            if not len(g):
                continue
            sr = rs[rs.well == w].sample_role.iloc[0]
            sm = rs[rs.well == w]["sample"].iloc[0]
            a.plot(g.tm / 60, g.m, color=pal[i % len(pal)], lw=1.8, ls="--" if sr == "no_fp_control" else "-",
                   label=f"{w} ({sm})")
        a.axhline(0, color="#8a8a86", lw=0.8)
        a.set_xlabel("time (h)")
        a.set_ylabel("median (I - empty_bg) far from cells (counts)")
        a.set_title(f"{ds} {r}: background residual > {ctx.pc['mask_validation']['bg_far_px']} px from any cell\n"
                    f"(frames with >= {ctx.pc['mask_validation']['bg_min_far_px']} such px; median over fields)", fontsize=9)
        a.grid(True, color="#e6e6e3", lw=0.6)
        a.spines[["top", "right"]].set_visible(False)
        a.legend(fontsize=7.5, frameon=False)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"bg_residual_{ds}.png")
    save_fig(fig, p)
    return p


def fig_candidates(ctx, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    roles = [r for r in ctx.pc["roles"] if har["roles"].get(r, {}).get("has_harmony")]
    if not roles:
        return None
    prim = prepro.PRIMARY_CANDIDATES
    f8 = int(ctx.pc["flatfield"]["compare_downsample"])
    fig, ax = plt.subplots(len(roles), 5, figsize=(17, 3.4 * len(roles)), squeeze=False)
    for i, r in enumerate(roles):
        h = har["roles"][r]
        st = prepro.block_mean(load_bg(ctx, ds, r)["static"], f8)
        surf = np.load(os.path.join(ctx.work, f"harmony_bg_block8_{ds}_{r}.npy"))
        vmin, vmax = np.percentile(st, [1, 99])
        ax[i, 0].imshow(st, cmap="Blues_r", vmin=vmin, vmax=vmax)
        ax[i, 0].set_title(f"{r}: empty-well median (data)\n{vmin:.0f}-{vmax:.0f} counts", fontsize=9)
        for j, n in enumerate(prim):
            v0, v1 = np.percentile(surf[j], [1, 99])
            ax[i, j + 1].imshow(surf[j], cmap="Blues_r", vmin=v0, vmax=v1)
            mark = "  <- chosen" if n == h["chosen"] else ""
            ax[i, j + 1].set_title(f"Background x Mean: {n}\nr = {h['r_bg_block'][n]:.3f}{mark}", fontsize=9)
        for a in ax[i]:
            a.set_xticks([])
            a.set_yticks([])
    fig.suptitle(f"{ds}: Harmony Background polynomial - candidate term orderings vs empty-well data "
                 f"(Pearson r on 135x135 block means; each panel scaled to its own p1-p99, r is scale-invariant)",
                 fontsize=10)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"flatfield_candidates_{ds}.png")
    save_fig(fig, p)
    return p


def fig_profiles(ctx, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    dec = load_json(os.path.join(ctx.work, f"decisions_{ds}.json")) or {}
    roles = ctx.pc["roles"]
    B = int(ctx.pc["empirical"]["block_px"])
    fig, ax = plt.subplots(len(roles), 5, figsize=(19, 3.6 * len(roles)), squeeze=False)
    vmin, vmax = 0.4, 1.25
    rr, cc = np.mgrid[0:IMG // B, 0:IMG // B]
    radb = np.hypot(rr * B + (B - 1) / 2 - (IMG - 1) / 2, cc * B + (B - 1) / 2 - (IMG - 1) / 2)
    for i, r in enumerate(roles):
        h = har["roles"].get(r, {})
        d = dec.get(r, {})
        emp = empirical_summary(ctx, ds, r)
        light = light_component(ctx, ds, r)
        panels = []
        sib_blk = None
        if h.get("has_harmony"):
            blk = np.load(os.path.join(ctx.work, f"harmony_fg_blocks_{ds}_{r}.npz"))[h["chosen"]]
            panels.append(("Harmony Foreground\n(" + h["chosen"] + ")", blk))
        elif h.get("sibling") and os.path.exists(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{r}.npz")):
            sib_blk = np.load(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{r}.npz"))[h["sibling"]["chosen"]]
            panels.append((f"Harmony FG of SIBLING measurement\n('{h['sibling']['channel_name']}', report only)", sib_blk))
        else:
            panels.append(("Harmony Foreground\n(not available)", None))
        panels.append(("cell-pixel empirical\n(27x27 blocks)" + (f", rel={emp['reliability']:.2f}" if emp else ""),
                       emp["prof"] if emp else None))
        panels.append(("empirical poly fit (deg %d)" % ctx.pc["empirical"]["poly_degree"]
                       + (f"\nsplit-half fit r={emp['r_fit_half']:.3f}" if emp else ""),
                       prepro.block_mean(emp["fit"], B) if emp else None))
        panels.append(("empty-well light component\n" + (f"rel={light['reliability']:.2f}, {light['level_counts']:.1f} counts"
                                                         if light else "(n/a for dark proxy role)"),
                       light["prof"] if light else None))
        im = None
        for j, (title, arr) in enumerate(panels):
            a = ax[i, j]
            if arr is None:
                a.text(0.5, 0.5, "n/a", ha="center", va="center", transform=a.transAxes, color="#52514e")
            else:
                im = a.imshow(arr, cmap="Blues_r", vmin=vmin, vmax=vmax)
            a.set_title(f"{r}: {title}", fontsize=8.5)
            a.set_xticks([])
            a.set_yticks([])
        if im is not None:
            plt.colorbar(im, ax=ax[i, 3], fraction=0.046, label="relative (mean 1)")
        a = ax[i, 4]
        edges = np.arange(0, radb.max() + 60, 60)
        mids = 0.5 * (edges[1:] + edges[:-1])

        def radial(arr, w=None):
            out = []
            for k in range(len(edges) - 1):
                m = (radb >= edges[k]) & (radb < edges[k + 1]) & np.isfinite(arr)
                if w is not None:
                    m &= w > 0
                out.append(np.average(arr[m], weights=None if w is None else w[m]) if m.sum() else np.nan)
            out = np.array(out)
            return out / np.nanmean(out[:2])
        if h.get("has_harmony"):
            a.plot(mids, radial(panels[0][1]), color="#0b0b0b", lw=2, label="Harmony FG")
        elif sib_blk is not None:
            a.plot(mids, radial(sib_blk), color="#0b0b0b", lw=1.5, ls="-.", label="sibling-measurement Harmony FG")
        if emp:
            a.plot(mids, radial(emp["prof"], emp["weights"]), color=ROLE_COLORS[r], lw=2, label="cells (blocks)")
            a.plot(mids, radial(prepro.block_mean(emp["fit"], B)), color=ROLE_COLORS[r], lw=1.2, ls="--", label="cells (poly fit)")
        if light:
            a.plot(mids, radial(light["prof"]), color="#8a8a86", lw=1.5, ls=":", label="empty-well light")
        a.set_ylim(0.3, 1.2)
        a.set_xlabel("distance from image centre (px)")
        a.set_ylabel("relative to centre")
        a.set_title(f"{r}: radial profiles; FINAL source = {d.get('source', '?')}", fontsize=8.5)
        a.grid(True, color="#e6e6e3", lw=0.6)
        a.spines[["top", "right"]].set_visible(False)
        a.legend(fontsize=7, frameon=False)
    fig.suptitle(f"{ds}: illumination (foreground) profiles, mean-normalised; corner = image corner (radius ~764 px)",
                 fontsize=10)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"flatfield_profiles_{ds}.png")
    save_fig(fig, p)
    return p


def fig_validation(ctx, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
    roles = ctx.pc["roles"]
    fig, ax = plt.subplots(len(roles), 3, figsize=(13.5, 4.0 * len(roles)), squeeze=False)
    for i, r in enumerate(roles):
        h = har["roles"].get(r, {})
        emp = empirical_summary(ctx, ds, r)
        emp_lab = r
        proxy = ctx.pc["empirical"]["reference_role_for_unmeasured"]
        if emp is None and proxy and proxy != r:
            emp = empirical_summary(ctx, ds, proxy)
            emp_lab = f"{proxy} (proxy)"
        light = light_component(ctx, ds, r)
        ffinal = prepro._load_npy(prepro.path_flatfield(ctx.cfg, ds, r, base=ctx.outdir))
        meta = load_json(prepro.path_flatfield_meta(ctx.cfg, ds, r, base=ctx.outdir)) or {}
        if meta.get("source", "none") == "none":
            ffinal = None
        # panel 1: cells (blocks) vs reference profile
        a = ax[i, 0]
        B = int(ctx.pc["empirical"]["block_px"])
        if h.get("has_harmony"):
            xref = np.load(os.path.join(ctx.work, f"harmony_fg_blocks_{ds}_{r}.npz"))[h["chosen"]]
            xlab = "Harmony Foreground (block mean)"
        elif ffinal is not None:
            xref = prepro.block_mean(ffinal, B)
            xlab = "final flat-field (block mean)"
            if meta.get("source") == "empirical_cells" and emp_lab == r:
                xlab = "final flat-field (block mean; CIRCULAR: fitted to these cell-pixel data)"
        elif h.get("sibling") and os.path.exists(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{r}.npz")):
            xref = np.load(os.path.join(ctx.work, f"sibling_fg_blocks_{ds}_{r}.npz"))[h["sibling"]["chosen"]]
            xlab = "sibling Harmony FG (block mean; report only)"
        else:
            xref = None
            xlab = ""
        if emp is not None and xref is not None:
            ok = np.isfinite(emp["prof"])
            sz = 4 + 30 * emp["weights"][ok] / emp["weights"][ok].max()
            a.scatter(xref[ok], emp["prof"][ok], s=sz, color=ROLE_COLORS[r], alpha=0.5, lw=0)
            lo, hi = np.nanmin(xref), np.nanmax(xref)
            a.plot([lo, hi], [lo, hi], color="#52514e", lw=1)
            rv = prepro.pearson(xref, emp["prof"])
            rel = emp["reliability"]
            rdis = rv / np.sqrt(rel) if np.isfinite(rel) and rel > 0 else np.nan
            circ = " [circular]" if "CIRCULAR" in xlab else ""
            a.set_title(f"{r}: cell-pixel profile [{emp_lab}] vs {xlab.split(' (')[0]}{circ}\nr={rv:.3f}, "
                        f"reliability={rel:.2f}, r/sqrt(rel)={rdis:.3f}, amplitude slope="
                        f"{wslope(xref, emp['prof'], emp['weights']):.2f}", fontsize=8.5)
            a.set_xlabel(xlab)
            a.set_ylabel(f"cell-pixel profile {emp_lab} (27x27 blocks)")
        else:
            a.text(0.5, 0.5, "cell-pixel profile or reference n/a\n(" + ("fl_high excluded: saturated" if r == "fl_high" else "missing") + ")",
                   ha="center", va="center", transform=a.transAxes, color="#52514e", fontsize=9)
            a.set_title(f"{r}: cell-pixel profile", fontsize=8.5)
            a.axis("off")
        # panel 2: empty-well light component vs reference
        a = ax[i, 1]
        if light is not None and xref is not None:
            a.scatter(xref.ravel(), light["prof"].ravel(), s=6, color="#8a8a86", alpha=0.6, lw=0)
            lo, hi = np.nanmin(xref), np.nanmax(xref)
            a.plot([lo, hi], [lo, hi], color="#52514e", lw=1)
            rv = prepro.pearson(xref, light["prof"])
            a.set_title(f"{r}: empty-well light component vs {xlab.split(' (')[0]}\nr={rv:.3f}, reliability={light['reliability']:.2f}",
                        fontsize=8.5)
            a.set_xlabel(xlab)
            a.set_ylabel("empty-well light component (27x27 blocks)")
        else:
            a.text(0.5, 0.5, "n/a", ha="center", va="center", transform=a.transAxes, color="#52514e")
            a.set_title(f"{r}: empty-well light component", fontsize=8.5)
            a.axis("off")
        # panel 3: mask-based cell validation
        a = ax[i, 2]
        ffc, ffc_name = check_profile(ctx, ds, r, ffinal)
        mv = maskval_eval(ctx, ds, r, ffc)
        if mv is not None:
            ok = np.isfinite(mv["rad_int"])
            xm = mv["rad_mid"][ok]
            a.fill_between(xm, mv["rad_lo"][ok], mv["rad_hi"][ok], color=ROLE_COLORS[r], alpha=0.15, lw=0,
                           label="cells IQR")
            a.plot(xm, mv["rad_int"][ok], "o-", color=ROLE_COLORS[r], lw=2, ms=5, label="cells: median norm. mean (I-bg)")
            a.plot(xm, mv["rad_ff"][ok], color="#0b0b0b", lw=1.5, ls="--",
                   label="flat-field at the same cells" + (f" ({ffc_name})" if ffc_name != "final" else ""))
            # other candidate profiles evaluated at the same cells (thin grey)
            dec_r = (load_json(os.path.join(ctx.work, f"decisions_{ds}.json")) or {}).get(r, {})
            alt_names = list((dec_r.get("mask_validation") or {}).get("alternatives", {}))
            emp_r = empirical_summary(ctx, ds, r)
            if emp_r is not None and meta.get("source") != "empirical_cells" and "empirical_fit" in alt_names:
                mva = maskval_eval(ctx, ds, r, emp_r["fit"])
                if mva is not None:
                    a.plot(mva["rad_mid"][ok], mva["rad_ff"][ok], color="#8a8a86", lw=1.2, ls=":", label="empirical cell-pixel fit")
            a.axhline(1.0, color="#c3c2b7", lw=0.8)
            a.set_ylim(0.2, 1.4)
            a.set_xlabel("distance of the cell centroid from the image centre (px)")
            a.set_ylabel(f"relative to r < {ctx.pc['mask_validation']['radial_ref_px']} px")
            sw = ", ".join(f"{w} {v:.2f}" for w, v in mv["slope_per_well"].items())
            a.set_title(f"{r}: cellpose masks, {mv['n_cells']} cell-frames / {mv['n_frames']} frames\n"
                        f"FE log-log slope {mv['loglog_slope']:.2f} (1 = follows profile; per well: {sw})\n"
                        f"radial rms vs profile {mv['rms_ff']:.3f}, vs flat {mv['rms_flat']:.3f}", fontsize=7.5)
            a.legend(fontsize=6.5, frameon=False, loc="lower left")
        else:
            why = ("no flat-field for this role (source = none)" if ffc is None else
                   "no usable cellpose masks for the validation wells")
            if r not in ctx.pc["mask_validation"]["roles"]:
                why = f"{r} not in mask_validation.roles (saturated)"
            a.text(0.5, 0.5, why, ha="center", va="center", transform=a.transAxes, color="#52514e", fontsize=9)
            a.set_title(f"{r}: mask-based cell validation", fontsize=8.5)
            a.axis("off")
        for a in ax[i]:
            a.grid(True, color="#e6e6e3", lw=0.6)
            a.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"{ds}: flat-field validation (each point = 40x40 px block, size ~ number of cell pixels)", fontsize=10)
    fig.tight_layout()
    p = os.path.join(ctx.qcdir, f"flatfield_validation_{ds}.png")
    save_fig(fig, p)
    return p


def bg_structure_stats(ctx, ds):
    """numbers describing the empty-well image (for the report)."""
    from scipy import ndimage as ndi
    out = {}
    dark = ctx.pc["light_component"]["dark_proxy_role"]
    bg = load_bg(ctx, ds, dark)
    if bg is None:
        return out
    stt = bg["static"]
    f8 = int(ctx.pc["empty_bg"]["downsample"])
    blk = prepro.block_mean(stt, f8)
    sm = prepro.upsample_grid(ndi.gaussian_filter(blk, float(ctx.pc["empty_bg"]["gaussian_sigma_blocks"]), mode="nearest"))
    out["fixed_pattern_rms"] = float(np.std(stt - sm))
    out["block_p01"], out["block_p99"] = [float(v) for v in np.percentile(blk, [1, 99])]
    out["split_step"] = float(stt[540:548].mean() - stt[532:540].mean())
    if "tc" in bg:
        out["noise_" + dark] = float(np.nanmedian(bg["tc"].noise_sd))
    sig = {}
    for r in ctx.pc["empirical"]["roles"]:
        e = load_empirical(ctx, ds, r)
        if e is not None and "frame_median_cell_signal" in e and len(e["frame_median_cell_signal"]):
            sig[r] = float(np.median(e["frame_median_cell_signal"]))
    out["cell_signal"] = sig
    return out


def _every(n):
    n = int(n)
    return "every" if n == 1 else "every " + {2: "2nd", 3: "3rd"}.get(n, f"{n}th")


def _fmt(v, nd=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "n/a"
    if isinstance(v, (int, np.integer)):
        return str(v)
    return f"{v:.{nd}f}"


def write_report(ctx, datasets, figs):
    cfg, pc = ctx.cfg, ctx.pc
    rep = pc.get("report", {}) or {}
    dw = float(rep.get("drift_window_h", 2.0))      # first / last window of the background level (h)
    rw = float(rep.get("residual_window_h", 5.0))   # first / last window of the background residual (h)
    L = []
    L.append("# Preprocessing report - empty-well background and flat-field (spec 3.1)\n")
    L.append(f"Generated by `scripts/01b_preprocess_background.py` on {datetime.datetime.now().isoformat(timespec='seconds')}. "
             "All parameters: `config/config.yaml` section `preprocessing`. Downstream API: `scripts/prepro.py` "
             "(`load_flatfield`, `empty_bg_image`, plus `empty_bg_image_fullres`, `empty_bg_value`, `flatfield_info`).\n")
    L.append("SUMMARY_PLACEHOLDER")
    summary = []
    for ds in datasets:
        tcp = prepro.path_timecourse(cfg, ds, base=ctx.outdir)
        if not os.path.exists(tcp):
            continue
        tc = pd.read_csv(tcp)
        har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
        dec = load_json(os.path.join(ctx.work, f"decisions_{ds}.json")) or {}
        wells = ctx.empty_wells(ds)
        L.append(f"\n## Dataset {ds}\n")
        s = ctx.samples[(ctx.samples.dataset == ds) & ctx.samples.well.isin(wells)]
        L.append(f"* Empty wells (Poly10_Video.csv Sample == \"{pc['empty_well_sample']}\", via `common.load_samples`): "
                 + ", ".join(f"{w} (sample_role={r})" for w, r in zip(s.well, s.sample_role)))
        T = ctx.n_timepoints(ds)
        L.append(f"* Timepoints: {T}. Usable empty-well frames per timepoint: "
                 f"{int(tc.groupby('timepoint').n_frames.max().min())}-{int(tc.groupby('timepoint').n_frames.max().max())}; "
                 f"timepoints without enough frames (< {pc['empty_bg']['min_frames_per_timepoint']}, NaN rows): "
                 f"{int(tc[tc.role == pc['roles'][0]]['median'].isna().sum())}.")
        L.append("\n### Empty-well background level and drift\n")
        lc = _level_col(tc)
        L.append("Level = " + ("`bg_model_mean` (spatial mean of the per-timepoint per-pixel-median image; continuous). The pooled "
                               "pixel `median` of integer counts (spec column, also given) moves in 0.5-1 count steps, which is as "
                               "large as the fl_low/fl_mid drift, so drift numbers use the continuous level."
                               if lc == "bg_model_mean" else "pooled pixel median.") + "\n")
        L.append(f"| role | ch | level first {dw:g} h | level last {dw:g} h | change (counts) | change % | linear slope (counts/h) | pooled median first -> last {dw:g} h | pixel noise SD | p05-p95 spread (spatial) |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        dark = pc["light_component"]["dark_proxy_role"]
        light_rows = []
        dstats = {}
        tdark = tc[tc.role == dark].set_index("timepoint")
        for r in pc["roles"]:
            t = tc[tc.role == r]
            if not len(t):
                continue
            dst = _drift_stats(t, lc, dw)
            dstats[r] = dst
            dmed = _drift_stats(t, "median", dw)
            L.append(f"| {r} | {common.channel_id(cfg, ds, r)} | {_fmt(dst.get('first2h'), 1)} | {_fmt(dst.get('last2h'), 1)} | "
                     f"{_fmt(dst.get('change'), 2)} | {_fmt(dst.get('change_pct'), 1)} | {_fmt(dst.get('slope_counts_per_h'), 3)} | "
                     f"{_fmt(dmed.get('first2h'), 1)} -> {_fmt(dmed.get('last2h'), 1)} | "
                     f"{_fmt(float(np.nanmedian(t.noise_sd)), 1)} | {_fmt(float(np.nanmedian(t.p95 - t.p05)), 1)} |")
            if r != dark and len(tdark):
                tt = t.set_index("timepoint")
                lp = (tt[lc] - tdark[lc]).dropna()
                if len(lp) > 8:
                    tm = tt.loc[lp.index, "time_min"].values / 60
                    a0 = lp.values[tm <= tm.min() + dw].mean()
                    a1 = lp.values[tm >= tm.max() - dw].mean()
                    k = np.argmin(np.abs(tm - (tm.min() + rw)))
                    light_rows.append((r, a0, a1, 100 * (a1 - a0) / a0, 100 * (lp.values[k] - a0) / a0))
                    summary.append(("drift", ds, r, a0, a1, 100 * (a1 - a0) / a0, dst.get("change")))
        if light_rows:
            L.append("\nLight-dependent part of the empty-well background (level(role) - level(" + dark + "); the "
                     f"{dark} empty-well image is ~exposure-independent, i.e. dominated by the camera offset pattern):\n")
            L.append(f"| role | first {dw:g} h (counts) | last {dw:g} h (counts) | total change % | change after ~{rw:g} h % | share of the total change reached by ~{rw:g} h |")
            L.append("|---|---|---|---|---|---|")
            for r, a0, a1, pct, p5 in light_rows:
                share = p5 / pct if abs(pct) > 1e-9 else np.nan
                L.append(f"| {r} | {a0:.2f} | {a1:.2f} | {pct:+.1f} | {p5:+.1f} | {_fmt(share, 2)} |")
        st = bg_structure_stats(ctx, ds)
        L.append(f"\nStructure of the empty-well image (from `empty_bg_static_{ds}_{dark}.npy`): spatial p1-p99 range of the "
                 f"8x-block image {_fmt(st.get('block_p01'), 1)}-{_fmt(st.get('block_p99'), 1)} counts (bright central columns, darker "
                 f"left/right edges); per-pixel fixed pattern (static minus its smoothed 135-grid model) {_fmt(st.get('fixed_pattern_rms'), 2)} "
                 f"counts rms; mean step across the sensor split (rows 540-547 minus rows 532-539) {_fmt(st.get('split_step'), 2)} counts. "
                 f"The same pattern is present at all exposures (the {dark} image is not dimmer than the longer-exposure images by the "
                 "exposure ratio), i.e. it is a camera offset pattern, not light. Pixel noise (frame minus per-pixel median) "
                 f"{_fmt(st.get('noise_' + dark), 1)} counts SD in {dark}.\n")
        sig = st.get("cell_signal", {})
        if sig:
            L.append("Typical cell signal for scale (median over frames of the median background-subtracted cell-pixel value in "
                     "expressing wells, from the empirical stage): " + ", ".join(f"{r} {v:.0f} counts" for r, v in sig.items()) + ".\n")
        qr = cfg["quant_channel_role"]
        if qr in dstats and dstats[qr] and qr in sig:
            dq = dstats[qr]
            L.append(f"Quantification channel ({qr}): empty-well level {dq['first2h']:.2f} -> {dq['last2h']:.2f} counts "
                     f"(change {dq['change']:+.2f} counts, {dq['change_pct']:+.2f} %; linear trend {dq['slope_counts_per_h']:+.3f} "
                     f"counts/h), i.e. {100 * abs(dq['change']) / sig[qr]:.2f} % of the typical {qr} cell signal "
                     f"({sig[qr]:.0f} counts)" + (f": background drift is negligible for {qr} quantification." if
                                                 100 * abs(dq['change']) / sig[qr] < 1 else
                                                 ": use the per-timepoint model (drift is not negligible).") + "\n")
        L.append(f"Interpretation (figure `10_qc/preprocessing/background_timecourse_{ds}.png`): the camera-offset part of the "
                 "background is stable over time; the light-dependent part (medium/plate autofluorescence and stray light) is small "
                 "in absolute counts. Its decline over the time course (table above) is consistent with photobleaching or chemical "
                 "change of medium/plate autofluorescence and/or a decline of excitation power; empty wells alone cannot separate "
                 "these. If medium autofluorescence did not increase, the relative decline is an upper bound for a decline of the "
                 "effective excitation power over the experiment. "
                 "The per-timepoint `empty_bg` model follows this drift, so background subtraction is not biased by it.\n")
        rs = load_bgresid(ctx, ds)
        if rs is not None:
            mvc = pc["mask_validation"]
            L.append("\n### Does the empty-well model hold in wells with cells?\n")
            L.append(f"Median of (I - empty_bg) over pixels > {mvc['bg_far_px']} px from every cellpose mask (fields "
                     f"{mvc.get('fields')}, {_every(mvc['timepoint_stride'])} timepoint, frames with >= {mvc['bg_min_far_px']} "
                     f"such pixels; figure `10_qc/preprocessing/bg_residual_{ds}.png`). Per well, the field-median residual "
                     f"of each timepoint is summarised as its median over the first / last {rw:g} h and its maximum.\n")
            L.append(f"| role | well | sample | first {rw:g} h | last {rw:g} h | max | last {rw:g} h as % of typical cell signal | frames scored |")
            L.append("|---|---|---|---|---|---|---|---|")
            for r in [x for x in mvc["roles"] if x in rs.role.unique()]:
                for w in sorted(rs.well.unique(), key=lambda x: int(x[1:])):
                    g = rs[(rs.role == r) & (rs.well == w)]
                    if not len(g):
                        continue
                    gt = g.groupby("timepoint").agg(res=("resid_median", "median"), tmin=("time_min", "mean"))
                    h = gt.tmin / 60
                    e = gt.res[h <= h.min() + rw].median()
                    l_ = gt.res[h >= h.max() - rw].median()
                    mx = gt.res.max()
                    pct_sig = 100 * l_ / sig[r] if r in sig and sig[r] > 0 else np.nan
                    L.append(f"| {r} | {w} | {g['sample'].iloc[0]} | {e:+.1f} | {l_:+.1f} | {mx:+.1f} | {_fmt(pct_sig, 1)} | {len(g)} |")
            L.append("\nInterpretation: a residual near 0 in the Vector (no-FP) well means the medium-only model is correct in "
                     "wells with cells (cells without FP add no background). In FP-expressing wells the residual is fluorescence "
                     "not covered by the masks: a gradual rise with expression is out-of-focus / scattered light from the "
                     "fluorescent cells (and possibly FP in the medium), which the empty-well model cannot contain and which the "
                     "local annulus background of 04_extract_features measures; abrupt jumps to hundreds or thousands of counts "
                     "late in the time course coincide with confluent / multi-layer frames (see `qc.confluency_flag` and the "
                     "segmentation QC) and most likely mean that the 'far' pixels lie on unsegmented fluorescent cells (missing "
                     "masks) rather than a change of the medium background (inferred, not verified per frame). The empty-well model is therefore a floor / fallback, not a replacement for the local "
                     "background.\n")
        # Harmony ordering
        L.append("\n### Harmony flat-field polynomials: term ordering\n")
        hr = har.get("roles", {})
        if not any(v.get("has_harmony") for v in hr.values()):
            L.append(f"No FlatfieldProfile entries exist in the {ds} Index.idx.xml export (`00_inventory/flatfield_profiles_{ds}.json` "
                     "is empty; a grep of the XML for 'Flatfield' finds nothing), so the Harmony polynomial cannot be used for this "
                     "dataset. Term ordering determined on GFP is recorded in `prepro.py`.\n")
            sibs = {r: hr[r]["sibling"] for r in pc["roles"] if hr.get(r, {}).get("sibling")}
            if sibs:
                s0 = next(iter(sibs.values()))
                L.append(f"**Sibling measurement check (report only; `flatfield.sibling_use: {s0.get('use')}`).** The Harmony export "
                         f"`{s0['xml']}` (input_root-relative, read-only) contains FlatfieldProfiles for channels of the same names. "
                         "Its Background x Mean polynomial was correlated with THIS dataset's empty-well median image (same camera?) "
                         "and its Foreground with this dataset's cell-pixel profiles (same illumination?):\n")
                L.append("| role | sibling channel | r(BG) xdk_yk(x=col) | r(BG) xk_ydk(x=col) | ordering | sibling BG Mean vs empty-well mean | FG range (mean 1) |")
                L.append("|---|---|---|---|---|---|---|")
                for r, sb in sibs.items():
                    L.append(f"| {r} | {sb['channel_name']} | {sb['r_bg_block']['xdk_yk(x=col)']:.3f} | "
                             f"{sb['r_bg_block']['xk_ydk(x=col)']:.3f} | {sb['chosen']} ({'pass' if sb['ordering_ok'] else 'FAIL'}, "
                             f"margin {sb['primary_margin']:.3f}) | {sb['bg_mean']:.1f} vs {sb['static_mean']:.1f} | "
                             f"{sb['fg_min']:.3f}-{sb['fg_max']:.3f} |")
                L.append("")
        else:
            L.append("Pearson r between Background profile x Mean and the time-averaged empty-well median image (135x135 block means; "
                     "full-resolution r in brackets). Candidates `xdk_yk(x=col)` and `xk_ydk(x=row)` (and likewise the other pair) "
                     "are algebraically identical surfaces, so the 4 named candidates form two distinct surfaces; flips test the axis "
                     "direction.\n")
            names = [c["name"] for c in prepro.CANDIDATES]
            L.append("| candidate | " + " | ".join(r for r in pc["roles"] if hr.get(r, {}).get("has_harmony")) + " |")
            L.append("|---|" + "---|" * sum(1 for r in pc["roles"] if hr.get(r, {}).get("has_harmony")))
            for n in names:
                cells = []
                for r in pc["roles"]:
                    h = hr.get(r, {})
                    if not h.get("has_harmony"):
                        continue
                    mark = " **(chosen)**" if n == h["chosen"] else ""
                    cells.append(f"{h['r_bg_block'][n]:.3f} [{h['r_bg_fullres'][n]:.3f}]{mark}")
                L.append(f"| {n} | " + " | ".join(cells) + " |")
            for r in pc["roles"]:
                h = hr.get(r, {})
                if h.get("has_harmony"):
                    L.append(f"\n* {r}: best ordering `{h['best_primary']}`, margin over the other ordering = {h['primary_margin']:.3f} "
                             f"(criterion r >= {pc['flatfield']['min_r_background']} and margin >= {pc['flatfield']['min_r_margin']}): "
                             f"**{'pass' if h['ordering_ok'] else 'FAIL'}**. Harmony Background Mean {h['bg_mean']:.1f} vs empty-well mean "
                             f"{h['static_mean']:.1f} counts (Harmony estimates its background from all wells incl. out-of-focus cell "
                             f"fluorescence). Foreground profile range (mean 1): {h['fg_min']:.3f}-{h['fg_max']:.3f} "
                             f"(p1-p99 {h['fg_p01']:.3f}-{h['fg_p99']:.3f}).")
            L.append("\nResult: coefficient C[d][k] multiplies X^(d-k)·Y^k with X = (column - Origin[0])·Scale[0] and "
                     "Y = (row - Origin[1])·Scale[1], row 0 at the top (no axis flip). The Background barely separates this "
                     "surface from its vertical mirror (`+flipY` rows); the axis direction is fixed by the Foreground-vs-cell-"
                     "profile check below (`best FG candidate for this ref`).\n")
        # Foreground validation
        L.append("\n### Foreground (illumination) validation and final flat-field\n")
        L.append("References: (i) **cell-pixel profile** - in all expressing wells (PolyX + FP), pixels with (I - empty_bg) > "
                 f"{pc['empirical']['cell_threshold_noise_k']} x pixel noise, normalised by the frame's median "
                 f"cell-pixel value and clipped to [0,{pc['empirical']['norm_clip_max']}], averaged in 40x40 px blocks over "
                 f"{_every(pc['empirical']['timepoint_stride'])} timepoint, 9 fields; frames containing any pixel >= "
                 f"{pc['empirical']['saturation_exclude']} are skipped entirely (centre cells clip first, so pixel-wise exclusion "
                 "would bias the profile); split-half reliability from odd vs even wells (Spearman-Brown). A role without an "
                 "informative own profile is checked against the " + pc['empirical']['reference_role_for_unmeasured'] + " profile "
                 "(same laser line and light path). (ii) **empty-well light component** = static(role) - static(" + dark + "), "
                 "split-half from even vs odd timepoints - reported only (not in `decision_references`), because it mixes "
                 "out-of-focus medium fluorescence/disk crosstalk with small channel-to-channel differences of the camera offset "
                 "pattern. r_dis = r / sqrt(reliability) corrects for reference noise. Criteria: reference informative if reliability >= "
                 f"{pc['flatfield']['min_empirical_reliability']}; Harmony Foreground accepted if its ordering passed and r_dis >= "
                 f"{pc['flatfield']['min_r_fg_disattenuated']} for every informative reference; otherwise fallback "
                 f"`{pc['flatfield']['fallback']}` (the degree-{pc['empirical']['poly_degree']} polynomial fit of the same role's cell-pixel "
                 f"profile) if the split-half fits correlate r >= {pc['flatfield']['empirical_min_fit_split_r']}, else none. "
                 "Pearson r ignores the DEPTH of the fall-off; `amp slope` = weighted least-squares slope of the reference "
                 "on the candidate profile (1 = same amplitude) is reported alongside (not a criterion, because the mask-free "
                 "cell-pixel reference is biased towards flatness, see Caveats).\n")
        L.append("| role | Harmony | reference | reliability | r(FG, ref) | r_dis | amp slope | best FG candidate for this ref |")
        L.append("|---|---|---|---|---|---|---|---|")
        for r in pc["roles"]:
            d = dec.get(r)
            if not d:
                continue
            if not d["references"]:
                L.append(f"| {r} | {'yes' if d['has_harmony'] else 'no'} | (none) | | | | | |")
            for n, v in d["references"].items():
                L.append(f"| {r} | {'yes' if d['has_harmony'] else 'no'} | {n} | {_fmt(v['reliability'], 2)} | {_fmt(v.get('r_fg'))} | "
                         f"{_fmt(v.get('r_fg_disattenuated'))} | {_fmt(v.get('amp_slope'), 2)} | {v.get('best_candidate_for_fg', 'n/a')} |")
        sibc = {r: dec[r]["sibling_check"] for r in pc["roles"] if dec.get(r, {}).get("sibling_check")}
        if sibc:
            L.append("\nSibling-measurement Harmony Foreground vs this dataset's references (report only):\n")
            L.append("| role | reference | r(sibling FG, ref) | r_dis | amp slope | best candidate (r) | r vs empirical fit |")
            L.append("|---|---|---|---|---|---|---|")
            for r, c in sibc.items():
                for n, v in c["references"].items():
                    L.append(f"| {r} | {n} | {_fmt(v['r_fg'])} | {_fmt(v['r_fg_disattenuated'])} | {_fmt(v['amp_slope'], 2)} | "
                             f"{v['best_candidate_for_fg']} ({_fmt(v['r_best'])}) | {_fmt(c.get('r_vs_empirical_fit'))} |")
            L.append("\nA sibling profile that matched the empty-well camera pattern (Background) but not the cell-pixel "
                     "illumination profile (Foreground) is evidence that Harmony's Foreground estimate is measurement-specific "
                     "and cannot be transferred; it is therefore not used.")
        L.append("\n| role | FINAL source | flags | profile min-max (p1-p99) | empirical fit split-half r | empirical fit vs Harmony FG r | light vs cells r |")
        L.append("|---|---|---|---|---|---|---|")
        for r in pc["roles"]:
            d = dec.get(r)
            if not d:
                continue
            e = d.get("empirical", {})
            lc = d.get("emptywell_light", {})
            prof = (f"{d['profile_min']:.3f}-{d['profile_max']:.3f} ({d['profile_p01']:.3f}-{d['profile_p99']:.3f})"
                    if "profile_min" in d else "-")
            L.append(f"| {r} | **{d['source']}** | {', '.join(d['flags']) or '-'} | {prof} | {_fmt(e.get('r_fit_half'))} | "
                     f"{_fmt(e.get('r_fit_vs_harmony_fg'))} | {_fmt(lc.get('r_vs_empirical_cells'))} |")
            if d.get("harmony_rejected_because"):
                L.append(f"\n  * {r}: Harmony Foreground rejected - {'; '.join(d['harmony_rejected_because'])}.")
        # ---- mask-based check (report only)
        mvm = load_json(os.path.join(ctx.work, f"maskval_{ds}.meta.json")) or {}
        mvc = pc["mask_validation"]
        nmf = mvm.get("n_mask_frames_profile", mvm.get("n_mask_frames"))
        L.append(f"\n**Mask-based cell check (report only, not a decision criterion).** Cellpose masks of wells "
                 f"{', '.join(mvm.get('wells', []))}, fields {mvc.get('fields', 'all')}, {_every(mvc['timepoint_stride'])} timepoint "
                 + (f"({nmf} mask frames; the background-residual check above also uses "
                    f"{', '.join(mvm.get('bg_wells', [])) or 'no extra wells'}). " if nmf else
                    "- masks did not exist at run time -> not performed; re-run `--stages maskval decide qc` later. ")
                 + f"Unsaturated cells with {mvc['min_cell_bc']} <= mean(I - empty_bg) in frames whose median selected cell >= "
                 f"{mvc['min_frame_median_bc']} counts; each cell divided by its frame's median. `FE slope` = frame-fixed-effect "
                 "slope of log(normalised cell intensity) on log(profile value at the centroid): 1 = cells follow the profile, "
                 "0 = no relation; `radial rms` = rms difference between the radial median curve of the cells and of the "
                 "profile at the same cells (both relative to r < "
                 f"{mvc['radial_ref_px']} px), compared with a flat profile (no correction). Cell-to-cell expression "
                 "differences and clonal colonies make this noisy; consistency across wells is the relevant signal.\n")
        rows_mv = [(r, dec[r]["mask_validation"]) for r in pc["roles"] if dec.get(r, {}).get("mask_validation")]
        if rows_mv:
            L.append("| role | profile | FE slope (all wells) | FE slope per well | radial rms vs profile | radial rms vs flat | n cell-frames |")
            L.append("|---|---|---|---|---|---|---|")
            for r, mv in rows_mv:
                for n, v in mv.get("alternatives", {}).items():
                    L.append(f"| {r} | {n} | {_fmt(v['loglog_slope'], 2)} | "
                             + ", ".join(f"{w} {_fmt(s, 2)}" for w, s in v["slope_per_well"].items())
                             + f" | {_fmt(v['rms_ff'])} | {_fmt(v['rms_flat'])} | {v['n_cells']} |")
        L.append("")
    # ---- summary at the top
    S = ["## Summary\n", "| dataset | role | flat-field source | Harmony ordering r (chosen / other) | FG vs cell profile r_dis "
         "(reference) | mask check of the final profile: FE slope; radial rms vs profile / flat (n cell-frames) | flags |",
         "|---|---|---|---|---|---|---|"]
    for ds in datasets:
        dec = load_json(os.path.join(ctx.work, f"decisions_{ds}.json")) or {}
        har = load_json(os.path.join(ctx.work, f"harmony_{ds}.json")) or {"roles": {}}
        for r in pc["roles"]:
            d = dec.get(r)
            if not d:
                continue
            h = har["roles"].get(r, {})
            if h.get("has_harmony"):
                other = max(v for n, v in h["r_bg_block"].items()
                            if n in prepro.PRIMARY_CANDIDATES and h["surface_class"][n] != h["surface_class"][h["best_primary"]])
                ordr = f"{h['r_bg_block'][h['chosen']]:.3f} / {other:.3f}"
            else:
                ordr = "no Harmony profile"
            refs = [(n, v) for n, v in d["references"].items() if n.startswith("cells")]
            rd = "; ".join(f"{_fmt(v.get('r_fg_disattenuated'))} ({n}, rel {_fmt(v['reliability'], 2)})" for n, v in refs) or "-"
            mv = d.get("mask_validation") or {}
            mvs = (f"{mv['loglog_slope']:.2f}; rms {mv['rms_ff']:.3f} vs flat {mv['rms_flat']:.3f} ({mv['n_cells']})"
                   + ("" if mv.get("profile_checked") == "final" else f" [tested: {mv.get('profile_checked')}]")
                   if mv.get("loglog_slope") is not None else "n/a")
            S.append(f"| {ds} | {r} | **{d['source']}** | {ordr} | {rd} | {mvs} | {', '.join(d['flags']) or '-'} |")
    drift = [x for x in summary if x[0] == "drift"]
    if drift:
        S.append("\nEmpty-well background drift (light-dependent part = level(role) - level(" + pc["light_component"]["dark_proxy_role"]
                 + f"), first {dw:g} h -> last {dw:g} h): " + "; ".join(f"{ds} {r}: {a0:.1f} -> {a1:.1f} counts ({pct:+.0f} %)"
                                                         for _, ds, r, a0, a1, pct, _c in drift) + ".\n")
    L[L.index("SUMMARY_PLACEHOLDER")] = "\n".join(S) + "\n"
    L.append("\n## Outputs\n")
    L.append("* `01_preprocessing/empty_bg_{DS}_{R}.npy` (T,135,135) float32 - per-timepoint per-pixel median over all usable empty-well "
             f"frames, {pc['empty_bg']['downsample']}x block mean, Gaussian sigma {pc['empty_bg']['gaussian_sigma_blocks']} block; NaN rows "
             "where no timepoint data. `prepro.empty_bg_image` upsamples bilinearly (cv2 INTER_LINEAR, block centres = pixel centres) "
             f"and borrows the nearest valid timepoint within {pc['empty_bg']['max_fill_gap_timepoints']} timepoints.")
    L.append("* `01_preprocessing/empty_bg_static_{DS}_{R}.npy` (1080,1080) - time-averaged full-resolution empty-well median "
             "(keeps per-pixel sCMOS offsets; used by `prepro.empty_bg_image_fullres` = static + smooth drift).")
    L.append("* `01_preprocessing/background_timecourse_{DS}.csv` - timepoint, time_min, role, median, p05, p95, mad (+ mean, p999, "
             "noise_sd = SD (clipped at 5 robust SD) of frame minus per-pixel median = pixel noise, n_frames, n_wells) over all empty-well pixels at that timepoint, "
             "plus bg_model_mean = spatial mean of the smoothed per-pixel-median image (continuous level; use it for drift). "
             "`background_frames_{DS}.csv` gives the pixel statistics per frame.")
    L.append("* `01_preprocessing/flatfield_{DS}_{R}.npy` (1080,1080) float32, mean 1 + `flatfield_{DS}_{R}.json` provenance; "
             "`prepro.load_flatfield` returns None when source is `none` or the file is missing. Use as (I - bg) / flatfield.")
    L.append("* `01_preprocessing/_work/` - cached intermediates (per-stage selections, Harmony/sibling evaluations, "
             "empirical cell-pixel accumulators, `maskval_cells_{DS}.csv` cell rows and `maskval_bgresid_{DS}.csv` per-frame "
             "far-from-cell residuals, `decisions_{DS}.json`).")
    L.append("* QC figures: " + ", ".join(f"`{os.path.relpath(p, cfg['output_dir'])}`" for p in figs if p))
    L.append("\n## Caveats\n")
    L.append("* Downstream use: `04_extract_features` currently applies only the quantification-channel (fl_low) "
             "flat-field (`*_ff` features); the fl_mid / fl_high decisions are recorded for completeness and have no "
             "downstream effect.")
    L.append("* The flat-field describes the spatial illumination/detection profile only; it does not correct temporal drift of "
             "excitation power (not measurable independently of medium autofluorescence decay in empty wells).")
    L.append("* The cell-pixel reference is mask-free (threshold on background-subtracted intensity), so dim cell pixels at the "
             "dim image periphery are more often excluded; this biases the empirical profile towards flatness (it underestimates "
             "the edge fall-off). fl_high is excluded from cell-based estimation because of saturation (clipping would flatten it).")
    L.append("* Validation statistics are shape-based (Pearson r). The amplitude (depth of the edge fall-off) is less certain: "
             "the mask-free cell-pixel reference is biased flat (amp slope < 1 expected even for a correct profile), and the "
             "mask-based check is noisy (clonal colonies, cell-to-cell expression differences, few wells). A residual "
             "illumination error of the order of the differences between the candidate profiles (see the radial panels) "
             "remains in `*_ff` features at the image periphery; field-level summaries are dominated by the central area "
             "where all profiles agree within a few %.")
    L.append("* The flat-field is a multiplicative illumination model; it is applied after subtracting the background. It does "
             "not remove differences in focus or segmentation quality between the centre and the corners of the field.")
    L.append("* Fluorescence intensities are relative (camera counts); the background model is medium-only and does not include "
             "out-of-focus glow from neighbouring cells (the local annulus background in 04_extract_features handles that).")
    save_text(os.path.join(ctx.outdir, "preprocessing_report.md"), "\n".join(L) + "\n")


QC_FIGS = ("background_timecourse", "bg_residual", "empty_bg_maps", "flatfield_candidates", "flatfield_profiles",
           "flatfield_validation")


def stage_qc(ctx, datasets):
    """figures for the selected datasets; the report always covers every dataset whose outputs exist (so a
    single-dataset rerun does not drop the other dataset from the report)."""
    n_new = 0
    for ds in datasets:
        if not os.path.exists(prepro.path_timecourse(ctx.cfg, ds, base=ctx.outdir)):
            continue
        for fn in (fig_timecourse, fig_bg_residual, fig_bg_maps, fig_candidates, fig_profiles, fig_validation):
            try:
                n_new += fn(ctx, ds) is not None
            except Exception as e:
                ctx.lg.exception(f"[qc] {ds} {fn.__name__} failed: {e}")
    all_ds = [ds for ds in ctx.cfg["datasets"] if os.path.exists(prepro.path_timecourse(ctx.cfg, ds, base=ctx.outdir))]
    figs = [os.path.join(ctx.qcdir, f"{n}_{ds}.png") for ds in all_ds for n in QC_FIGS
            if os.path.exists(os.path.join(ctx.qcdir, f"{n}_{ds}.png"))]
    write_report(ctx, all_ds, figs)
    ctx.lg.info(f"[qc] wrote {n_new} figures + preprocessing_report.md (report covers {all_ds})")


# ============================================================ main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+", default=["GFP", "RFP"])
    ap.add_argument("--roles", nargs="+", default=None, help="subset of fl_low fl_mid fl_high")
    ap.add_argument("--wells", nargs="+", default=None, help="restrict wells (empty and empirical wells)")
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--timepoints", default=None, help="e.g. 0-20 or 0,5,10 (testing)")
    ap.add_argument("--stages", nargs="+", default=STAGES, choices=STAGES)
    ap.add_argument("--mask-wells", nargs="+", default=None, help="override preprocessing.mask_validation.wells")
    ap.add_argument("--empirical-stride", type=int, default=None, help="override preprocessing.empirical.timepoint_stride")
    ap.add_argument("--outdir", default=None, help="default OUTPUT_DIR/01_preprocessing (use a scratch dir for tests)")
    ap.add_argument("--qcdir", default=None, help="default OUTPUT_DIR/10_qc/preprocessing")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()
    args.timepoints = parse_tp_spec(args.timepoints)
    cfg = common.load_config(args.config)
    lg = common.get_logger(SCRIPT, cfg)
    ctx = Ctx(cfg, args, lg)
    lg.info(f"start: datasets={args.datasets} stages={args.stages} roles={ctx.roles()} wells={args.wells} "
            f"fields={args.fields} timepoints={args.timepoints} outdir={ctx.outdir} overwrite={args.overwrite}")
    t0 = time.time()
    for ds in args.datasets:
        if "bg" in args.stages:
            stage_bg(ctx, ds)
        if "harmony" in args.stages:
            stage_harmony(ctx, ds)
        if "empirical" in args.stages:
            stage_empirical(ctx, ds)
        if "maskval" in args.stages:
            stage_maskval(ctx, ds)
        if "decide" in args.stages:
            stage_decide(ctx, ds)
    if "qc" in args.stages:
        stage_qc(ctx, args.datasets)
    lg.info(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
