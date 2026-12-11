#!/usr/bin/env python
"""STEP 3/7 — single-cell segmentation of bright-field frames with Cellpose.

Run with the *segmentation* env (cellpose 3.1.1.2, torch MPS), i.e. the python of that environment:
  python 02_segment_cells.py --pilot
  python 02_segment_cells.py            # everything

Design
  * The Cellpose network runs on the Apple-GPU (MPS) in the main process with
    compute_masks=False; flows (dP, cellprob) are sent to N CPU worker processes
    that run cellpose.dynamics.compute_masks (the slow, CPU-friendly part).
    This is numerically the same algorithm as CellposeModel.eval(); masks can
    differ in a handful of boundary pixels between devices (float rounding).
  * One compressed (zlib) uint16 TIFF per (dataset, well, field, timepoint):
      02_segmentation/masks/{DS}/{well}/f{FF}/t{TTT}.tif
    Existing files are skipped -> the run is resumable.
  * Per-frame log: 02_segmentation/seg_log_{DS}.csv (appended).
  * Frames flagged frame_usable=False by 01_inventory (blank placeholders) are skipped.
Only the BF channel is used, so masks are independent of the fluorescence
(except in RFP, whose BF channel contains mScarlet bleed-through; see README).
"""
import os
import sys
import time
import argparse
import multiprocessing as mp

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

PILOT = {"GFP": ["B1", "B7", "B17", "B18", "B20", "B22"],
         "RFP": ["C1", "C7", "C17", "C18", "C20", "C22"]}
PILOT_FIELDS = [1, 5]


def mask_worker(in_q, out_q, seg_cfg, n_threads):
    import torch
    torch.set_num_threads(n_threads)
    from cellpose import dynamics
    import tifffile
    while True:
        item = in_q.get()
        if item is None:
            break
        key, path, dP, cellprob, meta = item
        t0 = time.time()
        try:
            out = dynamics.compute_masks(dP, cellprob, niter=200,
                                         cellprob_threshold=seg_cfg["cellprob_threshold"],
                                         flow_threshold=seg_cfg["flow_threshold"],
                                         min_size=seg_cfg["min_size_px"],
                                         max_size_fraction=seg_cfg["max_size_fraction"],
                                         device=torch.device("cpu"))
            masks = out[0] if isinstance(out, tuple) else out
            masks = masks.astype(np.uint16)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            tmp = path + ".tmp.tif"
            tifffile.imwrite(tmp, masks, compression=seg_cfg.get("mask_compression", "zlib"))
            os.replace(tmp, path)
            areas = np.bincount(masks.ravel())[1:]
            areas = areas[areas > 0]
            meta.update(status="ok", n_cells=int(len(areas)),
                        median_area_px=float(np.median(areas)) if len(areas) else np.nan,
                        confluency=float((masks > 0).mean()), mask_s=round(time.time() - t0, 3))
        except Exception as e:  # keep going; record failure
            meta.update(status=f"error:{type(e).__name__}:{e}", n_cells=-1, mask_s=round(time.time() - t0, 3))
        out_q.put(meta)


def build_worklist(cfg, datasets, wells, fields, tps, overwrite):
    import pandas as pd
    todo = []
    for ds in datasets:
        ft = common.load_frame_times(cfg, ds)
        ft = ft[ft.frame_usable]
        if wells:
            ft = ft[ft.well.isin(wells[ds] if isinstance(wells, dict) else wells)]
        if fields:
            ft = ft[ft.field.isin(fields)]
        if tps is not None:
            ft = ft[ft.timepoint.isin(tps)]
        ft = ft.sort_values(["row", "col", "field", "timepoint"])
        for r in ft.itertuples():
            mp_ = common.mask_path(cfg, ds, r.well, r.field, r.timepoint)
            if overwrite or not os.path.exists(mp_):
                todo.append((ds, r.well, int(r.field), int(r.timepoint), mp_))
    return todo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["GFP", "RFP"])
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    ap.add_argument("--timepoints", default=None, help="e.g. 0-20 or 0,5,10")
    ap.add_argument("--pilot", action="store_true", help="pilot wells/fields only")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--interleave", action="store_true",
                    help="process wells in GFP/RFP alternating order (B1, C1, B2, C2, ...) so both datasets progress together")
    ap.add_argument("--empty-well-fields", nargs="+", type=int, default=None,
                    help="for sample_role == empty_well ('None') segment only these fields (masks of empty wells are "
                         "only needed to verify that they are empty)")
    args = ap.parse_args()

    cfg = common.load_config()
    seg = cfg["segmentation"]
    log = common.get_logger("02_segment_cells", cfg)
    tps = None
    if args.timepoints:
        if "-" in args.timepoints:
            a, b = map(int, args.timepoints.split("-"))
            tps = list(range(a, b + 1))
        else:
            tps = [int(x) for x in args.timepoints.split(",")]
    wells, fields = args.wells, args.fields
    if args.pilot:
        wells, fields = PILOT, PILOT_FIELDS
    todo = build_worklist(cfg, args.datasets, wells, fields, tps, args.overwrite)
    if args.empty_well_fields:
        smp = common.load_samples(cfg)
        empty = set(zip(smp.dataset[smp.sample_role == "empty_well"], smp.well[smp.sample_role == "empty_well"]))
        todo = [t for t in todo if (t[0], t[1]) not in empty or t[2] in args.empty_well_fields]
    if args.interleave:
        # well rank within its dataset (column order), then dataset -> B1, C1, B2, C2, ...
        todo.sort(key=lambda t: (common.parse_well(t[1])[1], t[0], t[2], t[3]))
    if args.limit:
        todo = todo[: args.limit]
    log.info(f"{len(todo)} frames to segment (model={seg['model_type']}, diameter={seg['diameter_px']}, "
             f"flow_thr={seg['flow_threshold']}, cellprob_thr={seg['cellprob_threshold']})")
    if not todo:
        return

    import torch
    from cellpose import models, version as cp_version
    dev = torch.device(seg.get("device_net", "mps") if torch.backends.mps.is_available() else "cpu")
    model = models.CellposeModel(gpu=dev.type != "cpu", device=dev, model_type=seg["model_type"])
    log.info(f"cellpose {cp_version} torch {torch.__version__} device {dev}")

    ctx = mp.get_context("spawn")
    in_q, out_q = ctx.Queue(maxsize=2 * seg["mask_workers"]), ctx.Queue()
    workers = [ctx.Process(target=mask_worker, args=(in_q, out_q, seg, seg["mask_threads_per_worker"]), daemon=True)
               for _ in range(seg["mask_workers"])]
    for w in workers:
        w.start()

    import pandas as pd
    logs = {ds: common.out_path(cfg, "02_segmentation", f"seg_log_{ds}.csv") for ds in args.datasets}
    state = {"done": 0, "submitted": 0}
    t_start, pending = time.time(), []

    def flush():
        if not pending:
            return
        df = pd.DataFrame(pending)
        for ds_, g in df.groupby("dataset"):
            g.to_csv(logs[ds_], mode="a", header=not os.path.exists(logs[ds_]), index=False)
        pending.clear()

    def collect(block):
        """Move finished worker results into `pending`; block for at most one result."""
        import queue
        while True:
            try:
                m = out_q.get(timeout=900) if block else out_q.get_nowait()
            except queue.Empty:
                return
            state["done"] += 1
            pending.append(m)
            if len(pending) >= 50:
                flush()
            if block:
                return

    # prefetch BF images in a background thread (I/O overlaps with GPU inference)
    import threading
    import queue as _queue
    pre_q = _queue.Queue(maxsize=4)

    def prefetch():
        for (ds_, well_, field_, tp_, path_) in todo:
            bfp = common.raw_image_path(cfg, ds_, well_, field_, common.channel_id(cfg, ds_, "bf"), tp_)
            pre_q.put((bfp, common.read_raw(bfp)))
        pre_q.put(None)

    threading.Thread(target=prefetch, daemon=True).start()

    for i, (ds, well, field, tp, path) in enumerate(todo):
        t0 = time.time()
        bf_path, img = pre_q.get()
        sub = img[::4, ::4]  # summary stats on a 1/16 subsample (QC only)
        meta = dict(dataset=ds, well=well, field=field, timepoint=tp, bf_path=os.path.basename(bf_path),
                    bf_median=float(np.median(sub)), bf_p01=float(np.percentile(sub, 1)),
                    bf_p99=float(np.percentile(sub, 99)), bf_max=int(img.max()),
                    model=seg["model_type"], diameter=seg["diameter_px"],
                    flow_threshold=seg["flow_threshold"], cellprob_threshold=seg["cellprob_threshold"])
        if img.max() == 0:
            meta.update(status="blank_bf", n_cells=0)
            pending.append(meta)
            continue
        _, flows, _ = model.eval(img, channels=[0, 0], diameter=seg["diameter_px"],
                                 flow_threshold=seg["flow_threshold"], cellprob_threshold=seg["cellprob_threshold"],
                                 batch_size=seg["batch_size"], compute_masks=False)
        meta["net_s"] = round(time.time() - t0, 3)
        in_q.put(((ds, well, field, tp), path, flows[1].astype(np.float32), flows[2].astype(np.float32), meta))
        state["submitted"] += 1
        collect(block=False)
        if (i + 1) % 100 == 0:
            el = time.time() - t_start
            log.info(f"{i + 1}/{len(todo)} submitted, {state['done']} written, {el / (i + 1):.2f} s/frame, "
                     f"ETA {el / (i + 1) * (len(todo) - i - 1) / 3600:.2f} h")
    for _ in workers:
        in_q.put(None)
    while state["done"] < state["submitted"]:
        before = state["done"]
        collect(block=True)
        if state["done"] == before:  # a worker died / timed out
            log.error(f"timeout waiting for workers ({state['done']}/{state['submitted']})")
            break
    flush()
    for w in workers:
        w.join(timeout=60)
    done = state["done"]
    log.info(f"finished {done} frames in {(time.time() - t_start) / 3600:.2f} h")


if __name__ == "__main__":
    main()
