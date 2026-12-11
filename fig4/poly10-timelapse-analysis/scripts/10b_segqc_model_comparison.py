#!/usr/bin/env python
"""10b — requested custom Cellpose model (SC_100) vs the pipeline model (cyto3).

Run with the *segmentation* env (cellpose 3.1.1.2, torch MPS), as ONE short process
(the Apple GPU is shared with 02_segment_cells.py), i.e. the python of that environment:
  python 10b_segqc_model_comparison.py [--overwrite]

For each frame in cfg['segqc']['model_comparison']['frames'] the BF channel is
segmented with
  * cyto3      : model/diameter/flow/cellprob exactly as cfg['segmentation'] (the pipeline setting)
  * SC100_d30  : CellposeModel(pretrained_model=cfg['segmentation']['requested_custom_model'],
                 gpu=True, device=mps), flow_threshold/cellprob from cfg (original CLI values 0.1 / 0),
                 diameter 30 (rescale = diam_mean/30 = 1.0)
  * SC100_dNone: same, diameter=None -> cellpose 3 uses the model's stored diam_labels
                 (rescale = diam_mean/diam_labels)
  * sensitivity runs (cfg model_comparison.sensitivity_diameters / sensitivity_flow_thresholds):
    SC100_d15 (image upscaled 2x: tests a pure training-scale mismatch) and SC100_d30_flow0.4
Outputs (read by 10_segmentation_qc.py, which draws the comparison figure):
  10_qc/segmentation/model_comparison/{DS}_{well}_f{FF}_t{TTT}__{run}.tif   uint16 label masks
  10_qc/segmentation/model_comparison/model_comparison_counts.csv
  10_qc/segmentation/model_comparison/model_info.json   (cellpose/torch versions, diam_mean/diam_labels,
                                                       whether the cellpose-3 CLI accepts --net_avg)
Note: the original cellpose-2 CLI run used --net_avg. That option averaged the 4 networks of a
*built-in* model (e.g. cyto_0..3) and had no effect for a single custom model; it no longer exists in
cellpose 3 (argparse rejects it), so it is not part of this comparison.
"""
import os
import sys
import json
import time
import argparse
import subprocess

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402

SCRIPT = "10b_segqc_model_comparison"


def frame_key(ds, well, field, tp):
    return f"{ds}_{well}_f{int(field):02d}_t{int(tp):03d}"


def check_net_avg_cli():
    """Ask the cellpose-3 CLI parser whether --net_avg exists (argparse exits before any model/GUI loads)."""
    try:
        r = subprocess.run([sys.executable, "-m", "cellpose", "--dir", "/nonexistent_dir_for_argparse_check",
                            "--net_avg"], capture_output=True, text=True, timeout=120)
        msg = (r.stderr or r.stdout).strip().splitlines()
        return {"returncode": r.returncode, "message": msg[-1] if msg else ""}
    except Exception as e:  # pragma: no cover
        return {"returncode": None, "message": f"check failed: {e}"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--datasets", nargs="+", default=None, help="restrict configured frames to these datasets")
    ap.add_argument("--wells", nargs="+", default=None)
    ap.add_argument("--fields", nargs="+", type=int, default=None)
    args = ap.parse_args()

    cfg = common.load_config()
    seg, mc = cfg["segmentation"], cfg["segqc"]["model_comparison"]
    log = common.get_logger(SCRIPT, cfg)
    out_dir = common.out_path(cfg, "10_qc", "segmentation", "model_comparison")
    frames = [tuple(f) for f in mc["frames"]]
    if args.datasets:
        frames = [f for f in frames if f[0] in args.datasets]
    if args.wells:
        frames = [f for f in frames if f[1] in args.wells]
    if args.fields:
        frames = [f for f in frames if int(f[2]) in args.fields]

    runs = [("cyto3", {"model_type": seg["model_type"]},
             {"diameter": seg["diameter_px"], "flow_threshold": seg["flow_threshold"],
              "cellprob_threshold": seg["cellprob_threshold"]})]
    for d in mc["custom_diameters"]:
        runs.append((f"SC100_d{'None' if d is None else int(d)}", {"pretrained_model": seg["requested_custom_model"]},
                     {"diameter": d, "flow_threshold": mc["custom_flow_threshold"],
                      "cellprob_threshold": mc["custom_cellprob_threshold"]}))
    for d in mc.get("sensitivity_diameters", []) or []:  # pure scale mismatch? (upsampled image, original CLI thresholds)
        runs.append((f"SC100_d{int(d)}", {"pretrained_model": seg["requested_custom_model"]},
                     {"diameter": float(d), "flow_threshold": mc["custom_flow_threshold"],
                      "cellprob_threshold": mc["custom_cellprob_threshold"]}))
    for ft_ in mc.get("sensitivity_flow_thresholds", []) or []:  # is the failure the model or the strict threshold?
        runs.append((f"SC100_d30_flow{ft_:g}", {"pretrained_model": seg["requested_custom_model"]},
                     {"diameter": 30, "flow_threshold": float(ft_),
                      "cellprob_threshold": mc["custom_cellprob_threshold"]}))

    todo = [(f, r) for r in runs for f in frames
            if args.overwrite or not os.path.exists(os.path.join(out_dir, f"{frame_key(*f)}__{r[0]}.tif"))]
    counts_p = os.path.join(out_dir, "model_comparison_counts.csv")
    log.info(f"{len(todo)} (frame, model) evaluations to run")
    if not todo:
        return

    net_avg = check_net_avg_cli()  # run before torch is imported here -> only one heavy process at a time
    import torch
    import tifffile
    import pandas as pd
    from cellpose import models, version as cp_version
    dev = torch.device("mps") if torch.backends.mps.is_available() else torch.device("cpu")
    info = {"cellpose": str(cp_version), "torch": torch.__version__, "device": str(dev),
            "net_avg_cli_check": net_avg, "models": {}}
    rows = []
    if os.path.exists(counts_p) and not args.overwrite:
        rows = pd.read_csv(counts_p).to_dict("records")
    imgs = {}
    for run_name, init_kw, eval_kw in runs:
        work = [f for (f, r) in todo if r[0] == run_name]
        if not work:
            continue
        model = models.CellposeModel(gpu=dev.type != "cpu", device=dev, **init_kw)
        info["models"][run_name] = {"init": {k: str(v) for k, v in init_kw.items()},
                                    "eval": {k: (None if v is None else float(v)) for k, v in eval_kw.items()},
                                    "diam_mean": float(model.diam_mean),
                                    "diam_labels": float(getattr(model, "diam_labels", np.nan))}
        for f in work:
            ds, well, field, tp = f
            if f not in imgs:
                imgs[f] = common.read_channel(cfg, ds, well, int(field), "bf", int(tp))
            t0 = time.time()
            masks, _, _ = model.eval(imgs[f], channels=[0, 0], batch_size=mc["batch_size"],
                                     min_size=seg["min_size_px"], max_size_fraction=seg["max_size_fraction"],
                                     **eval_kw)
            dt = time.time() - t0
            masks = masks.astype(np.uint16)
            p = os.path.join(out_dir, f"{frame_key(*f)}__{run_name}.tif")
            tmp = p + ".tmp.tif"
            tifffile.imwrite(tmp, masks, compression="zlib")
            os.replace(tmp, p)
            a = np.bincount(masks.ravel())[1:]
            a = a[a > 0]
            rows = [r for r in rows if not (r["frame"] == frame_key(*f) and r["run"] == run_name)]
            rows.append(dict(frame=frame_key(*f), dataset=ds, well=well, field=int(field), timepoint=int(tp),
                             run=run_name, diameter=eval_kw["diameter"], flow_threshold=eval_kw["flow_threshold"],
                             cellprob_threshold=eval_kw["cellprob_threshold"], n_cells=int(len(a)),
                             median_area_px=float(np.median(a)) if len(a) else np.nan,
                             confluency=float((masks > 0).mean()), runtime_s=round(dt, 2)))
            log.info(f"{frame_key(*f)} {run_name}: {len(a)} objects, {dt:.1f} s")
        del model
        if dev.type == "mps":
            torch.mps.empty_cache()
    df = pd.DataFrame(rows).sort_values(["dataset", "well", "field", "timepoint", "run"])
    df.to_csv(counts_p + ".tmp", index=False)
    os.replace(counts_p + ".tmp", counts_p)
    ip = os.path.join(out_dir, "model_info.json")
    if os.path.exists(ip) and not args.overwrite:
        old = json.load(open(ip))
        old.get("models", {}).update(info["models"])
        info["models"] = old.get("models", info["models"])
    with open(ip + ".tmp", "w") as fh:
        json.dump(info, fh, indent=2)
    os.replace(ip + ".tmp", ip)
    log.info(f"wrote {counts_p}")


if __name__ == "__main__":
    main()
