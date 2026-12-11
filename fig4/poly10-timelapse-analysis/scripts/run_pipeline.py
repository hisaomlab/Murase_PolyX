#!/usr/bin/env python
"""Run the whole Poly10 pipeline (or selected steps) in the right conda environment.

  python run_pipeline.py --list                 # show steps
  python run_pipeline.py --skip foci_study      # everything (idempotent: finished outputs are skipped);
                                                #  foci_study needs 06_detect_foci.py to have been run first
  python run_pipeline.py --from tracking        # resume from a step
  python run_pipeline.py --steps features merge # only these steps
  python run_pipeline.py --dry-run

Every step script is itself resumable/idempotent, so re-running after an interruption only
computes what is missing. Environments (config.yaml `envs`): the segmentation step uses the
cellpose env, all others the analysis env. Logs: logs/run_pipeline.log + each script's own log.
"""
import os
import sys
import time
import argparse
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: E402

# (name, script, args, env, description)
STEPS = [
    ("inventory", "01_inventory.py", [], "analysis", "parse Harmony XML, file audit, frame times"),
    ("preprocess", "01b_preprocess_background.py", [], "analysis", "empty-well background, flat-field"),
    ("segment", "02_segment_cells.py", ["--interleave", "--empty-well-fields", "1", "5"], "segmentation",
     "cellpose cyto3 on bright-field (GPU/MPS); longest step (~15 h on an M2)"),
    ("segqc_reliability", "10_segmentation_qc.py", ["--reliability-only", "--workers", "4"], "analysis",
     "per-frame segmentation reliability + latched reliable window (all well-fields)"),
    ("tracking", "03_track_cells.py", ["--datasets", "GFP", "RFP", "--workers", "2"], "analysis",
     "IoU/Hungarian tracking with drift correction, split/bud events"),
    ("features", "04_extract_features.py", ["--workers", "3"], "analysis",
     "single-cell morphology, fluorescence, heterogeneity, foci"),
    ("merge", "04_extract_features.py", ["--merge-only"], "analysis",
     "single_cell_frame_features.parquet (+ sample names, tracking columns)"),
    ("foci_study", "06_detect_foci.py", ["--stage", "report"], "analysis",
     "pilot foci method comparison report (study stages are run separately, see README)"),
    ("aggregation", "05_aggregation_analysis.py", [], "analysis",
     "control-based aggregation-like calls, proxy robustness, onsets, expression dependence"),
    ("morphology", "06_morphology_analysis.py", [], "analysis", "morphology time courses, growth, budding"),
    ("timeseries", "07_time_series_analysis.py", [], "analysis",
     "track summaries, event ordering, lags, sample(-time) summaries"),
    ("figures", "08_make_figures.py", [], "analysis", "figures A-L"),
    ("movies", "09_make_movies.py", [], "analysis", "QC movies"),
    ("digest", "11_report_digest.py", [], "analysis", "numbers quoted in analysis_report.md -> 07_summary/report_digest.md"),
    ("segqc_report", "10_segmentation_qc.py", ["--workers", "4"], "analysis",
     "full segmentation QC report (sampled overlays)"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", nargs="+", default=None)
    ap.add_argument("--from", dest="from_step", default=None)
    ap.add_argument("--skip", nargs="+", default=[])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--keep-going", action="store_true", help="continue with later steps if one fails")
    args = ap.parse_args()
    cfg = common.load_config()
    log = common.get_logger("run_pipeline", cfg)
    names = [s[0] for s in STEPS]
    if args.list:
        for n, sc, a, env, d in STEPS:
            print(f"{n:18s} {sc:32s} [{env}] {d}")
        return
    sel = names
    if args.from_step:
        sel = names[names.index(args.from_step):]
    if args.steps:
        bad = [s for s in args.steps if s not in names]
        if bad:
            sys.exit(f"unknown steps {bad}; use --list")
        sel = [n for n in names if n in args.steps]
    sel = [n for n in sel if n not in args.skip]
    py = {"analysis": cfg["envs"]["analysis_python"], "segmentation": cfg["envs"]["segmentation_python"]}
    for n, sc, a, env, d in STEPS:
        if n not in sel:
            continue
        path = os.path.join(HERE, sc)
        cmd = [py[env], path] + a
        if not os.path.exists(path):
            log.warning(f"[{n}] {sc} not found - skipped")
            continue
        log.info(f"[{n}] {d}\n    $ {' '.join(cmd)}")
        if args.dry_run:
            continue
        t0 = time.time()
        r = subprocess.run(cmd, cwd=HERE)
        log.info(f"[{n}] exit {r.returncode} after {(time.time() - t0) / 60:.1f} min")
        if r.returncode != 0 and not args.keep_going:
            sys.exit(f"step {n} failed (exit {r.returncode}); fix and re-run with --from {n}")


if __name__ == "__main__":
    main()
