# Focus-detector sensitivity study (DoG re-tuning)

These are the supplementary analyses used to choose and validate the primary focus (punctum) detector
parameters, the `foci.dog` block in `config/config.yaml`. The scripts are not part of `run_pipeline.py`.
They need the outputs of the main pipeline up to step 05: the per-cell calls in `05_aggregation/calls/`,
the per-cell features in `04_single_cell_features/`, the masks, and the raw images. Run every script
with the **analysis environment**.

Each script reads `config/config.yaml` through `scripts/common.py`. All results are written to
`<output_dir>/05_aggregation/sensitivity_2026-10/`.

Fluorescence alone cannot prove physical aggregation, so the code uses the terms puncta / foci /
aggregation-like.

| Order | Script | Purpose | Main outputs (under `sensitivity_2026-10/`) |
|---|---|---|---|
| 1 | `06b_foci_sensitivity.py --stage sample` and `--stage sheets` | Stratified sample of 480 call-eligible cells (240 per dataset). Writes blind annotation sheets with no sample, well or detection information. | `annotation_sheets/`, `hidden/cell_key.parquet` |
| 2 | (manual) | Two annotators score every cell independently and blind (0 diffuse / 1 punctum / 2 unsure). | `labels_annotator_A.csv`, `labels_annotator_B.csv` (not distributed) |
| 3 | `06b_foci_sensitivity.py --stage extract`, `diagnose`, `sweep`, `verify` | Extracts candidate foci regions for response variants (channel × DoG surround × region fraction). Evaluates the 1,152-set default filter grid post hoc on the FP-control and spike-in frames. Checks the post-hoc engine against `foci.detect()`. | `hidden/extract/`, `hidden/sweep_*.parquet`, `hidden/verify_posthoc.csv` |
| 4 | `06c_select.py` | Extended grid (8,640 sets). Visual recall and false-positive rate against the consensus labels, FP-control rates per expression bin, and spike-in recall. Applies the documented selection rule. | `selection/labels_merged.csv`, `agreement.txt`, `tradeoff_*.csv`, `chosen_set.json` |
| 5 | `06d_galleries.py` | Before / after overlay galleries for the chosen set. Re-checks `foci.detect()` against the sweep engine. | `selection/galleries/` |
| 6 | `verify/v1_heldout.py counts` and `verify/v1_heldout.py render` | Independent check on **held-out fields** (fields not used for tuning). Compares production values, `foci.detect()` with the previous and the new parameters, and an independent re-implementation of the selection rule. Renders a visual sample. | `verify/heldout_cells.parquet`, `verify/pages/`, `verify/visual_sample.csv` |
| 7 | `verify/v3_rates.py` | Held-out FP-control, Vector and aggregation-prone-well rates, compared with the tuning fields. | `verify/heldout_rates.csv`, `heldout_fp_bins.csv`, `heldout_well_rates.csv` |
| 8 | `verify/v4_alts.py` | Held-out rates for the chosen set and its nearest feasible alternatives. | `verify/heldout_alts*.{parquet,csv}` |
| 9 | `verify/v5_heldout_grid.py` | Held-out per-bin FP-control rates for every fl_low set that was feasible on the tuning fields. | `verify/heldout_grid.csv` |

Example:

```bash
cd studies/foci_sensitivity
python 06b_foci_sensitivity.py --stage sample
python 06b_foci_sensitivity.py --stage sheets
# ... annotators fill in the labels ...
python 06b_foci_sensitivity.py --stage extract --workers 2
python 06b_foci_sensitivity.py --stage diagnose
python 06b_foci_sensitivity.py --stage sweep
python 06b_foci_sensitivity.py --stage verify
python 06c_select.py
python 06d_galleries.py
python verify/v1_heldout.py counts --workers 2
python verify/v1_heldout.py render
python verify/v3_rates.py
python verify/v4_alts.py
python verify/v5_heldout_grid.py
```

Notes:

* The study design is fixed by constants at the top of each script: random seeds, wells, fields, sample
  sizes and the parameter grids. These are study-specific and intentionally not in `config/config.yaml`.
  The wells refer to this experiment's plate layout.
* `06c_select.py`, `06d_galleries.py` and the `verify/` scripts load `06b_foci_sensitivity.py` (and
  `v1_heldout.py`) by file path, so keep the folder structure.
* The parameters selected by this study are the `foci.dog` block of the config. The previous set is kept
  as `foci.dog_previous`.
