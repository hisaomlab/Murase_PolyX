# Figure SX: panel to pipeline output map

Figure SX shows the **GFP dataset only** (moxGFP–Poly₁₀X, plate row B, wells B1–B24). The RFP
(mScarlet-I) dataset goes through the same pipeline but is not part of Figure SX.

All paths below are relative to `output_dir` in `config/config.yaml`. `{DS}` = `GFP` for Figure SX.
The panels were assembled from the figures written by `scripts/08_make_figures.py`. That script only
plots the tables produced by steps 05–07. It introduces no new definitions.

## Panel overview

| Panel | Title in Figure SX | Pipeline figure (08_figures/) | Source table (column) | Producing script(s) |
|---|---|---|---|---|
| A | Schematic | none (drawn by hand) | none | none |
| B | Fluorescence intensity | `fig_C_fluorescence_GFP.png` | `07_summary/sample_time_summary.csv`, subset `primary`: `mean_bc_median`, `mean_bc_q25` / `mean_bc_q75`, `mean_bc_median_ci_lo` / `_ci_hi` | 04 → 05 → 07 → 08 (`fig_C`) |
| C | Cells with aggregate-like foci | `fig_E_fraction_positive_GFP.png`, **upper block** (puncta-positive) | `07_summary/sample_time_summary.csv`, subset `primary`: `frac_puncta_positive`, `frac_puncta_positive_ci_lo` / `_ci_hi` | 04 (`foci.py`, DoG) → 05 → 07 → 08 (`fig_E`) |
| D | Cell area | `fig_F_area_GFP.png` | `06_morphology/morphology_time_course.csv`, subset `analysis_grade`: `area_um2_median`, `area_um2_q25` / `_q75`, `area_um2_ci_lo` / `_ci_hi` | 04 → 06 → 08 (`fig_morph`) |
| E | Morphologically abnormal cells | `fig_G_elongation_GFP.png`, **lower block** (fraction elongated) | `06_morphology/morphology_time_course.csv`, subset `analysis_grade`: `frac_elongated`, `frac_elongated_ci_lo` / `_ci_hi` | 04 → 06 → 08 (`fig_elong`) |
| F | Heatmaps (4 columns) | `fig_J_heatmap_GFP_relabel.png` | columns 1–2 from `sample_time_summary.csv` (`mean_bc_median` → z-score, `frac_puncta_positive`); columns 3–4 from `morphology_time_course.csv` (`area_um2_median`, `frac_elongated`) | 05 / 06 / 07 → 08 (`fig_J`, config `figures.fig_J_alt_orders`, suffix `relabel`) |
| B–F | Red dashed line / red tick ("end of reliable window") | same figures | `10_qc/segmentation/frame_reliability_GFP.csv` (latest-ending field of each well) | 10 (`--reliability-only`) → 08 |

Step numbers: 01 `01_inventory.py`, 01b `01b_preprocess_background.py`, 02 `02_segment_cells.py`,
03 `03_track_cells.py`, 04 `04_extract_features.py`, 05 `05_aggregation_analysis.py`,
06 `06_morphology_analysis.py`, 07 `07_time_series_analysis.py`, 08 `08_make_figures.py`,
10 `10_segmentation_qc.py`.

## Data flow common to every panel

1. `01_inventory.py` parses `Images/Index.idx.xml` and writes the frame table with per-frame acquisition
   times, `00_inventory/frame_times_GFP.csv`. All-zero placeholder TIFFs that are missing from the XML are
   marked `frame_usable = False` and handled as gaps.
2. `01b_preprocess_background.py` builds the empty-well background model (wells with Sample `None`).
   Step 04 uses it only as a fallback background.
3. `02_segment_cells.py` runs Cellpose `cyto3` on the bright-field channel (GFP ch3) and writes one label
   mask per frame to `02_segmentation/masks/`.
4. `10_segmentation_qc.py --reliability-only` determines the latched **reliable segmentation window** for
   each well-field (config `segqc.window_*`).
5. `03_track_cells.py` links cells over time and attaches `in_reliable_window` to every cell-frame.
6. `04_extract_features.py` measures each cell in each frame: morphology from the mask, background-corrected
   fluorescence `mean_bc` on the fl_low channel (GFP ch1), and foci with the primary DoG detector in
   `foci.py`.
7. `05_aggregation_analysis.py` writes the per-cell calls to `05_aggregation/calls/`:
   * `analysis_grade`: segmentation QC ok, not saturated, inside the reliable window.
   * `is_expressing`: `mean_bc` above the Vector 99th percentile for the same 1-h bin.
   * `call_eligible`: both of the above.
   * `puncta_positive`: n_foci ≥ 1.
8. `06_morphology_analysis.py` and `07_time_series_analysis.py` summarise the cells per sample and 1-h time
   bin, with field-cluster bootstrap 95 % CIs (`analysis.n_boot`, `analysis.bootstrap_seed`).
9. `08_make_figures.py` draws the figures.

## Which cells each panel uses

| Panel(s) | Poly₁₀X and moxGFP alone (FP) | Vector |
|---|---|---|
| B, C, F columns 1–2 | call-eligible cell-frames (analysis-grade AND expressing) | all analysis-grade cell-frames (autofluorescence reference) |
| D, E, F columns 3–4 | all analysis-grade cell-frames (expressing or not) | all analysis-grade cell-frames |

## Key definitions and parameters (config keys)

* **Fluorescence intensity (B, F1)**: per-cell `mean_bc` is the mean fl_low intensity in the mask minus the
  local background. The local background is the median of an annulus 3–12 px from the cell
  (`background.*`, `features.*`), with fallbacks recorded in `bg_source`. No flat-field or bleaching
  correction is applied. The panel plots the median per 1-h bin (`analysis.time_bin_h`) on a log axis,
  with values floored at 1 count (`figures.fluor_floor_counts`).
* **Aggregate-like foci (C, F2)**: fraction of cells with at least one focus found by the DoG detector
  (`foci.primary_method: dog`, parameters `foci.common` + `foci.dog`, `aggregation_analysis.puncta_min_foci: 1`).
  This is *not* the pipeline's separate `aggregation_like` call (aggregation_index above the FP-control
  99th percentile), which Figure SX does not show.
* **Cell area (D, F3)**: `area_um2` = mask pixel count × `pixel_size_um`². The panel plots the median per bin.
* **Morphologically abnormal (E, F4)**: elongation ratio (`aspect_ratio` = major / minor axis of the
  moment-equivalent ellipse) ≥ `analysis.elongated_aspect_ratio` (1.5).
* **Bands (B–E)**: B and D show the median, the IQR (grey) and the 95 % CI of the median (line colour).
  C and E show the fraction with its 95 % CI. All CIs are field-cluster bootstrap CIs (technical, within one
  well). Bins with fewer than 20 cell-frames are not drawn
  (`timeseries_analysis.min_cells_per_time_bin`, `morphology_analysis.time_course_min_cells`,
  `figures.drop_low_n`).
* **Reference lines (B–E)**: moxGFP alone (FP, well B18) and Vector (B20) appear in every panel
  (`figures.reference_samples`).
* **Heatmap (F)**:
  * Row order and labels come from `figures.sample_order` and `figures.fig_J_alt_orders` (suffix
    `relabel`): Δ = FP (moxGFP alone), the residue letter for each Poly₁₀X, φ = Vector.
  * Column 1 is the z-score of log₁₀(median `mean_bc`). The mean and SD are taken over all Poly₁₀X + FP
    entries of the dataset, and the colour limits are fixed at ±2.5.
  * The colour limits of columns 2–4 are shared with the RFP figure (2nd–98th percentiles pooled over both
    datasets).
  * Light grey = no data. Darker grey = not applicable (Vector row, foci column).
* **End of reliable window (red)**: last in-window frame of the well's latest-ending field. The line is not
  drawn when the window reaches the end of imaging. A segmented frame fails the window when any of these
  holds:
  * mask confluency > `segqc.window_confluency_flag` (0.65);
  * unsegmented bright-field texture > `segqc.window_max_unseg_texture_frac` (0.10);
  * object count drops by more than `segqc.count_drop_fraction` (15 %).

  The window ends at the first failing frame for which at least 2 of 3 consecutive frames fail
  (`segqc.window_persist_k/w`).

## Regenerating the Figure SX source figures

```bash
cd scripts
python 08_make_figures.py --figures C E F G J --overwrite   # analysis environment
```

This regenerates the figure files listed above for both datasets, together with the other versions of
figures G and J. It requires the outputs of steps 01–07 and 10.

## Validation studies behind the focus detector (not plotted in Figure SX)

* `studies/foci_sensitivity/`: sensitivity re-tuning of the DoG parameters, with blind visual annotation by
  two annotators, a parameter sweep and checks on held-out fields. The result is the `foci.dog` block of
  the config.
* `studies/polyY_check/`: blind visual audit and quantitative profile of Poly₁₀Y.
