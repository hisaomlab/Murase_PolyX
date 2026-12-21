# FRAP analysis of Hsp70 foci in yeast

Scripts and processed data for the FRAP experiments in Figure SX of the paper cited in the README at the top of this repository. In these experiments, a point within Hsp70–mScarlet-I foci was photobleached in *S. cerevisiae* cells overexpressing EGFP or EGFP–Poly₁₀E ("PolyE"). The movies were acquired on an Olympus FV3000.

The scripts:

- read the FV3000 `.oir` movies directly;
- segment the cells with Cellpose;
- follow the bleached focus over time;
- measure the bleached spot, the whole cell and the background;
- normalise and test the recovery curves;
- draw the figure panels;
- measure the fluorescence density of the bleached focus before the bleach, and relate it to the recovery.

This folder also contains everything the scripts produced from the raw movies (`FRAP_analysis/`). The statistics and all figure panels can be reproduced from this folder alone. The raw movies (about 10 GB) are needed only to redo the segmentation and measurements.

## Contents

| Path | Contents |
|---|---|
| `frap/` | Analysis scripts (see "Reproducing the results") |
| `FRAP_analysis/traces/` | Per-frame intensities of each movie: bleached spot, whole cell, other cells, focus and background (one CSV per movie) |
| `FRAP_analysis/masks/` | Cellpose masks, bleach-spot mask and tracking shifts of each movie |
| `FRAP_analysis/qc/` | Segmentation and tracking overview of each movie |
| `FRAP_analysis/segmentation_summary.csv` | Segmentation, bleach position and timing of each movie |
| `FRAP_analysis/acquisition_times.csv` | Start time and focus position of each movie |
| `FRAP_analysis/bleach_qc.csv` | Bleach depth of each movie and whether it was analysed |
| `FRAP_analysis/panelA_frames/` | The raw mScarlet frames shown in panel A (two movies) |
| `FRAP_analysis/paper_style/` | Figure panels and result tables |
| `FRAP_analysis/movies/` | Movies of all analysed cells side by side |
| `FRAP_analysis/agg_density/` | Pre-bleach fluorescence density of the bleached focus and of the whole cell: per-cell values, statistics and figures; imaging settings of each movie; the pre-bleach frames used (`prebleach_frames/`) |
| `FRAP_analysis/density_recovery/` | Focus density against FRAP recovery: correlations per strain and for both strains together, sensitivity analyses and figures |

## Requirements

- Python 3.12. The analysis was run on macOS.
- The packages in `requirements.txt`. Install them with:

  ```bash
  pip install -r requirements.txt
  ```

  These are the versions used for the published analysis. `requirements-lock.txt` lists every installed package, including indirect dependencies.
- Cellpose 4 installs PyTorch and uses a GPU if one is available (on macOS through MPS). On first use, Cellpose downloads its `cpsam_v2` model (about 1.2 GB, internet access needed) to `~/.cellpose/models`. Cellpose is needed only when the analysis is rerun from the raw movies.
- The figures use Arial, with Liberation Sans or DejaVu Sans as fallbacks.
- `movies.py` is optional. It writes H.264 (`avc1`) video, which OpenCV supports on macOS but not on every system.

## Reproducing the results

### From this folder alone

Run these commands from this folder (`fig5/PolyE_HSP70_FRAP/`):

```bash
python frap/bleach_qc.py
python frap/paper_norm.py
python frap/paper_figures.py
python frap/agg_density.py
python frap/density_recovery.py
```

They rewrite `FRAP_analysis/bleach_qc.csv` and the tables and figures in `FRAP_analysis/paper_style/`, `FRAP_analysis/agg_density/` and `FRAP_analysis/density_recovery/` from the included traces, masks, panel-A frames, pre-bleach frames and imaging settings. `agg_density/prebleach_frames/` and `agg_density/imaging_settings.csv` are inputs and are not rewritten (they come from the raw movies, step 8 below). `density_recovery.py` takes about one minute.

### From the raw movies

The raw movies are available at [data repository, to be added].

- **File names:** the scripts expect one file per bleached cell, named `<group>_<number>_LSM.oir`, for example `EGFP_0001_LSM.oir` or `PolyE_0015_LSM.oir`. The group is taken from the part of the name before the first underscore.
- **Channels:** the scripts expect two fluorescence channels with the dye names saved by the FV3000 software: `EGFP` and `mScaretI3`. `mScaretI3` is the mScarlet channel; the name is spelled this way in the acquisition settings. The scripts also expect a transmitted-light channel without a dye name, which `oir_reader.py` labels `CH3_TD`.
- **Frames:** each movie contains 3 pre-bleach frames, a point stimulation (event `STI_Start`/`STI_End` in the file) and 867 post-bleach frames at 35.5-ms intervals.
- **Location:** put the movies in `raw_data/` next to `frap/`, or set the environment variable `FRAP_RAW_DIR` to the folder that holds them. All results are written to `FRAP_analysis/` (see `frap/paths.py`).

Then run the scripts from this folder, in this order:

| Step | Command | What it does | Output in `FRAP_analysis/` |
|---|---|---|---|
| 1 | `python frap/cache.py` | Reads each `.oir` movie (`oir_reader.py`) and stores the image stacks, time stamps and bleach point. Needs about 10 GB of disk space. | `cache/*.npz` (not included here) |
| 2 | `python frap/extract.py` | Segments cells and foci with Cellpose. Tracks the focus by phase cross-correlation. Measures the bleached spot, the whole cell, the other cells and the background in every frame. | `traces/`, `masks/`, `qc/`, `segmentation_summary.csv` |
| 3 | `python frap/acquisition_times.py` | Start time and focus position of each movie. | `acquisition_times.csv` |
| 4 | `python frap/bleach_qc.py` | Bleach depth of each cell. Cells with a depth below 50 % are excluded from the main analysis. | `bleach_qc.csv` |
| 5 | `python frap/paper_norm.py` | Normalisation, values at each time point, single-exponential fits, statistics and sensitivity analyses. | `paper_style/*.csv` |
| 6 | `python frap/paper_figures.py` | Figure panels (PNG, 300 dpi). | `paper_style/*.png`, `paper_style/representative_cells.json`, `panelA_frames/` |
| 7 | `python frap/movies.py` (optional) | Movie of all analysed cells side by side. | `movies/*.mp4` |
| 8 | `python frap/prebleach.py` | Reads each `.oir` movie and keeps the 3 pre-bleach frames of the mScarlet and EGFP channels and the detector, laser and scan settings. | `agg_density/prebleach_frames/`, `agg_density/imaging_settings.csv` |
| 9 | `python frap/agg_density.py` | Fluorescence density of the bleached focus and of the whole cell before the bleach, EGFP vs PolyE. | `agg_density/agg_density_*.csv`, `agg_density/*.png` |
| 10 | `python frap/density_recovery.py` | Focus density against FRAP recovery. | `density_recovery/*.csv`, `density_recovery/*.png` |

Steps 1 and 2 take the longest.

- **Inputs of each step:**
  - Step 2 lists the movies in the raw folder and reads any that are not cached yet.
  - Step 4 uses only `traces/`.
  - Step 5 uses `traces/`, `segmentation_summary.csv`, `acquisition_times.csv` and `bleach_qc.csv`.
  - Step 6 reads the two movies shown in panel A from the raw folder if it is there, and otherwise from `panelA_frames/`.
  - Step 9 uses `agg_density/prebleach_frames/`, `agg_density/imaging_settings.csv`, `masks/`, `traces/`, `bleach_qc.csv`, `acquisition_times.csv` and `paper_style/paper_style_per_cell.csv`; it stops if a recorded detector, laser or scan setting differs between movies or is missing for some.
  - Step 10 uses `traces/`, `bleach_qc.csv` and the per-cell table of step 9.
- **Check of the included files:** with the package versions in `requirements-lock.txt` on macOS, running all steps on the raw movies reproduces every file in `FRAP_analysis/` exactly.
- **Choosing the cells in panel A:** `python frap/paper_figures.py --preview EGFP_0003 PolyE_0012 ...` draws candidate cells for panel A side by side. It was used to choose the two cells shown.

## Methods in brief

The normalisation and the figure layout follow Namba & Moriya (2024) *J. Cell Sci.* 137, jcs261977, Fig. 4B/C. Script and file names starting with `paper` refer to this style. In the code and the output columns, `rfp` is the mScarlet channel, and "aggregate" or `agg` is the Hsp70 focus.

- **Regions:**
  - The bleached spot is a circle of 4 px (0.34 µm) radius centred on the stimulation point. It is moved with the focus.
  - The whole cell is the Cellpose mask of the bleached cell.
  - The background is the median of the pixels more than 5 px away from any Cellpose cell, taken in every frame.
  - The bleached focus is the Cellpose mask of the Hsp70 focus at, or within 4 px of, the stimulation point, segmented on the pre-bleach frames (touching fragments of one focus are merged; `extract.py`).
- **Normalisation:**
  - Double normalisation: F = (I_spot / I_spot,pre) / (I_cell / I_cell,pre), using background-subtracted intensities and the mean of the 3 pre-bleach frames. This corrects for the fluorescence removed by the bleach and for photobleaching during imaging.
  - Relative fluorescence = 100 × (F − F₀) / (F_pre − F₀). F₀ is F in the first post-bleach image, and F_pre is the mean of F over the 3 pre-bleach frames.
  - `paper_norm.py` also writes an uncorrected version, without the division by the whole cell.
- **Time:**
  - Time 0 is the first post-bleach image. This image was acquired 4.48 s after the bleach: the acquisition protocol left 9.0 s between the last pre-bleach and the first post-bleach image, and the bleach falls in the middle of that interval.
  - In the curve figure the 9.0-s interval is drawn as one frame interval.
- **Exclusion:** cells whose bleached spot kept more than 50 % of its pre-bleach fluorescence in the first post-bleach image were excluded from the main analysis (`MIN_DEPTH` in `bleach_qc.py`). The sensitivity table and `figS_bleach_depth.png` also show the excluded cells.
- **Time points:** the values at 5, 10, …, 30 s are means over 0.5 s around each time point.
- **Statistics:** EGFP and PolyE cells are compared at each time point by two-sided Mann–Whitney U-tests. The P values are adjusted across the six time points by the Benjamini–Hochberg procedure.
- **Focus density** (`agg_density.py`):
  - Focus density = mean mScarlet intensity in the mask of the bleached focus minus the background, in the mean of the 3 pre-bleach frames. The focus mask, the cell mask and the background are those described under Regions.
  - Whole-cell level = mean mScarlet intensity in the cell mask minus the background; it includes the focus.
  - Focus / whole cell = focus density divided by the whole-cell level.
  - All movies were acquired with the same detector, laser and scan settings (`imaging_settings.csv`), so the intensities can be compared between cells.
  - Saturation: the data are 10-bit and each frame combines 5 scans. Focus pixels reached the maximum (1023) in 3 EGFP movies (2 of them among the analysed cells), and in 4 analysed EGFP foci more than 10 % of the pixels were ≥ 900 (`sat_px`, `near_sat_frac` in `agg_density_per_cell.csv`). Saturation can only lower the EGFP values; `agg_density_sensitivity.csv` repeats the comparison without these cells.
  - EGFP and PolyE are compared by two-sided Mann–Whitney U-tests on the 31 cells kept in the FRAP analysis (bleach depth ≥ 50 %; 16 EGFP, 15 PolyE). `fig_focus_cell.png` shows the unadjusted P values. The script also writes further measures and sensitivity analyses (described in its docstring).
- **Focus density and recovery** (`density_recovery.py`, exploratory):
  - Spearman's rank correlation between focus density and the relative fluorescence at 5, 10, …, 30 s, for each strain and for both strains together (31 cells).
  - P values from permutations. For both strains together, they are also adjusted across the six time points (Benjamini–Hochberg; `q_bh_timepoints` in `pooled_correlations.csv`); per strain, across all 64 pairs of measures in `correlations.csv` (`q_bh_within_group`). 95 % confidence intervals by bootstrap, with cells resampled within each strain.
  - `figS_dr_scatter_pooled.png` shows Spearman's ρ and the unadjusted permutation P for all 31 cells; the adjusted values and the strain-adjusted correlation are in `pooled_correlations.csv`.
  - Strain-adjusted correlation: the ranks are centred within each strain before correlating (a partial Spearman correlation controlling for strain). PolyE foci have both lower density and lower recovery, so the correlation over both strains also reflects the difference between the strains; the strain-adjusted correlation does not.
- **Design:** each strain was imaged on its own slide, EGFP first. Differences between the strains therefore cannot be separated from differences between slides or imaging times.

## Output files used in Figure SX

| Figure panel | File in `FRAP_analysis/paper_style/` |
|---|---|
| A (images) | `fig_FRAP_A_paper_style.png` |
| B (recovery curves) | `fig_FRAP_B_paper_style.png` |
| C (time points, statistics) | `fig_quant_paper_style.png` |
| Numbers and P values | `paper_style_summary.csv`, `paper_style_per_cell.csv` |

The other files in `paper_style/` are supplementary checks:

- `figS_uncorrected_paper_style.png`: curves without photobleaching correction.
- `figS_time_confound.png`: recovery against acquisition time.
- `figS_bleach_depth.png`: bleach depth of each cell.
- `paper_style_sensitivity.csv`: results under alternative analysis choices.

## Output files of the focus-density analyses

| Figure | File | Numbers |
|---|---|---|
| Focus density, whole-cell level and focus / whole cell | `FRAP_analysis/agg_density/fig_focus_cell.png` | `agg_density_summary.csv` (rows `density`, `cell_level`, `focus_to_cell`), `agg_density_per_cell.csv` |
| Focus density against recovery at 5–30 s, both strains together | `FRAP_analysis/density_recovery/figS_dr_scatter_pooled.png` | `pooled_correlations.csv` |

The other tables and figures in `agg_density/` and `density_recovery/` are further measures and sensitivity analyses (see the docstrings of the two scripts). `agg_density/prebleach_frames/` and `agg_density/imaging_settings.csv` are the inputs taken from the raw movies.

## Citation and license

See the README at the top of this repository for the citation. The code is distributed under the MIT License of this repository (`LICENSE.txt` at the top).
