# FRAP analysis of Hsp70 foci in yeast

Scripts and processed data for the FRAP experiments in Figure SX of the paper cited in the README at the top of this repository. In these experiments, a point within Hsp70–mScarlet-I foci was photobleached in *S. cerevisiae* cells overexpressing EGFP or EGFP–Poly₁₀E ("PolyE"). The movies were acquired on an Olympus FV3000.

The scripts:

- read the FV3000 `.oir` movies directly;
- segment the cells with Cellpose;
- follow the bleached focus over time;
- measure the bleached spot, the whole cell and the background;
- normalise and test the recovery curves;
- draw the figure panels.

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
```

They rewrite `FRAP_analysis/bleach_qc.csv` and the tables and figures in `FRAP_analysis/paper_style/` from the included traces, masks and panel-A frames.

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

Steps 1 and 2 take the longest.

- **Inputs of each step:**
  - Step 2 lists the movies in the raw folder and reads any that are not cached yet.
  - Step 4 uses only `traces/`.
  - Step 5 uses `traces/`, `segmentation_summary.csv`, `acquisition_times.csv` and `bleach_qc.csv`.
  - Step 6 reads the two movies shown in panel A from the raw folder if it is there, and otherwise from `panelA_frames/`.
- **Check of the included files:** with the package versions in `requirements-lock.txt` on macOS, running all seven steps on the raw movies reproduces every file in `FRAP_analysis/` exactly.
- **Choosing the cells in panel A:** `python frap/paper_figures.py --preview EGFP_0003 PolyE_0012 ...` draws candidate cells for panel A side by side. It was used to choose the two cells shown.

## Methods in brief

The normalisation and the figure layout follow Namba & Moriya (2024) *J. Cell Sci.* 137, jcs261977, Fig. 4B/C. Script and file names starting with `paper` refer to this style. In the code and the output columns, `rfp` is the mScarlet channel, and "aggregate" or `agg` is the Hsp70 focus.

- **Regions:**
  - The bleached spot is a circle of 4 px (0.34 µm) radius centred on the stimulation point. It is moved with the focus.
  - The whole cell is the Cellpose mask of the bleached cell.
  - The background is the median of the pixels more than 5 px away from any Cellpose cell, taken in every frame.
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

## Output files used in Figure SX

| Figure panel | File in `FRAP_analysis/paper_style/` |
|---|---|
| A (images) | `fig_FRAP_A_paper_style.png` |
| B (recovery curves) | `fig_FRAP_B_paper_style.png` |
| C (time points, statistics) | `fig_quant_paper_style.png` |
| Numbers and P values | `paper_style_summary.csv`, `paper_style_per_cell.csv` |

The other files are supplementary checks:

- `figS_uncorrected_paper_style.png`: curves without photobleaching correction.
- `figS_time_confound.png`: recovery against acquisition time.
- `figS_bleach_depth.png`: bleach depth of each cell.
- `paper_style_sensitivity.csv`: results under alternative analysis choices.

## Citation and license

See the README at the top of this repository for the citation. The code is distributed under the MIT License of this repository (`LICENSE.txt` at the top).
