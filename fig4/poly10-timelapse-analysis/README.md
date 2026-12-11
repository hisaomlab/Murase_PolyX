# poly10-timelapse-analysis

Single-cell image analysis of *Saccharomyces cerevisiae* time-lapse data acquired on an Opera Phenix
high-content system. The cells express fluorescent-protein–Poly₁₀X fusions: moxGFP–Poly₁₀X (GFP dataset)
and mScarlet-I–Poly₁₀X (RFP dataset). X is each of 20 amino acids. For every cell in every frame, the
pipeline:

* segments the cell from the bright-field image with Cellpose (`cyto3`);
* tracks it over time;
* measures its background-corrected fluorescence, morphology and intracellular foci (puncta);
* summarises these measurements per sample and time bin, using control-based thresholds and
  field-cluster bootstrap confidence intervals.

The code in this repository produced the panels of **Figure SX** of the accompanying manuscript (GFP /
moxGFP dataset only). See [`docs/figure_panel_map.md`](docs/figure_panel_map.md).

> Fluorescence images alone cannot prove physical aggregation. The code and the outputs therefore use the
> terms *puncta*, *foci* and *aggregation-like*.

## Repository layout

```
poly10-timelapse-analysis/
├── README.md
├── LICENSE
├── config/config.yaml            all parameters (local paths are placeholders)
├── envs/
│   ├── requirements-segmentation.txt   Cellpose step (Python 3.10)
│   └── requirements-analysis.txt       all other steps (Python 3.11)
├── scripts/                      the pipeline
│   ├── run_pipeline.py           runs the steps in order, each in its environment
│   ├── common.py                 paths, image IO, sample sheet, logging
│   ├── prepro.py                 empty-well background / flat-field helpers
│   ├── foci.py                   focus (punctum) detectors (pure functions)
│   ├── analysis_common.py        shared analysis definitions (cell filters, thresholds, onsets, bootstrap)
│   └── 01_inventory.py … 11_report_digest.py
├── studies/                      supplementary analyses used to choose / validate parameters
│   ├── foci_sensitivity/         DoG detector re-tuning (blind annotation, sweep, held-out checks)
│   └── polyY_check/              Poly₁₀Y blind audit and quantitative profile
└── docs/
    ├── figure_panel_map.md       Figure SX panels -> figures, tables and scripts
    └── methods.md                Methods text (image analysis, statistics, code availability)
```

The repository contains no raw images and no analysis outputs. Raw data: [data repository / accession
placeholder].

## Requirements

The code uses **two Python environments**. Cellpose 3 imports numba, and numba 0.61 requires NumPy ≤ 2.2
(the segmentation environment used NumPy 2.2.6), whereas the analysis environment uses NumPy 2.4.

| Environment | Used by | Python | Key packages | Requirements file |
|---|---|---|---|---|
| segmentation | `02_segment_cells.py` (and the optional `10b_segqc_model_comparison.py`) | 3.10 | cellpose 3.1.1.2, torch 2.4.1 | `envs/requirements-segmentation.txt` |
| analysis | every other script, including `run_pipeline.py` and `studies/` | 3.11 | numpy 2.4, scipy, pandas, pyarrow, scikit-image, opencv-python, matplotlib, imageio-ffmpeg | `envs/requirements-analysis.txt` |

The requirements files pin the exact versions used for the published analysis (macOS 15.5, Apple M2,
8 GB RAM).

* **GPU**: `02_segment_cells.py` runs the Cellpose network on the Apple-silicon GPU (PyTorch MPS) when it
  is available, and on the CPU otherwise, which is much slower. It does not use CUDA.
* **Movies**: `09_make_movies.py` needs `imageio-ffmpeg`, which bundles an ffmpeg binary.

## Installation

```bash
git clone https://github.com/hisaomlab/Murase_PolyX.git
cd Murase_PolyX/fig4/poly10-timelapse-analysis

# segmentation environment
conda create -n poly10-seg python=3.10
conda activate poly10-seg
pip install -r envs/requirements-segmentation.txt
which python          # -> put this path into config.yaml envs.segmentation_python
conda deactivate

# analysis environment
conda create -n poly10-analysis python=3.11
conda activate poly10-analysis
pip install -r envs/requirements-analysis.txt
```

The two environments exchange data only through files. The segmentation step reads the frame table from
`00_inventory/frame_times_{DS}.csv`, a CSV copy, because the two environments have different pyarrow
versions.

## Input data

### Opera Phenix / Harmony export

Each dataset (one plate measurement) is a Harmony export folder with this layout:

```
<input_root>/
├── Poly10_GFP_tIME_SIN__2025-06-06T18_38_39-Measurement 1/    # config datasets.GFP.dir
│   └── Images/
│       ├── Index.idx.xml                                       # Harmony metadata (HarmonyV5 schema)
│       ├── r02c01f01p01-ch1sk1fk1fl1.tiff
│       ├── r02c01f01p01-ch2sk1fk1fl1.tiff
│       └── ...
├── poly10_RFP_Time_1__2025-06-06T18_57_03-Measurement 1/      # config datasets.RFP.dir
│   └── Images/ ...
└── poly10_RFP__2025-06-06T17_45_02-Measurement 1/Images/Index.idx.xml
                                                                # optional: preprocessing.flatfield.sibling_index_xml
                                                                # (report-only flat-field check; skipped if absent)
```

Image files are named `rRRcCCfFFp01-chNsk{T+1}fk1fl1.tiff`:

| Field | Meaning |
|---|---|
| `RR` | plate row (02 = row B) |
| `CC` | plate column |
| `FF` | field (Harmony FieldID, 1-based) |
| `N` | Harmony ChannelID |
| `T+1` | TimepointID + 1 (`sk1` = first time point) |

All images are single-plane, 16-bit, LZW-compressed TIFFs of 1080 × 1080 px. The channel roles of each
dataset are set in `config.yaml` (`datasets.*.channels`):

| Role | GFP dataset | RFP dataset |
|---|---|---|
| bright field (segmentation) | ch3 | ch2 |
| low exposure (quantification, unsaturated) | ch1 | ch3 |
| mid exposure (sensitivity checks) | ch2 | ch4 |
| high exposure (saturated, not quantified) | ch4 | ch1 |

`01_inventory.py` checks the TIFFs against `Index.idx.xml`. Files that exist on disk but are missing from
the XML are all-zero placeholders; they are treated as missing frames. The raw data are only ever read.

### Sample sheet (CSV)

The sample sheet is one CSV file (`sample_csv` in the config) with the columns `Well, No, Sample, Row, Column`:

```
Well,No,Sample,Row,Column
B1,GFP,A,2,1
B2,GFP,P,2,2
...
B18,GFP,FP,2,18
B20,GFP,Vector,2,20
B22,GFP,None,2,22
```

| Column | Content |
|---|---|
| `Well` | well name (row letter + column number, no zero padding) |
| `No` | dataset key; must match a key of `datasets` in the config (`GFP`, `RFP`) |
| `Sample` | one-letter amino acid X of Poly₁₀X, or a control (see below) |
| `Row`, `Column` | numeric plate row and column |

The controls in `Sample` are mapped to roles by `sample_roles` in the config:

* `FP`: fluorescent protein alone (diffuse control; shown as Δ in heatmaps);
* `Vector`: cells without fluorescent protein (autofluorescence control; φ);
* `None`: empty wells (medium only, used as the background reference).

The string `None` is read as a sample name, not as a missing value.

## Configuration

All parameters and thresholds are in [`config/config.yaml`](config/config.yaml). Each key carries a
comment that gives its source (`[metadata]` = Harmony XML, `[chosen]` = analysis decision) and the
rationale. Before running, edit the local paths:

| Key | Set to |
|---|---|
| `input_root` | folder that contains the Harmony export folders (`datasets.*.dir`) |
| `output_dir` | folder for all outputs (created if missing) |
| `sample_csv` | the sample sheet |
| `envs.segmentation_python` | full path of the segmentation environment's `python` |
| `envs.analysis_python` | `python` (the active analysis environment) or a full path |
| `segmentation.requested_custom_model` | path of the custom Cellpose model; only used by the optional `10b_segqc_model_comparison.py`; the model is not distributed |

Leave all other values unchanged to reproduce the published analysis. To use a config file elsewhere, set
`POLY10_CONFIG=/path/to/config.yaml`; otherwise the scripts read `config/config.yaml` of this repository.
To keep your local paths out of version control, put them in a private copy (for example
`config/config.local.yaml`, which `.gitignore` excludes) and point `POLY10_CONFIG` to it. With the unedited
placeholder paths, scripts that run create a relative `path/to/output/` folder in the current directory
(also excluded by `.gitignore`).

## How to run

### Whole pipeline

Run from the activated **analysis** environment. `run_pipeline.py` starts each step with the interpreter
named in `envs`: the segmentation environment for `segment`, the analysis environment for every other step.

```bash
conda activate poly10-analysis
cd scripts
python run_pipeline.py --list            # show the steps
python run_pipeline.py --dry-run         # print the commands without running them
python run_pipeline.py --skip foci_study # full analysis (finished outputs are skipped)
python run_pipeline.py --from tracking --skip foci_study   # resume from a step
python run_pipeline.py --steps figures   # only selected steps
```

Use `--skip foci_study` unless the pilot foci study has been run with `python 06_detect_foci.py` (see the
note on `foci_study` below). That step only rebuilds the study report; without the study outputs it fails,
and `run_pipeline.py` stops at the first failed step (`--keep-going` continues with the later steps).

Every script is resumable and idempotent: finished outputs are skipped unless `--overwrite` is given. Each
script writes its log to `<output_dir>/logs/<script>.log`, and most scripts accept `--datasets / --wells /
--fields / --pilot` filters. Run `python <script> --help` for the options of each step. Exceptions:
`01_inventory.py` and `11_report_digest.py` take no options (running them with `--help` runs the step) and
always rewrite their outputs; `studies/foci_sensitivity/06d_galleries.py` and `verify/v3_rates.py`,
`v4_alts.py` and `v5_heldout_grid.py` also take no options.

### Steps

| Step (`run_pipeline.py`) | Script | Environment | What it does | Main outputs (under `output_dir`) |
|---|---|---|---|---|
| `inventory` | `01_inventory.py` | analysis | Parses `Index.idx.xml`, audits files, builds per-frame acquisition times and the channel table, checks the sample sheet | `00_inventory/` (`image_index_*.parquet`, `frame_times_*.csv`, `channels_*.csv`, `metadata_summary.md`) |
| `preprocess` | `01b_preprocess_background.py` (+ `prepro.py`) | analysis | Empty-well background model over time; validates the flat-field (illumination) profiles | `01_preprocessing/` (`empty_bg_*.npy`, `flatfield_*.npy`, `preprocessing_report.md`), `10_qc/preprocessing/` |
| `segment` | `02_segment_cells.py` | **segmentation** | Cellpose `cyto3` on the bright-field channel (diameter 30 px, flow 0.4, cellprob 0) | `02_segmentation/masks/{DS}/{well}/fFF/tTTT.tif`, `seg_log_{DS}.csv` |
| `segqc_reliability` | `10_segmentation_qc.py --reliability-only` | analysis | Per-frame segmentation reliability and the latched **reliable window** for each well-field | `10_qc/segmentation/frame_reliability_{DS}.csv` (+ per-mask statistics cache `10_qc/segmentation/cache/`) |
| `tracking` | `03_track_cells.py` | analysis | Drift correction; IoU/Hungarian linking with gap closing; candidate split and bud events | `03_tracking/{DS}/{well}_fFF_{tracks,events,track_summary}.parquet`, `tracking_qc_{DS}.csv` |
| `features` | `04_extract_features.py` (+ `foci.py`) | analysis | Per cell and frame: morphology, local background, fluorescence, heterogeneity, foci (primary DoG detector plus secondary detectors and the mid-exposure channel) | `04_single_cell_features/{DS}/{well}_fFF.parquet` (+ `.json` sidecars) |
| `merge` | `04_extract_features.py --merge-only` | analysis | Merged table with sample names and tracking columns; frame QC | `04_single_cell_features/single_cell_frame_features.parquet`, `frame_qc_{DS}.parquet` |
| `foci_study` | `06_detect_foci.py --stage report` | analysis | Report of the pilot comparison of focus-detection methods (tophat / DoG / LoG / local ratio); see note below | `05_aggregation/foci_method_comparison.md` |
| `aggregation` | `05_aggregation_analysis.py` | analysis | Control-based thresholds; per-cell calls (`call_eligible`, `puncta_positive`, `aggregation_like`); proxy robustness; onsets (Kaplan–Meier); expression dependence | `05_aggregation/` (`calls/`, `expressing_thresholds.csv`, `fp_thresholds.csv`, `well_summary.csv`, `km_onset*.csv`, `aggregation_report.md`) |
| `morphology` | `06_morphology_analysis.py` | analysis | Morphology time courses, population growth rates, candidate budding events, morphology onsets | `06_morphology/` (`morphology_time_course.csv`, `growth_rates.csv`, `division_stats.csv`, `morphology_report.md`) |
| `timeseries` | `07_time_series_analysis.py` | analysis | Track summaries, event ordering, lagged correlations, landmark analysis, summaries per sample and time bin | `07_summary/` (`sample_time_summary.csv`, `sample_summary.csv`, `track_summary.csv`, `timeseries_report.md`) |
| `figures` | `08_make_figures.py` | analysis | Figures A–L (display only) with captions | `08_figures/fig_*.png`, `figure_captions.md` |
| `movies` | `09_make_movies.py` | analysis | QC movies (raw fluorescence + outlines + track IDs + foci) of the selected well-fields; see the note on the movie selection below | `09_movies/*.mp4`, `09_movies/stills/` |
| `digest` | `11_report_digest.py` | analysis | Collects key numbers from the output tables | `07_summary/report_digest.md`, `report_digest_per_sample.csv` |
| `segqc_report` | `10_segmentation_qc.py` | analysis | Full segmentation QC report with sampled overlays | `10_qc/segmentation_qc_summary.csv`, `10_qc/segmentation/`, `10_qc/segmentation_qc.md` |
| (manual, optional) | `10b_segqc_model_comparison.py` | **segmentation** | Compares a custom Cellpose model (`requested_custom_model`) with `cyto3` on a few frames | `10_qc/segmentation/model_comparison/` |

Notes on the steps:

* **`foci_study`**: `06_detect_foci.py` is the pilot study (2026-10-01) that compared four focus detectors
  and chose DoG as the primary detector. Its data stages (`extract`, `analyse`, `examples`, `spikein`,
  `persistence`) are run once with `python 06_detect_foci.py`. The pipeline step only rebuilds the report,
  so skip it with `--skip foci_study` if the study has not been run. The primary analysis does not depend
  on it, because the selected detector parameters are fixed in `config.yaml` (`foci.*`).
* **Movie selection (`movies`)**: `09_make_movies.py` renders the well-fields listed in
  `09_movies/movie_selection.csv`. Only `08_make_figures.py --write-movie-selection` (full data) writes this
  file, and `run_pipeline.py` does not pass that option; without the file, `movies.default_selection` of the
  config is used. For the data-driven selection used in the published analysis, run
  `python 08_make_figures.py --write-movie-selection` before the `movies` step.
* **Runtime on an Apple M2 with 8 GB RAM**:
  * segmentation: about 1.6 s per frame (about 16 h for the roughly 35,500 frames of both datasets);
  * feature extraction: about 2 s per frame per process;
  * tracking: 0.15–0.3 s per frame;
  * steps 05–09: about 30 min.

### Running steps individually

```bash
cd scripts
# segmentation environment
path/to/segmentation_env/bin/python 02_segment_cells.py --pilot          # pilot wells / fields only
path/to/segmentation_env/bin/python 02_segment_cells.py --interleave --empty-well-fields 1 5
# analysis environment
python 01_inventory.py
python 04_extract_features.py --workers 3
python 08_make_figures.py --figures C E F G J --overwrite
python 08_make_figures.py --write-movie-selection   # data-driven movie selection for 09_make_movies.py
```

## Statistical design

The design is the same for every step:

* Each sample (Poly₁₀X or control) has **one well per dataset** (n = 1 biological replicate).
* The 9 fields of a well are technical sub-samples. Cells and cell-frames are observations, never
  replicates.
* Every CI is a field-cluster bootstrap CI: the fields of the well are resampled with replacement
  (`analysis.n_boot`, `analysis.bootstrap_seed`). It therefore reflects technical and spatial variability
  only.
* No cell-level p-values are computed between samples.
* Absolute GFP and RFP intensities are never compared.

## Figure SX (manuscript) → outputs

Figure SX uses the GFP (moxGFP) dataset only. Full details are in
[`docs/figure_panel_map.md`](docs/figure_panel_map.md).

| Panel | Content | Pipeline figure (`08_figures/`) | Table |
|---|---|---|---|
| A | Schematic | (hand-drawn) | none |
| B | Fluorescence intensity (median of cells) | `fig_C_fluorescence_GFP.png` | `07_summary/sample_time_summary.csv` (`mean_bc_median`) |
| C | Cells with aggregate-like foci (fraction with ≥ 1 focus) | `fig_E_fraction_positive_GFP.png` (upper block) | `07_summary/sample_time_summary.csv` (`frac_puncta_positive`) |
| D | Cell area (median of cells) | `fig_F_area_GFP.png` | `06_morphology/morphology_time_course.csv` (`area_um2_median`) |
| E | Morphologically abnormal cells (elongation ratio ≥ 1.5) | `fig_G_elongation_GFP.png` (lower block) | `06_morphology/morphology_time_course.csv` (`frac_elongated`) |
| F | Heatmaps of B–E | `fig_J_heatmap_GFP_relabel.png` | as B–E |

## Supplementary studies (`studies/`)

These analyses were used to choose and validate parameters. They are not part of `run_pipeline.py`, and
each folder has its own README.

* [`studies/foci_sensitivity/`](studies/foci_sensitivity/README.md) re-tuned the primary DoG focus detector:
  * blind visual annotation of 480 cells by two annotators;
  * a sweep of 8,640 parameter sets against the visual labels, the FP-control false-positive rates and
    synthetic spike-ins;
  * checks on held-out fields.

  The selected parameters are the `foci.dog` block of the config.
* [`studies/polyY_check/`](studies/polyY_check/README.md): blind visual audit and quantitative profile of
  Poly₁₀Y.

The annotators' label files and annotation sheets are not included.

## Notes for users of the code

* **Unchanged code**: the scripts in `scripts/` are those used for the published analysis. Only usage
  lines, comments and two descriptive header strings of the `10_segmentation_qc.py` outputs were edited
  (local paths, personal references and local environment names removed; the full-pipeline usage example
  of `run_pipeline.py` corrected). No computation was changed.
  * `04_extract_features.py` records the SHA-1 of `foci.py` in every feature sidecar. The `foci.py` in this
    repository has the recorded value (`f7dea6b057b5`) and is therefore kept byte-identical, including its
    docstring.
  * In the study scripts, fixed local paths were replaced: they now resolve `scripts/` relative to their own
    location and the output folder from the config, so keep the folder structure.
* **Environment names**: "analysis env" in usage lines and comments is the analysis environment, and
  "segmentation env" / "cellpose env" is the segmentation environment (`envs/`).
* **Pilot well lists**: the `--pilot` option of `02`, `03`, `04` and `05` uses well lists written in those
  scripts. They are the same as `segqc.pilot_wells` / `segqc.pilot_fields` in the config. The plate layout
  of this experiment is hard-coded in the same way in the design constants of the `studies/` scripts.
* **Comments that point elsewhere**:
  * "spec §x" and `PIPELINE_SPEC.md` refer to the internal development specification, which is not
    included. The definitions are given in the config comments, the script docstrings and `docs/`.
  * Some comments name reports in the output folder (for example `10_qc/segmentation_qc.md` or
    `05_aggregation/foci_sensitivity_update.md`). These are analysis outputs, not part of this repository.
  * Comments and generated report text that mention `scripts/06b_*`, `06c_*`, `06e_*` or `06f_*` (for
    example the docstring of `foci.py`) refer to the study scripts, which are now under `studies/`
    (`studies/foci_sensitivity/`, `studies/polyY_check/`). `foci.py` is kept unchanged so that its SHA-1
    matches the feature sidecars.
  * Dates in comments (2026-09/10/12) record when a parameter or display choice was made.

## License

Released under the MIT License. See [`LICENSE`](LICENSE).

## How to cite

If you use this code, please cite the accompanying article:

> Murase Y, Kitamura N, Namba S, Satoh A, Makino T, Moriya A, Moriya H. Amino acid homorepeats act as buffers to
> maintain proteostasis and constrain the compatible sequence space of proteomes. *eLife* (Reviewed Preprint, v1, 2026).
> https://doi.org/10.7554/eLife.110733.1

and this repository: [repository URL / archive DOI, e.g. Zenodo].

Please also cite Cellpose (Stringer et al., *Nature Methods* 2021; Stringer & Pachitariu, *Nature
Methods* 2025), which this pipeline uses for segmentation.
