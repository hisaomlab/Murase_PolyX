# GFP thermal shift assay of EGFP and PolyE

Data and scripts for the GFP thermal shift assay of EGFP and EGFP–Poly₁₀E ("PolyE"). GFP fluorescence was
read on an Agilent Mx3000P (MxPro software) while the temperature was raised step by step. The script finds
an apparent melting temperature (Tm) for each well, and `t_test.py` compares the Tm of EGFP and PolyE.

## Contents

| Path | Contents |
|---|---|
| `20260720_Vector_EGFP_PolyE.xlsx` | Fluorescence data exported from MxPro (dye setting `SYBR`): 96 wells, 66 temperature steps from about 25 to 90 °C (about 1 °C apart), 3 reads per well at each step |
| `Sample_Sheet.xlsx` | Sample in each well (see "Plate layout") |
| `GFP_thermal_shift_analysis.py` | Analysis: blank subtraction, normalisation, sigmoid fit, Tm, plots |
| `t_test.py` | Welch's t-test of the fitted Tm, EGFP vs PolyE |
| `thermal_shift_analysis/thermal_shift_results.xlsx` | Output of the analysis script: every intermediate table and the Tm of each well and sample |
| `thermal_shift_analysis/Raw_plot.png` | Raw fluorescence, mean ± SD of the wells (Vector, EGFP, PolyE) |
| `thermal_shift_analysis/Normalized_plot.png` | Normalised fluorescence, mean ± SD of the wells (EGFP, PolyE) |
| `thermal_shift_analysis/Tm_plot.png` | Fitted Tm, mean ± SD with each well (EGFP, PolyE) |

The comments and messages in the scripts are in Japanese.

## Plate layout

| Row | Columns 1–3 | Columns 5–7 | Columns 9–11 |
|---|---|---|---|
| A | Vector | EGFP | PolyE |
| B | Vectorb | EGFPb | PolyEb |
| C | Vectorc | EGFPc | PolyEc |
| D | – | Buffer | – |

All other wells are labelled `Empty` in the sample sheet and are not analysed. The MxPro export numbers the
wells 1–96 row by row (1 = A1, 12 = A12, 13 = B1, …).

The plots and `t_test.py` use EGFP and PolyE (row A); the plots are limited to them by `sample_name` in the
script. The other samples are analysed in the same way and appear in the result tables.

## Requirements

- Python 3.12 with the packages in `requirements.txt`:

  ```bash
  pip install -r requirements.txt
  ```

- The plots use the Arial font.

## Running the analysis

```bash
python GFP_thermal_shift_analysis.py
python t_test.py
```

The scripts find their input files relative to their own location, so they can be run from any folder.
`GFP_thermal_shift_analysis.py` rewrites the results workbook and the three plots in `thermal_shift_analysis/`.
`t_test.py` prints its result:

```
--------------------------------
EGFP vs PolyE
EGFP: 78.45 ± 2.95 (n=3)
PolyE: 76.93 ± 0.18 (n=3)
t = 0.889
p = 0.4670
```

The included outputs were made with matplotlib 3.10.0 and openpyxl 3.1.5 on another computer. With the versions
in `requirements.txt` (on macOS), the rerun gives the same tables, with fitted Tm values that differ by less
than 0.00001 °C, and plots that look the same but are not pixel-identical.

## Analysis

The settings are at the top of `GFP_thermal_shift_analysis.py`. For each well, the script:

1. averages the 3 reads at each temperature step;
2. subtracts the blank: the mean of the `Vector` wells (A1–A3) at each temperature step (`blank_sample`). The
   same blank is used for every row, so `Vectorb` and `Vectorc` are analysed as samples;
3. normalises the curve: 1 is the median of 25–30 °C and 0 the median of 85–90 °C;
4. fits a decreasing four-parameter sigmoid to the normalised curve. The midpoint is the apparent Tm
   (`Tm_fit_C`), which is used in the plots and the statistics.

Two other estimates are also reported:

- `Tm_half_C`: the temperature, linearly interpolated between steps, at which the normalised curve first falls
  below 0.5;
- `Tm_derivative_C`: the measured step temperature at which the smoothed curve (Savitzky–Golay, 11 points,
  cubic) falls most steeply. It therefore moves in steps of about 1 °C.

The column `QC_flag` of the sheet `Well_Tm` is `SATURATED` if any read is ≥ 65,500, `LOW_FIT_R2` if the fit
has R² < 0.95, `FIT_FAILED` if the fit failed or was not attempted, `NONPOSITIVE_AMPLITUDE` if the
blank-subtracted signal does not fall with temperature, `SKIPPED` for blank and `Empty` wells, and `OK`
otherwise. All Buffer, Vectorb and Vectorc wells are flagged.

The sigmoid fit is limited to a bottom of −1 to 0.8, a top of 0.2 to 2, a width of 0.05 to 20 °C and a Tm within
the measured range. `QC_flag` does not check whether a fit reached one of these limits. In rows B and C, 10 of
the 12 EGFP and PolyE fits reached the lower limit of the bottom (−1) and have widths of about 18 °C; their
`Tm_fit_C` (about 85 °C) is about 15 °C higher than their `Tm_half_C` (about 70 °C). In row A, no fit was
flagged or reached a limit.

Sheets of `thermal_shift_results.xlsx`:

| Sheet | Contents |
|---|---|
| `Raw_Data` | The MxPro data as read |
| `Sample_Sheet` | The sample sheet as used |
| `Endpoint_Average` | Mean of the 3 reads per well and temperature step, with the sample information |
| `Blank_Corrected` | Blank-subtracted fluorescence |
| `Normalized_and_Fit` | Normalised, smoothed and fitted curves |
| `Well_Tm` | Tm, fit parameters and QC flags of each well |
| `Sample_Tm` | Mean and SD of the Tm of each sample (`n_wells` counts the wells, including wells without a fitted Tm) |
| `Blank_Curve` | The blank at each temperature step |
| `Parameters` | Settings used |

## Statistics

`t_test.py`: Welch's two-sided t-test of `Tm_fit_C` (sheet `Well_Tm`), EGFP vs PolyE, 3 wells each. The values
after ± are SDs.

## Changes made for publication

- Local file paths were removed:
  - from `t_test.py`, which now reads the results workbook next to it;
  - from a comment in `GFP_thermal_shift_analysis.py`;
  - from the `Parameters` sheet of `thermal_shift_results.xlsx`. The script now records only the file names.
- The folder path that Excel saves in a workbook was removed from `Sample_Sheet.xlsx`.

Nothing else in the data, scripts or outputs was changed.

## Citation and license

See the README at the top of this repository for the citation. The code is distributed under the MIT License
of this repository (`LICENSE.txt` at the top).
