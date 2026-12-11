# Poly₁₀Y check (blind visual audit and quantitative profile)

The DoG detector found Poly₁₀Y puncta-positive only slightly more often than the moxGFP / mScarlet-I-only
control. These supplementary analyses ask whether Poly₁₀Y is mostly diffuse, or whether it carries
inhomogeneity that the focus detector does not count.

The scripts are not part of `run_pipeline.py`. They need the main pipeline outputs (steps 01–07) and the
`studies/foci_sensitivity/06b_foci_sensitivity.py` module, which `06e_polyY_check.py` loads by relative
path. Run every script with the **analysis environment**. All results are written to
`<output_dir>/05_aggregation/polyY_check_2026-10/`.

Design limits:

* There is one well per condition (n = 1 biological replicate).
* CIs are field-cluster bootstrap CIs, which measure technical variability only.
* GFP and RFP are analysed separately.
* Fluorescence alone cannot prove physical aggregation.

| Order | Script | Purpose | Main outputs (under `polyY_check_2026-10/`) |
|---|---|---|---|
| 1 | `06e_polyY_check.py` (`--stage sample`, then `render`) | Random Poly₁₀Y cells next to expression-matched reference cells: FP-only (negative), Poly₁₀H (diffuse) and Poly₁₀W (punctate). Writes blind annotation sheets. Everything that could unblind the annotators goes to `hidden/` only. | `annotation_sheets/`, `hidden/cell_key.parquet`, `hidden/build_log.md` |
| 2 | (manual) | Two annotators score the sheets independently and blind. | `labels_annotator_A.csv`, `labels_annotator_B.csv` (not distributed) |
| 3 | `polyY_unblind.py` (`--stage frames`, `tables`, `figures`; default all) | Unblinding: agreement, consensus, prevalence per group with field-cluster bootstrap, detector vs visual calls, and illustrative crops. | `results/`, `figures/` |
| 4 | `06f_polyY_quant.py` (`--stage tables`, `images`, `isum`; default all) | Quantitative profile of Poly₁₀Y vs FP / H / W / F from the stored tables. Also re-runs the detector on sampled frames (threshold relaxation, which filter blocks each candidate, threshold regime). | `quant/` |

Example:

```bash
cd studies/polyY_check
python 06e_polyY_check.py --stage sample
python 06e_polyY_check.py --stage render --workers 3
# ... annotators fill in the labels ...
python polyY_unblind.py
python 06f_polyY_quant.py --workers 3
```

The study design is fixed by constants at the top of each script: seeds, groups, cells per group and
time strata. These are specific to this experiment and intentionally not in `config/config.yaml`.
