# Breast cancer recurrence-free survival: develop in Rotterdam, validate in GBSG

## Reproduce
    Rscript run_all.R
    quarto render report.qmd

Packages: survival, survminer, ggplot2, patchwork, dplyr, gtsummary, rms, riskRegression,
survRM2, dcurves, tidycmprsk, knitr, rmarkdown. Run `renv::init()` once to lock versions.

| Script | Produces |
|---|---|
| R/00_setup.R | shared helpers (sourced by the others) |
| R/01_data.R | harmonized data, Table 1 |
| R/02_km.R | fig_km_grade, fig_km_nodes, fig_km |
| R/03_cox.R | univariable and multivariable Cox |
| R/04_diagnostics.R | fig_martingale, fig_age_spline, fig_schoenfeld_*; frozen model |
| R/05_validation.R | fig_calibration, fig_calibration_smooth; validation metrics |
| R/06_sensitivity.R | sensitivity.csv |
| R/07_competing_risks.R | competing-risks models |
| R/08_rmst_dca.R | 5-year RMST, fig_dca |

## LaTeX documents
    pdflatex analysis_plan.tex
    pdflatex report.tex    # run Rscript run_all.R first, for the figures

`report.tex` was generated from `report.qmd`; its numbers are fixed text. If results change, regenerate it from the .qmd.
