# Task 5/6 upgrade: Model-free 5-year RMST and Clinical Decision Curve Analysis (DCA)
source("R/00_setup.R")
suppressPackageStartupMessages({
  library(survRM2)
  library(dcurves)
})

D <- load_out("data")
val <- load_out("validation")$val
rott <- D$rott
gb   <- D$gbsg

## 1. 5-year RMST by Tumor Grade (PH-free alternative in Rotterdam)
rmst_grade <- rmst2(
  time   = rott$time,
  status = rott$event,
  arm    = rott$grade3,  # 1 = Grade 3, 0 = Grade 2
  tau    = HORIZON
)

## 2. Decision Curve Analysis (DCA) at 5 years in GBSG
gb_dca <- gb |> mutate(pred_risk5 = val$risk)
dca_res <- dca(
  Surv(time, event) ~ pred_risk5,
  data = gb_dca,
  time = HORIZON,
  thresholds = seq(0.15, 0.80, by = 0.05),
  label = list(pred_risk5 = "Frozen Rotterdam Model")
)

save_fig(
  plot(dca_res) +
    labs(title = "Decision Curve Analysis at 5 Years (GBSG Validation)",
         x = "Threshold probability for intervention",
         y = "Net benefit"),
  "fig_dca", 6.2, 4.0
)

save_out(list(rmst_grade = rmst_grade, dca = dca_res), "rmst_dca")
