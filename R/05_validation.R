# Task 6: External validation in GBSG (frozen model, zero refitting) + smooth calibration
source("R/00_setup.R")
D <- load_out("data")
m <- load_out("frozen_model")
set.seed(2026)

rott <- add_age_spline(D$rott, m$knots)
gb   <- add_age_spline(D$gbsg, m$knots)
dev  <- validate_frozen(m, rott)
val  <- validate_frozen(m, gb)

## Bootstrap optimism correction (500 resamples in Rotterdam)
d5 <- censor_at(rott)
B <- 500
opt <- replicate(B, {
  b <- d5[sample(nrow(d5), replace = TRUE), ]
  k <- unname(quantile(b$age10, c(0.05, 0.35, 0.65, 0.95)))
  b <- add_age_spline(b, k)
  f <- freeze(fit_cox(FINAL, b), k)
  o <- add_age_spline(d5, k)
  c(cindex(b, lp_frozen(f, b))["est"] - cindex(o, lp_frozen(f, o))["est"],
    coef(coxph(Surv(time, event) ~ lp, cbind(o, lp = lp_frozen(f, o)))))
})

c_corr <- unname(dev$c["est"] - mean(opt[1, ]))
drop   <- c_corr - unname(val$c["est"])
drop_se <- sqrt(dev$c["se"]^2 + val$c["se"]^2)
brier  <- setNames(val$brier$Brier, val$brier$model)
criteria <- c(
  cindex = drop <= 0.05,
  slope  = val$slope[1] >= 0.80 & val$slope[1] <= 1.20,
  brier  = brier["Model"] < brier["Null model"]
)

## 1. Quartile calibration points
cal <- lapply(list(Rotterdam = list(rott, dev), GBSG = list(gb, val)), function(z) {
  q <- cut(z[[2]]$risk, quantile(z[[2]]$risk, 0:4 / 4), include.lowest = TRUE, labels = 1:4)
  bind_rows(lapply(1:4, function(i) {
    data.frame(quarter = i, n = sum(q == i), at_risk5 = sum(z[[1]]$time[q == i] >= 5),
               pred = mean(z[[2]]$risk[q == i]), t(km_risk(z[[1]][q == i, ])))
  }))
}) |> bind_rows(.id = "cohort") |>
  mutate(cohort = factor(cohort, c("Rotterdam", "GBSG"),
                         c("Rotterdam (development)", "GBSG (validation)")))

## 2. Smooth calibration curve for GBSG via riskRegression
sc_cal <- Score(
  list("Frozen Cox model" = val$risk),
  formula = Surv(time, event) ~ 1,
  data = gb,
  times = HORIZON,
  plots = "calibration"
)

png("output/fig_calibration_smooth.png", width = 1200, height = 1000, res = 220)
plotCalibration(sc_cal, times = HORIZON, cens.method = "local",
                xlab = "Predicted 5-year risk", ylab = "Observed 5-year risk",
                col = COL[2], lwd = 2.5, legend = FALSE)
title("Smoothed 5-year calibration curve (GBSG validation)")
dev.off()

## 3. Side-by-side quartile calibration plot
save_fig(
  ggplot(cal, aes(pred, est, color = cohort)) +
    geom_abline(linetype = 2, color = "grey55") +
    geom_line(linewidth = 0.5, alpha = 0.5) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.012, linewidth = 0.6) +
    geom_point(size = 2.4) +
    scale_color_manual(values = COL[1:2], name = NULL) +
    scale_x_continuous(labels = scales::percent, limits = c(0.15, 0.95)) +
    scale_y_continuous(labels = scales::percent, limits = c(0.15, 0.95)) +
    coord_equal() +
    annotate("text", x = 0.84, y = 0.93, label = "perfect", size = 3, color = "grey35") +
    labs(x = "Predicted 5-year risk", y = "Observed 5-year risk (Kaplan-Meier)"),
  "fig_calibration", 4.6, 4.8
)

save_out(list(
  dev = dev, val = val, c_corr = c_corr, slope_corr = mean(opt[2, ]),
  drop = drop, drop_ci = unname(drop + c(-1.96, 1.96) * drop_se),
  criteria = criteria, cal = cal
), "validation")