# Task 7: repeat development and validation under the pre-planned alternatives
source("R/00_setup.R")
D <- load_out("data"); np <- D$rott; all <- D$rott_all; gb <- D$gbsg
run <- function(label, dev, vars = FINAL, h = HORIZON) {
  k <- unname(quantile(dev$age10, c(.05, .35, .65, .95))); dev <- add_age_spline(dev, k)
  fit <- fit_cox(vars, if (is.finite(h)) censor_at(dev, h) else dev); m <- freeze(fit, k)
  v <- validate_frozen(m, add_age_spline(gb, k)); a <- cindex(censor_at(dev), lp_frozen(m, dev))
  n <- grep("nodes", names(coef(fit)), value = TRUE)
  data.frame(Analysis = label, n = fit$n, events = fit$nevent, c_dev = a[["est"]], c_val = v$c[["est"]], slope = v$slope[1],
    slope_lo = v$slope[2], slope_hi = v$slope[3], oe = v$oe[["est"]], brier = v$brier$Brier[v$brier$model == "Model"],
    brier_null = v$brier$Brier[v$brier$model == "Null model"], grade_hr = exp(coef(fit)[["grade3"]]), hormon_hr = exp(coef(fit)[["hormon"]]))
}
alt <- np; alt$time <- np$time_alt; alt$event <- np$event_alt
sens <- bind_rows(
  run("Primary (node-positive, 5-year)", np),
  run("(a) Full Rotterdam cohort", all, sub("nodes_l2", "nodes_l2p1", FINAL)),
  run("(b) Full follow-up", np, h = Inf),
  run("(c) Late deaths censored earlier", alt))
rownames(sens) <- NULL; save_out(sens, "sensitivity"); write.csv(sens, "output/sensitivity.csv", row.names = FALSE)
