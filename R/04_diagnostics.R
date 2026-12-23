# Task 5: Assumption checking, PH fixes (time-varying Cox), and age spline plot
source("R/00_setup.R")
d <- load_out("data")$rott
init <- load_out("cox_initial")
set.seed(2026)

## 1. Functional form: linear vs 4-knot restricted cubic spline
cont <- c(age10 = "Age", nodes_l2 = "log2(nodes)", pgr_l2 = "log2(PgR + 1)", er_l2 = "log2(ER + 1)")
ff <- sapply(names(cont), function(v) {
  alt <- update(cox_formula(LINEAR), as.formula(sprintf(". ~ . - %s + rcs(%s, 4)", v, v)))
  anova(init, coxph(alt, d))$`Pr(>|Chi|)`[2]
})

mart <- bind_rows(lapply(names(cont), function(v) {
  m0 <- coxph(cox_formula(setdiff(LINEAR, v)), d)
  data.frame(var = cont[[v]], x = d[[v]] * ifelse(v == "age10", 10, 1),
             res = residuals(m0, "martingale"))
}))
mart$var <- factor(mart$var, cont)

save_fig(
  ggplot(mart, aes(x, res)) +
    geom_point(size = 0.4, alpha = 0.15, color = "grey40") +
    geom_smooth(method = "loess", formula = y ~ x, color = COL[1], fill = COL[1], alpha = 0.2, linewidth = 0.8) +
    facet_wrap(~var, scales = "free_x", nrow = 1) +
    coord_cartesian(ylim = c(-1.5, 1)) +
    labs(x = NULL, y = "Martingale residual"),
  "fig_martingale", 9, 2.5
)

## 2. Final horizon-censored Cox model (age as 4-knot spline, 5-year horizon)
knots <- unname(quantile(d$age10, c(0.05, 0.35, 0.65, 0.95)))
ds <- add_age_spline(d, knots)
d5 <- censor_at(ds)
final <- coxph(cox_formula(FINAL), d5, x = TRUE)

age_mat <- function(dd) { dd$Age <- as.matrix(dd[paste0("age_s", 1:3)]); dd }
zph_fit <- function(dd) {
  cox.zph(coxph(Surv(time, event) ~ Age + meno + size + grade3 + nodes_l2 + pgr_l2 + er_l2 + hormon, age_mat(dd)))
}
zph <- list(initial = cox.zph(init), spline_full = zph_fit(ds), final = zph_fit(d5))

## 3. Plot partial-effect spline curve for Age (vs. reference age 50)
age_hr <- function(fit, ages, ref = 50) {
  b <- function(a) Hmisc::rcspline.eval(a / 10, knots = knots, inclx = TRUE)
  X <- sweep(rbind(b(c(ref, ages)))[-1, , drop = FALSE], 2, b(c(ref, ages))[1, ])
  i <- paste0("age_s", 1:3)
  est <- drop(X %*% coef(fit)[i])
  se <- sqrt(rowSums((X %*% vcov(fit)[i, i]) * X))
  data.frame(age = ages, hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
}
age_curve <- age_hr(final, 30:80)

save_fig(
  ggplot(age_curve, aes(age, hr)) +
    geom_hline(yintercept = 1, linetype = 2, color = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = COL[1], alpha = 0.18) +
    geom_line(color = COL[1], linewidth = 0.9) +
    labs(x = "Age at surgery (years)", y = "Hazard ratio (vs. age 50)",
         title = "Non-linear effect of age on 5-year RFS") +
    scale_y_continuous(trans = "log", breaks = c(0.75, 1, 1.25, 1.5, 2)),
  "fig_age_spline", 5.2, 3.6
)

## 4. Upgraded PH fix: Piecewise time-varying Cox (split at 2 years)
sp <- survSplit(Surv(time, event) ~ ., data = d5, cut = 2, episode = "period")
sp$period <- factor(sp$period, levels = 1:2, labels = c("0-2y", "2-5y"))

tv_formula <- Surv(tstart, time, event) ~ age_s1 + age_s2 + age_s3 + meno + size + grade3 +
  nodes_l2 * period + pgr_l2 * period + er_l2 * period + hormon
fit_tv <- coxph(tv_formula, data = sp)
fit_base_sp <- coxph(reformulate(FINAL, "Surv(tstart, time, event)"), data = sp)
tv_lrt_p <- anova(fit_base_sp, fit_tv)$`Pr(>|Chi|)`[2]

## 5. Schoenfeld residual plots
lab <- c(age10 = "Age", Age = "Age", meno = "Menopause", size = "Size",
         grade3 = "Grade 3", nodes_l2 = "Nodes", pgr_l2 = "PgR", er_l2 = "ER", hormon = "Hormonal therapy")
sch <- function(z, title) {
  df <- bind_rows(lapply(colnames(z$y), function(v) data.frame(v = lab[[v]], t = z$time, y = z$y[, v])))
  p <- setNames(z$table[colnames(z$y), "p"], lab[colnames(z$y)])
  df$v <- factor(df$v, unique(df$v),
                 sprintf("%s (p %s)", unique(df$v), ifelse(p[unique(df$v)] < 0.001, "< 0.001", sprintf("= %.3f", p[unique(df$v)]))))
  lim <- df |> group_by(v) |> summarise(lo = quantile(y, 0.02), hi = quantile(y, 0.98))
  pts <- df |> left_join(lim, "v") |> filter(y >= lo, y <= hi)
  ggplot(df, aes(t, y)) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
    geom_point(data = pts, size = 0.3, alpha = 0.15, color = "grey40") +
    geom_smooth(method = "loess", formula = y ~ x, color = COL[1], fill = COL[1], alpha = 0.2, linewidth = 0.8) +
    facet_wrap(~v, scales = "free_y", nrow = 2) +
    labs(x = "Years since surgery", y = "Effect, log HR", title = title)
}
save_fig(sch(zph$initial, "Full follow-up, initial model"), "fig_schoenfeld_initial", 9, 3.8)
save_fig(sch(zph$final, "First 5 years, final model"), "fig_schoenfeld_final", 9, 3.8)

## 6. Influence diagnostics (dfbetas)
dfb <- residuals(final, "dfbetas"); colnames(dfb) <- names(coef(final))
worst <- order(apply(abs(dfb), 1, max), decreasing = TRUE)[1:10]
fit10 <- coxph(cox_formula(FINAL), d5[-worst, ])

s <- summary(final)$conf.int
save_out(final, "cox_final")
save_out(fit_tv, "cox_timevarying")
save_out(freeze(final, knots), "frozen_model")
save_out(list(
  ff = ff, zph = lapply(zph, `[[`, "table"), tv_lrt_p = tv_lrt_p,
  final_hr = data.frame(term = rownames(s), hr = s[, 1], lo = s[, 3], hi = s[, 4], row.names = NULL),
  age = age_hr(final, c(30, 35, 40, 60, 70)), age_curve = age_curve,
  knots = knots, n = final$n, events = final$nevent,
  dfb_max = max(abs(dfb)), coef_shift = exp(cbind(all = coef(final), without10 = coef(fit10))),
  c10 = c(concordance(final)$concordance, concordance(fit10)$concordance)
), "diagnostics")