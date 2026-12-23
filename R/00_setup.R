# Shared packages, plotting style and helper functions
suppressPackageStartupMessages({
  library(survival); library(survminer); library(ggplot2); library(patchwork)
  library(dplyr); library(gtsummary); library(rms); library(riskRegression)
})
HORIZON <- 5                                   # years; the prediction target
COL <- c("#257de0", "#f47230", "#00b894")      # colorblind-checked series colors
theme_set(theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10, face = "bold"),
        legend.position = "top"))

save_out <- function(x, name) saveRDS(x, file.path("output", paste0(name, ".rds")))
load_out <- function(name) readRDS(file.path("output", paste0(name, ".rds")))
save_fig <- function(p, name, w, h) ggsave(file.path("output", paste0(name, ".png")), p,
                                           width = w, height = h, dpi = 220, bg = "white")

# Stop follow-up at the horizon: later events become censored at the horizon
censor_at <- function(d, h = HORIZON) {
  d$event <- ifelse(d$time > h, 0, d$event); d$time <- pmin(d$time, h); d
}

# Spline columns for age, using knots fixed in the development data
add_age_spline <- function(d, knots) {
  b <- Hmisc::rcspline.eval(d$age10, knots = knots, inclx = TRUE)
  d[paste0("age_s", 1:3)] <- as.data.frame(b); d
}

LINEAR <- c("age10", "meno", "size", "grade3", "nodes_l2", "pgr_l2", "er_l2", "hormon")
FINAL  <- c("age_s1", "age_s2", "age_s3", LINEAR[-1])
cox_formula <- function(v) reformulate(v, response = "Surv(time, event)")
# Fit with the data stored in the call, so the baseline hazard can be recovered inside functions
fit_cox <- function(v, d) do.call(coxph, list(formula = cox_formula(v), data = d, x = TRUE))

# Freeze a fitted model: coefficients plus the baseline cumulative hazard at 5 years.
# Nothing in this object is ever re-estimated in GBSG.
freeze <- function(fit, knots = NULL) {
  bh <- basehaz(fit, centered = FALSE)
  list(terms = delete.response(terms(fit)), xlev = fit$xlevels, beta = coef(fit),
       H5 = max(bh$hazard[bh$time <= HORIZON]), knots = knots)
}
lp_frozen <- function(m, d) {
  X <- model.matrix(m$terms, model.frame(m$terms, d, xlev = m$xlev))[, -1, drop = FALSE]
  drop(X[, names(m$beta)] %*% m$beta)
}
risk_frozen <- function(m, d) 1 - exp(-m$H5 * exp(lp_frozen(m, d)))

cindex <- function(d, lp) {
  cc <- concordance(Surv(time, event) ~ lp, data = cbind(d, lp = lp), reverse = TRUE)
  c(est = unname(cc$concordance), se = sqrt(unname(cc$var)))
}
km_risk <- function(d, t = HORIZON) {
  s <- summary(survfit(Surv(time, event) ~ 1, d), times = t)
  c(est = 1 - s$surv, lo = 1 - s$upper, hi = 1 - s$lower)
}
# All validation measures for one frozen model in one dataset
validate_frozen <- function(m, d_full) {
  d5 <- censor_at(d_full); lp <- lp_frozen(m, d_full); risk <- risk_frozen(m, d_full)
  sl <- coxph(Surv(time, event) ~ lp, data = cbind(d5, lp = lp))
  sc <- Score(list(Model = risk), formula = Surv(time, event) ~ 1, data = d_full,
              times = HORIZON, metrics = "brier", null.model = TRUE, conf.int = TRUE)
  b <- as.data.frame(sc$Brier$score); con <- as.data.frame(sc$Brier$contrasts)
  obs <- km_risk(d_full)
  list(c = cindex(d5, lp), slope = c(coef(sl), confint(sl)), brier = b, brier_diff = con,
       observed = obs, expected = mean(risk), oe = obs / mean(risk), lp = lp, risk = risk)
}
