# Task 2: harmonize the two cohorts, define RFS, describe them
source("R/00_setup.R")
harmonize <- function(d, cohort) {
  d$size <- if (is.factor(d$size)) as.integer(d$size) else as.integer(cut(d$size, c(0, 20, 50, Inf)))
  d |> transmute(cohort, age, age10 = age / 10, meno, size = factor(size, 1:3, c("<=20 mm", ">20-50 mm", ">50 mm")),
    grade, grade3 = as.integer(grade == 3), nodes, nodes_l2 = log2(nodes),
    pgr, pgr_l2 = log2(pgr + 1), er, er_l2 = log2(er + 1), hormon, time, event)
}
r <- survival::rotterdam
# RFS event = recurrence, or death without recurrence (at the death date)
r$time  <- with(r, ifelse(recur == 1, rtime, dtime)) / 365.25
r$event <- with(r, pmax(recur, death))
late <- with(r, recur == 0 & death == 1 & dtime > rtime)    # died after recurrence follow-up ended
g <- survival::gbsg; g$time <- g$rfstime / 365.25; g$event <- g$status

rott_all <- harmonize(r, "Rotterdam"); gbsg_h <- harmonize(g, "GBSG")
rott_all$nodes_l2p1 <- log2(rott_all$nodes + 1); gbsg_h$nodes_l2p1 <- log2(gbsg_h$nodes + 1)
rott_all$late <- late
rott_all$time_alt  <- ifelse(late, r$rtime / 365.25, rott_all$time)
rott_all$event_alt <- ifelse(late, 0, rott_all$event)
rott_all$cr <- factor(ifelse(r$recur == 1, 1, ifelse(r$death == 1, 2, 0)), 0:2,
                      c("censored", "recurrence", "death"))
rott <- filter(rott_all, nodes > 0)
stopifnot(nrow(rott) == 1546, nrow(gbsg_h) == 686, all(rott$time > 0), min(gbsg_h$nodes) == 1)

miss <- sapply(list(Rotterdam = r, GBSG = g), function(d) mean(is.na(d)) * 100)
describe <- function(d) {
  fu <- quantile(survfit(Surv(time, 1 - event) ~ 1, d), 0.5)       # reverse Kaplan-Meier
  md <- quantile(survfit(Surv(time, event) ~ 1, d), 0.5)
  c(n = nrow(d), events = sum(d$event), pct_censored = 100 * mean(d$event == 0),
    fu = unname(fu$quantile), fu_lo = unname(fu$lower), fu_hi = unname(fu$upper),
    med_rfs = unname(md$quantile), risk5 = unname(km_risk(d)["est"]), at_risk5 = sum(d$time >= 5))
}
save_out(list(rott = rott, rott_all = rott_all, gbsg = gbsg_h), "data")
save_out(list(miss = miss, rott = describe(rott), rott_all = describe(rott_all), gbsg = describe(gbsg_h),
              late_all = sum(late), late_np = sum(rott$late)), "describe")

tab <- bind_rows(rott, gbsg_h) |>
  mutate(cohort = factor(cohort, c("Rotterdam", "GBSG"))) |>
  select(cohort, age, meno, size, grade, nodes, pgr, er, hormon) |>
  tbl_summary(by = cohort, type = list(c(meno, hormon) ~ "dichotomous", grade ~ "categorical"),
    label = list(age ~ "Age (years)", meno ~ "Postmenopausal", size ~ "Tumor size", grade ~ "Grade",
      nodes ~ "Positive nodes", pgr ~ "PgR (fmol/l)", er ~ "ER (fmol/l)", hormon ~ "Hormonal therapy"),
    missing = "ifany") |> modify_header(label ~ "Characteristic")
save_out(tab |> as_tibble(col_labels = TRUE), "table1")
