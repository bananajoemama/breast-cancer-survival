# Task 3: Kaplan-Meier curves in the development cohort
source("R/00_setup.R")
d <- load_out("data")$rott |>
  mutate(Grade = factor(grade3, 0:1, c("Grade 2", "Grade 3")),
         Nodes = cut(nodes, c(0, 3, 9, Inf), c("1-3 nodes", "4-9 nodes", "10+ nodes")))
km_plot <- function(f, title, labs) {
  fit <- surv_fit(f, data = d)
  p <- ggsurvplot(fit, data = d, conf.int = TRUE, conf.int.alpha = 0.15, censor = FALSE, size = 0.7,
    palette = COL[seq_along(labs)], legend.labs = labs, legend.title = "", xlim = c(0, 15), break.time.by = 5,
    xlab = "Years since surgery", ylab = "Recurrence-free survival", title = title, risk.table = TRUE,
    risk.table.title = "Number at risk", risk.table.fontsize = 3, tables.y.text.col = FALSE,
    ggtheme = theme_get(), tables.theme = theme_cleantable(base_size = 9))
  tb <- p$table + theme(plot.title = element_text(size = 9))
  (p$plot + scale_y_continuous(limits = c(0, 1), labels = scales::percent)) / tb + plot_layout(heights = c(4, 1.25))
}
a <- km_plot(Surv(time, event) ~ Grade, "A. By tumor grade", levels(d$Grade))
b <- km_plot(Surv(time, event) ~ Nodes, "B. By number of positive nodes", levels(d$Nodes))
save_fig(a, "fig_km_grade", 4.6, 4.2); save_fig(b, "fig_km_nodes", 4.6, 4.2)
save_fig(wrap_elements(a) | wrap_elements(b), "fig_km", 9, 4.2)
stats <- function(f) {
  m <- summary(survfit(f, d))$table; lr <- survdiff(f, d); s5 <- summary(survfit(f, d), times = 5)
  list(median = m[, c("records", "events", "median", "0.95LCL", "0.95UCL")], chisq = lr$chisq,
       p = pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE), rfs5 = setNames(s5$surv, s5$strata))
}
save_out(list(grade = stats(Surv(time, event) ~ Grade), nodes = stats(Surv(time, event) ~ Nodes)), "km")
