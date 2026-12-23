# Task 4: univariable and multivariable Cox models, exactly as planned (linear terms, full follow-up)
source("R/00_setup.R")
d <- load_out("data")$rott
tidy_hr <- function(f) { s <- summary(f)$conf.int; data.frame(term = rownames(s), hr = s[, 1], lo = s[, 3], hi = s[, 4], row.names = NULL) }
uni <- bind_rows(lapply(LINEAR, function(v) tidy_hr(coxph(cox_formula(v), d))))
multi <- coxph(cox_formula(LINEAR), d, x = TRUE)
save_out(multi, "cox_initial")
save_out(list(uni = uni, multi = tidy_hr(multi)), "cox_tables")
