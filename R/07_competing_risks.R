# Stretch task: death without recurrence as a competing risk (Rotterdam, node-positive, full follow-up)
source("R/00_setup.R"); suppressPackageStartupMessages(library(tidycmprsk))
d <- load_out("data")$rott
rhs <- "age10 + meno + size + grade3 + nodes_l2 + pgr_l2 + er_l2 + hormon"
g <- function(b, V) data.frame(hr = exp(b), lo = exp(b - 1.96 * sqrt(diag(V))), hi = exp(b + 1.96 * sqrt(diag(V))))
cs_rec <- coxph(as.formula(paste("Surv(time, cr == 'recurrence') ~", rhs)), d)
cs_dth <- coxph(as.formula(paste("Surv(time, cr == 'death') ~", rhs)), d)
fg <- crr(as.formula(paste("Surv(time, cr) ~", rhs)), d, failcode = "recurrence")
fgt <- fg$tidy
ci <- cuminc(Surv(time, cr) ~ 1, d); cit <- tidy(ci, times = c(5, 10))
naive <- 1 - summary(survfit(Surv(time, cr == "recurrence") ~ 1, d), times = 10)$surv
save_out(list(cs_rec = g(coef(cs_rec), vcov(cs_rec)), cs_dth = g(coef(cs_dth), vcov(cs_dth)),
  fg = data.frame(term = fgt$term, hr = exp(fgt$estimate), lo = exp(fgt$conf.low), hi = exp(fgt$conf.high)),
  cuminc = as.data.frame(cit), naive10 = naive, counts = table(d$cr)), "competing")
