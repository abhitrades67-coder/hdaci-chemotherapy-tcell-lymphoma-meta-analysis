# Step 3. Analyses of participant-level times reconstructed from published Kaplan-Meier curves: Cox hazard ratio,
# proportional hazards, time-varying effect, restricted mean survival time (RMST), and the meta-analysis repeated with
# hazard ratios from the reconstructed data.
# Input:  data/curve_list.csv, data/curves/, data/numbers_at_risk.csv, results/effect_estimates.csv
# Output: results/curves_by_study.csv, results/curves_by_design.csv, results/reconstructed_times.csv
suppressPackageStartupMessages(library(flexsurv))
source("R/pooling_functions.R")
source("R/reconstruct_functions.R")
set.seed(20261218)
arms <- read.csv("data/curve_list.csv", stringsAsFactors = FALSE)
nar <- read.csv("data/numbers_at_risk.csv", stringsAsFactors = FALSE)
est <- read.csv("results/effect_estimates.csv", stringsAsFactors = FALSE)
est <- est[est$use == "primary", ]
HORIZON <- 24

rebuild <- function(a) {
  d <- read.csv(file.path("data/curves", paste0(a$curve, ".csv")))
  d <- d[order(d$time), ]; d$survival <- cummin(pmin(d$survival, 1))
  z <- nar[nar$curve == a$curve & nar$months < max(d$time) & nar$at_risk > 0, ]
  r <- if (nrow(z)) reconstruct(d$time, d$survival, a$n, z$months, z$at_risk) else reconstruct(d$time, d$survival, a$n)
  r <- end_event(r, d$time, d$survival)
  r$end <- max(d$time)
  r
}
rmst <- function(x, tau) {
  t <- summary(survfit(Surv(time, status) ~ 1, data = x), rmean = tau)$table
  c(unname(t["rmean"]), unname(t["se(rmean)"]))
}
time_varying <- function(x, by_study = FALSE) {
  f <- if (by_study) Surv(time, status) ~ group + study_id else Surv(time, status) ~ group
  f0 <- tryCatch(flexsurvspline(f, data = x, k = 1, scale = "hazard"), error = function(e) NULL)
  f1 <- tryCatch(flexsurvspline(f, anc = list(gamma1 = ~group), data = x, k = 1, scale = "hazard"), error = function(e) NULL)
  if (is.null(f0) || is.null(f1)) NA else 1 - pchisq(2 * (f1$loglik - f0$loglik), 1)
}

key <- paste(arms$study_id, arms$outcome); rows <- list(); times <- list()
for (k in unique(key)) {
  a <- arms[key == k, ]
  t <- rebuild(a[a$arm == "HDAC inhibitor", ]); c <- rebuild(a[a$arm == "control", ])
  x <- rbind(cbind(t$rec[, c("time", "status")], group = 1L), cbind(c$rec[, c("time", "status")], group = 0L))
  x <- cbind(study_id = a$study_id[1], study_label = a$study_label[1], design = a$design[1], outcome = a$outcome[1], x)
  times[[k]] <- x
  cx <- coxph(Surv(time, status) ~ group, data = x); ci <- exp(confint(cx))
  shorter <- min(t$end, c$end)
  # horizon of 24 months, or the end of the curves when they stop between 22 and 24 months
  h <- if (shorter >= HORIZON) HORIZON else if (shorter >= 22) floor(2 * shorter) / 2 else NA
  m <- est[est$study_id == a$study_id[1] & est$outcome == a$outcome[1], ]
  r <- data.frame(study_id = a$study_id[1], study_label = a$study_label[1], design = a$design[1], outcome = a$outcome[1],
    n_hdaci = nrow(t$rec), n_control = nrow(c$rec), events_hdaci = sum(t$rec$status), events_control = sum(c$rec$status),
    basis_hdaci = t$basis, basis_control = c$basis, fit_hdaci = t$dev_main, fit_control = c$dev_main,
    hr_used = m$estimate, hr_used_lower = m$lower, hr_used_upper = m$upper,
    hr = exp(coef(cx)), hr_lower = ci[1], hr_upper = ci[2], ph_p = cox.zph(cx, transform = "km")$table["group", "p"],
    time_varying_p = time_varying(x), horizon = h, rmst_hdaci = NA, rmst_control = NA, rmst_difference = NA, rmst_se = NA)
  if (!is.na(h)) {
    p <- rmst(t$rec, h); q <- rmst(c$rec, h)
    r[c("rmst_hdaci", "rmst_control", "rmst_difference", "rmst_se")] <- c(p[1], q[1], p[1] - q[1], sqrt(p[2]^2 + q[2]^2))
  }
  rows[[k]] <- r
}
by_study <- do.call(rbind, rows); times <- do.call(rbind, times)

by_design <- list()
for (o in c("PFS", "OS")) for (des in c("RCT", "NRSI")) {
  s <- by_study[by_study$outcome == o & by_study$design == des, ]
  s2 <- s[!is.na(s$rmst_difference), ]
  p <- pool(s2$rmst_difference, s2$rmst_se)
  x <- times[times$outcome == o & times$design == des, ]
  x$study_id <- factor(x$study_id, levels = unique(x$study_id))
  cx <- coxph(Surv(time, status) ~ group + strata(study_id), data = x); ci <- exp(confint(cx))
  # hazard ratios estimated from P values replaced by those from the reconstructed data
  d <- est[est$outcome == o & est$design == des, ]
  i <- match(d$study_id, s$study_id); swap <- !is.na(i) & d$estimated_hr == "Y"
  d$yi[swap] <- log(s$hr[i[swap]])
  d$sei[swap] <- (log(s$hr_upper[i[swap]]) - log(s$hr_lower[i[swap]])) / (2 * Z975)
  q <- pool(d$yi, d$sei)
  by_design[[length(by_design) + 1]] <- data.frame(outcome = o, design = des, studies = nrow(s), participants = nrow(x),
    events = sum(x$status), rmst_difference = p$est, rmst_lower = p$lci, rmst_upper = p$uci, rmst_prediction_lower = p$pil,
    rmst_prediction_upper = p$piu, stratified_hr = exp(coef(cx)), stratified_lower = ci[1], stratified_upper = ci[2],
    ph_p = cox.zph(cx, transform = "km")$table["group", "p"], time_varying_p = time_varying(x, TRUE),
    meta_analysis_studies = q$k, replaced = sum(swap), replaced_hr = exp(q$est), replaced_lower = exp(q$lci),
    replaced_upper = exp(q$uci))
}
by_design <- do.call(rbind, by_design)
write.csv(by_study, "results/curves_by_study.csv", row.names = FALSE)
write.csv(by_design, "results/curves_by_design.csv", row.names = FALSE)
write.csv(times, "results/reconstructed_times.csv", row.names = FALSE)
print(by_design, digits = 3, row.names = FALSE)
