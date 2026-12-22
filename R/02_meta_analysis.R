# Step 2. Random-effects meta-analyses. Randomized (RCT) and non-randomized (NRSI) studies are analyzed separately; the
# two are combined only in a labeled secondary analysis.
# Input:  results/effect_estimates.csv
# Output: results/meta_analysis.csv, results/leave_one_out.csv
source("R/pooling_functions.R")
dat <- read.csv("results/effect_estimates.csv", stringsAsFactors = FALSE)
measure <- function(o) if (o %in% c("PFS", "OS", "PFS_TFH")) "HR" else "RR"
outcomes <- c("PFS", "OS", "CR", "ORR", "AE3_ANY", "AE3_NEUT", "AE3_THROMB", "AE3_ANEMIA", "AE3_INFECT", "AE3_FEBNEUT",
              "PFS_TFH")
res <- list(); loo <- list()
row <- function(o, des, analysis, d, method = "REML", r = NULL) {
  if (is.null(r)) r <- pool(d$yi, d$sei, method)
  res[[length(res) + 1]] <<- data.frame(outcome = o, design = des, analysis = analysis, k = r$k,
    participants = sum(d$n_hdaci) + sum(d$n_control), measure = measure(o), estimate = exp(r$est), lower = exp(r$lci),
    upper = exp(r$uci), prediction_lower = exp(r$pil), prediction_upper = exp(r$piu), tau2 = r$tau2, I2 = r$i2, p = r$p,
    interval = r$interval, studies = paste(d$study_label, collapse = "; "))
}
note <- function(o, des, analysis, k, p, tau2 = NA, I2 = NA, interval = "")
  res[[length(res) + 1]] <<- data.frame(outcome = o, design = des, analysis = analysis, k = k, participants = NA,
    measure = measure(o), estimate = NA, lower = NA, upper = NA, prediction_lower = NA, prediction_upper = NA,
    tau2 = tau2, I2 = I2, p = p, interval = interval, studies = "")

sensitivity <- list(
  "excluding critical (ROBINS-I) or high (RoB 2) risk of bias" = function(d) !d$risk_of_bias %in% c("Critical", "High"),
  "excluding historical controls" = function(d) d$control != "historical",
  "excluding conference abstracts and reports available only as abstracts" =
    function(d) d$conference_abstract != "Y" & d$abstract_only != "Y",
  "excluding studies conducted only in China" = function(d) d$region != "China",
  "excluding non-English reports" = function(d) d$non_english != "Y",
  "restricted to add-on designs (identical backbone)" = function(d) d$add_on_design == "Y",
  "excluding estimated hazard ratios" = function(d) d$estimated_hr != "Y",
  "excluding cohorts that enrolled participants under 18" = function(d) d$enrolled_under_18 != "Y")
subgroups <- c("line of therapy" = "line", "TFH phenotype" = "tfh", "backbone" = "backbone",
               "hypomethylating agent" = "hypomethylating_agent", "add-on design" = "add_on_design",
               "control group" = "control")

for (o in outcomes) {
  for (des in c("RCT", "NRSI")) {
    d <- dat[dat$outcome == o & dat$design == des & dat$use == "primary", ]
    if (!nrow(d)) next
    r <- pool(d$yi, d$sei)
    row(o, des, "primary", d, r = r)
    if (nrow(d) > 1) {
      row(o, des, "Paule-Mandel estimator", d, "PM")
      f <- rma(yi = d$yi, sei = d$sei, method = "DL"); pr <- predict(f)
      row(o, des, "DerSimonian-Laird model, Wald interval", d,
          r = list(k = f$k, est = as.numeric(f$beta), lci = f$ci.lb, uci = f$ci.ub, pil = pr$pi.lb, piu = pr$pi.ub,
                   tau2 = f$tau2, i2 = f$I2, p = f$pval, interval = "Wald"))
      f <- rma(yi = d$yi, sei = d$sei, method = "EE")
      row(o, des, "common-effect model", d,
          r = list(k = f$k, est = as.numeric(f$beta), lci = f$ci.lb, uci = f$ci.ub, pil = NA, piu = NA, tau2 = NA,
                   i2 = f$I2, p = f$pval, interval = "Wald"))
    }
    if (nrow(d) >= 3) for (i in seq_len(nrow(d))) {
      l <- pool(d$yi[-i], d$sei[-i])
      loo[[length(loo) + 1]] <- data.frame(outcome = o, design = des, omitted = d$study_label[i], k = l$k,
        estimate = exp(l$est), lower = exp(l$lci), upper = exp(l$uci), tau2 = l$tau2, I2 = l$i2)
    }
    if (nrow(d) >= 10) note(o, des, "Egger test", nrow(d), regtest(r$fit, model = "lm")$pval)
    ov <- dat[dat$outcome == o & dat$design == des & dat$use == "overlap", ]
    if (nrow(ov)) row(o, des, "Gu 2024 in place of Wang X 2026", rbind(d[d$study_id != "wangx2026", ], ov))
    for (s in names(sensitivity)) {
      ds <- d[sensitivity[[s]](d), ]
      if (nrow(ds) == nrow(d)) next
      if (nrow(ds)) row(o, des, s, ds) else note(o, des, s, 0, NA)
    }
  }
  d <- dat[dat$outcome == o & dat$design == "NRSI" & dat$use == "primary", ]
  for (g in names(subgroups)) {
    v <- d[[subgroups[[g]]]]
    if (nrow(d) < 4 || length(unique(v)) < 2) next
    for (l in sort(unique(v))) row(o, "NRSI", sprintf("subgroup, %s: %s", g, l), d[v == l, ])
    m <- rma(yi = d$yi, sei = d$sei, mods = ~ factor(v), method = "REML", test = "knha", control = CTL)
    note(o, "NRSI", paste("interaction test:", g), m$k, m$QMp, m$tau2, m$I2, "meta-regression, HKSJ F test")
  }
  both <- dat[dat$outcome == o & dat$use == "primary", ]
  if (length(unique(both$design)) == 2) row(o, "RCT and NRSI", "secondary analysis, designs combined", both)
}
res <- do.call(rbind, res); loo <- do.call(rbind, loo)
write.csv(res, "results/meta_analysis.csv", row.names = FALSE)
write.csv(loo, "results/leave_one_out.csv", row.names = FALSE)
print(subset(res, analysis == "primary", select = -studies), digits = 3, row.names = FALSE)
