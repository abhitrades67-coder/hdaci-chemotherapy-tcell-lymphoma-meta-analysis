# Step 1. Effect estimate and standard error (log scale) of every study and outcome.
#   counts         log risk ratio, with 0.5 added to every cell when an arm has no events or only events
#   hazard ratio   logarithm and standard error from the reported 95% confidence interval; strata of one study are
#                  combined by inverse variance
#   P value        method of Tierney and colleagues: V = events * n1 * n0 / (n1 + n0)^2, log HR = direction * z / sqrt(V)
# Input:  data/studies.csv, data/reported_values.csv
# Output: results/effect_estimates.csv
Z975 <- qnorm(0.975)
val <- read.csv("data/reported_values.csv", stringsAsFactors = FALSE)
stu <- read.csv("data/studies.csv", stringsAsFactors = FALSE)
dir.create("results", showWarnings = FALSE)

one <- function(r) {
  if (r$type == "counts") {
    cc <- if (r$events_hdaci %in% c(0, r$n_hdaci) || r$events_control %in% c(0, r$n_control)) 0.5 else 0
    a <- r$events_hdaci + cc; b <- r$n_hdaci + 2 * cc; c <- r$events_control + cc; d <- r$n_control + 2 * cc
    return(c(log((a / b) / (c / d)), sqrt(1 / a - 1 / b + 1 / c - 1 / d)))
  }
  if (r$type == "p_value") {
    v <- r$events * r$n_hdaci * r$n_control / (r$n_hdaci + r$n_control)^2
    return(c(r$direction * qnorm(1 - r$p_value / 2) / sqrt(v), 1 / sqrt(v)))
  }
  y <- log(r$hr) * if (r$hr_inverted == "Y") -1 else 1
  c(y, (log(r$hr_upper) - log(r$hr_lower)) / (2 * Z975))
}

est <- t(sapply(seq_len(nrow(val)), function(i) one(val[i, ])))
val$yi <- est[, 1]; val$sei <- est[, 2]
key <- paste(val$study_id, val$outcome)
rows <- lapply(unique(key), function(k) {
  d <- val[key == k, ]
  if (nrow(d) > 1) {
    w <- 1 / d$sei^2
    d$yi[1] <- sum(w * d$yi) / sum(w); d$sei[1] <- 1 / sqrt(sum(w))
    d$stratum[1] <- "strata combined"
  }
  d[1, ]
})
out <- do.call(rbind, rows)
out$estimate <- exp(out$yi); out$lower <- exp(out$yi - Z975 * out$sei); out$upper <- exp(out$yi + Z975 * out$sei)
out$estimated_hr <- ifelse(out$type == "p_value", "Y", "N")
out <- merge(out, stu, by = "study_id", sort = FALSE)
# overall survival in Zong 2024 was adjusted for age, IPI and transplantation; its other results were not
out$risk_of_bias[out$study_id == "zong2024" & out$outcome == "OS"] <- "Serious"
out$order <- match(paste(out$study_id, out$outcome), unique(key))
out <- out[order(out$order), ]; out$order <- NULL
write.csv(out, "results/effect_estimates.csv", row.names = FALSE)
cat(nrow(out), "effect estimates written\n")
