# Reconstruction of participant-level times from the coordinates of published Kaplan-Meier curves.
# Reconstructed data approximate the published curves; they are not individual participant data.
suppressPackageStartupMessages({library(IPDfromKM); library(survival)})

# one run of the Guyot algorithm (IPDfromKM); returns data.frame(time, status)
guyot_run <- function(tt, ss, n, trisk = NULL, nrisk = NULL, tot.events = NULL) {
  dat <- data.frame(time = tt, surv = ss)
  prep <- suppressWarnings(preprocess(dat = dat, trisk = trisk, nrisk = nrisk, totalpts = if (is.null(nrisk)) n else NULL,
                                      maxy = 1))
  est <- suppressWarnings(getIPD(prep = prep, armID = 1, tot.events = tot.events))
  rec <- est$IPD[, c("time", "status")]
  rec[order(rec$time), ]
}

# Guyot algorithm without numbers at risk, censoring spread evenly over the whole curve. The algorithm is run with a
# trial value for the total number of events; fewer events mean more participants censored along the curve. The
# largest number of events that leaves no more than one participant under observation at the end of the curve is
# found by bisection.
guyot_even <- function(tt, ss, n) {
  t_end <- max(tt)
  left <- function(rec) sum(rec$status == 0 & rec$time >= t_end - 1e-6)
  full <- guyot_run(tt, ss, n)
  if (left(full) <= 1) return(full)
  lo <- 1; hi <- sum(full$status); best <- NULL
  while (hi - lo > 1) {
    mid <- floor((lo + hi) / 2)
    r <- tryCatch(guyot_run(tt, ss, n, tot.events = mid), error = function(e) NULL)
    if (is.null(r)) {lo <- mid; next}
    if (left(r) <= 1) {best <- r; lo <- mid} else hi <- mid
  }
  if (is.null(best)) best <- tryCatch(guyot_run(tt, ss, n, tot.events = lo), error = function(e) full)
  best
}

# Step-height method, for small arms in which single events are visible as separate steps. At each drop the fraction
# lost, q = 1 - S_after / S_before, equals events / number at risk. The number still under observation is carried
# forward from the previous drop. Each pair (events d, number at risk nj) is scored by
#   how well d / nj reproduces q (normal error, reading error of about one pixel or 8% of q),
#   how plausible the implied number censored since the previous drop is (binomial, with censoring times of the
#   participants who never have an event taken as uniform over the rest of the curve), and
#   a penalty of log(rho) for each event tied with another at the same time,
# and the best pair is kept. Participants censored between two drops are spread evenly between them; those left after
# the last drop are spread evenly up to the end of the curve.
step_height <- function(tt, ss, n, rho = 0.1) {
  o <- order(tt); tt <- tt[o]; ss <- cummin(pmin(ss[o], 1))
  N <- length(tt); t_end <- max(tt); s_end <- min(ss)
  time <- c(); status <- c()
  atrisk <- n; s_model <- 1; t_prev <- 0
  i <- 1
  while (i <= N && atrisk > 0) {
    if (s_model - ss[i] < max(0.35 / n, 0.4 * s_model / atrisk)) {i <- i + 1; next}   # reading noise, or carried forward
    # a step drawn across neighboring pixel columns is read at the level where it settles: further falls in the
    # next columns (up to 4) are added while each is smaller than 0.6 of one event step; a larger fall is a new event
    j <- i
    while (j < N && j - i < 4 && ss[j] - ss[j + 1] > 0.0015 && ss[j] - ss[j + 1] < 0.6 * s_model / atrisk) j <- j + 1
    q <- (s_model - ss[j]) / s_model
    sq <- max(0.004 / s_model, 0.08 * q) / 2
    pc <- min(0.95, max(0.01, min(1, s_end / s_model) * (tt[i] - t_prev) / max(t_end - t_prev, 1e-6)))
    best <- NULL
    for (d in 1:atrisk) {
      n0 <- min(atrisk, max(d, round(d / q)))
      for (nj in unique(pmin(atrisk, pmax(d, n0 + (-2:2))))) {
        lp <- dbinom(atrisk - nj, atrisk, pc, log = TRUE) + (d - 1) * log(rho) - 0.5 * ((d / nj - q) / sq)^2
        if (is.null(best) || lp > best[3]) best <- c(d, nj, lp)
      }
    }
    d <- best[1]; nj <- best[2]
    cens <- atrisk - nj
    if (cens > 0) {
      time <- c(time, t_prev + (1:cens) / (cens + 1) * (tt[i] - t_prev)); status <- c(status, rep(0L, cens))
    }
    time <- c(time, rep(tt[i], d)); status <- c(status, rep(1L, d))
    atrisk <- nj - d
    s_model <- s_model * (1 - d / nj); t_prev <- tt[i]
    i <- j + 1
  }
  if (atrisk > 0) {
    tc <- if (t_end > t_prev) t_prev + (1:atrisk) / atrisk * (t_end - t_prev) else rep(t_end, atrisk)
    time <- c(time, tc); status <- c(status, rep(0L, atrisk))
  }
  out <- data.frame(time = time, status = status)
  out[order(out$time, -out$status), ]
}

# Distance between the Kaplan-Meier curve of reconstructed data and the digitized curve, in percentage points. At each
# of 300 times the digitized curve may be read anywhere within +/- delta months, so that a small shift of a step in
# time is not counted as a large error. Returned: the largest and mean distance over the whole curve, the largest
# distance while at least 'few' participants remain under observation in the reconstructed data ("main"), and, for
# the tail with fewer participants, the largest distance expressed in event steps (one step = S / number at risk).
band_dev <- function(rec, tt, ss, delta = NULL, few = 5) {
  o <- order(tt); tt <- tt[o]; ss <- cummin(pmin(ss[o], 1))
  t_end <- max(tt)
  if (is.null(delta)) delta <- max(0.25, 0.01 * t_end)
  g <- seq(0, t_end, length.out = 300)
  sd <- stats::stepfun(tt, c(1, ss))
  f <- survfit(Surv(time, status) ~ 1, data = rec)
  sr <- stats::stepfun(f$time, c(1, f$surv))(g)
  hi <- sd(pmax(g - delta, 0)); lo <- sd(pmin(g + delta, t_end))
  dv <- 100 * pmax(lo - sr, sr - hi, 0)
  R <- sapply(g, function(x) sum(rec$time >= x - 1e-9))
  main <- R >= few
  step <- 100 * pmax(sr, hi) / pmax(R, 1)
  c(max = max(dv), mean = mean(dv), main = if (any(main)) max(dv[main]) else 0,
    tail_steps = if (any(!main)) max(dv[!main] / pmax(step[!main], 1e-9)) else 0)
}

# Candidate reconstructions in order of preference:
#   (1) Guyot algorithm with the published numbers at risk;
#   (2) without numbers at risk, the step-height method for arms of up to 'small' participants and the Guyot algorithm
#       with evenly spread censoring for larger arms, then the other of the two.
# A candidate is accepted when its Kaplan-Meier curve stays within 'accept' percentage points of the digitized curve
# for as long as at least five participants remain under observation, and within the height of one event step after
# that (with so few participants one step is the resolution of the curve). The first accepted candidate is kept; if
# none is accepted, the closest is kept and flagged. rule = "end" gives the sensitivity analysis for curves without
# published numbers at risk: Guyot algorithm with no censoring before the end of the curve.
reconstruct <- function(tt, ss, n, trisk = NULL, nrisk = NULL, rule = c("auto", "end"), accept = 3, small = 30) {
  rule <- match.arg(rule)
  has_nar <- !is.null(nrisk) && length(nrisk) > 1
  cand <- list()
  add <- function(name, fun) {
    r <- tryCatch(fun(), error = function(e) NULL)
    if (is.null(r) || !nrow(r) || any(!is.finite(r$time))) return(FALSE)
    dv <- band_dev(r, tt, ss)
    cand[[name]] <<- list(rec = r, basis = name, dev_max = dv[["max"]], dev_mean = dv[["mean"]], dev_main = dv[["main"]],
                          tail_steps = dv[["tail_steps"]])
    dv[["main"]] <= accept && dv[["tail_steps"]] <= 1
  }
  if (has_nar && add("numbers at risk", function() guyot_run(tt, ss, n, trisk, nrisk)))
    return(c(cand[["numbers at risk"]], flag = ""))
  if (rule == "end" && !has_nar) {
    add("no censoring before the end", function() guyot_run(tt, ss, n))
    if (length(cand)) return(c(cand[[1]], flag = ""))
  }
  ord <- if (n <= small) c("step height", "even censoring") else c("even censoring", "step height")
  for (k in ord) {
    ok <- if (k == "step height") add(k, function() step_height(tt, ss, n)) else add(k, function() guyot_even(tt, ss, n))
    if (ok) return(c(cand[[k]], flag = if (has_nar) "numbers at risk did not reproduce the curve" else ""))
  }
  best <- cand[[which.min(sapply(cand, function(x) x$dev_main + 3 * pmax(x$tail_steps - 1, 0)))]]
  c(best, flag = sprintf("no rule within %g points of the curve; closest kept", accept))
}

# A curve that falls to 0% ends with an event of the last participant under observation. The Guyot algorithm carries the
# censoring rate of the previous interval into the stretch after the last published number at risk and can censor that
# participant instead; when the reconstructed curve does not reach 0%, the last censored participant is made an event at
# the time of the final drop, and the reconstruction is checked again.
end_event <- function(x, tt, ss) {
  if (min(ss) > 0.01 || x$basis == "published individual values") return(x)
  f <- survfit(Surv(time, status) ~ 1, data = x$rec)
  if (min(f$surv) <= 0.01) return(x)
  td <- min(tt[ss <= 0.01])
  k <- which(x$rec$status == 0)
  k <- k[which.max(x$rec$time[k])]
  x$rec$time[k] <- td; x$rec$status[k] <- 1L
  x$rec <- x$rec[order(x$rec$time, -x$rec$status), ]
  bd <- band_dev(x$rec, tt, ss)
  x$dev_max <- bd[["max"]]; x$dev_mean <- bd[["mean"]]; x$dev_main <- bd[["main"]]; x$tail_steps <- bd[["tail_steps"]]
  x$end_event <- TRUE
  x
}

km_summary <- function(rec, times = c(12, 24, 36)) {
  f <- survfit(Surv(time, status) ~ 1, data = rec)
  md <- unname(summary(f)$table["median"])
  s <- summary(f, times = times, extend = TRUE)$surv
  tmax <- max(rec$time)
  s[times > tmax] <- NA
  c(n = nrow(rec), events = sum(rec$status), median = md, setNames(100 * s, paste0("s", times)), t_max = tmax)
}
