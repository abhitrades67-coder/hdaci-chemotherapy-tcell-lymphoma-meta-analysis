# Random-effects pooling used in every script.
# Between-study variance by restricted maximum likelihood; Hartung-Knapp-Sidik-Jonkman (HKSJ) interval, replaced by the
# standard interval from the same model where the HKSJ interval is narrower; 95% prediction interval from a
# t distribution with k - 2 degrees of freedom when at least three studies contribute.
suppressPackageStartupMessages(library(metafor))

Z975 <- qnorm(0.975)
CTL <- list(stepadj = 0.5, maxiter = 1000)

pool <- function(yi, sei, method = "REML") {
  k <- length(yi)
  if (k == 1) {
    return(list(k = 1, est = yi, lci = yi - Z975 * sei, uci = yi + Z975 * sei, pil = NA, piu = NA, tau2 = NA, i2 = NA,
                p = 2 * pnorm(-abs(yi / sei)), interval = "single study", weights = 100, fit = NULL))
  }
  h <- rma(yi = yi, sei = sei, method = method, test = "knha", control = CTL)
  s <- rma(yi = yi, sei = sei, method = method, test = "z", control = CTL)
  std <- (s$ci.ub - s$ci.lb) > (h$ci.ub - h$ci.lb)
  g <- if (std) s else h
  half <- if (k >= 3) qt(0.975, k - 2) * sqrt(h$tau2 + g$se^2) else NA
  b <- as.numeric(g$beta)
  list(k = k, est = b, lci = g$ci.lb, uci = g$ci.ub, pil = b - half, piu = b + half, tau2 = h$tau2, i2 = h$I2,
       p = g$pval, interval = if (std) "standard" else "HKSJ", weights = weights(h), fit = h)
}
