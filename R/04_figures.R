# Step 4. Forest plots, reconstructed curves and funnel plots.
# Input:  results/effect_estimates.csv, results/reconstructed_times.csv, data/curve_list.csv, data/curves/
# Output: figures/ (TIFF and PNG, 600 dpi)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(survival)})
source("R/pooling_functions.R")
dir.create("figures", showWarnings = FALSE)
dat <- read.csv("results/effect_estimates.csv", stringsAsFactors = FALSE)
INK <- "#1a1a1a"; BLUE <- "#1f4e79"; GREY <- "#7a7a7a"; FONT <- "Arial"
f2 <- function(x) formatC(x, format = "f", digits = 2)

save_figure <- function(p, name, width, height) {
  ragg::agg_tiff(file.path("figures", paste0(name, ".tiff")), width = width, height = height, units = "in", res = 600,
                 compression = "lzw", background = "white"); print(p); invisible(dev.off())
  ragg::agg_png(file.path("figures", paste0(name, ".png")), width = width, height = height, units = "in", res = 600,
                background = "white"); print(p); invisible(dev.off())
}

# One forest plot. Everything is placed on a horizontal scale from 0 to 1; the plotting area runs from X0 to X1.
forest <- function(outcome, design, title, ticks, left, right) {
  d <- dat[dat$outcome == outcome & dat$design == design & dat$use == "primary", ]
  r <- pool(d$yi, d$sei)
  hr <- outcome %in% c("PFS", "OS"); X0 <- 0.47; X1 <- 0.73
  lim <- log(range(ticks)); px <- function(v) X0 + (v - lim[1]) / diff(lim) * (X1 - X0)
  cut <- function(v) pmin(pmax(v, lim[1]), lim[2])
  k <- nrow(d); d$y <- rev(seq_len(k)) + 2; top <- k + 3.1
  d$w <- r$weights
  d$name <- paste0(d$study_label, ifelse(d$estimated_hr == "Y", "*", ""))
  d$a <- if (hr) d$n_hdaci else paste0(d$events_hdaci, "/", d$n_hdaci)
  d$b <- if (hr) d$n_control else paste0(d$events_control, "/", d$n_control)
  d$lo <- d$yi - Z975 * d$sei; d$hi <- d$yi + Z975 * d$sei
  tot <- if (hr) c(sum(d$n_hdaci), sum(d$n_control)) else
    c(paste0(sum(d$events_hdaci), "/", sum(d$n_hdaci)), paste0(sum(d$events_control), "/", sum(d$n_control)))
  tk <- data.frame(x = px(log(ticks)), l = format(ticks, drop0trailing = TRUE, trim = TRUE))
  dia <- data.frame(x = px(cut(c(r$lci, r$est, r$uci, r$est))), y = 1.6 + c(0, .3, 0, -.3))
  S <- 2.75
  txt <- function(x, y, l, h = 0, face = "plain", col = INK, size = S)
    annotate("text", x = x, y = y, label = l, hjust = h, family = FONT, fontface = face, colour = col, size = size)
  p <- ggplot() + theme_void(base_family = FONT) +
    annotate("segment", x = 0, xend = 1, y = top - .5, yend = top - .5, linewidth = .35, colour = INK) +
    annotate("segment", x = px(0), xend = px(0), y = .45, yend = top - .5, linewidth = .3, colour = GREY) +
    annotate("segment", x = px(r$est), xend = px(r$est), y = 1.6, yend = top - .5, linewidth = .3, colour = BLUE, linetype = "22") +
    geom_segment(data = d, aes(x = px(cut(lo)), xend = px(cut(hi)), y = y, yend = y), linewidth = .4, colour = INK) +
    geom_point(data = d, aes(x = px(yi), y = y, size = w), shape = 15, colour = BLUE) +
    scale_size_area(max_size = 3.4, limits = c(0, NA), guide = "none") +
    geom_polygon(data = dia, aes(x, y), fill = BLUE, colour = BLUE) +
    txt(0, top, "Study", face = "bold") + txt(.345, top, "HDACi", .5, "bold") + txt(.425, top, "Control", .5, "bold") +
    txt(.835, top, sprintf("%s (95%% CI)", if (hr) "HR" else "RR"), .5, "bold") + txt(1, top, "Weight", 1, "bold") +
    txt(0, d$y, d$name) + txt(.345, d$y, d$a, .5) + txt(.425, d$y, d$b, .5) +
    txt(.835, d$y, sprintf("%s (%s to %s)", f2(exp(d$yi)), f2(exp(d$lo)), f2(exp(d$hi))), .5) +
    txt(1, d$y, sprintf("%.1f%%", d$w), 1) +
    txt(0, 1.6, "Random-effects estimate", face = "bold") + txt(.345, 1.6, tot[1], .5, "bold") + txt(.425, 1.6, tot[2], .5, "bold") +
    txt(.835, 1.6, sprintf("%s (%s to %s)", f2(exp(r$est)), f2(exp(r$lci)), f2(exp(r$uci))), .5, "bold") +
    annotate("segment", x = X0, xend = X1, y = .45, yend = .45, linewidth = .35, colour = INK) +
    annotate("segment", x = tk$x, xend = tk$x, y = .45, yend = .3, linewidth = .35, colour = INK) +
    txt(tk$x, 0, tk$l, .5, size = 2.45) +
    txt(px(0) - .012, -.62, left, 1, size = 2.45) + txt(px(0) + .012, -.62, right, 0, size = 2.45) +
    labs(title = title) + coord_cartesian(xlim = c(0, 1), ylim = c(-.9, top + .4), expand = FALSE, clip = "off") +
    theme(plot.title = element_text(size = 9, face = "bold", colour = INK, margin = margin(b = 3)),
          plot.margin = margin(4, 6, 2, 6))
  # arrowheads where an interval runs beyond the axis
  for (i in which(d$lo < lim[1])) p <- p + annotate("segment", x = X0 + .004, xend = X0 - .004, y = d$y[i], yend = d$y[i],
    arrow = arrow(length = unit(.05, "in"), type = "closed"), linewidth = .3, colour = INK)
  for (i in which(d$hi > lim[2])) p <- p + annotate("segment", x = X1 - .004, xend = X1 + .004, y = d$y[i], yend = d$y[i],
    arrow = arrow(length = unit(.05, "in"), type = "closed"), linewidth = .3, colour = INK)
  het <- paste0("τ² = ", formatC(r$tau2, format = "f", digits = 3), "; I² = ", round(r$i2), "%")
  if (!is.na(r$pil)) {
    a <- cut(r$pil); b <- cut(r$piu)
    p <- p + annotate("segment", x = px(a), xend = px(b), y = .95, yend = .95, linewidth = .9, colour = BLUE) +
      txt(0, .95, paste0("95% prediction interval (", het, ")")) +
      txt(.835, .95, sprintf("%s to %s", f2(exp(r$pil)), f2(exp(r$piu))), .5)
    if (r$pil < lim[1]) p <- p + annotate("segment", x = X0 + .004, xend = X0 - .004, y = .95, yend = .95,
      arrow = arrow(length = unit(.05, "in"), type = "closed"), linewidth = .3, colour = BLUE)
    if (r$piu > lim[2]) p <- p + annotate("segment", x = X1 - .004, xend = X1 + .004, y = .95, yend = .95,
      arrow = arrow(length = unit(.05, "in"), type = "closed"), linewidth = .3, colour = BLUE)
  } else p <- p + txt(0, .95, het)
  attr(p, "rows") <- top + 1.3
  p
}
stack <- function(...) {
  p <- list(...)
  wrap_plots(p, ncol = 1, heights = sapply(p, function(x) attr(x, "rows") + 1))
}
height <- function(...) sum(sapply(list(...), function(x) attr(x, "rows") + 1.6)) * 0.185

HL <- "Favors HDAC inhibitor"; HR <- "Favors control"
hrt <- c(.1, .25, .5, 1, 2, 4); rrt <- c(.25, .5, 1, 2, 4)
main <- list(
  Figure_2 = list(forest("PFS", "RCT", "A. Randomized trials", hrt, HL, HR), forest("PFS", "NRSI", "B. Non-randomized studies", hrt, HL, HR)),
  Figure_3 = list(forest("OS", "RCT", "A. Randomized trials", hrt, HL, HR), forest("OS", "NRSI", "B. Non-randomized studies", hrt, HL, HR)),
  Figure_4 = list(forest("CR", "RCT", "A. Randomized trials", rrt, HR, HL), forest("CR", "NRSI", "B. Non-randomized studies", rrt, HR, HL)),
  Figure_S1 = list(forest("ORR", "RCT", "A. Randomized trials", rrt, HR, HL), forest("ORR", "NRSI", "B. Non-randomized studies", rrt, HR, HL)))
MF <- "Fewer events"; MM <- "More events"; aet <- c(.125, .25, .5, 1, 2, 4, 8)
main$Figure_S2 <- list(forest("AE3_NEUT", "NRSI", "A. Neutropenia", aet, MF, MM), forest("AE3_THROMB", "NRSI", "B. Thrombocytopenia", aet, MF, MM),
                       forest("AE3_ANEMIA", "NRSI", "C. Anemia", aet, MF, MM), forest("AE3_INFECT", "NRSI", "D. Infection", aet, MF, MM))
for (n in names(main)) save_figure(do.call(stack, main[[n]]), n, 7.1, do.call(height, main[[n]]))

# Figure S3: Kaplan-Meier curves of the reconstructed data over the digitized curves
x <- read.csv("results/reconstructed_times.csv", stringsAsFactors = FALSE)
arms <- read.csv("data/curve_list.csv", stringsAsFactors = FALSE)
step <- function(t, s) data.frame(time = c(0, t), survival = c(1, s))
km <- list(); dg <- list()
for (i in seq_len(nrow(arms))) {
  a <- arms[i, ]; g <- as.integer(a$arm == "HDAC inhibitor")
  z <- x[x$study_id == a$study_id & x$outcome == a$outcome & x$group == g, ]
  f <- survfit(Surv(time, status) ~ 1, data = z)
  tag <- data.frame(panel = paste0(sub(" \\(.*", "", a$study_label), ", ", a$outcome),
                    arm = if (g) "HDAC inhibitor plus chemotherapy" else "Control")
  km[[i]] <- cbind(step(f$time, f$surv), tag)
  d <- read.csv(file.path("data/curves", paste0(a$curve, ".csv"))); d <- d[order(d$time), ]
  dg[[i]] <- cbind(data.frame(time = d$time, survival = d$survival), tag)
}
km <- do.call(rbind, km); dg <- do.call(rbind, dg); lev <- unique(km$panel)
km$panel <- factor(km$panel, lev); dg$panel <- factor(dg$panel, lev)
COL <- c("HDAC inhibitor plus chemotherapy" = "#1f4e79", "Control" = "#c55a11")
p <- ggplot(km, aes(time, 100 * survival, colour = arm)) + geom_step(linewidth = .5) +
  geom_step(data = dg, aes(group = arm), linetype = "11", linewidth = .4, colour = "black") +
  facet_wrap(~panel, ncol = 4, scales = "free_x") + scale_colour_manual(values = COL, name = NULL, breaks = names(COL)) +
  scale_x_continuous(breaks = scales::breaks_pretty(4)) + scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Months", y = "Survival (%)") + theme_bw(base_size = 8, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = .2, colour = "grey90"), legend.position = "bottom",
        strip.background = element_rect(fill = "white"), strip.text = element_text(face = "bold"))
save_figure(p, "Figure_S3", 7.1, 8.2)

# Figure S4: funnel plots
funnel_plot <- function(o, title) {
  d <- dat[dat$outcome == o & dat$design == "NRSI" & dat$use == "primary", ]
  r <- pool(d$yi, d$sei); m <- max(d$sei) * 1.08
  tri <- data.frame(x = c(r$est - Z975 * m, r$est, r$est + Z975 * m), y = c(m, 0, m))
  eg <- regtest(r$fit, model = "lm")$pval
  tk <- if (o == "ORR") c(.8, 1, 1.25, 1.5, 2) else c(.125, .25, .5, 1, 2, 4, 8)
  tk <- tk[log(tk) >= min(tri$x, d$yi) - .1 & log(tk) <= max(tri$x, d$yi) + .1]
  ggplot(d, aes(yi, sei)) + geom_polygon(data = tri, aes(x, y), fill = "grey95", colour = "grey60", linetype = "22", linewidth = .3) +
    annotate("segment", x = r$est, xend = r$est, y = 0, yend = m, linewidth = .4, colour = BLUE) + geom_point(size = 1.6, colour = INK) +
    scale_y_reverse(expand = expansion(c(0, 0))) + scale_x_continuous(breaks = log(tk), labels = format(tk, drop0trailing = TRUE, trim = TRUE)) +
    labs(title = title, subtitle = sprintf("Egger test P = %s (%d studies)", if (eg < .1) sprintf("%.3f", eg) else f2(eg), nrow(d)),
         x = sprintf("%s (log scale)", if (o %in% c("PFS", "OS")) "Hazard ratio" else "Risk ratio"), y = "Standard error") +
    theme_classic(base_size = 8, base_family = FONT) + theme(plot.title = element_text(face = "bold", size = 8.5))
}
p <- funnel_plot("PFS", "A. Progression-free survival") + funnel_plot("OS", "B. Overall survival") +
  funnel_plot("CR", "C. Complete response") + funnel_plot("ORR", "D. Overall response") + plot_layout(ncol = 2)
save_figure(p, "Figure_S4", 7.1, 5.8)
cat("figures written\n")
