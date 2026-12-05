# R/analysis/fig_a3b_fpr_time_dgst.R
#
# Follow-up to Figure A3: does the Delta R^2 > 0 false-positive rate under symmetric migration
# follow time since the branch began ("still settling") or the change in G_ST ("differentiating
# now") rather than the level of G_ST?
#   (1) Delta R^2 > 0 (gamma = 1/2) against generations since generation 2000, bins of 100
#       generations (4 censuses per lineage per bin), one line per symmetric rate.
#   (2) Delta R^2 > 0 against the rate of change of G_ST: centred difference
#       G_ST(t + 50) - G_ST(t - 50) within each lineage and branch, i.e. G_ST per 100
#       generations (generation 2000 from the burn-in row); binned at the pooled deciles, each
#       rate plotted at its own mean within a bin (>= 100 censuses from >= 10 lineages).
#   Intervals: lineage-clustered bootstrap, the 100 lineages resampled, B = 10,000.
# Run from the repository root. Writes local/figures/fig-fpr-vs-time-v1.{png,csv} and
# local/figures/fig-fpr-vs-dgst-v1.{png,csv}.

suppressPackageStartupMessages(library(ggplot2))
load("data/derived/lineages_1170/results_sym050.rda"); extra <- ln_census
load("data/derived/lineages_1170/results.rda"); d <- rbind(ln_census, extra)

RATES <- c("Symmetric (m = 0.050)" = "m = 0.050 (Nm = 5)", "Symmetric (m = 0.025)" = "m = 0.025 (Nm = 2.5)",
           "Symmetric (m = 0.010)" = "m = 0.010 (Nm = 1)", "Symmetric (m = 0.005)" = "m = 0.005 (Nm = 0.5)",
           "Symmetric (m = 0.0025)" = "m = 0.0025 (Nm = 0.25)")
COLS <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"), RATES)
SHPS <- setNames(c(16, 17, 15, 18, 25), RATES)

# branch rows plus each lineage's generation-2000 row, copied into every branch, for the difference
b0 <- d[d$scenario == "Burn-in" & d$generation == 2000, c("lineage", "Gst")]
br <- d[d$scenario %in% names(RATES) & d$generation > 2000, ]
g <- merge(br[, c("lineage", "scenario", "generation", "Gst")],
           data.frame(lineage = rep(b0$lineage, each = length(RATES)), scenario = rep(names(RATES), nrow(b0)),
                      generation = 2000, Gst = rep(b0$Gst, each = length(RATES))), all = TRUE)
key <- function(l, s, t) paste(l, s, t)
G <- setNames(g$Gst, key(g$lineage, g$scenario, g$generation))
br$dGst <- G[key(br$lineage, br$scenario, br$generation + 50)] - G[key(br$lineage, br$scenario, br$generation - 50)]

s <- br[br$graph_ok == 1 & !is.na(br$dR2_g05), ]
s$series <- factor(RATES[s$scenario], RATES)
s$y <- s$dR2_g05 > 0

LIN <- sort(unique(s$lineage)); set.seed(20261205)
W <- t(rmultinom(10000L, length(LIN), rep(1, length(LIN))))
boot <- function(x) {
  k <- tabulate(match(x$lineage[x$y], LIN), length(LIN)); n <- tabulate(match(x$lineage, LIN), length(LIN))
  bt <- as.vector(W %*% k) / pmax(as.vector(W %*% n), 1)
  c(fpr = sum(k) / sum(n), lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)), n = sum(n), lineages = sum(n > 0))
}
by_bins <- function(x, bins, xval) do.call(rbind, lapply(split(x, list(x$series, bins), drop = TRUE), function(z) {
  if (nrow(z) < 100 || length(unique(z$lineage)) < 10) return(NULL)
  data.frame(series = z$series[1], x = xval(z), t(boot(z)))
}))
theme_fig <- theme_minimal(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left", panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3), axis.text = element_text(colour = "#666666"))
draw <- function(r, xlab, xscale = NULL) {
  p <- ggplot(r, aes(x, fpr, colour = series, fill = series, shape = series)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
    scale_colour_manual(values = COLS, name = NULL) + scale_fill_manual(values = COLS, name = NULL) +
    scale_shape_manual(values = SHPS, name = NULL) +
    scale_y_continuous(labels = scales::percent, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = expression("False-positive rate, "*Delta*R^2 > 0)) +
    guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) + theme_fig
  if (!is.null(xscale)) p <- p + xscale
  p
}
dir.create("local/figures", showWarnings = FALSE)

## (1) time since the branch began
tb <- cut(s$generation - 2000, seq(0, 2000, 100))
r1 <- by_bins(s, tb, function(z) mean(z$generation - 2000))
write.csv(r1, "local/figures/fig-fpr-vs-time-v1.csv", row.names = FALSE)
ggsave("local/figures/fig-fpr-vs-time-v1.png",
       draw(r1, "Generations since the branch began (bins of 100)", scale_x_continuous(breaks = seq(0, 2000, 250))),
       width = 9, height = 4.6, dpi = 200, bg = "white")

## (2) rate of change of G_ST
s2 <- s[!is.na(s$dGst), ]
db <- cut(s2$dGst, unique(quantile(s2$dGst, seq(0, 1, 0.1))), include.lowest = TRUE)
r2 <- by_bins(s2, db, function(z) mean(z$dGst))
write.csv(r2, "local/figures/fig-fpr-vs-dgst-v1.csv", row.names = FALSE)
ggsave("local/figures/fig-fpr-vs-dgst-v1.png",
       draw(r2, expression("Change in "*G[ST]*" per 100 generations (centred)")) +
         geom_vline(xintercept = 0, colour = "#bdbdbd", linewidth = 0.4),
       width = 9, height = 4.6, dpi = 200, bg = "white")

## ---- printed summaries ------------------------------------------------------------------
cat("Peak of Delta R^2 > 0 by rate (100-generation bins):\n")
print(do.call(rbind, lapply(split(r1, r1$series), function(z) data.frame(series = z$series[1],
  peak_gen = z$x[which.max(z$fpr)], peak = round(max(z$fpr), 3), first = round(z$fpr[1], 3), last = round(z$fpr[nrow(z)], 3),
  below5_after_peak = { a <- z[z$x > z$x[which.max(z$fpr)], ]; i <- which(a$fpr < 0.05)[1]; if (is.na(i)) NA else a$x[i] }))), row.names = FALSE)
cat("\nMean change in G_ST per 100 generations, by rate and 250-generation window:\n")
print(round(tapply(s2$dGst, list(cut(s2$generation - 2000, seq(0, 2000, 250)), s2$series), mean), 4))
cat("\nLogistic fits on pooled censuses (deviance explained, %): level of G_ST vs change vs both, with rate\n")
f <- function(fm) { m <- glm(fm, binomial, s2); round(100 * (1 - m$deviance / m$null.deviance), 2) }
print(c(Gst = f(y ~ Gst), dGst = f(y ~ dGst), both = f(y ~ Gst + dGst),
        rate = f(y ~ series), rate_Gst = f(y ~ series + Gst), rate_dGst = f(y ~ series + dGst),
        rate_both = f(y ~ series + Gst + dGst), time = f(y ~ poly(I(generation - 2000), 3)),
        rate_time = f(y ~ series * poly(I(generation - 2000), 3))))
