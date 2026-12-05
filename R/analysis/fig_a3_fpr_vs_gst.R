# R/analysis/fig_a3_fpr_vs_gst.R
#
# Figure A3 (local/results_v2.md): false-positive rate against G_ST under symmetric
# migration, one series per migration rate, so it shows whether the rates fall on one curve.
#   Censuses   five symmetric branches (generations 2025-4000) and the burn-in
#              (m = 0.025, generations 1000-2000), every census with a Population Graph
#   Bins       deciles of G_ST over all those censuses pooled; within a bin each series is
#              plotted at its own mean G_ST, if it has >= 100 censuses from >= 10 lineages
#   Tests      gamma = 1/2: source-sink gradient test p < 0.05; Delta R^2 > 0
#   Intervals  lineage-clustered bootstrap: resample the 100 lineages with replacement,
#              B = 10,000, the same resamples for every series and bin; 2.5% and 97.5% quantiles
# Run from the repository root. Writes local/figures/fig-fpr-vs-gst-v2.{png,csv} and prints
# a check of the lowest G_ST bin for the m = 0.050 branch (early vs later censuses).

suppressPackageStartupMessages(library(ggplot2))
load("data/derived/lineages_1170/results_sym050.rda"); extra <- ln_census
load("data/derived/lineages_1170/results.rda"); d <- rbind(ln_census, extra)

RATES <- c("Symmetric (m = 0.050)" = "m = 0.050 (Nm = 5)", "Symmetric (m = 0.025)" = "m = 0.025 (Nm = 2.5)",
           "Symmetric (m = 0.010)" = "m = 0.010 (Nm = 1)", "Symmetric (m = 0.005)" = "m = 0.005 (Nm = 0.5)",
           "Symmetric (m = 0.0025)" = "m = 0.0025 (Nm = 0.25)")
BURN <- "Burn-in, m = 0.025 (gen 1000-2000)"
s <- d[d$graph_ok == 1 & !is.na(d$Gst) &
         ((d$scenario %in% names(RATES) & d$generation > 2000) |
          (d$scenario == "Burn-in" & d$generation >= 1000)), ]
s$series <- ifelse(s$scenario == "Burn-in", BURN, RATES[s$scenario])
s$series <- factor(s$series, c(RATES, BURN))
s$bin <- cut(s$Gst, unique(quantile(s$Gst, seq(0, 1, 0.1))), include.lowest = TRUE)

LIN <- sort(unique(s$lineage)); B <- 10000L
set.seed(20261205)
W <- t(rmultinom(B, length(LIN), rep(1, length(LIN))))   # B x lineages: resample counts

TESTS <- list("Source–sink test, p < 0.05" = function(x) x$p_g05 < 0.05,
              "ΔR² > 0" = function(x) x$dR2_g05 > 0)
rows <- list()
for (tn in names(TESTS)) for (sr in levels(s$series)) for (b in levels(s$bin)) {
  x <- s[s$series == sr & s$bin == b, ]
  y <- TESTS[[tn]](x); ok <- !is.na(y); x <- x[ok, ]; y <- y[ok]
  if (nrow(x) < 100 || length(unique(x$lineage)) < 10) next
  k <- tabulate(match(x$lineage[y], LIN), length(LIN)); n <- tabulate(match(x$lineage, LIN), length(LIN))
  bt <- as.vector(W %*% k) / pmax(as.vector(W %*% n), 1)
  rows[[length(rows) + 1L]] <- data.frame(test = tn, series = sr, bin = b, gst = mean(x$Gst), n = nrow(x),
                                          lineages = sum(n > 0), fpr = sum(k) / sum(n),
                                          lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)))
}
r <- do.call(rbind, rows)
r$test <- factor(r$test, names(TESTS)); r$series <- factor(r$series, levels(s$series))
dir.create("local/figures", showWarnings = FALSE)
write.csv(r, "local/figures/fig-fpr-vs-gst-v2.csv", row.names = FALSE)

cols <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#8c8c8c"), levels(s$series))
shps <- setNames(c(16, 17, 15, 18, 25, 1), levels(s$series))
p <- ggplot(r, aes(gst, fpr, colour = series, fill = series, shape = series)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.4) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5, alpha = 0.7) +
  geom_line(linewidth = 0.5, alpha = 0.8) +
  geom_point(size = 2.1) +
  facet_wrap(~ test, nrow = 1) +
  scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  scale_shape_manual(values = shps, name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = expression(G[ST]~"of the census"), y = "False-positive rate") +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left", panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.text = element_text(colour = "#666666"), strip.text = element_text(face = "bold", hjust = 0),
        panel.spacing.x = unit(1.5, "lines"))
ggsave("local/figures/fig-fpr-vs-gst-v2.png", p, width = 10, height = 4.8, dpi = 200, bg = "white")

## ---- checks -----------------------------------------------------------------------------
cat("Bin composition (censuses per series):\n")
print(table(s$bin, s$series)[, levels(s$series)])
lo <- s[s$series == RATES[["Symmetric (m = 0.050)"]] & s$bin == levels(s$bin)[1], ]
cat("\nm = 0.050, lowest G_ST bin: Delta R^2 > 0 by generation window\n")
print(aggregate(cbind(fp_dR2 = dR2_g05 > 0, fp_S = p_g05 < 0.05, n = 1) ~ I(generation <= 2250), lo,
                function(v) if (all(v == 1)) length(v) else round(mean(v), 3)))
m5 <- s[s$series == RATES[["Symmetric (m = 0.050)"]], ]
cat("\nm = 0.050, all censuses: by 250-generation window\n")
print(aggregate(cbind(Gst = Gst, fp_dR2 = dR2_g05 > 0, fp_S = p_g05 < 0.05) ~ cut(generation, seq(2000, 4000, 250)),
                m5, function(v) round(mean(v), 3)))
