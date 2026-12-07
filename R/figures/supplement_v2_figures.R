# R/figures/supplement_v2_figures.R
#
# Supplement figures for the 100-lineage run (gstudio 1.17.0), analogs of the preprint's
# Figures S1, S2, S5 and S6. Each writes media/v2/fig-S<k>.png (300 dpi) and its plotted values
# to media/v2/fig-S<k>.csv; captions go in media/v2/captions.md, not in the images.
#
#   figS1  information loss: mean |Delta| and Delta-bar (gamma = 1/2) of every Redistributed
#          census against polymorphic loci per deme, with the locus-subsample null
#          (R/simulation/information_null_1170.R)
#   figS2  Symmetric baseline: C_D, diameter and mean |Delta| (gamma = 1/2) over the burn-in and
#          the Symmetric (m = 0.025) branch, with the exponential fit to the burn-in
#   figS5  bandwidth (R/simulation/bandwidth_sweep_1170.R)
#   figS6  sampling intensity (R/simulation/sampling_intensity_1170.R)
#
# Run from the repository root:  Rscript R/figures/supplement_v2_figures.R [figS1 figS2 figS5 figS6]

source("R/analysis/supplement_v2_results.R")              # D, PB, CG, rate(), with_core(), grp_label() (main guarded)
source("R/figures/results_v2_figures.R")                  # theme_v2, palette (main guarded)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

NCOL5 <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")

## ---- Figure S1: information loss ---------------------------------------------------------------
figS1 <- function() {
  inf <- readRDS(file.path(OUTD, "information_null.rds"))
  br <- seq(0, 13, 0.5); mid <- br[-1] - 0.25
  band <- function(v) inf |> mutate(b = cut(n_poly_pop, br, include.lowest = TRUE, labels = FALSE)) |> group_by(b) |>
    summarise(n = n(), med = median(.data[[v]]), lo = quantile(.data[[v]], 0.05), hi = quantile(.data[[v]], 0.95), .groups = "drop") |>
    filter(n >= 20) |> mutate(x = mid[b], var = v)
  nb <- bind_rows(band("mean_abs_delta"), band("dbar")) |> mutate(var = ifelse(var == "dbar", "dbar_g05", "mean_abs_delta_g05"))
  pts <- D |> filter(scenario == "Redistributed", generation > 2000) |>
    select(lineage, generation, n_poly_pop, mean_abs_delta_g05, dbar_g05) |>
    tidyr::pivot_longer(c(mean_abs_delta_g05, dbar_g05), names_to = "var", values_to = "y") |> filter(!is.na(y))
  VL <- c(mean_abs_delta_g05 = "Mean |Δ|", dbar_g05 = "Signed mean Δ̄")
  pts$var <- factor(VL[pts$var], VL); nb$var <- factor(VL[nb$var], VL)
  p <- ggplot() +
    geom_hline(data = data.frame(var = factor(VL[2], VL), y = 0), aes(yintercept = y), colour = "#b5b5b5", linewidth = 0.3) +
    geom_point(data = pts, aes(n_poly_pop, y), colour = RCOL[[2]], alpha = 0.18, size = 0.6, stroke = 0) +
    geom_ribbon(data = nb, aes(x, ymin = lo, ymax = hi), fill = "#3d3d3a", alpha = 0.18) +
    geom_line(data = nb, aes(x, med), colour = "#3d3d3a", linewidth = 0.7) +
    geom_vline(xintercept = 4.5, linetype = "dashed", colour = "#3d3d3a", linewidth = 0.4) +
    facet_wrap(~ var, ncol = 1, scales = "free_y", strip.position = "top") +
    scale_x_continuous(breaks = c(0, 2, 4.5, 8, 12, 16, 20), labels = c("0", "2", "4.5", "8", "12", "16", "20")) +
    labs(x = "Polymorphic loci per deme (mean)", y = NULL) + theme_v2()
  ggsave(file.path(OUT, "fig-S1.png"), p, width = 7, height = 6.5, dpi = 300, bg = "white")
  write.csv(nb, file.path(OUT, "fig-S1-null.csv"), row.names = FALSE)
  cat(sprintf("fig-S1: %d Redistributed censuses; null bins %d\n", n_distinct(paste(pts$lineage, pts$generation)), nrow(nb)))
}

## ---- Figure S2: Symmetric baseline -------------------------------------------------------------
figS2 <- function() {
  VL <- c(CD = "Mean degree centrality", diameter = "Diameter", mean_abs_delta_g05 = "Mean |Δ| (γ = ½)")
  x <- D |> filter(scenario %in% c("Burn-in", REF)) |> select(lineage, generation, all_of(names(VL))) |>
    tidyr::pivot_longer(all_of(names(VL)), names_to = "var", values_to = "y")
  s <- x |> group_by(var, generation) |> summarise(m = mean(y, na.rm = TRUE), sd = sd(y, na.rm = TRUE), n = sum(!is.na(y)), .groups = "drop")
  fits <- bind_rows(lapply(names(VL), function(v) {
    b <- s |> filter(var == v, generation <= 2000)
    f <- nls(m ~ yinf + (y0 - yinf) * exp(-generation / tau), data = b, algorithm = "port",
             start = list(yinf = tail(b$m, 1), y0 = b$m[1], tau = 300), lower = c(-Inf, -Inf, 1), upper = c(Inf, Inf, 1e5))
    cf <- coef(f); g <- seq(25, 4000, 25)
    data.frame(var = v, generation = g, fit = cf[["yinf"]] + (cf[["y0"]] - cf[["yinf"]]) * exp(-g / cf[["tau"]]),
               part = ifelse(g <= 2000, "fit", "projection"), tau = cf[["tau"]])
  }))
  s$var <- factor(VL[s$var], VL); fits$var <- factor(VL[fits$var], VL)
  p <- ggplot(s, aes(generation)) +
    geom_ribbon(aes(ymin = m - sd, ymax = m + sd), fill = RCOL[[2]], alpha = 0.2) +
    geom_line(aes(y = m), colour = RCOL[[2]], linewidth = 0.6) +
    geom_line(data = fits, aes(y = fit, linetype = part), colour = "#3d3d3a", linewidth = 0.6) +
    geom_vline(xintercept = 2000, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.4) +
    scale_linetype_manual(values = c(fit = "solid", projection = "22"), labels = c("Exponential fit to the burn-in", "Projection"), name = NULL) +
    facet_wrap(~ var, ncol = 1, scales = "free_y") +
    scale_x_continuous(breaks = seq(0, 4000, 1000)) + labs(x = "Generation", y = NULL) + theme_v2()
  ggsave(file.path(OUT, "fig-S2.png"), p, width = 7, height = 7, dpi = 300, bg = "white")
  write.csv(s, file.path(OUT, "fig-S2.csv"), row.names = FALSE)
  print(fits |> distinct(var, tau))
}

## ---- Figure S5: bandwidth ----------------------------------------------------------------------
figS5 <- function() {
  sw <- ld(file.path(OUTD, "bandwidth_sweep.rda"))$sweep |> filter(!is.na(setting), !(failed %in% TRUE)) |> with_core() |>
    mutate(group = grp_label(sample, core))
  POS <- c(NN = -2.6, `0.25` = -2, `0.35` = -1.5, `0.50` = -1, `0.71` = -0.5, `1.00` = 0, `1.41` = 0.5, `2.00` = 1, flat = 1.6)
  sw <- sw |> filter(setting %in% names(POS)) |> mutate(xpos = POS[setting])
  SYMS <- c("Burn-in", "Symmetric (m = 0.025)", "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)")
  SCOL <- setNames(c(BURN_COL, RCOL[[2]], RCOL[[4]], RCOL[[5]]), SYMS)
  ACOL <- c(Redistributed = "#2a78d6", Obstructed = "#d55181")
  ALLC <- c(SCOL, ACOL)
  CS <- scale_colour_manual(values = ALLC, limits = names(ALLC), name = NULL, drop = FALSE)
  rt <- function(d, y) d |> group_by(group, setting, xpos) |> group_modify(~ { r <- rate(.x$lineage, y(.x)); tibble(est = r[["est"]], lo = r[["lo"]], hi = r[["hi"]]) }) |> ungroup()
  sym <- sw |> filter(group %in% SYMS); pl <- sw |> filter(core == "plateau")
  a <- rt(sym, function(d) d$p < 0.05) |> mutate(panel = "a")
  b <- rt(pl, function(d) d$p < 0.05) |> mutate(scen = sub(",.*", "", group), panel = "b")
  cc <- sw |> filter(group %in% c(SYMS, "Redistributed, plateau core", "Obstructed, plateau core")) |> group_by(group, setting, xpos) |>
    summarise(est = median(abs(cor_Sk), na.rm = TRUE), .groups = "drop") |> mutate(panel = "c")
  d1 <- rt(sym, function(d) d$dR2 > 0); d2 <- rt(pl, function(d) d$dR2 > 0) |> mutate(scen = sub(",.*", "", group))
  # lineages placing sources upstream: lineage-median r(S, x) < 0
  e <- sw |> filter(core %in% c("plateau", "decay")) |> group_by(sample, core, setting, xpos, lineage) |> summarise(r = median(r_S, na.rm = TRUE), .groups = "drop") |>
    group_by(sample, core, setting, xpos) |> summarise(est = mean(r < 0, na.rm = TRUE), n = sum(!is.na(r)), .groups = "drop")
  XS <- scale_x_continuous(breaks = POS, labels = c("NN", "0.25", "", "0.5", "", "1", "", "2", "flat"), minor_breaks = NULL)
  vl <- geom_vline(xintercept = c(-1, 0), linetype = c("dashed", "solid"), colour = "#b5b5b5", linewidth = 0.3)
  h5 <- geom_hline(yintercept = 0.05, linetype = "dotted", colour = "#3d3d3a", linewidth = 0.4)
  pct <- scale_y_continuous(labels = function(v) paste0(100 * v))
  pa <- ggplot(a, aes(xpos, est, colour = group)) + vl + h5 + geom_line() + geom_point(size = 1.3) + XS + pct +
    CS + labs(x = "γ", y = "Source–sink p < 0.05 (%)", tag = "a") + theme_v2()
  pb_ <- ggplot(b, aes(xpos, est, colour = scen)) + vl + geom_ribbon(aes(ymin = lo, ymax = hi, fill = scen), alpha = 0.15, colour = NA) +
    geom_line() + geom_point(size = 1.3) + XS + pct + CS + scale_fill_manual(values = ACOL, guide = "none") +
    labs(x = "γ", y = "Plateau power (%)", tag = "b") + theme_v2()
  pc_ <- ggplot(cc |> mutate(kind = ifelse(grepl("plateau", group), sub(",.*", "", group), group)), aes(xpos, est, colour = kind)) + vl +
    geom_line() + geom_point(size = 1.3) + XS + CS +
    labs(x = "γ", y = "Median |cor(S, k)|", tag = "c") + theme_v2()
  pd <- ggplot() + vl + h5 +
    geom_line(data = d1, aes(xpos, est, colour = group)) + geom_point(data = d1, aes(xpos, est, colour = group), size = 1.3) +
    geom_line(data = d2, aes(xpos, est, colour = scen)) + geom_point(data = d2, aes(xpos, est, colour = scen), size = 1.3) +
    XS + pct + CS + labs(x = "γ", y = "ΔR² > 0 (%)", tag = "d") + theme_v2()
  pe <- ggplot(e, aes(xpos, est, colour = sample, linetype = core)) + vl + geom_line() + geom_point(size = 1.3) + XS + pct +
    CS + scale_linetype_manual(values = c(plateau = "plateau core", decay = "decay core") |> (\(z) c(plateau = "solid", decay = "22"))(), labels = c(plateau = "Plateau core", decay = "Decay core"), name = NULL) +
    labs(x = "γ", y = "Lineages with sources upstream (%)", tag = "e") + theme_v2()
  noc <- guides(colour = "none")
  pd <- pd + guides(colour = guide_legend(order = 1, ncol = 1))
  pe <- pe + noc + guides(linetype = guide_legend(order = 2, ncol = 1))
  p <- (pa + noc | pb_ + noc) / (pc_ + noc | pd) / (pe | guide_area()) + plot_layout(guides = "collect") &
    theme(legend.position = "right")
  ggsave(file.path(OUT, "fig-S5.png"), p, width = 10, height = 10, dpi = 300, bg = "white")
  write.csv(bind_rows(a, b, cc, d1 |> mutate(panel = "d"), d2 |> mutate(panel = "d"), e |> mutate(panel = "e")), file.path(OUT, "fig-S5.csv"), row.names = FALSE)
}

## ---- Figure S6: sampling intensity -------------------------------------------------------------
figS6 <- function() {
  r <- ld(file.path(OUTD, "sampling_intensity.rda"))$res |> filter(scheme == "spread")
  NL5 <- setNames(NCOL5, paste("n =", c(100, 50, 30, 20, 10)))
  cal <- r |> filter(scenario == REF, lineage <= 50) |> group_by(K, n) |> summarise(cut = max(0, quantile(dR2, 0.95, na.rm = TRUE)), .groups = "drop")
  rt <- function(d, y) d |> group_by(scenario, K, n) |> group_modify(~ { z <- rate(.x$lineage, y(.x)); tibble(est = z[["est"]], lo = z[["lo"]], hi = z[["hi"]]) }) |>
    ungroup() |> mutate(nl = factor(paste("n =", n), names(NL5)))
  A <- rt(r |> filter(scenario %in% ASYM), function(d) d$p_S < 0.05)
  B <- rt(r |> filter(scenario %in% ASYM, lineage > 50) |> inner_join(cal, by = c("K", "n")), function(d) d$dR2 > d$cut)
  C <- rt(r |> filter(!scenario %in% ASYM), function(d) d$p_S < 0.05)
  Dd <- rt(r |> filter(!scenario %in% ASYM), function(d) d$dR2 > 0)
  XK <- scale_x_log10(breaks = c(5, 8, 10, 12, 15, 18, 21, 25), minor_breaks = NULL)
  pct <- scale_y_continuous(labels = function(v) paste0(100 * v))
  h5 <- geom_hline(yintercept = 0.05, linetype = "dotted", colour = "#3d3d3a", linewidth = 0.4)
  pw <- function(d, tag, ylab) ggplot(d, aes(K, est, colour = nl, linetype = scenario)) + geom_line() + geom_point(size = 1.1) +
    XK + pct + coord_cartesian(ylim = c(0, 1)) + scale_colour_manual(values = NL5, name = NULL) +
    scale_linetype_manual(values = c(Redistributed = "solid", Obstructed = "22"), limits = c("Redistributed", "Obstructed"), name = NULL) + labs(x = "Demes sampled (K)", y = ylab, tag = tag) + theme_v2()
  fp <- function(d, tag, ylab) ggplot(d, aes(K, est, colour = nl, linetype = scenario)) + h5 +
    geom_ribbon(data = d |> filter(scenario == REF), aes(ymin = lo, ymax = hi, fill = nl), alpha = 0.10, colour = NA, show.legend = FALSE) +
    geom_line() + geom_point(size = 1.1) + XK + pct + scale_colour_manual(values = NL5, name = NULL) + scale_fill_manual(values = NL5, guide = "none") +
    scale_linetype_manual(values = setNames(c("solid", "22"), c(REF, "Symmetric (m = 0.005)")), limits = c(REF, "Symmetric (m = 0.005)"), name = NULL) +
    labs(x = "Demes sampled (K)", y = ylab, tag = tag) + theme_v2()
  p <- (pw(A, "A", "Source–sink power, plateau core (%)") | pw(B, "B", "ΔR² power at the calibrated cutoff (%)")) /
       (fp(C, "C", "Source–sink false positives (%)") | fp(Dd, "D", "ΔR² > 0 false positives (%)")) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.box = "horizontal")
  ggsave(file.path(OUT, "fig-S6.png"), p, width = 11, height = 8, dpi = 300, bg = "white")
  write.csv(bind_rows(A |> mutate(panel = "A"), B |> mutate(panel = "B"), C |> mutate(panel = "C"), Dd |> mutate(panel = "D")) |> select(-nl),
            file.path(OUT, "fig-S6.csv"), row.names = FALSE)
}

if (sys.nframe() == 0L) {
  ids <- commandArgs(TRUE); if (!length(ids)) ids <- c("figS1", "figS2", "figS5", "figS6")
  for (id in ids) get(id)()
}
