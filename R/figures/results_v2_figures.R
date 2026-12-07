# R/figures/results_v2_figures.R
#
# Main-text figures for the v2 results (local/v2_figures_tables_todo.md) from the 100-lineage
# run on gstudio 1.17.0. One function per figure; each writes media/v2/fig-<id>.png (300 dpi)
# and its values to media/v2/fig-<id>.csv. Captions are drafted in media/v2/captions.md, not
# in the images. Phases, data and the lineage-clustered bootstrap come from
# R/analysis/results_v2.R.
#
#   fig2  calibration: (a) G_ST, H_S, D_G through generations 0-4000 by symmetric rate;
#         (b) false-positive rate against census G_ST, source-sink and Delta R^2 > 0;
#         (c) Delta R^2 > 0 against generations since the branch began, one panel per rate
#   fig4  directional isolation through time: R^2 cGD and Delta R^2 for Symmetric
#         (m = 0.025), Redistributed and Obstructed, median and IQR; phase strip
#   fig5  divMigrate against w_{j|i}: rho with the true matrix through time, and the share of
#         censuses with a usable divMigrate matrix, all seven branches
#   fig3  (needs replay_S_nm.rda) median S per deme through generations 1800-4000, and the
#         source-sink rejection rate and share r(S,x) < 0 through time; phase strip
#
# Run from the repository root:  Rscript R/figures/results_v2_figures.R [fig2 fig4 fig5 fig3]

source("R/analysis/results_v2.R")                         # data, phases, bootstrap (main guarded)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUT <- "media/v2"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

RLAB <- c("Symmetric (m = 0.050)" = "m = 0.050 (N×m = 5)", "Symmetric (m = 0.025)" = "m = 0.025 (N×m = 2.5)",
          "Symmetric (m = 0.010)" = "m = 0.010 (N×m = 1)", "Symmetric (m = 0.005)" = "m = 0.005 (N×m = 0.5)",
          "Symmetric (m = 0.0025)" = "m = 0.0025 (N×m = 0.25)")
RCOL <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"), RLAB)
RSHP <- setNames(c(16, 17, 15, 18, 25), RLAB)
BURN_COL <- "#8c8c8c"; INK <- "#3d3d3a"; LINE <- "#257de0"
PH_COL <- c(ascent = "#86b6ef", plateau = "#2a78d6", decay = "#104281")      # ordinal blue ramp (lineage_phases.R)
SLAB <- c("Symmetric (m = 0.025)" = "Symmetric (m = 0.025)", Redistributed = "Redistributed", Obstructed = "Obstructed")

theme_v2 <- function(base = 10) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.text = element_text(colour = "#666666"), strip.text = element_text(colour = INK, hjust = 0),
        legend.position = "top", legend.justification = "left", plot.tag = element_text(face = "bold"))

DF <- rbind(R0$ln_census, R7$ln_census)                    # with generation 0 (markers only)
q_by <- function(x, v, keys) x |> group_by(across(all_of(keys))) |>
  summarise(med = median(.data[[v]], na.rm = TRUE), lo = quantile(.data[[v]], 0.25, na.rm = TRUE),
            hi = quantile(.data[[v]], 0.75, na.rm = TRUE), n = sum(!is.na(.data[[v]])), .groups = "drop")

# share of lineages in each phase at each census (full intervals, not cores)
phase_share <- function(s) {
  p <- PB |> filter(scenario == s)
  g <- expand.grid(lineage = p$lineage, generation = GRID)
  g <- g |> left_join(p, by = "lineage") |>
    mutate(phase = ifelse(generation >= Fi, "decay", ifelse(generation >= pmin(Rpi, Fi), "plateau", "ascent")))
  g |> count(generation, phase) |> mutate(share = n / nrow(p), scenario = s,
                                         phase = factor(phase, names(PH_COL)))
}
strip_plot <- function(scen, xlim = c(2000, 4000)) {
  sh <- bind_rows(lapply(intersect(scen, ASYM), phase_share)) |> mutate(scenario = factor(SLAB[scenario], SLAB[scen]))
  none <- data.frame(scenario = factor(SLAB[setdiff(scen, ASYM)], SLAB[scen]))
  p <- ggplot(sh, aes(generation, share, fill = phase)) +
    geom_area(position = position_stack(reverse = TRUE), colour = NA) +
    scale_fill_manual(values = PH_COL, labels = c("Ascent", "Plateau", "Decay"), name = "Lineages in phase", drop = FALSE) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = c(0, 0)) +
    scale_x_continuous(limits = xlim, breaks = c(2500, 3000, 3500), expand = c(0, 0)) +
    facet_grid(. ~ scenario, drop = FALSE) + labs(x = "Generation", y = "Lineages") + theme_v2() +
    theme(panel.grid = element_blank(), strip.text = element_blank(), legend.position = "bottom")
  if (nrow(none)) p <- p + geom_text(data = none, aes(x = mean(xlim), y = 0.5, label = "no imposed direction"),
                                     inherit.aes = FALSE, colour = "#8a8984", size = 3)
  p
}

## ---- Figure 2: calibration ------------------------------------------------------------------
fig2 <- function() {
  # (a) time courses
  vars <- c(Gst = "G[ST]", Hs = "H[S]", diameter = "D[G]")
  burn <- DF |> filter(scenario == "Burn-in")
  br <- DF |> filter(scenario %in% SYM)
  start <- burn |> filter(generation == 2000)
  br <- bind_rows(br, bind_rows(lapply(SYM, function(s) start |> mutate(scenario = s))))
  a_dat <- bind_rows(lapply(names(vars), function(v) bind_rows(
    q_by(burn, v, "generation") |> mutate(series = "Burn-in (m = 0.025)"),
    q_by(br, v, c("scenario", "generation")) |> mutate(series = RLAB[scenario]) |> select(-scenario)) |>
      mutate(var = factor(vars[v], vars)))) |> filter(!is.na(med))
  a_dat$series <- factor(a_dat$series, c("Burn-in (m = 0.025)", RLAB))
  cols <- c("Burn-in (m = 0.025)" = BURN_COL, RCOL)
  pa <- ggplot(a_dat, aes(generation, med, colour = series, fill = series)) +
    geom_vline(xintercept = 2000, linetype = "dashed", colour = "#bdbdbd", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.5) +
    facet_wrap(~ var, nrow = 1, scales = "free_y", labeller = label_parsed) +
    scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
    scale_x_continuous(breaks = seq(0, 4000, 1000)) + labs(x = "Generation", y = "Median (IQR) over lineages") +
    guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) + theme_v2()
  # (b) false-positive rate against census G_ST
  s <- D |> filter(graph_ok == 1, !is.na(Gst), (scenario %in% SYM & generation > 2000) | (scenario == "Burn-in" & generation >= 1000))
  s$series <- factor(ifelse(s$scenario == "Burn-in", "Burn-in (m = 0.025)", RLAB[s$scenario]), levels(a_dat$series))
  s$bin <- cut(s$Gst, unique(quantile(s$Gst, seq(0, 1, 0.1))), include.lowest = TRUE)
  tests <- list("Source–sink test, p < 0.05" = function(x) x$p_g05 < 0.05, "ΔR² > 0" = function(x) x$dR2_g05 > 0)
  b_dat <- bind_rows(lapply(names(tests), function(tn) bind_rows(lapply(split(s, list(s$series, s$bin), drop = TRUE), function(z) {
    y <- tests[[tn]](z); if (sum(!is.na(y)) < 100 || length(unique(z$lineage[!is.na(y)])) < 10) return(NULL)
    r <- rate(z$lineage, y)
    data.frame(test = tn, series = z$series[1], bin = z$bin[1], gst = mean(z$Gst), fpr = r[["est"]], lo = r[["lo"]], hi = r[["hi"]],
               n = r[["n"]], na = r[["na"]], lineages = r[["lineages"]]) }))))
  b_dat$test <- factor(b_dat$test, names(tests)); b_dat$series <- factor(b_dat$series, levels(a_dat$series))
  shp <- c("Burn-in (m = 0.025)" = 1, RSHP)
  pb <- ggplot(b_dat, aes(gst, fpr, colour = series)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.4) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, alpha = 0.7) + geom_line(linewidth = 0.45, alpha = 0.8) +
    geom_point(aes(shape = series, size = n), fill = "white") +
    facet_wrap(~ test, nrow = 1) +
    scale_colour_manual(values = cols, name = NULL, guide = "none") + scale_shape_manual(values = shp, guide = "none") +
    scale_size_area(max_size = 3, name = "Censuses", breaks = c(200, 1000, 2000)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = expression(G[ST]~"of the census"), y = "False-positive rate") + theme_v2()
  # (c) Delta R^2 > 0 against generations since the branch began
  c_in <- D |> filter(scenario %in% SYM, generation > 2000, graph_ok == 1)
  c_in$tb <- cut(c_in$generation - 2000, seq(0, 2000, 200))
  c_dat <- bind_rows(lapply(split(c_in, list(c_in$scenario, c_in$tb), drop = TRUE), function(z) {
    r <- rate(z$lineage, z$dR2_g05 > 0)
    data.frame(series = RLAB[z$scenario[1]], x = mean(z$generation - 2000), fpr = r[["est"]], lo = r[["lo"]], hi = r[["hi"]],
               n = r[["n"]], na = r[["na"]]) }))
  c_dat$series <- factor(c_dat$series, RLAB)
  pc_ <- ggplot(c_dat, aes(x, fpr, colour = series, fill = series)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.5) + geom_point(size = 1.2) +
    facet_wrap(~ series, nrow = 1) +
    scale_colour_manual(values = RCOL, guide = "none") + scale_fill_manual(values = RCOL, guide = "none") +
    scale_x_continuous(breaks = c(0, 1000, 2000)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Generations since the branch began (bins of 200)", y = expression(Delta*R^2 > 0)) + theme_v2() +
    theme(strip.text = element_text(size = 8))
  p <- pa / pb / pc_ + plot_annotation(tag_levels = "a") + plot_layout(heights = c(1, 1.1, 0.8))
  ggsave(file.path(OUT, "fig-2.png"), p, width = 10, height = 10.5, dpi = 300, bg = "white")
  write.csv(a_dat, file.path(OUT, "fig-2a.csv"), row.names = FALSE)
  write.csv(b_dat, file.path(OUT, "fig-2b.csv"), row.names = FALSE)
  write.csv(c_dat, file.path(OUT, "fig-2c.csv"), row.names = FALSE)
  invisible(p)
}

## ---- Figure 4: directional isolation through time ---------------------------------------------
fig4 <- function() {
  scen <- c(REF, ASYM)
  x <- D |> filter(scenario %in% scen, generation > 2000)
  dat <- bind_rows(q_by(x, "r2_cgd_g05", c("scenario", "generation")) |> mutate(var = "R^2~cGD"),
                   q_by(x, "dR2_g05", c("scenario", "generation")) |> mutate(var = "Delta*R^2")) |>
    filter(n >= 10) |> mutate(scenario = factor(SLAB[scenario], SLAB[scen]), var = factor(var, c("R^2~cGD", "Delta*R^2")))
  zero <- data.frame(var = factor("Delta*R^2", levels(dat$var)), y = 0)
  top <- ggplot(dat, aes(generation, med)) +
    geom_hline(data = zero, aes(yintercept = y), colour = "#bdbdbd", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = LINE, alpha = 0.18) + geom_line(colour = LINE, linewidth = 0.5) +
    facet_grid(var ~ scenario, scales = "free_y", switch = "y", labeller = labeller(var = label_parsed)) +
    scale_x_continuous(limits = c(2000, 4000), breaks = c(2500, 3000, 3500), expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_v2() +
    theme(strip.placement = "outside", axis.text.x = element_blank())
  p <- top / strip_plot(scen) + plot_layout(heights = c(1, 0.18))
  ggsave(file.path(OUT, "fig-4.png"), p, width = 9.5, height = 6, dpi = 300, bg = "white")
  write.csv(dat, file.path(OUT, "fig-4.csv"), row.names = FALSE)
  invisible(p)
}

## ---- Figure 5: divMigrate against w_{j|i} -------------------------------------------------------
fig5 <- function() {
  scen <- c(SYM, ASYM); lab <- c(RLAB, Redistributed = "Redistributed", Obstructed = "Obstructed")
  x <- D |> filter(scenario %in% scen, generation > 2000) |> mutate(both = nm_ok == 1 & !is.na(w_rho_tr_g05) & !is.na(nm_rho_run))
  bin <- function(g) 2000 + 100 * ceiling((g - 2000) / 100) - 50     # 100-generation bins, plotted at the middle
  x$gb <- bin(x$generation)
  rho <- bind_rows(
    x |> filter(both) |> group_by(scenario, gb) |> summarise(med = median(w_rho_tr_g05), n = n(), .groups = "drop") |> mutate(series = "w (both defined)"),
    x |> filter(both) |> group_by(scenario, gb) |> summarise(med = median(nm_rho_run), n = n(), .groups = "drop") |> mutate(series = "Nm (both defined)"),
    x |> filter(!is.na(w_rho_tr_g05)) |> group_by(scenario, gb) |> summarise(med = median(w_rho_tr_g05), n = n(), .groups = "drop") |> mutate(series = "w (all censuses)")) |>
    filter(n >= 20) |> mutate(panel = factor(lab[scenario], lab), series = factor(series, c("w (both defined)", "w (all censuses)", "Nm (both defined)")))
  ok <- x |> group_by(scenario, gb) |> summarise(share = mean(nm_ok %in% 1), .groups = "drop") |> mutate(panel = factor(lab[scenario], lab))
  scol <- c("w (both defined)" = "#257de0", "w (all censuses)" = "#257de0", "Nm (both defined)" = "#f47230")
  slty <- c("w (both defined)" = "solid", "w (all censuses)" = "dotted", "Nm (both defined)" = "solid")
  mk <- function(sc) {
    r <- ggplot(rho |> filter(scenario %in% sc), aes(gb, med, colour = series, linetype = series)) +
      geom_hline(yintercept = 0, colour = "#bdbdbd", linewidth = 0.3) + geom_line(linewidth = 0.55) +
      facet_wrap(~ panel, nrow = 1, drop = TRUE) +
      scale_colour_manual(values = scol, name = NULL) + scale_linetype_manual(values = slty, name = NULL) +
      scale_x_continuous(limits = c(2000, 4000), breaks = c(2500, 3000, 3500)) + scale_y_continuous(limits = c(-0.25, 0.75)) +
      labs(x = NULL, y = expression("Median "*rho*" with the true matrix")) + theme_v2() + theme(axis.text.x = element_blank())
    o <- ggplot(ok |> filter(scenario %in% sc), aes(gb, share)) + geom_area(fill = "#f47230", alpha = 0.35) +
      geom_line(colour = "#f47230", linewidth = 0.4) + facet_wrap(~ panel, nrow = 1, drop = TRUE) +
      scale_x_continuous(limits = c(2000, 4000), breaks = c(2500, 3000, 3500)) +
      scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      labs(x = "Generation", y = "divMigrate\nusable") + theme_v2() + theme(strip.text = element_blank())
    list(r, o)
  }
  a <- mk(SYM); b <- mk(ASYM)
  design <- "AAAAA\nBBBBB\nCC###\nDD###"
  p <- wrap_plots(A = a[[1]], B = a[[2]], C = b[[1]], D = b[[2]], design = design) +
    plot_layout(heights = c(1, 0.35, 1, 0.35), guides = "collect") & theme(legend.position = "top")
  ggsave(file.path(OUT, "fig-5.png"), p, width = 11, height = 7.5, dpi = 300, bg = "white")
  write.csv(rho, file.path(OUT, "fig-5-rho.csv"), row.names = FALSE); write.csv(ok, file.path(OUT, "fig-5-usable.csv"), row.names = FALSE)
  invisible(p)
}

## ---- Figure 3: detection (needs the replay) -------------------------------------------------------
fig3 <- function() {
  E <- ld("data/derived/lineages_1170/replay_S_nm.rda")
  scen <- c(REF, ASYM)
  S <- E$S_deme |> filter(scenario %in% c("Burn-in", scen))
  burnS <- S |> filter(scenario == "Burn-in")
  S <- bind_rows(S |> filter(scenario != "Burn-in"), bind_rows(lapply(scen, function(s) burnS |> mutate(scenario = s))))
  hm <- S |> group_by(scenario, generation, deme) |> summarise(n = sum(!is.na(S)), S = median(S, na.rm = TRUE), .groups = "drop") |>
    filter(n >= 10) |> mutate(scenario = factor(SLAB[scenario], SLAB[scen]))
  lim <- max(abs(quantile(hm$S, c(0.005, 0.995), na.rm = TRUE)))
  top <- ggplot(hm, aes(generation, deme, fill = pmax(pmin(S, lim), -lim))) + geom_raster() +
    geom_vline(xintercept = 2000, linetype = "dashed", colour = "#666666", linewidth = 0.3) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim), name = "Median S") +
    scale_y_reverse(breaks = c(1, 5, 10, 15, 20, 25), expand = c(0, 0)) +
    scale_x_continuous(limits = c(1787.5, 4012.5), expand = c(0, 0)) + facet_grid(. ~ scenario) +
    labs(x = NULL, y = "Deme (upstream at top)") + theme_v2() + theme(axis.text.x = element_blank(), panel.grid = element_blank())
  x <- D |> filter(scenario %in% scen, generation > 2000)
  x$gb <- 2000 + 100 * ceiling((x$generation - 2000) / 100) - 50
  rt <- bind_rows(lapply(split(x, list(x$scenario, x$gb), drop = TRUE), function(z) {
    a <- rate(z$lineage, z$p_g05 < 0.05); b <- rate(z$lineage, z$r_S_g05 < 0)
    data.frame(scenario = z$scenario[1], gb = z$gb[1],
               series = c("Source–sink test, p < 0.05", "r(S,x) < 0 (sources upstream)"),
               est = c(a[["est"]], b[["est"]]), lo = c(a[["lo"]], b[["lo"]]), hi = c(a[["hi"]], b[["hi"]]), n = a[["n"]], na = a[["na"]]) })) |>
    filter(n >= 20) |> mutate(scenario = factor(SLAB[scenario], SLAB[scen]))
  mcol <- c("Source–sink test, p < 0.05" = "#257de0", "r(S,x) < 0 (sources upstream)" = "#f47230")
  mid <- ggplot(rt, aes(gb, est, colour = series, fill = series)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#8c8c8c", linewidth = 0.35) +
    geom_hline(yintercept = 0.5, linetype = "dotted", colour = "#8c8c8c", linewidth = 0.35) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) + geom_line(linewidth = 0.55) +
    facet_grid(. ~ scenario) + scale_colour_manual(values = mcol, name = NULL) + scale_fill_manual(values = mcol, name = NULL) +
    scale_x_continuous(limits = c(1787.5, 4012.5), expand = c(0, 0)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + labs(x = NULL, y = "Share of censuses") + theme_v2() +
    theme(strip.text = element_blank(), axis.text.x = element_blank())
  p <- top / mid / strip_plot(scen, c(1787.5, 4012.5)) + plot_layout(heights = c(1.2, 0.7, 0.16))
  ggsave(file.path(OUT, "fig-3.png"), p, width = 10, height = 7.5, dpi = 300, bg = "white")
  write.csv(hm, file.path(OUT, "fig-3-S.csv"), row.names = FALSE); write.csv(rt, file.path(OUT, "fig-3-rates.csv"), row.names = FALSE)
  invisible(p)
}

if (sys.nframe() == 0L) {
  ids <- commandArgs(TRUE); if (!length(ids)) ids <- c("fig2", "fig4", "fig5")
  for (id in ids) { cat("==", id, "\n"); get(id)() }
}
