# R/analysis/supplement_v2_results.R
#
# Supplement tables for the 100-lineage run (gstudio 1.17.0), one function per section; each
# writes local/supplement_v2_tables/<id>.md, and assemble() collects them into
# local/supplement_v2_results.md. Conventions as R/analysis/results_v2.R (census terms;
# gamma = 1/2 unless stated; 95% lineage-clustered bootstrap intervals, B = 10,000).
#
#   S3_phase   phase-boundary sensitivity: horizon < 4.5 / 6 / 8 polymorphic loci per deme,
#              end of ascent at 80 / 90 / 95% of the He-gradient rise (from results.rda)
#   S3_base    Symmetric baseline: exponential approach fitted to each lineage's burn-in
#              (generations 25-2000) for C_D, diameter and mean |Delta|, projected over the
#              Symmetric (m = 0.025) branch
#   S3_info    information loss: Redistributed censuses against the locus-subsample null
#              (R/simulation/information_null_1170.R)
#   S5_perm    permutation nulls (R/simulation/permutation_nulls_1170.R)
#   S8         bandwidth sweep and per-graph tuning (R/simulation/bandwidth_sweep_1170.R)
#   S10        sampling intensity and design-specific cutoffs (R/simulation/sampling_intensity_1170.R)
#   S10_6      Araptus design calibration (R/case_study/araptus_design_calibration_1170.R)
#   NULLCHK    null-generator check (R/analysis/popgraph_null_validation_1170.R)
#
# Run from the repository root:  Rscript R/analysis/supplement_v2_results.R [ids...]

source("R/analysis/results_v2.R")                         # D, PB machinery, rate(), mean_ci(), md_table(), ...
TAB_DIR <- "local/supplement_v2_tables"; dir.create(TAB_DIR, showWarnings = FALSE)
OUTD <- "data/derived/lineages_1170"
ld_ok <- function(f) if (file.exists(f)) ld(f) else NULL

## ---- S3.3: phase-boundary sensitivity ---------------------------------------------------------
bounds_variant <- function(rise = 0.9, horizon = 4.5) {
  base <- D |> filter(scenario == "Burn-in", generation >= 1900) |> group_by(lineage) |> summarise(b = mean(slope_int))
  one <- function(s, l) {
    x <- D |> filter(scenario == s, lineage == l, generation > 2000) |> arrange(generation)
    sm <- smooth_rise(x$generation, x$slope_int); b <- base$b[base$lineage == l]
    amp <- if (is.null(sm)) NA else max(sm$f) - b
    R <- if (is.null(sm)) NA else { i <- which(sm$f >= b + rise * amp)[1]; if (is.na(i)) NA else sm$g[i] }
    Fg <- x$generation[which(x$n_poly_pop < horizon)[1]]
    data.frame(scenario = s, lineage = l, amp = amp, R = R, F = if (length(Fg)) Fg else NA)
  }
  pb <- bind_rows(lapply(c(ASYM, REF), function(s) bind_rows(lapply(LIN, function(l) one(s, l)))))
  thr <- quantile(pb$amp[pb$scenario == REF], 0.95, na.rm = TRUE)
  pb |> filter(scenario %in% ASYM) |>
    mutate(reorganized = amp > thr, Rp = ifelse(reorganized, R, F), Fi = ifelse(is.na(F), Inf, F), Rpi = ifelse(is.na(Rp), Inf, Rp),
           asc_a = 2000, asc_b = pmin(Rpi, Fi), asc_b = ifelse(is.finite(asc_b), asc_b, 4000),
           pl_ok = Rpi < Fi, pl_a = ifelse(pl_ok, Rpi, NA), pl_b = ifelse(pl_ok, ifelse(is.finite(Fi), Fi, 4000), NA),
           de_ok = is.finite(Fi), de_a = ifelse(de_ok, Fi, NA), de_b = ifelse(de_ok, 4000, NA))
}
S3_phase <- function() {
  V <- list(`R 90%, F < 4.5 (main)` = c(0.9, 4.5), `F < 6` = c(0.9, 6), `F < 8` = c(0.9, 8),
            `R 80%` = c(0.8, 4.5), `R 95%` = c(0.95, 4.5))
  rows <- list()
  for (v in names(V)) {
    pb <- bounds_variant(V[[v]][1], V[[v]][2]); cg <- core_grid(pb)
    for (s in ASYM) {
      w <- cg |> filter(scenario == s) |> left_join(D |> filter(scenario == s), by = c("scenario", "lineage", "generation"))
      for (ph in c("ascent", "plateau", "decay")) {
        z <- w |> filter(phase == ph); if (!nrow(z)) next
        rows[[length(rows) + 1L]] <- data.frame(Variant = v, Scenario = label(s), Phase = ph, Censuses = nrow(z),
          Lineages = n_distinct(z$lineage), `Source–sink p < 0.05` = pc(rate(z$lineage, z$p_g05 < 0.05)),
          `r(S,x) < 0` = pc(rate(z$lineage, z$r_S_g05 < 0)), `ΔR² > 0` = pc(rate(z$lineage, z$dR2_g05 > 0)),
          `Median r(S,x)` = f3(med(z$r_S_g05), 2), check.names = FALSE)
      }
    }
  }
  bd <- bind_rows(lapply(names(V), function(v) { pb <- bounds_variant(V[[v]][1], V[[v]][2])
    pb |> group_by(scenario) |> summarise(Variant = v, Reorganized = sum(reorganized %in% TRUE), `R (reorganized)` = iqr(R[reorganized %in% TRUE]),
                                         `Reaching decay` = sum(!is.na(F)), F = iqr(F), .groups = "drop") |> mutate(scenario = label(scenario)) |>
      rename(Scenario = scenario) }))
  write_block("S3_phase", c("**Table S3.3a. Phase boundaries under alternative rules**, generations, median (IQR) over lineages; 100 lineages per scenario.", "",
                            md_table(bd |> relocate(Variant)), "",
                            "**Table S3.3b. Phase-core rates under alternative boundaries, γ = ½,** percent with 95% lineage-clustered intervals.", "", md_table(bind_rows(rows))))
}

## ---- S3.5: Symmetric baseline -----------------------------------------------------------------
S3_base <- function() {
  vars <- c(CD = "C̄_D", diameter = "D_G", mean_abs_delta_g05 = "mean |Δ| (γ = ½)", Gst = "G_ST")
  fit1 <- function(t, y) {
    ok <- !is.na(y); t <- t[ok]; y <- y[ok]; if (length(y) < 20) return(NULL)
    yi <- mean(tail(y, 10)); y0 <- y[1]
    tryCatch(nls(y ~ yinf + (y0_ - yinf) * exp(-t / tau), start = list(yinf = yi, y0_ = y0, tau = 300),
                 control = nls.control(maxiter = 200, warnOnly = TRUE), algorithm = "port",
                 lower = c(-Inf, -Inf, 1), upper = c(Inf, Inf, 1e5)), error = function(e) NULL)
  }
  rows <- list()
  for (v in names(vars)) {
    res <- bind_rows(lapply(LIN, function(l) {
      b <- D |> filter(scenario == "Burn-in", lineage == l) |> arrange(generation)
      f <- fit1(b$generation, b[[v]]); if (is.null(f)) return(data.frame(lineage = l, tau = NA, ok = FALSE))
      cf <- coef(f); fw <- D |> filter(scenario == REF, lineage == l)
      pr <- cf[["yinf"]] + (cf[["y0_"]] - cf[["yinf"]]) * exp(-fw$generation / cf[["tau"]])
      lvl2000 <- b[[v]][b$generation == 2000]
      data.frame(lineage = l, tau = cf[["tau"]], yinf = cf[["yinf"]], at2000 = cf[["yinf"]] + (cf[["y0_"]] - cf[["yinf"]]) * exp(-2000 / cf[["tau"]]),
                 resid_fwd = mean(fw[[v]] - pr, na.rm = TRUE), ok = TRUE, sd_fwd = sd(fw[[v]], na.rm = TRUE),
                 share_2000 = 1 - exp(-2000 / cf[["tau"]]))
    }))
    rows[[v]] <- data.frame(Quantity = vars[[v]], `Lineages fitted` = sum(res$ok), `τ, median (IQR)` = iqr(res$tau),
                            `Share of the approach completed by 2000, median` = f3(med(res$share_2000), 3),
                            `Mean forward residual (Symmetric m = 0.025, 2025–4000), median` = f3(med(res$resid_fwd), 4),
                            `Forward SD within lineage, median` = f3(med(res$sd_fwd), 4), check.names = FALSE)
  }
  write_block("S3_base", c("**Table S3.5. Symmetric baseline.** Exponential approach y = y∞ + (y₀ − y∞) e^(−t/τ) fitted by least squares to each lineage's burn-in censuses (generations 25–2000, every 25) and projected across its Symmetric (m = 0.025) branch. The forward residual is the mean of observed minus projected over generations 2025–4000.", "", md_table(bind_rows(rows))))
}

## ---- S3.4: information loss -------------------------------------------------------------------
S3_info <- function() {
  f <- file.path(OUTD, "information_null.rds"); if (!file.exists(f)) return(invisible(NULL))
  inf <- readRDS(f)
  bins <- c(0, 2, 3, 4, 5, 6, 8, 10, 12, 21)
  inf$bin <- cut(inf$n_poly_pop, bins, include.lowest = TRUE)
  band <- inf |> group_by(bin) |> summarise(n = n(), q50_abs = median(mean_abs_delta), q95_abs = quantile(mean_abs_delta, 0.95),
                                           q05_dbar = quantile(dbar, 0.05), q95_dbar = quantile(dbar, 0.95), .groups = "drop")
  r <- D |> filter(scenario == "Redistributed", generation > 2000, !is.na(mean_abs_delta_g05)) |> mutate(bin = cut(n_poly_pop, bins, include.lowest = TRUE)) |>
    left_join(band, by = "bin")
  t1 <- band |> transmute(`Polymorphic loci per deme` = as.character(bin), `Null graphs` = n, `Median mean |Δ|` = f3(q50_abs, 4),
                         `95th pct mean |Δ|` = f3(q95_abs, 4), `Δ̄ 90% range` = sprintf("%s to %s", f3(q05_dbar, 4), f3(q95_dbar, 4)))
  t2 <- r |> group_by(bin) |> summarise(Censuses = n(), above = mean(mean_abs_delta_g05 > q95_abs, na.rm = TRUE),
                                       dbar_out = mean(dbar_g05 < q05_dbar | dbar_g05 > q95_dbar, na.rm = TRUE), .groups = "drop") |>
    transmute(`Polymorphic loci per deme` = as.character(bin), `Redistributed censuses` = Censuses,
              `Mean |Δ| above null 95th pct` = ifelse(is.nan(above), "no null", sprintf("%.1f%%", 100 * above)),
              `Δ̄ outside null 90% range` = ifelse(is.nan(dbar_out), "no null", sprintf("%.1f%%", 100 * dbar_out)))
  write_block("S3_info", c("**Table S3.4a. Locus-subsample null (Symmetric m = 0.025, generations 2500 and 3000; 2–12 polymorphic loci, 3 subsets each, 100 lineages), γ = ½,** by the mean number of the chosen loci polymorphic within demes.", "", md_table(t1), "",
                           "**Table S3.4b. Redistributed censuses (2025–4000) against the null at the same polymorphism.**", "", md_table(t2)))
}

## ---- shared: label phase cores on a table with lineage / sample / generation --------------------
with_core <- function(d, scol = "sample") {
  d |> left_join(CG |> rename(core = phase), by = setNames(c("scenario", "lineage", "generation"), c(scol, "lineage", "generation")),
                 relationship = "many-to-many")
}
SAMPLE_ORDER <- c("Burn-in", "Symmetric (m = 0.050)", "Symmetric (m = 0.025)", "Symmetric (m = 0.010)", "Symmetric (m = 0.005)",
                  "Symmetric (m = 0.0025)", "Redistributed", "Obstructed")
grp_label <- function(sample, core) ifelse(sample %in% ASYM, paste0(sample, ", ", core, " core"), sample)

## ---- S5.4: permutation nulls --------------------------------------------------------------------
S5_perm <- function() {
  full <- file.exists(file.path(OUTD, "permutation_nulls_full.rda"))
  f <- file.path(OUTD, if (full) "permutation_nulls_full.rda" else "permutation_nulls.rda"); if (!file.exists(f)) return(invisible(NULL)); e <- ld(f)
  br_every <- if (full) 100 else 200; lab_txt <- if (full) "burn-in censuses 1550–2000 every 50" else "burn-in censuses 1600–2000 every 100"
  rw <- with_core(e$rew |> mutate(failed = as.logical(failed))) |>
    filter(!(sample %in% ASYM) | !is.na(core)) |> mutate(group = grp_label(sample, core))
  t1 <- rw |> group_by(group) |> group_modify(~ tibble(Censuses = nrow(.x), Failed = sum(.x$failed),
          `p < 0.05` = pc(rate(.x$lineage, ifelse(.x$failed, NA, .x$p < 0.05))),
          `Median z` = f3(med(.x$z), 2), `Median observed mean |Δ|` = f3(med(.x$obs), 4), `Median null mean` = f3(med(.x$null_mean), 4))) |>
    ungroup() |> rename(Sample = group)
  le <- e$loc_edges
  t2 <- tibble(`Edges` = nrow(le), Censuses = n_distinct(paste(le$lineage, le$generation)),
               `Centred p < 0.05` = pc(rate(le$lineage, le$p_centred < 0.05)), `Uncentred p < 0.05` = pc(rate(le$lineage, le$p_uncentred < 0.05)),
               `Median null mean Δ` = f3(med(le$null_mean), 4), `Median |null mean| / null SD` = f3(med(abs(le$null_mean) / le$null_sd), 2))
  deg <- le |> mutate(kdiff = abs(k_from - k_to), kd = cut(kdiff, c(-1, 0, 2, 5, Inf), c("0", "1–2", "3–5", "> 5"))) |>
    group_by(`|k_i − k_j|` = kd) |> group_modify(~ tibble(Edges = nrow(.x), `Centred p < 0.05` = pc(rate(.x$lineage, .x$p_centred < 0.05)),
                                                          `Median |null mean|` = f3(med(abs(.x$null_mean)), 4))) |> ungroup()
  write_block("S5_perm", c(paste0("**Table S5.4a. Rewiring null (asymmetry_network(), degree-preserving, 99 rewirings), statistic mean |Δ|, one-sided upper tail.** Burn-in generations 1550–2000 every 50; branches every ", br_every, " generations ", 2000 + br_every, "–4000; asymmetric branches restricted to phase cores."), "", md_table(t1), "",
                           paste0("**Table S5.4b. Label-permutation null (asymmetry_permutation(), 499 permutations), ", lab_txt, ", per edge.** Every edge is a symmetric-model edge, so each rate is a false-positive rate."), "", md_table(t2), "",
                           "**Table S5.4c. Label-permutation null by the degree difference of the edge's ends.**", "", md_table(deg)))
}

## ---- S8: bandwidth -------------------------------------------------------------------------------
S8 <- function() {
  f <- file.path(OUTD, "bandwidth_sweep.rda"); if (!file.exists(f)) return(invisible(NULL)); e <- ld(f)
  sw <- e$sweep |> filter(!is.na(setting)) |> with_core() |> filter(!(sample %in% ASYM) | core %in% c("plateau", "decay")) |>
    mutate(group = grp_label(sample, core))
  nfail <- sum(e$sweep$failed %in% TRUE)
  SETS <- c("NN", "0.25", "0.35", "0.50", "0.71", "1.00", "1.41", "2.00", "flat", "star")
  GR <- c("Burn-in", "Symmetric (m = 0.025)", "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)", "Redistributed, plateau core", "Obstructed, plateau core",
          "Redistributed, decay core", "Obstructed, decay core")
  tab <- function(stat, fun) {
    w <- sw |> filter(group %in% GR) |> group_by(group, setting) |> group_modify(~ tibble(v = fun(.x))) |> ungroup() |>
      mutate(setting = factor(setting, SETS), group = factor(group, GR)) |> arrange(group, setting) |>
      tidyr::pivot_wider(names_from = setting, values_from = v)
    names(w)[1] <- "Sample"; w$Sample <- as.character(w$Sample); w
  }
  r05 <- function(d) sprintf("%.1f", 100 * rate(d$lineage, d$p < 0.05)[["est"]])
  t_rej <- tab("rej", r05)
  t_rs <- tab("rS", function(d) f3(med(d$r_S), 2))
  t_dsh <- tab("dsh", function(d) f3(med(d$degree_share), 2))
  t_dr <- tab("dR", function(d) sprintf("%.1f", 100 * rate(d$lineage, d$dR2 > 0)[["est"]]))
  t_tr <- tab("tr", function(d) f3(med(d$w_rho_tr), 2))
  t_fw <- tab("fw", function(d) sprintf("%.1f", 100 * mean(d$w_fwd_gt, na.rm = TRUE)))
  t_sa <- tab("sa", function(d) f3(med(d$sign_agree05), 2))
  st <- sw |> filter(setting == "star", group %in% GR) |> group_by(Sample = factor(group, GR)) |>
    summarise(Graphs = n(), `γ*, median (IQR)` = sprintf("%.2f (%.2f–%.2f)", median(gamma), quantile(gamma, .25), quantile(gamma, .75)),
              `No root` = sum(gamma_star_flag == "no_root"), `Several roots` = sum(gamma_star_flag == "multi_root"),
              `Flat degree` = sum(gamma_star_flag == "flat_degree"), .groups = "drop") |> mutate(Sample = as.character(Sample))
  write_block("S8", c(sprintf("Settings: NN = nearest retained neighbour (γ → 0); γ = 0.25 … 2.00 in steps of √2; flat = γ → ∞ (w = 1/k); star = per-graph γ*, the largest root of cor(S(γ), S₀) = 0 on log₂γ ∈ [−2, 1]. Burn-in generations 1500–2000 every 50; symmetric branches every 100 generations; Redistributed and Obstructed every 50, restricted to phase cores. %d census × setting rows failed.", nfail), "",
    "**Table S8.1a. Source–sink test, p < 0.05 (%), by bandwidth.**", "", md_table(t_rej), "",
    "**Table S8.1b. Median r(S, x).**", "", md_table(t_rs), "",
    "**Table S8.1c. Degree share: median share of the variance in Δ_{i→j} explained by its degree-only term (R² of Δ on Δ⁰).**", "", md_table(t_dsh), "",
    "**Table S8.1d. ΔR² > 0 (%).**", "", md_table(t_dr), "",
    "**Table S8.1e. Spearman ρ of w with the true migration matrix, median.**", "", md_table(t_tr), "",
    "**Table S8.1f. Retained stepping-stone links with the forward weight above the reverse (%).**", "", md_table(t_fw), "",
    "**Table S8.1g. Sign agreement of Δ with Δ at γ = ½, median.**", "", md_table(t_sa), "",
    "**Table S8.2. Per-graph γ*.**", "", md_table(st)))
}

## ---- S10: sampling intensity -----------------------------------------------------------------------
S10 <- function() {
  f <- file.path(OUTD, "sampling_intensity.rda"); if (!file.exists(f)) return(invisible(NULL)); e <- ld(f)
  r <- e$res; if ("err" %in% names(r)) { nerr <- sum(!is.na(r$err)); r <- r |> filter(is.na(err)) } else nerr <- 0L
  SC <- c("Symmetric (m = 0.025)", "Symmetric (m = 0.005)", "Redistributed", "Obstructed")
  sp <- r |> filter(scheme == "spread")
  # rates by K x n
  rates <- function(d, y, nm) d |> group_by(scenario, K, n) |> summarise(v = sprintf("%.1f", 100 * mean(y(pick(everything())), na.rm = TRUE)), .groups = "drop") |>
    mutate(scenario = factor(scenario, SC)) |> arrange(scenario, desc(K)) |> tidyr::pivot_wider(names_from = n, names_prefix = "n = ", values_from = v) |>
    mutate(scenario = as.character(scenario)) |> rename(Scenario = scenario)
  tS <- rates(sp, function(d) d$p_S < 0.05)
  tD <- rates(sp, function(d) d$dR2 > 0)
  tC <- rates(sp, function(d) d$n_comp > 1)
  # calibrated Delta R^2 cutoffs: 95th percentile of Symmetric (m = 0.025) on lineages 1-50; evaluated on 51-100
  cal <- sp |> filter(scenario == REF, lineage <= 50) |> group_by(K, n) |> summarise(cut = max(0, quantile(dR2, 0.95, na.rm = TRUE)), .groups = "drop")
  ev <- sp |> filter(lineage > 50) |> inner_join(cal, by = c("K", "n")) |> group_by(scenario, K, n) |>
    summarise(v = sprintf("%.1f", 100 * mean(dR2 > cut, na.rm = TRUE)), .groups = "drop") |>
    mutate(scenario = factor(scenario, SC)) |> arrange(scenario, desc(K)) |> tidyr::pivot_wider(names_from = n, names_prefix = "n = ", values_from = v) |>
    mutate(scenario = as.character(scenario)) |> rename(Scenario = scenario)
  ct <- cal |> arrange(desc(K)) |> mutate(cut = f3(cut, 4)) |> tidyr::pivot_wider(names_from = n, names_prefix = "n = ", values_from = cut)
  # strong-drift cutoffs: 95th percentile of Symmetric (m = 0.005) on lineages 1-50; evaluated on 51-100
  cal5 <- sp |> filter(scenario == "Symmetric (m = 0.005)", lineage <= 50) |> group_by(K, n) |> summarise(cut = max(0, quantile(dR2, 0.95, na.rm = TRUE)), .groups = "drop")
  ev5 <- sp |> filter(lineage > 50) |> inner_join(cal5, by = c("K", "n")) |> group_by(scenario, K, n) |>
    summarise(v = sprintf("%.1f", 100 * mean(dR2 > cut, na.rm = TRUE)), .groups = "drop") |>
    mutate(scenario = factor(scenario, SC)) |> arrange(scenario, desc(K)) |> tidyr::pivot_wider(names_from = n, names_prefix = "n = ", values_from = v) |>
    mutate(scenario = as.character(scenario)) |> rename(Scenario = scenario)
  ct5 <- cal5 |> arrange(desc(K)) |> mutate(cut = f3(cut, 4)) |> tidyr::pivot_wider(names_from = n, names_prefix = "n = ", values_from = cut)
  # sources upstream, r(S, x) < 0, by K
  tU <- rates(sp, function(d) d$r_S < 0)
  u5 <- bind_rows(lapply(SC, function(sc) { d <- sp |> filter(scenario == sc, K == 5L)
    bind_rows(lapply(list(`all n` = d, `n = 30` = d |> filter(n == 30L)), function(z) {
      r_ <- rate(z$lineage, z$r_S < 0); tibble(Graphs = nrow(z), NA_ = sum(is.na(z$r_S)), `r(S,x) < 0` = pc(r_), `Median r(S,x)` = f3(med(z$r_S), 2)) }), .id = "Individuals") |>
      mutate(Scenario = sc, .before = 1) })) |> rename(`NA` = NA_)
  # contiguous and loci schemes
  oth <- r |> filter(scheme != "spread") |> group_by(Scenario = scenario, Scheme = scheme, K, n, L) |>
    summarise(Graphs = n(), `Source–sink p < 0.05` = sprintf("%.1f", 100 * mean(p_S < 0.05, na.rm = TRUE)),
              `ΔR² > 0` = sprintf("%.1f", 100 * mean(dR2 > 0, na.rm = TRUE)), Fragmented = sprintf("%.1f", 100 * mean(n_comp > 1)), .groups = "drop") |>
    mutate(Scenario = factor(Scenario, SC)) |> arrange(Scenario, Scheme, desc(K), desc(n), desc(L)) |> mutate(Scenario = as.character(Scenario))
  # largest component vs whole graph when fragmented
  lc <- sp |> filter(n_comp > 1) |> group_by(Scenario = scenario) |>
    summarise(`Fragmented graphs` = n(), `p < 0.05, whole` = sprintf("%.1f", 100 * mean(p_S < 0.05, na.rm = TRUE)),
              `p < 0.05, largest component` = sprintf("%.1f", 100 * mean(p_S_lc < 0.05, na.rm = TRUE)),
              `ΔR² > 0, whole` = sprintf("%.1f", 100 * mean(dR2 > 0, na.rm = TRUE)), `ΔR² > 0, largest component` = sprintf("%.1f", 100 * mean(dR2_lc > 0, na.rm = TRUE)),
              .groups = "drop")
  nc <- e$cens |> count(scenario)
  write_block("S10", c(sprintf("Censuses: %s. Graphs: %d (%d errors). Spread scheme rows: deme count K; columns: individuals per deme n; all 20 loci. Percent of graphs.",
                               paste(sprintf("%s %d", nc$scenario, nc$n), collapse = "; "), nrow(r), nerr), "",
    "**Table S10.1a. Source–sink test, p < 0.05 (%).**", "", md_table(tS), "",
    "**Table S10.1b. ΔR² > 0 (%).**", "", md_table(tD), "",
    "**Table S10.1c. Fragmented graphs (more than one component, %).**", "", md_table(tC), "",
    "**Table S10.2a. Design-specific ΔR² cutoffs: 95th percentile under Symmetric (m = 0.025), lineages 1–50, floored at 0.**", "", md_table(ct), "",
    "**Table S10.2b. Rate of ΔR² above the cutoff on lineages 51–100 (%):** false-positive rate in the symmetric rows, power in the asymmetric rows.", "", md_table(ev), "",
    "**Table S10.2c. Strong-drift ΔR² cutoffs: 95th percentile under Symmetric (m = 0.005; N×m = 0.5), lineages 1–50, floored at 0.**", "", md_table(ct5), "",
    "**Table S10.2d. Rate of ΔR² above the strong-drift cutoff on lineages 51–100 (%):** false-positive rate in the symmetric rows, power in the asymmetric rows.", "", md_table(ev5), "",
    "**Table S10.5a. Sources upstream, r(S,x) < 0 (%), spread scheme.** Asymmetric rows are plateau-core censuses; 50% is no direction.", "", md_table(tU), "",
    "**Table S10.5b. Sources upstream with five populations (K = 5), with 95% lineage-clustered intervals.**", "", md_table(u5), "",
    "**Table S10.3. Contiguous and locus-subset schemes.**", "", md_table(oth), "",
    "**Table S10.4. Fragmented spread graphs: whole graph against its largest component.**", "", md_table(lc)))
}

## ---- S10.6: Araptus design calibration -------------------------------------------------------------
S10_6 <- function() {
  f <- file.path(OUTD, "araptus_design_calibration.rda"); if (!file.exists(f)) return(invisible(NULL)); e <- ld(f)
  cal <- e$cal; sy <- cal |> filter(scenario == REF); sl <- cal |> filter(scenario == "Symmetric (m = 0.005)")
  set.seed(20261210L)
  bq <- function(z, lin) { ok <- !is.na(z); z <- z[ok]; lin <- lin[ok]; sp <- split(z, lin); ids <- names(sp)
    bs <- replicate(2000, quantile(unlist(sp[sample(ids, length(ids), TRUE)]), 0.95)); c(quantile(z, .95), quantile(bs, c(.025, .975))) }
  q <- bq(sy$dR2, sy$lineage); cutoff <- max(0, q[[1]])
  p_emp <- (1 + sum(sy$dR2 >= e$dR2_obs, na.rm = TRUE)) / (1 + sum(!is.na(sy$dR2)))
  p_low <- (1 + sum(sl$dR2 >= e$dR2_obs, na.rm = TRUE)) / (1 + sum(!is.na(sl$dR2)))
  t1 <- tibble(Quantity = c("Araptus observed ΔR²", "Null graphs, Symmetric (m = 0.025)", "Null graphs, Symmetric (m = 0.005)",
                            "ΔR² > 0 under Symmetric (m = 0.025)", "ΔR² > 0 under Symmetric (m = 0.005)",
                            "95th percentile, Symmetric (m = 0.025) [lineage bootstrap]", "Cutoff", "FPR at the cutoff, Symmetric (m = 0.005)",
                            "Empirical p, Symmetric (m = 0.025)", "Empirical p, Symmetric (m = 0.005)", "Fragmented null graphs, Symmetric (m = 0.025)",
                            "Median degree share, null", "Median mean degree, null"),
               Value = c(f3(e$dR2_obs, 4), sum(!is.na(sy$dR2)), sum(!is.na(sl$dR2)), pc(rate(sy$lineage, sy$dR2 > 0)), pc(rate(sl$lineage, sl$dR2 > 0)),
                         sprintf("%.4f [%.4f, %.4f]", q[1], q[2], q[3]), f3(cutoff, 4), sprintf("%.1f%%", 100 * mean(sl$dR2 > cutoff, na.rm = TRUE)),
                         f3(p_emp, 4), f3(p_low, 4), sprintf("%.1f%%", 100 * mean(sy$n_comp > 1)), f3(med(sy$deg_share), 2), f3(med(sy$mean_deg), 1)))
  pw <- cal |> filter(scenario %in% ASYM) |> group_by(Scenario = scenario) |>
    group_modify(~ tibble(Graphs = nrow(.x), `ΔR² > cutoff` = pc(rate(.x$lineage, .x$dR2 > cutoff)), `Source–sink p < 0.05` = pc(rate(.x$lineage, .x$p_S < 0.05)),
                          `Slope ratio < 1 among detections` = sprintf("%.1f%%", 100 * mean(.x$ratio[.x$dR2 > cutoff] < 1, na.rm = TRUE)),
                          `Median ΔR²` = f3(med(.x$dR2), 4))) |> ungroup()
  write_block("S10_6", c(sprintf("**Table S10.6a. Araptus design calibration** (K = 14 spread demes; n = %s in axis order; 8 polymorphic loci; 5 draws per census).", paste(e$n_axis, collapse = ", ")), "",
                         md_table(t1), "", "**Table S10.6b. Plateau-core power at the cutoff.**", "", md_table(pw)))
}

## ---- null-generator check ------------------------------------------------------------------------
NULLCHK <- function() {
  f <- file.path(OUTD, "popgraph_null_validation.rda"); if (!file.exists(f)) return(invisible(NULL)); v <- ld(f)$val
  ca <- ld(file.path(OUTD, "araptus_design_calibration.rda"))$cal; si <- ld(file.path(OUTD, "sampling_intensity.rda"))$res
  ref <- bind_rows(ca |> filter(scenario == REF) |> transmute(design = "araptus", dR2, n_comp),
                   si |> filter(scenario == REF, scheme == "spread", n == 30, K == 25) |> transmute(design = "K25n30", dR2, n_comp),
                   si |> filter(scenario == REF, scheme == "spread", n == 30, K == 12) |> transmute(design = "K12n30", dR2, n_comp))
  t <- bind_rows(lapply(c("araptus", "K25n30", "K12n30"), function(d) { w <- v |> filter(design == d); r <- ref |> filter(design == d)
    tibble(Design = d, `Graphs WF / run` = sprintf("%d / %d", sum(!is.na(w$dR2)), sum(!is.na(r$dR2))),
           `95th pct WF / run` = sprintf("%.4f / %.4f", quantile(w$dR2, .95, na.rm = TRUE), quantile(r$dR2, .95, na.rm = TRUE)),
           `90th pct WF / run` = sprintf("%.4f / %.4f", quantile(w$dR2, .90, na.rm = TRUE), quantile(r$dR2, .90, na.rm = TRUE)),
           `Median WF / run` = sprintf("%.4f / %.4f", median(w$dR2, na.rm = TRUE), median(r$dR2, na.rm = TRUE)),
           `ΔR² > 0 WF / run` = sprintf("%.1f%% / %.1f%%", 100 * mean(w$dR2 > 0, na.rm = TRUE), 100 * mean(r$dR2 > 0, na.rm = TRUE)),
           `Fragmented WF / run` = sprintf("%.1f%% / %.1f%%", 100 * mean(w$n_comp > 1, na.rm = TRUE), 100 * mean(r$n_comp > 1, na.rm = TRUE)),
           `KS p` = f3(suppressWarnings(ks.test(w$dR2, r$dR2)$p.value), 3)) }))
  write_block("NULLCHK", c("**Table S-NULL. ΔR² under the symmetric model: gstudio's Wright–Fisher frequency generator (25 demes of 100, stepping stone 0.025 each way, 20 biallelic loci, 2050–4000 generations) against Symmetric (m = 0.025) censuses of the run, subsampled to the same design.**", "", md_table(t)))
}

## ---- assemble -------------------------------------------------------------------------------
SORDER <- c("S3_phase", "S3_base", "S3_info", "S5_perm", "S8", "S10", "S10_6", "NULLCHK")
assemble_supp <- function() {
  blocks <- file.path(TAB_DIR, paste0(SORDER, ".md")); blocks <- blocks[file.exists(blocks)]
  writeLines(c("# Supplement reruns on the 100-lineage run (gstudio 1.17.0)", "",
               sprintf("Generated by `R/analysis/supplement_v2_results.R` on %s. Census terms; γ = ½ unless stated; intervals are 95%% lineage-clustered bootstraps (100 lineages, B = 10,000).", Sys.Date()), "",
               unlist(lapply(blocks, function(b) c(readLines(b), "")))), "local/supplement_v2_results.md")
}

if (sys.nframe() == 0L) {
  ids <- commandArgs(TRUE); if (!length(ids)) ids <- SORDER
  for (id in ids) if (exists(id)) get(id)()
  assemble_supp()
}
