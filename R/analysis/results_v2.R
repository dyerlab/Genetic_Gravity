# R/analysis/results_v2.R
#
# Tables for the v2 results (local/results_v2.md, local/v2_figures_tables_todo.md) from the
# 100-lineage run on gstudio 1.17.0. One function per table, named by its id; each writes a
# Markdown block to local/results_v2_tables/<id>.md, and assemble() copies every block into
# local/results_v2.md below the line <!-- GENERATED BELOW -->.
#
# Data      data/derived/lineages_1170/results.rda and results_sym050.rda (rbind), plus
#           replay_S_nm.rda for the divMigrate ratios (R/simulation/lineages_1170_replay_S_nm.R)
# Rules     gamma = 1/2 unless a table says otherwise; census terms only; intervals are 95%
#           lineage-clustered bootstraps (the 100 lineages resampled with replacement,
#           B = 10,000, seed 20261205, the same resamples for every rate); a census at which a
#           quantity cannot be measured is NA and NA counts are reported beside every rate
# Phases    Redistributed and Obstructed, per lineage, on the 25-generation census grid:
#           R (end of ascent) = first census at which a penalized-spline smooth (mgcv,
#             s(generation, k = 10), REML) of the interior He slope (demes 3-23) has completed
#             90% of its rise from the lineage's burn-in level (mean over generations
#             1900-2000) to the smooth's maximum; a lineage is "reorganized" if its rise
#             exceeds the 95th percentile of the rises of the Symmetric (m = 0.025) branches
#             (same smooth); lineages not reorganized are held in ascent until decay;
#           F (onset of decay) = first census with < 4.5 polymorphic loci per deme (mean);
#           ascent [2000, min(R, F)), plateau [R, F), decay [F, 4000]; core = the middle half
#             of each interval. A Redistributed branch that ended with every locus fixed has
#             no censuses after it stopped; those censuses are counted as NA in decay.
#           The paired Symmetric (m = 0.025) branch of the same lineage is read over the same
#           core windows.
#
# Run from the repository root:  Rscript R/analysis/results_v2.R  [ids...]
#   (no ids: every table, then assemble)

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv) })
options(dplyr.summarise.inform = FALSE)
TAB_DIR <- "local/results_v2_tables"; dir.create(TAB_DIR, showWarnings = FALSE)
MARK <- "<!-- GENERATED BELOW -->"

## ---- data -----------------------------------------------------------------------------------
ld <- function(f) { e <- new.env(); load(f, envir = e); e }
R0 <- ld("data/derived/lineages_1170/results.rda"); R7 <- ld("data/derived/lineages_1170/results_sym050.rda")
D <- rbind(R0$ln_census, R7$ln_census) |> filter(generation > 0)
STOPS <- rbind(R0$ln_stops, R7$ln_stops)
SYM <- c("Symmetric (m = 0.050)", "Symmetric (m = 0.025)", "Symmetric (m = 0.010)",
         "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)")
NM <- c("Symmetric (m = 0.050)" = 5, "Symmetric (m = 0.025)" = 2.5, "Symmetric (m = 0.010)" = 1,
        "Symmetric (m = 0.005)" = 0.5, "Symmetric (m = 0.0025)" = 0.25)
ASYM <- c("Redistributed", "Obstructed"); REF <- "Symmetric (m = 0.025)"
LIN <- sort(unique(D$lineage)); NL <- length(LIN)
GRID <- seq(2025, 4000, 25)

set.seed(20261205)
WB <- t(rmultinom(10000L, NL, rep(1, NL)))                  # B x lineages resample counts

## ---- helpers --------------------------------------------------------------------------------
# rate of a logical y with a lineage-clustered interval; NA y counted, not used
rate <- function(lineage, y) {
  ok <- !is.na(y); k <- tabulate(match(lineage[ok & y], LIN), NL); n <- tabulate(match(lineage[ok], LIN), NL)
  bt <- as.vector(WB %*% k) / pmax(as.vector(WB %*% n), 1)
  c(est = if (sum(n)) sum(k) / sum(n) else NA, lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)),
    n = sum(n), na = sum(!ok), lineages = sum(n > 0))
}
# lineage-clustered interval for a mean of a numeric x
mean_ci <- function(lineage, x) {
  ok <- !is.na(x); s <- rowsum(x[ok], lineage[ok])[, 1]; s <- unname(s[match(as.character(LIN), names(s))]); s[is.na(s)] <- 0
  n <- tabulate(match(lineage[ok], LIN), NL); bt <- as.vector(WB %*% s) / pmax(as.vector(WB %*% n), 1)
  c(est = sum(s) / sum(n), lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)), n = sum(n), na = sum(!ok))
}
pc <- function(r, d = 1) if (is.na(r["est"])) "NA" else sprintf("%.*f [%.*f, %.*f]", d, 100 * r["est"], d, 100 * r["lo"], d, 100 * r["hi"])
f3 <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
med <- function(x) if (all(is.na(x))) NA else median(x, na.rm = TRUE)
iqr <- function(x, d = 0) { x <- x[!is.na(x)]; if (!length(x)) return("NA")
  q <- quantile(x, c(0.25, 0.5, 0.75)); sprintf("%s (%s–%s)", f3(q[2], d), f3(q[1], d), f3(q[3], d)) }
md_table <- function(df, align = NULL) {
  if (is.null(align)) align <- c(":---", rep(":---:", ncol(df) - 1))
  c(paste("|", paste(names(df), collapse = " | "), "|"), paste("|", paste(align, collapse = " | "), "|"),
    apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
write_block <- function(id, lines) { writeLines(lines, file.path(TAB_DIR, paste0(id, ".md"))); cat(lines, sep = "\n"); cat("\n") }
gcol <- function(stem, gamma) paste0(stem, if (gamma == 1) "_g1" else "_g05")
label <- function(s) ifelse(s == "Burn-in", "*Burn-in* (m = 0.025, generations 1000–2000)",
                     ifelse(s %in% SYM, sprintf("m = %s (N×m = %s)", sub(".*m = ([0-9.]+).*", "\\1", s), NM[s]), sprintf("*%s*", s)))

## ---- phases ---------------------------------------------------------------------------------
smooth_rise <- function(g, y) {
  ok <- !is.na(y); if (sum(ok) < 12) return(NULL)
  f <- as.numeric(predict(gam(y ~ s(g, k = 10), data = data.frame(g = g[ok], y = y[ok]), method = "REML"),
                          data.frame(g = g)))
  list(g = g, f = f)
}
phase_bounds <- function() {
  base <- D |> filter(scenario == "Burn-in", generation >= 1900) |> group_by(lineage) |> summarise(b = mean(slope_int))
  one <- function(s, l) {
    x <- D |> filter(scenario == s, lineage == l, generation > 2000) |> arrange(generation)
    sm <- smooth_rise(x$generation, x$slope_int); b <- base$b[base$lineage == l]
    amp <- if (is.null(sm)) NA else max(sm$f) - b
    R <- if (is.null(sm)) NA else { i <- which(sm$f >= b + 0.9 * amp)[1]; if (is.na(i)) NA else sm$g[i] }
    Fg <- x$generation[which(x$n_poly_pop < 4.5)[1]]
    data.frame(scenario = s, lineage = l, amp = amp, R = R, F = if (length(Fg)) Fg else NA,
               last = max(x$generation))
  }
  pb <- bind_rows(lapply(c(ASYM, REF), function(s) bind_rows(lapply(LIN, function(l) one(s, l)))))
  thr <- quantile(pb$amp[pb$scenario == REF], 0.95, na.rm = TRUE)
  pb <- pb |> filter(scenario %in% ASYM) |>
    left_join(STOPS |> select(scenario, lineage, stop_gen, reason), by = c("scenario", "lineage")) |>
    mutate(reorganized = amp > thr, Rp = ifelse(reorganized, R, F),
           Fi = ifelse(is.na(F), Inf, F), Rpi = ifelse(is.na(Rp), Inf, Rp),
           asc_a = 2000, asc_b = pmin(Rpi, Fi), asc_b = ifelse(is.finite(asc_b), asc_b, 4000),
           pl_ok = Rpi < Fi, pl_a = ifelse(pl_ok, Rpi, NA), pl_b = ifelse(pl_ok, ifelse(is.finite(Fi), Fi, 4000), NA),
           de_ok = is.finite(Fi), de_a = ifelse(de_ok, Fi, NA), de_b = ifelse(de_ok, 4000, NA))
  attr(pb, "thr") <- thr
  pb
}
PB <- phase_bounds()

core_lims <- function(a, b) cbind(a + (b - a) / 4, b - (b - a) / 4)
# expand phase-core windows onto the census grid: one row per (scenario, lineage, phase, generation)
core_grid <- function(pb = PB) {
  out <- list()
  for (ph in c(asc = "ascent", pl = "plateau", de = "decay")) {
    pre <- c(ascent = "asc", plateau = "pl", decay = "de")[[ph]]
    a <- pb[[paste0(pre, "_a")]]; b <- pb[[paste0(pre, "_b")]]
    lim <- core_lims(a, b)
    for (i in seq_len(nrow(pb))) if (!is.na(lim[i, 1])) {
      g <- GRID[GRID >= lim[i, 1] & GRID <= lim[i, 2]]
      if (length(g)) out[[length(out) + 1L]] <- data.frame(scenario = pb$scenario[i], lineage = pb$lineage[i], phase = ph, generation = g)
    }
  }
  bind_rows(out) |> mutate(phase = factor(phase, c("ascent", "plateau", "decay")))
}
CG <- core_grid()
# censuses of an asymmetric scenario in its cores, and of the paired symmetric branch over the same windows
core_rows <- function(s) {
  w <- CG |> filter(scenario == s)
  list(asym = w |> left_join(D |> filter(scenario == s), by = c("scenario", "lineage", "generation")),
       ref = w |> select(-scenario) |> left_join(D |> filter(scenario == REF), by = c("lineage", "generation")))
}

## ---- Table 2 (A2): false-positive rates under symmetric migration -----------------------------
calib_rows <- function(gen_lo = 2025, gen_hi = 4000) {
  b <- D |> filter(scenario == "Burn-in", generation >= 1000, generation <= 2000)
  s <- D |> filter(scenario %in% SYM, generation >= gen_lo, generation <= gen_hi)
  bind_rows(b, s) |> mutate(sample = factor(scenario, c("Burn-in", SYM)))
}
fpr_table <- function(x, gamma = 0.5) {
  p <- x[[gcol("p", gamma)]]; dr <- x[[gcol("dR2", gamma)]]; bf <- x[[gcol("rel_fwd", gamma)]]
  x$s01 <- p < 0.01; x$s05 <- p < 0.05; x$s10 <- p < 0.10; x$dr <- dr > 0; x$post <- dr > 0 & bf < 1
  bind_rows(lapply(split(x, x$sample, drop = TRUE), function(z) {
    r <- lapply(c("s01", "s05", "s10", "dr", "post"), function(v) rate(z$lineage, z[[v]]))
    data.frame(Sample = label(as.character(z$sample[1])), Censuses = nrow(z),
               `NA (source–sink / ΔR²)` = sprintf("%d / %d", r[[2]]["na"], r[[4]]["na"]),
               `Source–sink, α = 0.01` = pc(r[[1]]), `α = 0.05` = pc(r[[2]]), `α = 0.10` = pc(r[[3]]),
               `ΔR² > 0` = pc(r[[4]]), `ΔR² > 0 and b_fwd/b_rev < 1` = pc(r[[5]]), check.names = FALSE)
  }))
}
T2 <- function() {
  x <- calib_rows()
  main <- fpr_table(x)
  note <- c("**Table 2 (A2). False-positive rates under symmetric migration, γ = ½.** Percent of censuses, 95% lineage-clustered bootstrap interval in brackets (100 lineages resampled, B = 10,000). Burn-in: generations 1000–2000; symmetric branches: generations 2025–4000. NA: censuses without a Population Graph (no test possible), or where the test or the IBGD fit failed. The last column is the post hoc rule (ΔR² > 0 with the forward slope the smaller, i.e. downstream flow in the axis's direction).", "")
  sup_split <- bind_rows(fpr_table(calib_rows(2025, 3000) |> filter(scenario != "Burn-in")) |> mutate(Generations = "2025–3000"),
                         fpr_table(calib_rows(3025, 4000) |> filter(scenario != "Burn-in")) |> mutate(Generations = "3025–4000")) |>
    relocate(Generations, .after = Sample) |> arrange(match(Sample, unique(Sample)))
  sup_g1 <- fpr_table(x, gamma = 1)
  write_block("T2_A2", c(note, md_table(main), "",
    "**Table S-A2a. As Table 2, branches split into generations 2025–3000 and 3025–4000 (γ = ½).**", "", md_table(sup_split), "",
    "**Table S-A2b. As Table 2 at γ = 1.**", "", md_table(sup_g1)))
}

## ---- Table 3 (B1-B3): asymmetric branches by phase core ---------------------------------------
B1 <- function() {
  thr <- attr(PB, "thr")
  rows <- bind_rows(lapply(ASYM, function(s) {
    p <- PB |> filter(scenario == s); ro <- p$reorganized %in% TRUE
    st <- STOPS |> filter(scenario == s, reason == "all loci fixed")
    data.frame(Scenario = label(s), `Reorganized` = sprintf("%d / %d", sum(ro), nrow(p)),
               `End of ascent R (reorganized)` = iqr(p$R[ro]),
               `Plateau length (reorganized, reaching decay)` = iqr((p$F - p$R)[ro & !is.na(p$F)]),
               `Reaching decay` = sprintf("%d / %d", sum(!is.na(p$F)), nrow(p)),
               `Onset of decay F` = iqr(p$F),
               `All loci fixed (stop)` = if (nrow(st)) sprintf("%d; %s", nrow(st), iqr(st$stop_gen)) else "0",
               check.names = FALSE)
  }))
  write_block("T3a_B1", c(sprintf("**Table 3a (B1). Phase boundaries**, generations, median (IQR) over lineages. Smooth: penalized spline of the interior He slope, k = 10, REML, on the 25-generation census grid 2025–4000; R at 90%% of the rise from the burn-in level (generations 1900–2000); reorganized: rise above the 95th percentile of the Symmetric (m = 0.025) rises (%.2e). Lineages not reorganized are held in ascent until decay. F: first census with < 4.5 polymorphic loci per deme.", thr), "", md_table(rows)))
}
by_core <- function(x) {
  # x: censuses (asymmetric or paired symmetric) with phase
  bind_rows(lapply(split(x, x$phase, drop = TRUE), function(z) {
    ss <- rate(z$lineage, z$p_g05 < 0.05); neg <- rate(z$lineage, z$r_S_g05 < 0); dr <- rate(z$lineage, z$dR2_g05 > 0)
    pos <- !is.na(z$dR2_g05) & z$dR2_g05 > 0
    b1 <- rate(z$lineage[pos], z$rel_fwd_g05[pos] < 1)
    data.frame(Phase = as.character(z$phase[1]), Censuses = nrow(z), Lineages = length(unique(z$lineage)),
               NA_ = sum(is.na(z$p_g05)), `Source–sink p < 0.05` = pc(ss), `r(S,x) < 0` = pc(neg),
               `Median r(S,x)` = f3(med(z$r_S_g05), 2), `Median R² cGD` = f3(med(z$r2_cgd_g05)),
               `Median R² dcGD` = f3(med(z$r2_dcgd_g05)), `ΔR² > 0` = pc(dr),
               `Median b_fwd/b_rev (ΔR² > 0; n)` = sprintf("%s (%d)", f3(med(z$rel_fwd_g05[pos]), 2), sum(pos)), `b_fwd/b_rev < 1 (ΔR² > 0)` = pc(b1),
               check.names = FALSE)
  }))
}
T3 <- function() {
  out <- c("**Table 3 (B2–B3). Asymmetric branches by phase core, γ = ½,** each beside the same lineages' Symmetric (m = 0.025) branch over the same core windows (paired). Rates are percent with 95% lineage-clustered intervals. Censuses: census slots in the phase cores; NA: slots without a test (no Population Graph, or after a branch stopped with every locus fixed). b_fwd/b_rev < 1: the forward (downstream) slope is the smaller, the imposed direction.", "")
  for (s in ASYM) {
    cr <- core_rows(s)
    a <- by_core(cr$asym) |> mutate(Branch = label(s)); r <- by_core(cr$ref) |> mutate(Branch = "paired m = 0.025")
    t <- bind_rows(a, r) |> mutate(Phase = factor(Phase, c("ascent", "plateau", "decay"))) |> arrange(Phase, Branch != label(s)) |>
      relocate(Branch, .after = Phase) |> mutate(Phase = as.character(Phase)) |> rename(`NA` = NA_)
    out <- c(out, sprintf("*%s*", s), "", md_table(t), "")
  }
  write_block("T3_B2B3", out)
}

## ---- Table 4 support: joint outcomes of the two tests ----------------------------------------
joint <- function(z) {
  ok <- !is.na(z$p_g05) & !is.na(z$dR2_g05); z <- z[ok, ]
  ss <- z$p_g05 < 0.05; dr <- z$dR2_g05 > 0
  cell <- function(v) sprintf("%d (%.1f%%)", sum(v), 100 * mean(v))
  both <- ss & dr
  agree <- if (any(both)) (z$r_S_g05[both] < 0) == (z$rel_fwd_g05[both] < 1) else logical(0)
  right <- if (any(both)) z$r_S_g05[both] < 0 & z$rel_fwd_g05[both] < 1 else logical(0)
  data.frame(Censuses = nrow(z), `NA` = sum(!ok), `Both reject` = cell(ss & dr), `Source–sink only` = cell(ss & !dr),
             `ΔR² only` = cell(!ss & dr), `Neither` = cell(!ss & !dr),
             `S and b agree (joint)` = if (length(agree)) sprintf("%d / %d", sum(agree), length(agree)) else "—",
             `Both in imposed direction (joint)` = if (length(right)) sprintf("%d / %d", sum(right), length(right)) else "—",
             check.names = FALSE)
}
T4 <- function() {
  sym <- bind_rows(lapply(SYM, function(s) joint(D |> filter(scenario == s, generation > 2000)) |> mutate(Sample = label(s), Phase = "2025–4000")))
  asy <- bind_rows(lapply(ASYM, function(s) { cr <- core_rows(s)$asym
    bind_rows(lapply(split(cr, cr$phase, drop = TRUE), function(z) joint(z) |> mutate(Sample = label(s), Phase = as.character(z$phase[1])))) }))
  t <- bind_rows(sym, asy) |> relocate(Sample, Phase)
  write_block("T4_joint", c("**Table 4 support. Joint outcomes of the two tests, γ = ½** (source–sink p < 0.05; ΔR² > 0), censuses with both tests defined; symmetric branches over generations 2025–4000, asymmetric branches by phase core. Agree: sign of r(S,x) and side of b_fwd/b_rev = 1 point the same way (r < 0 with b < 1, or r > 0 with b > 1); imposed direction: r < 0 and b < 1. Under symmetric migration there is no imposed direction; the column then counts joint detections that point downstream.", "", md_table(t)))
}


## ---- A1: symmetric drift by rate ------------------------------------------------------------
A1 <- function() {
  gens <- c(2000, 2500, 3000, 4000)
  rows <- list()
  for (s in SYM) for (g in gens) {
    z <- if (g == 2000) D |> filter(scenario == "Burn-in", generation == 2000) else D |> filter(scenario == s, generation == g)
    rows[[length(rows) + 1L]] <- data.frame(Sample = label(s), Generation = g, Lineages = nrow(z),
      `G_ST` = f3(mean(z$Gst, na.rm = TRUE)), `H_S` = f3(mean(z$Hs, na.rm = TRUE)),
      `Polymorphic loci per deme` = f3(mean(z$n_poly_pop, na.rm = TRUE), 1), `Fixed deme × locus cells` = f3(mean(z$fixed, na.rm = TRUE)),
      Edges = f3(mean(z$edges, na.rm = TRUE), 1), `C̄_D` = f3(mean(z$CD, na.rm = TRUE)), `D_G` = f3(mean(z$diameter, na.rm = TRUE), 1),
      `No graph` = sum(is.na(z$edges)), check.names = FALSE)
  }
  t <- bind_rows(rows); t$Sample[t$Generation == 2000] <- "*Burn-in*, generation 2000 (all branches)"
  t <- t[!duplicated(t[, c("Sample", "Generation")]), ]
  # burn-in slopes over generations 1500-2000, per 100 generations, lineage-clustered intervals
  b <- D |> filter(scenario == "Burn-in", generation >= 1500, generation <= 2000)
  sl <- function(v) { k <- b |> group_by(lineage) |> summarise(s = 100 * coef(lm(.data[[v]] ~ generation))[2])
    mean_ci(k$lineage, k$s) }
  slopes <- bind_rows(lapply(names(c(Gst = 1, Hs = 1, CD = 1, diameter = 1)), function(v) { r <- sl(v)
    lvl <- mean(b[[v]][b$generation == 1500], na.rm = TRUE)
    data.frame(Quantity = c(Gst = "G_ST", Hs = "H_S", CD = "C̄_D", diameter = "D_G")[[v]], `Mean at 1500` = f3(lvl),
               `Change per 100 generations` = sprintf("%s [%s, %s]", formatC(r["est"], format = "e", digits = 2),
                                                      formatC(r["lo"], format = "e", digits = 2), formatC(r["hi"], format = "e", digits = 2)),
               `Change 1500–2000, % of level` = f3(100 * 5 * r[["est"]] / lvl, 1), check.names = FALSE) }))
  write_block("A1", c("**Table A1. Drift by symmetric rate.** Means over the 100 lineages at each generation (generation 2000 is the shared end of the burn-in). C̄_D = 2E / (K(K − 1)); D_G weighted diameter. No graph: lineages without a Population Graph at that census.", "",
                      md_table(t), "", "**Burn-in, generations 1500–2000.** Per-lineage OLS slope on generation, mean over lineages with a 95% lineage-clustered interval.", "", md_table(slopes)))
}

## ---- A3: the symmetric null in detail --------------------------------------------------------
A3 <- function() {
  t <- bind_rows(lapply(c("Burn-in", SYM), function(s) {
    z <- if (s == "Burn-in") D |> filter(scenario == s, generation >= 1000) else D |> filter(scenario == s, generation > 2000)
    db <- mean_ci(z$lineage, z$dbar_g05); neg <- rate(z$lineage, z$r_S_g05 < 0)
    pos <- !is.na(z$dR2_g05) & z$dR2_g05 > 0; b1 <- rate(z$lineage[pos], z$rel_fwd_g05[pos] < 1)
    data.frame(Sample = label(s), Censuses = nrow(z), NA_ = sum(is.na(z$r_S_g05)),
               `Mean Δ (signed) × 10³` = sprintf("%.2f [%.2f, %.2f]", 1e3 * db["est"], 1e3 * db["lo"], 1e3 * db["hi"]),
               `r(S,x) < 0` = pc(neg), `Median r(S,x) (IQR)` = iqr(z$r_S_g05, 2), `Median ΔR²` = f3(med(z$dR2_g05)),
               `Median b_fwd/b_rev (ΔR² > 0; n)` = sprintf("%s (%d)", f3(med(z$rel_fwd_g05[pos]), 2), sum(pos)),
               `b_fwd/b_rev < 1 (ΔR² > 0)` = pc(b1), `Median degree share` = f3(med(z$degree_share_g05)), check.names = FALSE)
  })) |> rename(`NA` = NA_)
  write_block("A3", c("**Table A3. The symmetric null, γ = ½.** Burn-in generations 1000–2000; branches 2025–4000. Δ̄ is the mean over edges written upstream → downstream (positive: downstream demes the sinks); interval lineage-clustered. Expected under no direction: Δ̄ ≈ 0 and r(S,x) < 0 in 50% of censuses.", "", md_table(t)))
}

## ---- A4 / B5: divMigrate beside w_{j|i} ------------------------------------------------------
dm_summary <- function(z, nm = NULL, truth = NA) {
  both <- z$nm_ok %in% 1 & !is.na(z$w_rho_tr_g05) & !is.na(z$nm_rho_run)
  ok <- rate(z$lineage, z$nm_ok == 1)
  wf <- mean_ci(z$lineage, z$w_fwd_gt_g05); nf <- mean_ci(z$lineage, z$nm_fwd_gt)
  out <- data.frame(Censuses = nrow(z), `divMigrate usable` = pc(ok),
    `ρ w (both)` = f3(med(z$w_rho_tr_g05[both]), 2), `ρ Nm (both)` = f3(med(z$nm_rho_run[both]), 2), `Both defined` = sum(both),
    `ρ w (all)` = f3(med(z$w_rho_tr_g05), 2), `w: links forward` = pc(c(wf[1:3])), `Nm: links forward` = pc(c(nf[1:3])),
    check.names = FALSE)
  if (!is.null(nm)) {
    m <- z |> select(lineage, generation) |> inner_join(nm, by = c("lineage", "generation")) |> filter(nm_ok == 1)
    out$`Nm fwd:rev (mean links; median, IQR)` <- iqr(m$nm_ratio, 2)
    out$`Nm fwd:rev (per link; median, IQR)` <- iqr(m$nm_ratio_med, 2)
    out$`True ratio` <- truth
  }
  out
}
A4B5 <- function() {
  rp <- "data/derived/lineages_1170/replay_S_nm.rda"; NMR <- if (file.exists(rp)) ld(rp)$nm_links else NULL
  sym <- bind_rows(lapply(SYM, function(s) dm_summary(D |> filter(scenario == s, generation > 2000)) |> mutate(Sample = label(s), Phase = "2025–4000")))
  asy <- bind_rows(lapply(ASYM, function(s) { cr <- core_rows(s)$asym
    nm <- if (is.null(NMR)) NULL else NMR |> filter(scenario == s) |> select(-scenario)
    bind_rows(lapply(split(cr, cr$phase, drop = TRUE), function(z) dm_summary(z, nm, if (s == "Redistributed") "4.00" else "2.50") |>
      mutate(Sample = label(s), Phase = as.character(z$phase[1])))) }))
  t <- bind_rows(sym, asy) |> relocate(Sample, Phase)
  t[is.na(t)] <- "—"
  write_block("A4B5", c("**Table A4/B5. `divMigrate` (Nm, no bootstraps) beside gravity's w_{j|i} (γ = ½).** Usable: a finite, non-negative relative-migration matrix. ρ: Spearman correlation with the true migration matrix over the 600 ordered pairs, median over censuses where both are defined (both) or over every census with w (all). Links forward: share of the 24 stepping-stone links whose forward estimate exceeds the reverse (expected 50% under symmetry; the imposed direction under asymmetry), mean over censuses with a 95% lineage-clustered interval. Nm fwd:rev: mean forward over mean reverse relative Nm, and the median of the 24 per-link ratios, from the replay (`R/simulation/lineages_1170_replay_S_nm.R`); asymmetric phase cores only.", "", md_table(t)))
}

## ---- extra check: early vs late, and late rate against differentiation ----------------------
XC <- function() {
  early <- c(2025, 2500); late <- c(3525, 4000)
  pr <- bind_rows(lapply(SYM, function(s) {
    z <- D |> filter(scenario == s, !is.na(dR2_g05))
    e <- z |> filter(generation >= early[1], generation <= early[2]); l <- z |> filter(generation >= late[1], generation <= late[2])
    ke <- tabulate(match(e$lineage[e$dR2_g05 > 0], LIN), NL); ne <- tabulate(match(e$lineage, LIN), NL)
    kl <- tabulate(match(l$lineage[l$dR2_g05 > 0], LIN), NL); nl <- tabulate(match(l$lineage, LIN), NL)
    bt <- as.vector(WB %*% kl) / as.vector(WB %*% nl) - as.vector(WB %*% ke) / as.vector(WB %*% ne)
    lin_e <- ke / pmax(ne, 1); lin_l <- kl / pmax(nl, 1)
    data.frame(Sample = label(s), `Generations 2025–2500` = pc(rate(e$lineage, e$dR2_g05 > 0)),
               `Generations 3525–4000` = pc(rate(l$lineage, l$dR2_g05 > 0)),
               `Late − early (points)` = sprintf("%.1f [%.1f, %.1f]", 100 * (sum(kl) / sum(nl) - sum(ke) / sum(ne)), 100 * quantile(bt, 0.025), 100 * quantile(bt, 0.975)),
               `Lineages higher late / lower / equal` = sprintf("%d / %d / %d", sum(lin_l > lin_e), sum(lin_l < lin_e), sum(lin_l == lin_e)),
               check.names = FALSE)
  }))
  tg <- bind_rows(lapply(SYM, function(s) {
    l <- D |> filter(scenario == s, generation >= late[1], generation <= late[2], !is.na(dR2_g05))
    lg <- l |> group_by(lineage) |> summarise(g = mean(Gst), r = mean(dR2_g05 > 0), n = n())
    lg$tert <- cut(lg$g, quantile(lg$g, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("lowest third", "middle third", "highest third"))
    l <- l |> left_join(lg |> select(lineage, tert, g), by = "lineage")
    rr <- lapply(levels(lg$tert), function(t) { z <- l[l$tert == t, ]; c(r = pc(rate(z$lineage, z$dR2_g05 > 0)), g = f3(mean(lg$g[lg$tert == t]))) })
    ct <- suppressWarnings(cor.test(lg$g, lg$r, method = "spearman"))
    data.frame(Sample = label(s), `Lowest third (mean G_ST)` = sprintf("%s (%s)", rr[[1]]["r"], rr[[1]]["g"]),
               `Middle third` = sprintf("%s (%s)", rr[[2]]["r"], rr[[2]]["g"]), `Highest third` = sprintf("%s (%s)", rr[[3]]["r"], rr[[3]]["g"]),
               `Spearman ρ (lineage G_ST, lineage rate)` = sprintf("%.2f (p = %.2g)", ct$estimate, ct$p.value), check.names = FALSE)
  }))
  write_block("XC", c("**Extra check (a). ΔR² > 0 early and late in each symmetric branch, γ = ½**, paired by lineage: percent of censuses with 95% lineage-clustered intervals; the difference's interval resamples lineages jointly for both windows.", "", md_table(pr), "",
                      "**Extra check (b). Late in each branch (generations 3525–4000), ΔR² > 0 by lineage differentiation:** lineages split into thirds by their mean G_ST over the window; rate with a 95% lineage-clustered interval (mean G_ST of the third in parentheses); Spearman correlation across the 100 lineages.", "", md_table(tg)))
}

## ---- assemble -------------------------------------------------------------------------------
ORDER <- c("T2_A2", "T3a_B1", "T3_B2B3", "T4_joint", "A1", "A3", "A4B5", "XC")
assemble <- function() {
  f <- "local/results_v2.md"; x <- readLines(f)
  i <- which(x == MARK); if (length(i)) x <- x[seq_len(i[1] - 1L)]
  blocks <- file.path(TAB_DIR, paste0(ORDER, ".md")); blocks <- blocks[file.exists(blocks)]
  body <- unlist(lapply(blocks, function(b) c(readLines(b), "")))
  writeLines(c(x, MARK, "", sprintf("Generated by `R/analysis/results_v2.R` on %s.", Sys.Date()), "", body), f)
}

if (sys.nframe() == 0L) {
  ids <- commandArgs(TRUE); if (!length(ids)) ids <- c("T2", "B1", "T3", "T4", "A1", "A3", "A4B5", "XC")
  for (id in ids) get(id)()
  assemble()
}
