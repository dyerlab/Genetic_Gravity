# R/analysis/census_N_rerun_report.R
#
# Tables for the census-N rerun (local/test_simulation_Ne.md, Section 2.2) from
# data/derived/census_N_rerun/results.rda (R/simulation/census_N_rerun.R).
# Three generation rules on the same seeds (lineages 2001-2050; see the simulation script's
# header): "paper" (equal family sizes + resampling to N; the rule of the manuscript's lineages
# 1-50), "corrected" (multinomial parents, exactly N offspring, no resampling) and
# "resample_wr" (parents with replacement + resampling; the private driver since 19 June 2026
# and the fresh lineages 1001-1050). The decision compares corrected with paper.
# Every quantity: value under each rule, and corrected - paper and resample_wr - paper with a
# 95% interval from a paired cluster bootstrap over lineages (lineages 2001-2050 resampled
# with replacement, the same draw for every rule, B = 10,000; percentile interval). Rates and
# means are pooled over the resampled lineages' censuses (as R/analysis/fpr_cluster_ci.R);
# medians over pooled censuses (or lineages, for phase boundaries).
# Phases as R/simulation/fresh_replicates.R; phase cores as R/analysis/phase_core_rerun.R.
# Reproduction check: drift statistics of the manuscript's lineages 1-50 from their saved
# genotypes (GG_SIM_DIR), graph metrics from data/forward_scenarios.csv.
#
# Run from the repository root:  Rscript R/analysis/census_N_rerun_report.R
# Output: local/test_simulation_Ne_results.md (tables; the verdict and interpretation are
#   written by hand above the marker line), data/derived/census_N_rerun.rda,
#   local/test_simulation_Ne_timecourse.png

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv); library(igraph); library(ggplot2); library(parallel) })
source("R/common/gravity_convention.R")        # GC_SIM_DIR, gc_read_forward()
ld <- function(f) { e <- new.env(); load(f, envir = e); e }
R0 <- ld("data/derived/census_N_rerun/results.rda"); ROOT <- "data/derived/census_N_rerun"
meta <- R0$meta; LIN <- 2001:2050; CTRL <- 3001:3005; NB <- 10000L
ARMS <- c("paper", "corrected", "resample_wr"); AS <- c("Redistributed", "Obstructed"); PH <- c("ascent", "plateau", "decay")
ARM_LAB <- c(paper = "Paper rule", corrected = "Corrected", resample_wr = "With replacement + resampling")
ST <- R0$cn_stats; TT <- R0$cn_tests; DM <- R0$cn_dm
set.seed(20261204); BI <- matrix(sample.int(length(LIN), length(LIN) * NB, replace = TRUE), length(LIN))

## ---- paired cluster bootstrap -----------------------------------------------------------------
# d: arm, Replicate, v. type "rate"/"mean": pooled over censuses; "median": median of pooled values
cd <- function(d, type = "rate") {
  d <- d[!is.na(d$v) & d$Replicate %in% LIN, ]
  one <- function(a) {
    L <- split(as.numeric(d$v[d$arm == a]), factor(d$Replicate[d$arm == a], levels = LIN))
    if (type == "median") {
      pt <- if (length(unlist(L))) median(unlist(L)) else NA
      bt <- apply(BI, 2, function(i) { u <- unlist(L[i], use.names = FALSE); if (length(u)) median(u) else NA })
    } else {
      s <- vapply(L, sum, 0); n <- lengths(L); pt <- if (sum(n)) sum(s) / sum(n) else NA
      bt <- colSums(matrix(s[BI], nrow(BI))) / colSums(matrix(n[BI], nrow(BI)))
    }
    list(pt = pt, bt = bt, n = sum(lengths(L)), lin = sum(lengths(L) > 0))
  }
  r <- setNames(lapply(ARMS, one), ARMS)
  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
  dc <- r$corrected$bt - r$paper$bt; dw <- r$resample_wr$bt - r$paper$bt
  data.frame(paper = r$paper$pt, corrected = r$corrected$pt, resample_wr = r$resample_wr$pt,
             diff = r$corrected$pt - r$paper$pt, lo = q(dc, .025), hi = q(dc, .975),
             diff_w = r$resample_wr$pt - r$paper$pt, lo_w = q(dw, .025), hi_w = q(dw, .975),
             n_p = r$paper$n, n_c = r$corrected$n, n_w = r$resample_wr$n,
             lin_p = r$paper$lin, lin_c = r$corrected$lin, lin_w = r$resample_wr$lin)
}
long <- function(d, col) d |> transmute(arm, Replicate, v = .data[[col]])

## ---- phase boundaries, per rule (as fresh_replicates.R) --------------------------------------------
grid5 <- seq(2004, 2999, 5)
sm <- function(g, y) as.numeric(predict(gam(y ~ s(g, k = 10), data = data.frame(g = g, y = y), method = "REML"), data.frame(g = grid5)))
thr_ms <- ld("data/derived/he_gradient_boundary.rda")$thr
bounds <- bind_rows(lapply(ARMS, function(a) {
  s <- ST |> filter(arm == a, Replicate %in% LIN)
  base <- s |> filter(sample == "Burn-in", generation >= 1904) |> group_by(Replicate) |> summarise(b = mean(slope_int), .groups = "drop")
  b <- bind_rows(lapply(c("Symmetric", AS), function(sc) bind_rows(lapply(LIN, function(r) {
    x <- s |> filter(sample == sc, Replicate == r) |> arrange(generation)
    f <- sm(x$generation, x$slope_int); b0 <- base$b[base$Replicate == r]; amp <- max(f) - b0; i90 <- which(f >= b0 + 0.9 * amp)[1]
    data.frame(arm = a, Scenario = sc, Replicate = r, he_amp = amp, R_gen = if (is.na(i90)) NA else grid5[i90],
               F_gen = x$generation[x$n_poly_pop < 4.5][1]) }))))
  thr <- quantile(b$he_amp[b$Scenario == "Symmetric"], 0.95)
  b |> mutate(thr = unname(thr), reorganized = he_amp > thr, reorganized_ms = he_amp > thr_ms)
}))
IV <- bounds |> filter(Scenario %in% AS) |> mutate(R = R_gen, F = F_gen) |>
  mutate(Rp = ifelse(reorganized, R, F), Fi = ifelse(is.na(F), Inf, F), Rpi = ifelse(is.na(Rp), Inf, Rp),
         asc_a = 2000, asc_b = pmin(Rpi, Fi), asc_cens = !is.finite(asc_b), asc_b = ifelse(is.finite(asc_b), asc_b, 2999),
         pl_ok = Rpi < Fi, pl_a = ifelse(pl_ok, Rpi, NA), pl_b = ifelse(pl_ok, ifelse(is.finite(Fi), Fi, 2999), NA), pl_cens = pl_ok & !is.finite(Fi),
         de_ok = is.finite(Fi), de_a = ifelse(de_ok, Fi, NA), de_b = ifelse(de_ok, 2999, NA))
assign_phase <- function(d, core = TRUE) {           # as R/analysis/phase_core_rerun.R
  x <- d |> left_join(IV |> rename(sample = Scenario), by = c("arm", "sample", "Replicate")); g <- x$generation
  inn <- function(a, b, rc) { if (!core) g >= a & (g < b | (rc & g <= b)) else { lo <- a + (b - a) / 4; hi <- b - (b - a) / 4; g >= lo & g <= hi } }
  d$phase <- ifelse(!x$sample %in% AS, ifelse(x$sample == "Burn-in", "Burn-in", x$sample),
    ifelse(inn(x$asc_a, x$asc_b, x$asc_cens) %in% TRUE & (core | g < x$asc_b | x$asc_cens), "ascent",
    ifelse(x$pl_ok & inn(x$pl_a, x$pl_b, x$pl_cens) %in% TRUE, "plateau",
    ifelse(x$de_ok & inn(x$de_a, x$de_b, TRUE) %in% TRUE, "decay", NA))))
  d
}

## ---- formatting -------------------------------------------------------------------------------------
md <- function(df) { df <- as.data.frame(df); c(paste("|", paste(names(df), collapse = " | "), "|"),
  paste("|", paste(c(":---", rep(":---:", ncol(df) - 1)), collapse = " | "), "|"), apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")), "") }
fmt <- function(x, k) ifelse(is.na(x) | !is.finite(x), "—", switch(k, pct = sprintf("%.1f%%", 100 * x), pp = sprintf("%+.1f pp", 100 * x),
  g = sprintf("%.0f", x), gd = sprintf("%+.0f", x), d2 = sprintf("%.2f", x), d2s = sprintf("%+.2f", x), d3 = sprintf("%.3f", x), d3s = sprintf("%+.3f", x),
  d4 = sprintf("%.4f", x), d4s = sprintf("%+.4f", x)))
dci <- function(d, lo, hi, k) ifelse(is.na(d) | !is.finite(d), "—", sprintf("%s (%s to %s)", fmt(d, k), fmt(lo, k), fmt(hi, k)))
row3 <- function(r, k, kd) c(`Paper rule` = fmt(r$paper, k), Corrected = fmt(r$corrected, k), `Corrected − paper (95% CI)` = dci(r$diff, r$lo, r$hi, kd),
                             `With repl. + resampling` = fmt(r$resample_wr, k), `With repl. − paper (95% CI)` = dci(r$diff_w, r$lo_w, r$hi_w, kd))
L <- character(0); add <- function(...) L <<- c(L, ...)
tabrows <- function(rows) md(bind_rows(lapply(rows, function(x) as.data.frame(as.list(x), check.names = FALSE))))
R <- list()

## ---- the manuscript's lineages 1-50: drift from saved genotypes ------------------------------------------
markers_ms <- function(pop) {
  Lc <- grep("^L[0-9]", names(pop))
  M <- vapply(Lc, function(j) { a <- as.character(pop[[j]]); (substr(a, 1, 2) == "01") + (substr(a, 4, 5) == "01") }, numeric(nrow(pop)))
  pops <- sort(unique(pop$Population)); n <- as.vector(table(pop$Population)[pops])
  p <- rowsum(M, pop$Population)[pops, , drop = FALSE] / (2 * n)
  h <- 2 * p * (1 - p); pbar <- colSums(p * n) / sum(n); HT <- 2 * pbar * (1 - pbar); HS <- colMeans(h)
  c(Hs = mean(HS), Gst = (mean(HT) - mean(HS)) / mean(HT), fixed = mean(p == 0 | p == 1), n_poly_pop = mean(rowSums(p > 0 & p < 1)))
}
MS_CACHE <- file.path(ROOT, "manuscript_lineages_drift.rds")
MSD <- if (file.exists(MS_CACHE)) readRDS(MS_CACHE) else {
  jobs <- rbind(data.frame(sample = "Burn-in", generation = c(99, 499, 999, 1999, seq(1504, 1999, 5))),
                expand.grid(sample = names(meta$conds), generation = c(2004, 2999), stringsAsFactors = FALSE))
  jobs <- merge(data.frame(Replicate = 1:50), unique(jobs))
  x <- bind_rows(mclapply(seq_len(nrow(jobs)), function(i) { r <- jobs$Replicate[i]; s <- jobs$sample[i]; gen <- jobs$generation[i]
    f <- if (s == "Burn-in") sprintf("%s/replicate%d/rep%d-genotypes-%03d.rda", GC_SIM_DIR, r, r, gen) else
      sprintf("%s/replicate%d/rep%d-genotypes-scenario%d-%d.rda", GC_SIM_DIR, r, r, meta$conds[[s]], gen)
    if (!file.exists(f)) return(NULL); e <- new.env(); load(f, envir = e)
    data.frame(Replicate = r, sample = s, generation = gen, t(markers_ms(e$genotypes))) }, mc.cores = max(1L, detectCores() - 2L)))
  saveRDS(x, MS_CACHE); x }
ms_mean <- function(s, gen, v) { x <- MSD[MSD$sample == s & MSD$generation %in% gen, v]; if (length(x)) mean(x) else NA }

## ---- Table 1. drift ---------------------------------------------------------------------------------
STAT_LAB <- c(Hs = "H_S", Gst = "G_ST", fixed = "Fixed cells", n_poly_pop = "Polymorphic loci per deme")
kk <- function(v) switch(v, fixed = c("pct", "pp"), n_poly_pop = c("d2", "d2s"), c("d3", "d3s"))
t1 <- list()
for (gen in c(99, 499, 999, 1999)) for (v in c("Hs", "Gst", "fixed"))
  t1[[length(t1) + 1]] <- data.frame(Generation = gen, Scenario = "burn-in", Statistic = v, ms = ms_mean("Burn-in", gen, v),
                                     cd(ST |> filter(sample == "Burn-in", generation == gen) |> long(v), "mean"))
for (sc in names(meta$conds)) for (v in c("Hs", "Gst", "fixed"))
  t1[[length(t1) + 1]] <- data.frame(Generation = 2999, Scenario = sc, Statistic = v, ms = ms_mean(sc, 2999, v),
                                     cd(ST |> filter(sample == sc, generation == 2999) |> long(v), "mean"))
T1 <- bind_rows(t1); R$drift <- T1
T1b <- bind_rows(lapply(names(STAT_LAB), function(v) data.frame(Statistic = v, ms = ms_mean("Burn-in", seq(1504, 1999, 5), v),
  cd(ST |> filter(sample == "Burn-in", generation >= 1500) |> long(v), "mean"))))
lossrate <- function(d) d |> pivot_wider(names_from = generation, values_from = Hs, names_prefix = "g") |>
  mutate(v = ifelse(g2999 > 0, -log(g2999 / g2004) / 995, NA))
loss <- lossrate(ST |> filter(Replicate %in% LIN, sample != "Burn-in", generation %in% c(2004, 2999)) |> select(arm, Replicate, sample, generation, Hs))
loss_ms <- lossrate(MSD |> filter(sample != "Burn-in") |> select(Replicate, sample, generation, Hs))
T1c <- bind_rows(lapply(names(meta$conds), function(sc) data.frame(Scenario = sc, ms = mean(loss_ms$v[loss_ms$sample == sc], na.rm = TRUE),
  lost = sum(is.na(loss$v[loss$sample == sc & loss$arm == "paper"])), cd(loss |> filter(sample == sc), "mean"))))
R$drift_burnin_mean <- T1b; R$hs_loss_rate <- T1c; R$manuscript_lineages_drift <- MSD

## ---- Table 2. phases ------------------------------------------------------------------------------------
B2 <- bounds |> filter(Scenario %in% AS) |> left_join(IV |> select(arm, Scenario, Replicate, Rp, pl_ok, pl_a, pl_b, de_ok), by = c("arm", "Scenario", "Replicate"))
T2c <- B2 |> group_by(Scenario, arm) |> summarise(reorg = sum(reorganized), reorg_ms = sum(reorganized_ms), decay = sum(!is.na(F_gen)),
                                                  plateau = sum(pl_ok), thr = first(thr), n = n(), .groups = "drop") |>
  mutate(arm = factor(arm, ARMS)) |> arrange(Scenario, arm)
qf <- function(x) if (all(is.na(x))) "—" else sprintf("%.0f (%.0f–%.0f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
T2 <- bind_rows(lapply(AS, function(sc) { b <- B2 |> filter(Scenario == sc)
  bind_rows(lapply(c("R′, end of ascent (reorganized lineages)", "Plateau length, generations", "F, onset of decay (lineages reaching it)"), function(it) {
    v <- switch(substr(it, 1, 2), `R′` = ifelse(b$reorganized, b$R_gen, NA), Pl = ifelse(b$pl_ok, b$pl_b - b$pl_a, NA), ifelse(b$de_ok, b$F_gen, NA))
    d <- data.frame(arm = b$arm, Replicate = b$Replicate, v = v); r <- cd(d, "median")
    iqr <- IQR(d$v[d$arm == "paper"], na.rm = TRUE)
    data.frame(Scenario = sc, Item = it, q_p = qf(d$v[d$arm == "paper"]), q_c = qf(d$v[d$arm == "corrected"]), q_w = qf(d$v[d$arm == "resample_wr"]),
               r, iqr = iqr, shift_iqr = abs(r$diff) / iqr) })) }))
R$phases <- T2; R$phase_counts <- T2c
cens5 <- assign_phase(ST |> filter(Replicate %in% LIN, sample %in% AS) |> select(arm, Replicate, sample, generation), core = FALSE) |>
  count(arm, sample, phase) |> pivot_wider(names_from = phase, values_from = n, values_fill = 0) |> mutate(arm = factor(arm, ARMS)) |> arrange(sample, arm)

## ---- Tables 3-5 on the graph grid -------------------------------------------------------------------------
TT <- TT |> filter(Replicate %in% c(LIN, CTRL))
Tg <- function(gam) TT |> filter(gamma == gam, Replicate %in% LIN)
T3 <- bind_rows(lapply(c(0.5, 1), function(gam) { x <- Tg(gam)
  bind_rows(lapply(c("Burn-in", "Symmetric", "sym-low"), function(s) { y <- x |> filter(sample == s, if (s == "Burn-in") generation >= 1904 else TRUE)
    bind_rows(data.frame(gamma = gam, Sample = s, Test = "Source–sink, α = 0.05", kind = "fpr", cd(y |> transmute(arm, Replicate, v = p < .05))),
              data.frame(gamma = gam, Sample = s, Test = "ΔR² > 0", kind = "fpr", cd(y |> transmute(arm, Replicate, v = dR2 > 0)))) })) }))
R$fpr <- T3
T4 <- bind_rows(lapply(c(0.5, 1), function(gam) { x <- assign_phase(Tg(gam) |> filter(sample %in% AS), core = TRUE) |> filter(!is.na(phase)); out <- list()
  for (s in AS) for (ph in PH) { y <- x |> filter(sample == s, phase == ph); if (!nrow(y)) next
    a <- function(lab, kind, d, type = "rate") out[[length(out) + 1]] <<- data.frame(gamma = gam, Scenario = s, Phase = ph, Item = lab, kind = kind, cd(d, type))
    a("Source–sink rejection (α = 0.05)", "power", y |> transmute(arm, Replicate, v = p < .05))
    a("r(S, x) < 0 (sources upstream)", "orient", y |> transmute(arm, Replicate, v = r_S < 0))
    a("dIBGD preferred (ΔR² > 0)", "power", y |> transmute(arm, Replicate, v = dR2 > 0))
    a("Median slope ratio b_fwd/b_rev (ΔR² > 0)", "ratio", y |> filter(dR2 > 0) |> transmute(arm, Replicate, v = rel_fwd), "median") }
  bind_rows(out) }))
R$power <- T4
core50 <- assign_phase(Tg(0.5) |> filter(sample %in% AS), core = TRUE) |> filter(!is.na(phase)) |> count(arm, sample, phase) |>
  pivot_wider(names_from = phase, values_from = n, values_fill = 0) |> mutate(arm = factor(arm, ARMS)) |> arrange(sample, arm)

GM <- list(c("Δ̄ (γ = ½)", "dbar", "d4", "d4s", "0.5"), c("Δ̄ (γ = 1)", "dbar", "d4", "d4s", "1"), c("mean |Δ| (γ = ½)", "mean_abs_delta", "d3", "d3s", "0.5"),
           c("C̄_D", "CD", "d3", "d3s", "0.5"), c("Diameter D_G", "diameter", "d2", "d2s", "0.5"), c("Edges", "edges", "d2", "d2s", "0.5"))
T5 <- bind_rows(lapply(list(c("Burn-in (1904–1999)", "Burn-in"), c("Symmetric forward", "Symmetric"), c("sym-low forward", "sym-low")), function(s)
  bind_rows(lapply(GM, function(it) { y <- Tg(as.numeric(it[5])) |> filter(sample == s[2], if (s[2] == "Burn-in") generation >= 1904 else TRUE)
    data.frame(Sample = s[1], Item = it[1], k = it[3], kd = it[4], cd(long(y, it[2]), "mean")) }))))
R$sym_null <- T5
T5b <- local({ x <- assign_phase(Tg(0.5) |> filter(sample %in% AS), core = TRUE) |> filter(!is.na(phase)); out <- list()
  for (s in AS) for (ph in PH) { y <- x |> filter(sample == s, phase == ph); if (!nrow(y)) next
    for (it in GM[c(4, 5, 3, 1)]) out[[length(out) + 1]] <- data.frame(Scenario = s, Phase = ph, Item = sub(" \\(γ = ½\\)", "", it[1]), k = it[3], kd = it[4], cd(long(y, it[2]), "mean")) }
  bind_rows(out) })
R$phase_metrics <- T5b
fwd_ms <- gc_read_forward() |> mutate(sample = recode(Scenario, Isotropic = "Symmetric"))
T5c <- bind_rows(lapply(c("Symmetric", AS), function(s) bind_rows(lapply(c(2004, 2254, 2504, 2754, 2954), function(gen) {
  y <- Tg(0.5) |> filter(sample == s, generation == gen); m <- fwd_ms |> filter(sample == s, generation == gen)
  bind_rows(data.frame(Scenario = s, Generation = gen, Item = "C̄_D", k = "d3", kd = "d3s", ms = mean(m$CD), cd(long(y, "CD"), "mean")),
            data.frame(Scenario = s, Generation = gen, Item = "Diameter D_G", k = "d2", kd = "d2s", ms = mean(m$diameter), cd(long(y, "diameter"), "mean")),
            data.frame(Scenario = s, Generation = gen, Item = "mean |Δ| (γ = ½)", k = "d3", kd = "d3s", ms = NA, cd(long(y, "mean_abs_delta"), "mean"))) }))))
R$graph_by_generation <- T5c

## ---- Table 6. topology: edge-set Jaccard ----------------------------------------------------------------
edge_keys <- function(g) { e <- as_edgelist(g); paste(pmin(e[, 1], e[, 2]), pmax(e[, 1], e[, 2])) }
graphs_of <- function(arm, rep) {
  b <- readRDS(file.path(ROOT, arm, sprintf("burnin_%d.rds", rep)))$graphs
  f <- lapply(meta$conds, function(c) readRDS(file.path(ROOT, arm, sprintf("fwd_%d_%d.rds", rep, c)))$graphs)
  c(setNames(b, paste("Burn-in", names(b))), unlist(lapply(names(f), function(s) setNames(f[[s]], paste(s, names(f[[s]])))), recursive = FALSE))
}
jac <- function(G1, G2) { k <- intersect(names(G1), names(G2)); bind_rows(lapply(k, function(n) {
  if (is.null(G1[[n]]) || is.null(G2[[n]])) return(NULL); a <- edge_keys(G1[[n]]); b <- edge_keys(G2[[n]])
  data.frame(census = n, jaccard = length(intersect(a, b)) / length(union(a, b))) })) }
PAIRS <- list(c("corrected vs paper rule, same seed", "corrected", "paper", "0"), c("with repl. vs paper rule, same seed", "resample_wr", "paper", "0"),
              c("paper rule vs paper rule, second seed block", "paper", "paper", "1000"), c("with repl. vs with repl., second seed block", "resample_wr", "resample_wr", "1000"))
JA <- bind_rows(mclapply(PAIRS, function(pp) { reps <- if (pp[4] == "0") LIN else CTRL - 1000L
  bind_rows(lapply(reps, function(r) cbind(pair = pp[1], Replicate = r, jac(graphs_of(pp[2], r), graphs_of(pp[3], r + as.integer(pp[4])))))) }, mc.cores = 4)) |>
  mutate(sample = sub(" \\d+$", "", census), generation = as.integer(sub(".* ", "", census)),
         period = ifelse(sample == "Burn-in", ifelse(generation < 1000, "Burn-in 99–999", ifelse(generation < 1904, "Burn-in 1099–1899", "Burn-in 1904–1999")), sample))
T6 <- JA |> filter(Replicate %in% (CTRL - 1000L)) |> group_by(period, pair) |> summarise(j = mean(jaccard), .groups = "drop") |>
  pivot_wider(names_from = pair, values_from = j)
T6all <- JA |> filter(grepl("same seed", pair)) |> group_by(period, pair) |> summarise(j = mean(jaccard), .groups = "drop") |> pivot_wider(names_from = pair, values_from = j)
R$jaccard <- JA

## ---- Table 7. divMigrate ---------------------------------------------------------------------------------
DMx <- DM |> filter(Replicate %in% LIN) |> inner_join(Tg(0.5) |> select(arm, Replicate, sample, generation, w_rho_tr, w_fwd_gt), by = c("arm", "Replicate", "sample", "generation"))
DMx <- bind_rows(DMx |> filter(sample == "Symmetric") |> mutate(phase = "all"), assign_phase(DMx |> filter(sample %in% AS), core = TRUE) |> filter(!is.na(phase)))
T7 <- bind_rows(lapply(split(DMx, paste(DMx$sample, DMx$phase)), function(y) { s <- y$sample[1]; ph <- y$phase[1]
  bind_rows(data.frame(Scenario = s, Phase = ph, Item = "ρ(w_{j|i}, truth), median", k = "d2", kd = "d2s", cd(long(y, "w_rho_tr"), "median")),
            data.frame(Scenario = s, Phase = ph, Item = "ρ(divMigrate Nm, truth), median", k = "d2", kd = "d2s", cd(long(y |> filter(nm_ok == 1), "nm_rho_run"), "median")),
            data.frame(Scenario = s, Phase = ph, Item = "Nm defined (finite, ≥ 0)", k = "pct", kd = "pp", cd(y |> transmute(arm, Replicate, v = nm_ok == 1))),
            if (s != "Symmetric") bind_rows(
              data.frame(Scenario = s, Phase = ph, Item = "Links oriented correctly, w", k = "pct", kd = "pp", cd(long(y, "w_fwd_gt"), "mean")),
              data.frame(Scenario = s, Phase = ph, Item = "Links oriented correctly, Nm", k = "pct", kd = "pp", cd(long(y |> filter(nm_ok == 1), "nm_fwd_gt"), "mean")))) }))
T7 <- T7 |> mutate(Phase = factor(Phase, c("all", PH))) |> arrange(Scenario, Phase); R$divmigrate <- T7

## ---- verdict (corrected vs paper rule) ----------------------------------------------------------------------
V <- bind_rows(T3 |> filter(gamma == 0.5) |> transmute(table = "3", what = paste(Sample, Test), kind, paper, corrected, diff, lo, hi),
               T4 |> filter(gamma == 0.5, kind != "ratio") |> transmute(table = "4", what = paste(Scenario, Phase, Item), kind, paper, corrected, diff, lo, hi)) |>
  mutate(tol = ifelse(kind == "fpr", 0.02, 0.10), ci0 = lo <= 0 & hi >= 0, within = abs(diff) <= tol, pass = ci0 | within)
R$verdict_rows <- V

## ---- figure: time courses under the three rules, with the manuscript's lineages ----------------------------------
pal <- c(`Paper rule` = "#257de0", Corrected = "#f47230", `With replacement + resampling` = "#00b894")
tc1 <- ST |> filter(Replicate %in% LIN) |> select(arm, Replicate, sample, generation, Hs, Gst, n_poly_pop) |> pivot_longer(c(Hs, Gst, n_poly_pop), names_to = "metric")
tc2 <- Tg(0.5) |> select(arm, Replicate, sample, generation, CD, diameter, mean_abs_delta) |> pivot_longer(c(CD, diameter, mean_abs_delta), names_to = "metric")
burn_all <- function(d) bind_rows(d |> filter(sample != "Burn-in"), bind_rows(lapply(names(meta$conds), function(s) d |> filter(sample == "Burn-in") |> mutate(sample = s))))
MLAB <- c(Hs = "H_S", Gst = "G_ST", n_poly_pop = "Polymorphic loci per deme", CD = "Mean degree centrality", diameter = "Diameter", mean_abs_delta = "Mean |Δ| (γ = ½)")
tc <- burn_all(bind_rows(tc1, tc2)) |> group_by(arm, sample, metric, generation) |>
  summarise(med = median(value, na.rm = TRUE), q1 = quantile(value, .25, na.rm = TRUE), q3 = quantile(value, .75, na.rm = TRUE), .groups = "drop") |>
  mutate(sample = factor(sample, names(meta$conds)), metric = factor(metric, names(MLAB), MLAB), arm = factor(ARM_LAB[arm], ARM_LAB))
msl <- fwd_ms |> filter(sample %in% c("Symmetric", AS)) |> select(sample, Replicate = replicate, generation, n_poly_pop, CD, diameter) |>
  pivot_longer(c(n_poly_pop, CD, diameter), names_to = "metric") |> group_by(sample, metric, generation) |> summarise(med = median(value), .groups = "drop") |>
  mutate(sample = factor(sample, names(meta$conds)), metric = factor(metric, names(MLAB), MLAB))
lab <- tc |> filter(metric == "H_S", sample == "Symmetric", generation == 999) |> mutate(v = c(1.9, -0.9, 3.2)[as.integer(arm)])
p <- ggplot(tc, aes(generation, med, colour = arm, fill = arm)) +
  annotate("rect", xmin = -Inf, xmax = 2000, ymin = -Inf, ymax = Inf, fill = "#f2f2f2") +
  geom_ribbon(aes(ymin = q1, ymax = q3), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.6) +
  geom_line(data = msl, aes(generation, med), inherit.aes = FALSE, colour = "#191919", linewidth = 0.5, linetype = "22") +
  facet_grid(metric ~ sample, scales = "free_y", switch = "y") + scale_colour_manual(values = pal, name = NULL) + scale_fill_manual(values = pal, name = NULL) +
  scale_x_continuous(breaks = c(0, 1000, 2000, 3000)) + labs(x = "Generation", y = NULL) + theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.3), strip.placement = "outside",
        legend.position = "top", strip.text.y.left = element_text(angle = 90))
ggsave("local/test_simulation_Ne_timecourse.png", p, width = 10, height = 11, dpi = 200, bg = "white")

## ---- write ---------------------------------------------------------------------------------------------
save(R, bounds, meta, file = "data/derived/census_N_rerun.rda")
pv <- V$pass; nfail <- sum(pv %in% FALSE); nna <- sum(is.na(pv))
add("<!-- TABLES BELOW ARE WRITTEN BY R/analysis/census_N_rerun_report.R -->", "",
    sprintf("Automatic check, corrected vs paper rule (γ = ½, Tables 3–4): %d of %d test rates pass (interval includes zero, or |difference| ≤ 2 pp for false-positive rates, ≤ 10 pp for power, preference and orientation).%s%s",
            sum(pv %in% TRUE), nrow(V), if (nfail) paste0(" Failing: ", paste(sprintf("%s (%s)", V$what[pv %in% FALSE], fmt(V$diff[pv %in% FALSE], "pp")), collapse = "; "), ".") else "",
            if (nna) paste0(" Not testable (no censuses under one rule): ", paste(V$what[is.na(pv)], collapse = "; "), ".") else ""), "",
    sprintf("Run: %s; gstudio %s, diveRsity %s, %s; %d cores; %.0f min wall clock for the paper-rule arm (the other two arms took 72 min in an earlier pass, same code). Lineages 2001–2050 under every rule on the same seeds; paper-rule and with-replacement lineages 3001–3005 as a second seed block. Intervals: paired cluster bootstrap over the 50 lineages, B = 10,000. *Manuscript lineages 1–50*: the published lineages, measured here from their saved genotypes (drift) or `data/forward_scenarios.csv` (graph metrics).",
            meta$date, meta$gstudio, meta$diveRsity, meta$R, meta$cores, meta$total_min), "")

add("## Table 1. Drift in census terms", "", "Means over lineages. H_S = mean within-deme 2pq; G_ST = Nei's, ratio of means over loci (no sample-size correction); fixed = fraction of deme × locus cells with p = 0 or 1. Generations 99–1999 are the symmetric burn-in.", "",
    tabrows(lapply(seq_len(nrow(T1)), function(i) { r <- T1[i, ]; k <- kk(r$Statistic)
      c(Generation = r$Generation, Sample = r$Scenario, Statistic = unname(STAT_LAB[r$Statistic]), `Manuscript lineages 1–50` = fmt(r$ms, k[1]), row3(r, k[1], k[2])) })),
    "**Burn-in average, generations 1500–1999** (the 5-replicate check gave G_ST 0.335 for the driver's rule vs 0.287 corrected):", "",
    tabrows(lapply(seq_len(nrow(T1b)), function(i) { r <- T1b[i, ]; k <- kk(r$Statistic)
      c(Statistic = unname(STAT_LAB[r$Statistic]), `Manuscript lineages 1–50` = fmt(r$ms, k[1]), row3(r, k[1], k[2])) })),
    "**Rate of H_S loss over the forward phase**, −ln(H_S,2999 / H_S,2004) / 995 per generation, ×10⁴ (lineages with H_S,2999 = 0 dropped):", "",
    tabrows(lapply(seq_len(nrow(T1c)), function(i) { r <- T1c[i, ]; s <- 1e4; f <- function(x) sprintf("%.2f", s * x); g <- function(d, a, b) sprintf("%+.2f (%+.2f to %+.2f)", s * d, s * a, s * b)
      c(Scenario = r$Scenario, `Manuscript lineages 1–50` = f(r$ms), `Paper rule` = f(r$paper), Corrected = f(r$corrected), `Corrected − paper (95% CI)` = g(r$diff, r$lo, r$hi),
        `With repl. + resampling` = f(r$resample_wr), `With repl. − paper (95% CI)` = g(r$diff_w, r$lo_w, r$hi_w)) })))

add("## Table 2. Phases", "",
    sprintf("Reorganized lineages, each rule against its own *Symmetric* 95th percentile and against the manuscript's threshold (%.2e). Manuscript lineages 1–50: 44 / 50 *Redistributed* and 39 / 50 *Obstructed* reorganized; 50 and 6 reach decay.", thr_ms), "",
    md(T2c |> transmute(Scenario, Rule = ARM_LAB[as.character(arm)], `Own threshold` = sprintf("%.2e", thr), `Reorganized (own)` = sprintf("%d / %d", reorg, n),
                        `Reorganized (manuscript threshold)` = sprintf("%d / %d", reorg_ms, n), `With a plateau` = plateau, `Reach decay` = decay)),
    "Boundary medians (IQR) over lineages; corrected − paper difference of medians (95% CI); shift ÷ paper-rule IQR. Manuscript lineages 1–50, *Redistributed*: ascent ended at a median of 2332, plateau 325 generations, decay began at 2674.", "",
    tabrows(lapply(seq_len(nrow(T2)), function(i) { r <- T2[i, ]
      c(Scenario = r$Scenario, Item = r$Item, `Paper rule` = r$q_p, Corrected = r$q_c, `Corrected − paper (95% CI)` = dci(r$diff, r$lo, r$hi, "gd"),
        `Shift / IQR` = fmt(r$shift_iqr, "d2"), `With repl. + resampling` = r$q_w, `With repl. − paper (95% CI)` = dci(r$diff_w, r$lo_w, r$hi_w, "gd"),
        Lineages = sprintf("%d / %d / %d", r$lin_p, r$lin_c, r$lin_w)) })),
    "Censuses per phase (5-generation grid, full phases):", "", md(cens5 |> mutate(arm = ARM_LAB[as.character(arm)]) |> rename(Rule = arm, Scenario = sample)),
    "Censuses per phase core on the 50-generation test grid:", "", md(core50 |> mutate(arm = ARM_LAB[as.character(arm)]) |> rename(Rule = arm, Scenario = sample)))

add("## Table 3. False-positive rates", "", "*Burn-in*: graphs at 1904–1999 every 5 generations (20 per lineage). Forward: 2004–2954 every 50 (20 per lineage). 1,000 censuses per rule and sample. Manuscript benchmarks (Table S8, γ = ½, original lineages): source–sink 3.0% *burn-in*, 2.9% *Symmetric*, 2.9% sym-low; ΔR² > 0 2.6%, 4.4%, 12.2%. Fresh lineages (with replacement + resampling): source–sink 4.2% and 6.5%, ΔR² > 0 4.4% and 6.2% (*Symmetric*, sym-low).", "")
for (gam in c(0.5, 1)) add(sprintf("**γ = %s**", if (gam == 0.5) "½" else "1"), "",
    tabrows(lapply(which(T3$gamma == gam), function(i) { r <- T3[i, ]; c(Sample = r$Sample, Test = r$Test, row3(r, "pct", "pp")) })))

add("## Table 4. Power and direction, phase cores", "", "50-generation grid; censuses in the middle half of each lineage's phase interval. Slope ratio: median over censuses with ΔR² > 0. Manuscript benchmarks (γ = ½): source–sink 15% / 65% / 26% (*Redistributed* ascent / plateau / decay), 10% / 45% (*Obstructed* ascent / plateau); r(S, x) < 0 on the plateau 98% and 99%; dIBGD preferred on the plateau 89% and 78%, slope-ratio medians 0.06 and 0.08.", "")
for (gam in c(0.5, 1)) add(sprintf("**γ = %s**", if (gam == 0.5) "½" else "1"), "",
    tabrows(lapply(which(T4$gamma == gam), function(i) { r <- T4[i, ]; k <- if (r$kind == "ratio") c("d2", "d2s") else c("pct", "pp")
      c(Scenario = r$Scenario, Phase = r$Phase, Item = r$Item, row3(r, k[1], k[2]), Censuses = sprintf("%d / %d / %d", r$n_p, r$n_c, r$n_w)) })))

add("## Table 5. Graph statistics", "", "**Symmetric null** (means over censuses; Δ̄ with edges written upstream → downstream). Manuscript: Δ̄ = −0.0015, C̄_D 0.315, D_G 16.3 (*Symmetric* forward).", "",
    tabrows(lapply(seq_len(nrow(T5)), function(i) { r <- T5[i, ]; c(Sample = r$Sample, Item = r$Item, row3(r, r$k, r$kd)) })),
    "**Graph metrics by phase core, γ = ½** (manuscript, *Redistributed*, full phases: C̄_D 0.309 / 0.274 / 0.236, D_G 15.8 plateau and 10.2 decay, mean |Δ| 0.049 / 0.080 / 0.147):", "",
    tabrows(lapply(seq_len(nrow(T5b)), function(i) { r <- T5b[i, ]; c(Scenario = r$Scenario, Phase = r$Phase, Item = r$Item, row3(r, r$k, r$kd)) })),
    "**Graph metrics at fixed generations** (the absolute-generation view of the time-course figures):", "",
    tabrows(lapply(seq_len(nrow(T5c)), function(i) { r <- T5c[i, ]; c(Scenario = r$Scenario, Generation = r$Generation, Item = r$Item,
      `Manuscript lineages 1–50` = fmt(r$ms, r$k), row3(r, r$k, r$kd)) })))

add("## Table 6. Topology: edge-set overlap", "",
    "Mean Jaccard overlap of edge sets at matched censuses (same generation and scenario). *Same seed*: lineages 2001–2005 under two rules on the same seeds. *Second seed block*: lineages 2001–2005 against 3001–3005 under one rule, i.e. independent histories. Restricted to lineages 2001–2005 so every column uses the same five lineages:", "",
    md(T6 |> mutate(across(-period, ~ sprintf("%.3f", .x))) |> rename(Period = period)),
    "Same-seed overlap over all 50 lineages:", "", md(T6all |> mutate(across(-period, ~ sprintf("%.3f", .x))) |> rename(Period = period)))

add("## Table 7. divMigrate and w_{j|i} against the true migration matrix", "",
    "γ = ½. divMigrate relative Nm (stat = \"Nm\", no bootstraps) on the 50-generation forward grid; ρ for Nm over censuses where Nm is finite and non-negative. *Symmetric*: all forward censuses; asymmetric scenarios: phase cores. Orientation: fraction of retained stepping-stone links where the forward weight exceeds the reverse. Manuscript (γ = ½, Supplement S9): see the text for the benchmark values.", "",
    tabrows(lapply(seq_len(nrow(T7)), function(i) { r <- T7[i, ]; c(Scenario = r$Scenario, Phase = as.character(r$Phase), Item = r$Item, row3(r, r$k, r$kd),
                                                                  Censuses = sprintf("%d / %d / %d", r$n_p, r$n_c, r$n_w)) })))
add("Figure: `local/test_simulation_Ne_timecourse.png`: medians and interquartile ranges over 50 lineages per rule (shaded = burn-in); black dashed = median of the manuscript's lineages 1–50 (forward phase, `data/forward_scenarios.csv`).", "")

OUT <- "local/test_simulation_Ne_results.md"; MARK <- "<!-- TABLES BELOW ARE WRITTEN BY R/analysis/census_N_rerun_report.R -->"
head_txt <- if (file.exists(OUT)) { x <- readLines(OUT); i <- which(x == MARK); if (length(i)) x[seq_len(i[1] - 1)] else character(0) } else character(0)
writeLines(c(head_txt, L), OUT); cat("Wrote", OUT, "\n")
