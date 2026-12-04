# R/simulation/census_N_rerun.R
#
# Census-N rerun (local/test_simulation_Ne.md): do the paper's simulation results depend
# on the post-migration resampling step in the private driver's one_generation()?
#
# ---- Three generation rules ---------------------------------------------------------------------
# Every rule starts with the same migration step, pop <- gstudio::migrate(pop, m = mig_mat):
# each deme's emigrants are a multinomial draw over the stepping-stone row, so deme sizes
# after migration vary (94-107 around N = 100 at m = 0.025 per direction). Then, per deme with
# n_i adults (offspring always replace the adults; Mendelian segregation, one random allele
# from each parent at each locus):
#
#  "paper"       The rule that produced the manuscript's lineages 1-50 (all scenarios; files
#                written 3-7 May and 15-17 June 2026 by AsymmetricPopGraphs/R/simulate.R at
#                commit a94cc92/497fc11, which called gstudio::mixed_mating(s = 0) of that
#                time). mixed_mating(s = 0) called mate(data): every adult is the mother of
#                exactly one offspring and the father is a random permutation of the adults
#                (equal family sizes; a mother can draw herself, about one pair per deme).
#                Then, if n_i != N, the n_i offspring are resampled with replacement to N.
#                Reproduced here as one_generation_paper() (same distribution, not the same
#                random draws as gstudio's old code).
#  "resample_wr" The driver as it stands since commit f5d9feb (19 June 2026), used by
#                R/simulation/fresh_replicates.R (lineages 1001-1050, Table S8 "Fresh"):
#                simulate.R masks gstudio::mixed_mating() with its own vectorized version
#                (line 44), which draws each of the n_i offspring's mother and father
#                independently with replacement from the n_i adults; then the same
#                resampling to N. This is the driver's one_generation(), unchanged.
#  "corrected"   one_generation_corrected(): exactly N = 100 offspring from the n_i adults,
#                mother drawn with replacement, father with replacement from the n_i - 1
#                other adults, no resampling (gstudio 1.17.0 simulate_pop(mating =
#                "wright_fisher")).
# Offspring genotypes for "paper" and "corrected" use the genotype code of the driver's
# mixed_mating() (pair_offspring()).
#
# ---- Runs ---------------------------------------------------------------------------------
# Arms on the same seeds (burn-in rep * 10000, forward rep * 10000 + cond): every rule on
# lineages 2001-2050, and "paper" and "resample_wr" also on 3001-3005 (second seed block, the
# run-to-run topology control).
# Conditions 1 Symmetric, 2 Redistributed, 3 Obstructed, 5 sym-low (FORWARD table of
# simulate.R). The two arms share the generation-0 population; their random streams
# diverge from generation 1 on.
# Per census (every 5 generations, 4-1999 and 2004-2999, plus generation 0): interior He
# slope, polymorphic loci per deme (phase markers, as fresh_replicates.R), and the drift
# statistics H_S (mean within-deme 2pq), H_T, Nei's G_ST over loci (ratio of means,
# no sample-size correction), fraction of deme x locus cells fixed, loci polymorphic overall.
# Population Graphs (build_graph()): burn-in 99, 199, ..., 1899 and 1904-1999 every 5;
# forward 2004-2954 every 50. divMigrate (stat = "Nm", no bootstraps, as
# divmigrate_matrix_census.R) on the forward grid of conditions 1-3.
# Tests and graph statistics on every graph at gamma = 1/2 and 1: source_sink_test()
# (B = 999, seed 20261002 + census index, the index shared by the arms), ibgd(mode = "dcGD")
# (Delta R^2, slope ratio), mean Delta (edges written upstream -> downstream), mean |Delta|,
# edges, mean degree centrality C_D = 2E / (K (K - 1)), weighted diameter (igraph), and
# w_{j|i} against the transposed true migration matrix (half_bandwidth_compute.R truth_w()).
#
# Run from the repository root:  Rscript R/simulation/census_N_rerun.R
#   (resumable: everything is cached under data/derived/census_N_rerun/<arm>/)
# Output: data/derived/census_N_rerun/results.rda (`cn_stats`, `cn_tests`, `cn_dm`, `meta`)

suppressPackageStartupMessages({ library(gstudio); library(igraph); library(dplyr); library(parallel) })
source("R/common/gravity_convention.R")      # gc_x(), gc_xg()
SIMR  <- file.path(Sys.getenv("GG_SIM_REPO", "/Users/rodney/Documents/Research/PopulationGenetics/AsymmetricPopGraphs"), "R", "simulate.R")
ROOT  <- "data/derived/census_N_rerun"; OUTF <- file.path(ROOT, "results.rda")
CONDS <- c(Symmetric = 1L, Redistributed = 2L, Obstructed = 3L, `sym-low` = 5L)
RUNS  <- rbind(data.frame(arm = "paper", rep = c(2001:2050, 3001:3005)), data.frame(arm = "corrected", rep = 2001:2050),
               data.frame(arm = "resample_wr", rep = c(2001:2050, 3001:3005)))
CORES <- as.integer(Sys.getenv("MC_CORES", unset = max(1L, detectCores() - 1L)))
for (a in unique(RUNS$arm)) dir.create(file.path(ROOT, a), showWarnings = FALSE, recursive = TRUE)

## ---- simulator functions and constants, as in R/simulate.R (same lines fresh_replicates.R loads) ----
local({
  src <- readLines(SIMR)
  keep <- c(1:(grep("Run controls", src)[1] - 1), grep("^stepping_stone_1d_asym <- ", src):(grep("^# Save genotype snapshot", src) - 1))
  suppressMessages(eval(parse(text = src[keep]), envir = globalenv()))
})
stopifnot(exists("one_generation"), exists("mixed_mating"), !identical(mixed_mating, gstudio::mixed_mating))
burnin_seed  <- function(rep) rep * 10000L
forward_seed <- function(rep, cond) rep * 10000L + cond

# Offspring from paired parent rows, with the genotype code of the driver's mixed_mating()
pair_offspring <- function(data, moms_idx, dads_idx) {
  locus_cols <- names(data)[sapply(data, function(x) inherits(x, "locus"))]
  num_offspring <- length(moms_idx)
  ret <- data.frame(ID = seq_len(num_offspring))
  for (col in setdiff(names(data), locus_cols)) if (col != "ID") ret[[col]] <- data[[col]][moms_idx]
  for (loc in locus_cols) {
    moms_col <- as.character(data[[loc]][moms_idx]); dads_col <- as.character(data[[loc]][dads_idx])
    mom_a1 <- substr(moms_col, 1, 2); mom_a2 <- substr(moms_col, 4, 5)
    dad_a1 <- substr(dads_col, 1, 2); dad_a2 <- substr(dads_col, 4, 5)
    choice_mom <- runif(num_offspring) > 0.5; choice_dad <- runif(num_offspring) > 0.5
    off_mom <- ifelse(choice_mom, mom_a1, mom_a2); off_dad <- ifelse(choice_dad, dad_a1, dad_a2)
    off_col <- paste(pmin(off_mom, off_dad), pmax(off_mom, off_dad), sep = ":")
    class(off_col) <- "locus"; ret[[loc]] <- off_col
  }
  ret[, c(intersect(names(data), names(ret)), setdiff(names(ret), names(data))), drop = FALSE]
}

one_generation_corrected <- function(pop, mig_mat, N, stratum = "Population") {
  pop      <- migrate(pop, stratum = stratum, m = mig_mat)
  pops     <- partition(pop, stratum)
  off_list <- vector("list", length(pops)); names(off_list) <- names(pops)
  for (pname in names(pops)) {
    adults <- pops[[pname]]; n <- nrow(adults)
    if (n == 0L) stop(sprintf("Deme %s has no adults after migration.", pname))
    moms <- sample.int(n, N, replace = TRUE)
    dads <- if (n < 2L) moms else { d <- sample.int(n - 1L, N, replace = TRUE); d + (d >= moms) }
    off <- pair_offspring(adults, moms, dads)
    off[[stratum]] <- pname; off_list[[pname]] <- off
  }
  pop <- do.call(rbind, off_list); rownames(pop) <- NULL
  pop
}
one_generation_paper <- function(pop, mig_mat, N, stratum = "Population") {
  pop      <- migrate(pop, stratum = stratum, m = mig_mat)
  pops     <- partition(pop, stratum)
  off_list <- vector("list", length(pops)); names(off_list) <- names(pops)
  for (pname in names(pops)) {
    adults <- pops[[pname]]; n <- nrow(adults)
    if (n == 0L) stop(sprintf("Deme %s has no adults after migration.", pname))
    off <- pair_offspring(adults, seq_len(n), sample.int(n))      # each adult mother once; fathers a permutation
    if (n != N) off <- off[sample(seq_len(n), size = N, replace = TRUE), , drop = FALSE]
    off[[stratum]] <- pname; off_list[[pname]] <- off
  }
  pop <- do.call(rbind, off_list); rownames(pop) <- NULL
  pop
}
STEP <- list(paper = one_generation_paper, corrected = one_generation_corrected, resample_wr = one_generation)

markers <- function(pop) {
  L <- grep("^L[0-9]", names(pop))
  M <- vapply(L, function(j) { a <- as.character(pop[[j]]); (substr(a, 1, 2) == "01") + (substr(a, 4, 5) == "01") }, numeric(nrow(pop)))
  pops <- sort(unique(pop$Population)); n <- as.vector(table(pop$Population)[pops])
  p <- rowsum(M, pop$Population)[pops, , drop = FALSE] / (2 * n)
  h <- 2 * p * (1 - p); he <- rowMeans(h); x <- as.integer(sub("\\D+", "", pops)); int <- x >= 3 & x <= 23
  pbar <- colSums(p * n) / sum(n); HT <- 2 * pbar * (1 - pbar); HS <- colMeans(h)
  c(slope_int = unname(coef(lm(he[int] ~ x[int]))[2]), n_poly_pop = mean(rowSums(p > 0 & p < 1)),
    Hs = mean(HS), Ht = mean(HT), Gst = if (mean(HT) > 0) (mean(HT) - mean(HS)) / mean(HT) else NA_real_,
    fixed = mean(p == 0 | p == 1), n_poly_global = sum(pbar > 0 & pbar < 1), n_min = min(n), n_max = max(n))
}
BURN_GRAPH <- c(seq(99L, 1899L, 100L), seq(1904L, 1999L, 5L))
FWD_GRAPH  <- seq(2004L, 2954L, 50L)
dm_matrix <- function(pop) {
  gp <- gstudio::to_genepop(pop, stratum = "Population"); path <- tempfile(fileext = ".gen")
  on.exit(unlink(path)); writeLines(gp, path)
  invisible(capture.output(dm <- diveRsity::divMigrate(infile = path, stat = "Nm", boots = 0, plot_network = FALSE)))
  M <- as.matrix(dm$nmRelMig); pn <- levels(factor(as.character(pop$Population)))
  if (is.null(rownames(M))) dimnames(M) <- list(pn, pn)
  M[POP_NAMES, POP_NAMES]
}

run_burnin <- function(arm, rep) {
  f <- file.path(ROOT, arm, sprintf("burnin_%d.rds", rep)); if (file.exists(f)) return(invisible())
  set.seed(burnin_seed(rep))
  pop <- make_populations(make_initial_freqs(K, L, POP_NAMES, LOCUS_NAMES), N = 100L)
  m <- stepping_stone_1d_asym(K, M_BURN, M_BURN, POP_NAMES); step <- STEP[[arm]]
  st <- list(data.frame(generation = 0L, t(markers(pop)))); graphs <- list()
  for (gen in seq_len(N_GEN_BURNIN - 1L)) {
    pop <- step(pop, m, 100L)
    if ((gen + 1L) %% 5L == 0L) st[[length(st) + 1]] <- data.frame(generation = gen, t(markers(pop)))
    if (gen %in% BURN_GRAPH) graphs[[as.character(gen)]] <- tryCatch(build_graph(pop), error = function(e) NULL)
  }
  saveRDS(list(stats = do.call(rbind, st), graphs = graphs, pop1999 = pop), f)
}

run_forward <- function(arm, rep, cond) {
  f <- file.path(ROOT, arm, sprintf("fwd_%d_%d.rds", rep, cond)); if (file.exists(f)) return(invisible())
  pop <- readRDS(file.path(ROOT, arm, sprintf("burnin_%d.rds", rep)))$pop1999
  row <- FORWARD[FORWARD$cond == cond, ]
  m <- stepping_stone_1d_asym(K, row$m_fwd, row$m_rev, POP_NAMES); step <- STEP[[arm]]
  set.seed(forward_seed(rep, cond)); st <- list(); graphs <- list(); dm <- list()
  for (s in seq_len(N_GEN_FWD)) {
    pop <- step(pop, m, 100L); gen <- 1999L + s
    if (s %% 5L == 0L) st[[length(st) + 1]] <- data.frame(generation = gen, t(markers(pop)))
    if (gen %in% FWD_GRAPH) {
      graphs[[as.character(gen)]] <- tryCatch(build_graph(pop), error = function(e) NULL)
      if (cond %in% 1:3) {                          # divMigrate draws no random numbers, so the simulation stream is unchanged
        rs <- .Random.seed
        dm[[as.character(gen)]] <- tryCatch(dm_matrix(pop), error = function(e) NULL)
        .Random.seed <<- rs
      }
    }
  }
  saveRDS(list(stats = do.call(rbind, st), graphs = graphs, dm = dm, pop2999 = pop), f)
}

## ---- graph statistics and tests -----------------------------------------------------------
OFF <- row(diag(25)) != col(diag(25)); RATES <- list(Symmetric = c(0.025, 0.025), Redistributed = c(0.040, 0.010), Obstructed = c(0.025, 0.010))
true_T <- function(smp) { r <- RATES[[smp]]; T0 <- matrix(0, 25, 25, dimnames = list(POP_NAMES, POP_NAMES)); i <- 1:24
  T0[cbind(i, i + 1L)] <- r[1]; T0[cbind(i + 1L, i)] <- r[2]; diag(T0) <- NA; T0 }
truth_w <- function(W, smp) {                       # as R/simulation/half_bandwidth_compute.R
  Wf <- matrix(0, 25, 25, dimnames = list(POP_NAMES, POP_NAMES)); Wf[rownames(W), colnames(W)] <- W; diag(Wf) <- NA
  T0 <- true_T(smp); Tr <- T0 / max(T0[OFF]); TrT <- t(Tr); Ws <- Wf / max(Wf[OFF]); i <- 1:24
  fw <- Wf[cbind(i + 1, i)]; rv <- Wf[cbind(i, i + 1)]; ret <- fw > 0 & rv > 0
  c(w_rho_tr = suppressWarnings(cor(Ws[OFF], TrT[OFF], method = "spearman")), links = sum(ret), w_fwd_gt = mean(fw[ret] > rv[ret]))
}
truth_nm <- function(M, smp) {                     # as node_potential_reanalysis(.R / _followup.R)
  T0 <- true_T(smp); Tr <- T0 / max(T0[OFF]); i <- 1:24
  ok <- all(is.finite(M[OFF])) && all(M[OFF] >= 0)
  c(nm_ok = ok, nm_rho_run = if (ok) suppressWarnings(cor((M / max(M[OFF]))[OFF], Tr[OFF], method = "spearman")) else NA,
    nm_fwd_gt = if (ok) mean(M[cbind(i, i + 1)] > M[cbind(i + 1, i)]) else NA)
}
SAMPLES <- c("Burn-in", names(CONDS))
census_grid <- rbind(expand.grid(sample = "Burn-in", generation = BURN_GRAPH, stringsAsFactors = FALSE),
                     expand.grid(sample = names(CONDS), generation = FWD_GRAPH, stringsAsFactors = FALSE))
seed_of <- function(rep, smp, gen) 20261002L + (rep %% 1000L) * 1000L + match(paste(smp, gen), paste(census_grid$sample, census_grid$generation))

test_run <- function(arm, rep) {
  f <- file.path(ROOT, arm, sprintf("tests_%d.rds", rep)); if (file.exists(f)) return(invisible())
  out <- list(); dmo <- list()
  for (smp in SAMPLES) {
    obj <- readRDS(file.path(ROOT, arm, if (smp == "Burn-in") sprintf("burnin_%d.rds", rep) else sprintf("fwd_%d_%d.rds", rep, CONDS[[smp]])))
    for (gs in names(obj$graphs)) {
      g <- obj$graphs[[gs]]; gen <- as.integer(gs); if (is.null(g)) next
      x <- gc_xg(g); base <- data.frame(arm = arm, Replicate = rep, sample = smp, generation = gen, edges = ecount(g),
                                       CD = 2 * ecount(g) / (25 * 24), diameter = diameter(g), components = components(g)$no)
      for (gam in c(0.5, 1)) {
        ed <- gravity_edges(g, gam, x)
        set.seed(seed_of(rep, smp, gen)); t1 <- tryCatch(source_sink_test(g, x, gam), error = function(e) NULL)
        ib <- tryCatch(ibgd(g, x, mode = "dcGD", gamma = gam)$estimate, error = function(e) c(`R2 cGD` = NA, `adj R2 dcGD` = NA, `slope ratio` = NA))
        tw <- if (smp %in% names(RATES)) truth_w(neighbourhood_weights(g, gam), smp) else c(w_rho_tr = NA, links = NA, w_fwd_gt = NA)
        out[[length(out) + 1]] <- cbind(base, data.frame(gamma = gam, dbar = mean(ed$Delta), mean_abs_delta = mean(abs(ed$Delta)),
          r_S = if (is.null(t1)) NA else unname(t1$statistic), p = if (is.null(t1)) NA else t1$p.value,
          r2_cgd = unname(ib["R2 cGD"]), r2_dcgd = unname(ib["adj R2 dcGD"]), dR2 = unname(ib["adj R2 dcGD"] - ib["R2 cGD"]),
          rel_fwd = unname(ib["slope ratio"]), t(tw)))
      }
      if (!is.null(obj$dm[[gs]])) dmo[[length(dmo) + 1]] <- data.frame(arm = arm, Replicate = rep, sample = smp, generation = gen, t(truth_nm(obj$dm[[gs]], smp)))
    }
  }
  saveRDS(list(tests = bind_rows(out), dm = bind_rows(dmo)), f)
}

## ---- run ---------------------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  t0 <- Sys.time(); tick <- function(msg) cat(sprintf("[%s] %s (%.1f min)\n", format(Sys.time(), "%H:%M"), msg, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res <- mclapply(seq_len(nrow(RUNS)), function(i) try(run_burnin(RUNS$arm[i], RUNS$rep[i])), mc.cores = CORES, mc.preschedule = FALSE)
  if (any(vapply(res, inherits, NA, "try-error"))) stop("burn-in failures: ", paste(unique(unlist(res[vapply(res, inherits, NA, "try-error")])), collapse = "; "))
  tick("burn-in done")
  fj <- merge(RUNS, data.frame(cond = CONDS))
  res <- mclapply(seq_len(nrow(fj)), function(i) try(run_forward(fj$arm[i], fj$rep[i], fj$cond[i])), mc.cores = CORES, mc.preschedule = FALSE)
  if (any(vapply(res, inherits, NA, "try-error"))) stop("forward failures: ", paste(unique(unlist(res[vapply(res, inherits, NA, "try-error")])), collapse = "; "))
  t_sim <- as.numeric(difftime(Sys.time(), t0, units = "mins")); tick("forward done")
  res <- mclapply(seq_len(nrow(RUNS)), function(i) try(test_run(RUNS$arm[i], RUNS$rep[i])), mc.cores = CORES, mc.preschedule = FALSE)
  if (any(vapply(res, inherits, NA, "try-error"))) stop("test failures: ", paste(unique(unlist(res[vapply(res, inherits, NA, "try-error")])), collapse = "; "))
  tick("tests done")

  rd <- function(arm, f) readRDS(file.path(ROOT, arm, f))
  cn_stats <- bind_rows(lapply(seq_len(nrow(RUNS)), function(i) { a <- RUNS$arm[i]; r <- RUNS$rep[i]
    bind_rows(cbind(arm = a, Replicate = r, sample = "Burn-in", rd(a, sprintf("burnin_%d.rds", r))$stats),
              bind_rows(lapply(names(CONDS), function(s) cbind(arm = a, Replicate = r, sample = s, rd(a, sprintf("fwd_%d_%d.rds", r, CONDS[[s]]))$stats)))) }))
  tl <- lapply(seq_len(nrow(RUNS)), function(i) rd(RUNS$arm[i], sprintf("tests_%d.rds", RUNS$rep[i])))
  cn_tests <- bind_rows(lapply(tl, `[[`, "tests")); cn_dm <- bind_rows(lapply(tl, `[[`, "dm"))
  meta <- list(date = as.character(Sys.Date()), runs = RUNS, conds = CONDS, forward = FORWARD[FORWARD$cond %in% CONDS, ],
               sim_min = t_sim, total_min = as.numeric(difftime(Sys.time(), t0, units = "mins")),
               gstudio = as.character(packageVersion("gstudio")), diveRsity = as.character(packageVersion("diveRsity")),
               R = R.version.string, cores = CORES)
  save(cn_stats, cn_tests, cn_dm, meta, file = OUTF)
  tick(sprintf("wrote %s", OUTF))
}
