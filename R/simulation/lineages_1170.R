# R/simulation/lineages_1170.R
#
# 100 lineages on gstudio 1.17.0 (Wright-Fisher mating, parental migration), with every
# census analysed in line and only derived values kept. Settings agreed 2026-12-04
# (sketched in R/simulation/simulations_1.17.R):
#
#   Demes        K = 25 demes of N = 100 diploids, L = 20 biallelic loci, no mutation;
#                ancestral p ~ N(0.5, 0.1) clipped to [0.01, 0.99], every deme alike
#   Model        simulate_pop(engine = "matrix", mating = "wright_fisher",
#                migration_model = "parental"): every deme keeps exactly N, and the
#                fraction of offspring with immigrant parents is the nominal rate
#   Burn-in      generations 1-2000, symmetric 1-D stepping stone, m = 0.025 each way
#   Branches     generations 2001-4000 from the generation-2000 population, six migration
#                matrices (rows = source, forward = toward higher deme index):
#                  Redistributed            m_fwd 0.040  m_rev 0.010
#                  Obstructed               m_fwd 0.025  m_rev 0.010
#                  Symmetric (m = 0.025)    0.025 each way (the burn-in continued)
#                  Symmetric (m = 0.010), (m = 0.005), (m = 0.0025)
#   Census       every 25 generations, burn-in included, plus generation 0 (markers only)
#   Per census   markers: H_S, H_T, G_ST (ratio of means over loci), fraction of deme x
#                locus cells fixed, polymorphic loci per deme (mean) and overall, interior
#                He slope (demes 3-23); Population Graph: edges, C_D = 2E / (K (K - 1)),
#                weighted diameter, components; at gamma = 1/2 and 1: Delta-bar and mean
#                |Delta| (edges written upstream -> downstream), source_sink_test()
#                (B = 999), ibgd(mode = "dcGD") (R^2 cGD, adj R^2 dcGD, Delta R^2, slope
#                ratio), w_{j|i} against the transposed true migration matrix; divMigrate
#                (diveRsity, stat = "Nm", no bootstraps) against the true matrix
#   Stopping     a branch ends at the 3rd census in a row without a Population Graph, or
#                when every locus is fixed across the metapopulation (burn-in never stops)
#   Seeds        lineage seed s = 20261204 + 1000 * lineage: burn-in set.seed(s), every
#                branch set.seed(s + 1) (one shared stream per lineage, so scenario
#                contrasts within a lineage are paired); each census's tests seeded from
#                (lineage, scenario, generation). simulate_pop() runs the census hook
#                with the random state preserved, so the analysis never changes a run.
#   Saved        data/derived/lineages_1170/lineage_###.rds (census table + stop log) and
#                the generation-2000 population (genotype_matrix, ~20 KB) to rerun any
#                branch; results.rda (`ln_census`, `ln_stops`, `meta`) once all are done
#
# Run from the repository root (resumable: finished lineages are skipped):
#   Rscript R/simulation/lineages_1170.R
# Environment: GG_GSTUDIO_DEV (gstudio 1.17.0 checkout, loaded with pkgload, never
# installed), MC_CORES, GG117_LINEAGES ("1:100"), GG117_BURN, GG117_MAXGEN, GG117_EVERY,
# GG117_OUT (smoke tests use short horizons and their own output folder).

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressPackageStartupMessages({ library(igraph); library(parallel) })
GSTUDIO <- Sys.getenv("GG_GSTUDIO_DEV", "/Users/rodney/Coding/gstudio")
suppressMessages(pkgload::load_all(GSTUDIO, quiet = TRUE, export_all = FALSE))
stopifnot(packageVersion("gstudio") >= "1.17.0")

ev <- function(name, default) Sys.getenv(name, default)
CFG <- list(
  lineages = eval(parse(text = ev("GG117_LINEAGES", "1:100"))),
  K = 25L, N = 100L, L = 20L,
  burn = as.integer(ev("GG117_BURN", "2000")),
  max_gen = as.integer(ev("GG117_MAXGEN", "4000")),
  every = as.integer(ev("GG117_EVERY", "25")),
  m_burn = 0.025, gammas = c(0.5, 1), nperm = 999L, fail_streak = 3L,
  seed_base = 20261204L,
  out = ev("GG117_OUT", "data/derived/lineages_1170"),
  cores = as.integer(ev("MC_CORES", max(1L, detectCores() - 1L)))
)
stopifnot(CFG$burn %% CFG$every == 0L, (CFG$max_gen - CFG$burn) %% CFG$every == 0L)
dir.create(file.path(CFG$out, "gen_burnin_end"), recursive = TRUE, showWarnings = FALSE)

POP_NAMES   <- sprintf("Pop%02d", seq_len(CFG$K))
LOCUS_NAMES <- sprintf("L%02d", seq_len(CFG$L))
X <- setNames(seq_len(CFG$K), POP_NAMES)                   # deme index along the stepping stone
SCENARIOS <- data.frame(
  scenario = c("Redistributed", "Obstructed", "Symmetric (m = 0.025)", "Symmetric (m = 0.010)",
               "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)"),
  m_fwd = c(0.040, 0.025, 0.025, 0.010, 0.005, 0.0025),
  m_rev = c(0.010, 0.010, 0.025, 0.010, 0.005, 0.0025),
  stringsAsFactors = FALSE)

# Stepping stone as in AsymmetricPopGraphs/R/simulate.R: row = source, the end demes keep
# what they cannot send
stepping_stone <- function(m_fwd, m_rev) {
  M <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES)); i <- seq_len(CFG$K - 1L)
  M[cbind(i, i + 1L)] <- m_fwd; M[cbind(i + 1L, i)] <- m_rev; diag(M) <- 1 - rowSums(M)
  M
}
start_population <- function() {
  p <- pmin(pmax(rnorm(CFG$L, 0.5, 0.1), 0.01), 0.99)
  f <- expand.grid(Allele = c("01", "02"), Locus = LOCUS_NAMES, Population = POP_NAMES,
                   stringsAsFactors = FALSE)
  f$Frequency <- ifelse(f$Allele == "01", p[match(f$Locus, LOCUS_NAMES)], 1 - p[match(f$Locus, LOCUS_NAMES)])
  as_genotype_matrix(make_populations(f[, c("Population", "Locus", "Allele", "Frequency")], N = CFG$N))
}

## ---- census measures ---------------------------------------------------------------------
markers <- function(x) {
  A <- vapply(seq_len(ncol(x$a1)), function(j) {           # copies of allele "01" per individual
    k <- match("01", x$alleles[[j]]); if (is.na(k)) numeric(nrow(x$a1)) else (x$a1[, j] == k) + (x$a2[, j] == k)
  }, numeric(nrow(x$a1)))
  n <- as.vector(table(factor(x$strata, POP_NAMES)))
  p <- rowsum(A, factor(x$strata, POP_NAMES)) / (2 * n)
  h <- 2 * p * (1 - p); he <- rowMeans(h); int <- X >= 3 & X <= 23
  pbar <- colSums(p * n) / sum(n); HT <- mean(2 * pbar * (1 - pbar)); HS <- mean(colMeans(h))
  c(slope_int = unname(coef(lm(he[int] ~ X[int]))[2]), n_poly_pop = mean(rowSums(p > 0 & p < 1)),
    Hs = HS, Ht = HT, Gst = if (HT > 0) (HT - HS) / HT else NA_real_, fixed = mean(p == 0 | p == 1),
    n_poly_global = sum(pbar > 0 & pbar < 1))
}

OFF <- row(diag(CFG$K)) != col(diag(CFG$K)); I1 <- seq_len(CFG$K - 1L)
true_T <- function(m_fwd, m_rev) {                         # off-diagonal forward rates, diagonal NA
  T0 <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES))
  T0[cbind(I1, I1 + 1L)] <- m_fwd; T0[cbind(I1 + 1L, I1)] <- m_rev; diag(T0) <- NA; T0
}
truth_w <- function(W, T0) {                               # as half_bandwidth_compute.R / census_N_rerun.R
  Wf <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES)); Wf[rownames(W), colnames(W)] <- W
  diag(Wf) <- NA; TrT <- t(T0 / max(T0[OFF])); Ws <- Wf / max(Wf[OFF])
  fw <- Wf[cbind(I1 + 1L, I1)]; rv <- Wf[cbind(I1, I1 + 1L)]; ret <- fw > 0 & rv > 0
  c(w_rho_tr = suppressWarnings(cor(Ws[OFF], TrT[OFF], method = "spearman")), links = sum(ret),
    w_fwd_gt = if (any(ret)) mean(fw[ret] > rv[ret]) else NA_real_)
}
divmigrate_truth <- function(x, T0) {
  path <- tempfile(fileext = ".gen"); on.exit(unlink(path)); writeLines(to_genepop(x), path)
  dm <- tryCatch({ invisible(capture.output(r <- suppressWarnings(diveRsity::divMigrate(infile = path, stat = "Nm", boots = 0,
                                                                        plot_network = FALSE)))); r },
                 error = function(e) NULL)
  if (is.null(dm)) return(c(nm_ok = FALSE, nm_rho_run = NA, nm_fwd_gt = NA))
  M <- as.matrix(dm$nmRelMig); if (is.null(rownames(M))) dimnames(M) <- list(POP_NAMES, POP_NAMES)
  M <- M[POP_NAMES, POP_NAMES]; Tr <- T0 / max(T0[OFF]); ok <- all(is.finite(M[OFF])) && all(M[OFF] >= 0)
  c(nm_ok = ok,
    nm_rho_run = if (ok) suppressWarnings(cor((M / max(M[OFF]))[OFF], Tr[OFF], method = "spearman")) else NA,
    nm_fwd_gt = if (ok) mean(M[cbind(I1, I1 + 1L)] > M[cbind(I1 + 1L, I1)]) else NA)
}

GRAPH_NA <- c(edges = NA, CD = NA, diameter = NA, components = NA)
gamma_cols <- c("dbar", "mean_abs_delta", "r_S", "p", "degree_share", "r2_cgd", "r2_dcgd", "dR2", "rel_fwd",
                "w_rho_tr", "links", "w_fwd_gt")
GRAPH_COLS <- c(names(GRAPH_NA), as.vector(outer(gamma_cols, paste0("_g", sub("\\.", "", vapply(CFG$gammas, format, ""))), paste0)))
graph_measures <- function(g, T0, test_seed) {
  out <- c(edges = ecount(g), CD = 2 * ecount(g) / (CFG$K * (CFG$K - 1)), diameter = diameter(g),
           components = components(g)$no)
  for (gam in CFG$gammas) {
    v <- setNames(rep(NA_real_, length(gamma_cols)), gamma_cols)
    W <- tryCatch(neighbourhood_weights(g, gam), error = function(e) NULL)
    if (!is.null(W)) {
      ed <- gravity_edges(g, gam, X, weights = W)
      v[c("dbar", "mean_abs_delta")] <- c(mean(ed$Delta), mean(abs(ed$Delta)))
      set.seed(test_seed)
      t1 <- tryCatch(source_sink_test(g, X, gam, nperm = CFG$nperm, weights = W), error = function(e) NULL)
      if (!is.null(t1)) v[c("r_S", "p", "degree_share")] <- c(t1$statistic, t1$p.value, t1$estimate)
      ib <- tryCatch(ibgd(g, X, mode = "dcGD", gamma = gam)$estimate, error = function(e) NULL)
      if (!is.null(ib)) v[c("r2_cgd", "r2_dcgd", "dR2", "rel_fwd")] <-
        c(ib["R2 cGD"], ib["adj R2 dcGD"], ib["adj R2 dcGD"] - ib["R2 cGD"], ib["slope ratio"])
      v[c("w_rho_tr", "links", "w_fwd_gt")] <- truth_w(W, T0)
    }
    out <- c(out, setNames(v, paste0(gamma_cols, "_g", sub("\\.", "", format(gam)))))
  }
  out
}

# One census hook per run segment. `offset` turns simulate_pop()'s generation into the
# lineage's; `state` carries the consecutive graph failures to stop_when.
make_hook <- function(lineage, scen_idx, offset, T0, state) {
  function(x, generation) {
    gen <- offset + generation
    mk <- markers(x)
    g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
    if (is.null(g) || ecount(g) == 0L) { state$fails <- state$fails + 1L; g <- NULL } else state$fails <- 0L
    state$n_poly_global <- mk[["n_poly_global"]]
    test_seed <- CFG$seed_base + 7919L * lineage + 101L * scen_idx + gen
    gm <- if (is.null(g)) setNames(rep(NA_real_, length(GRAPH_COLS)), GRAPH_COLS) else graph_measures(g, T0, test_seed)
    c(generation = gen, mk, graph_ok = !is.null(g), gm, divmigrate_truth(x, T0))
  }
}
stop_rule <- function(state) function(x, generation)
  state$fails >= CFG$fail_streak || state$n_poly_global == 0

as_rows <- function(census, lineage, scenario)
  data.frame(lineage = lineage, scenario = scenario, do.call(rbind, census), row.names = NULL, check.names = FALSE)

## ---- one lineage -------------------------------------------------------------------------
run_lineage <- function(lin) {
  f <- file.path(CFG$out, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(invisible("done"))
  t0 <- Sys.time(); s <- CFG$seed_base + 1000L * lin
  set.seed(s)
  pop <- start_population()
  T_burn <- true_T(CFG$m_burn, CFG$m_burn)
  st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
  g0 <- c(generation = 0, markers(pop))
  burn <- simulate_pop(pop, ngen = CFG$burn, mating = "wright_fisher",
                       migration = migration_event(stepping_stone(CFG$m_burn, CFG$m_burn)),
                       engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                       on_census = make_hook(lin, 0L, 0L, T_burn, st), verbose = FALSE)
  rows <- list(as_rows(attr(burn, "census"), lin, "Burn-in"))
  attr(burn, "census") <- NULL
  saveRDS(burn, file.path(CFG$out, "gen_burnin_end", sprintf("lineage_%03d_gen%04d.rds", lin, CFG$burn)))
  stops <- list()
  for (k in seq_len(nrow(SCENARIOS))) {
    sc <- SCENARIOS[k, ]; T0 <- true_T(sc$m_fwd, sc$m_rev)
    st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
    set.seed(s + 1L)                                       # shared stream for every branch of the lineage
    r <- simulate_pop(burn, ngen = CFG$max_gen - CFG$burn, mating = "wright_fisher",
                      migration = migration_event(stepping_stone(sc$m_fwd, sc$m_rev)),
                      engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                      on_census = make_hook(lin, k, CFG$burn, T0, st), stop_when = stop_rule(st),
                      verbose = FALSE)
    rows[[length(rows) + 1L]] <- as_rows(attr(r, "census"), lin, sc$scenario)
    sa <- attr(r, "stopped_at")
    stops[[k]] <- data.frame(lineage = lin, scenario = sc$scenario,
                             stop_gen = if (is.null(sa)) NA_integer_ else CFG$burn + sa,
                             reason = if (is.null(sa)) "reached max_gen"
                                      else if (st$n_poly_global == 0) "all loci fixed" else "no graph")
  }
  census <- do.call(rbind, rows)
  first <- census[1, ]; first[] <- NA                      # generation 0: markers only
  first$lineage <- lin; first$scenario <- "Burn-in"; first[names(g0)] <- as.list(g0)
  census <- rbind(first, census)
  saveRDS(list(census = census, stops = do.call(rbind, stops),
               minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), f)
  invisible("ok")
}

## ---- run ---------------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
  log("gstudio %s from %s; lineages %s; %d cores; burn-in %d, to %d, census every %d -> %s",
      as.character(packageVersion("gstudio")), GSTUDIO, deparse(range(CFG$lineages)), CFG$cores,
      CFG$burn, CFG$max_gen, CFG$every, CFG$out)
  res <- mclapply(CFG$lineages, function(l) {
    r <- try(run_lineage(l))
    cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l,
                if (inherits(r, "try-error")) paste("FAILED:", r) else r))
    r
  }, mc.cores = CFG$cores, mc.preschedule = FALSE)
  bad <- CFG$lineages[vapply(res, inherits, NA, "try-error")]
  if (length(bad)) stop("failed lineages: ", paste(bad, collapse = ", "))
  parts <- lapply(file.path(CFG$out, sprintf("lineage_%03d.rds", CFG$lineages)), readRDS)
  ln_census <- do.call(rbind, lapply(parts, `[[`, "census"))
  ln_stops  <- do.call(rbind, lapply(parts, `[[`, "stops"))
  meta <- list(date = as.character(Sys.Date()), cfg = CFG, scenarios = SCENARIOS,
               gstudio = as.character(packageVersion("gstudio")),
               diveRsity = as.character(packageVersion("diveRsity")), R = R.version.string,
               lineage_minutes = vapply(parts, `[[`, 0, "minutes"),
               wall_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  save(ln_census, ln_stops, meta, file = file.path(CFG$out, "results.rda"))
  log("wrote %s (%d census rows, %.1f min)", file.path(CFG$out, "results.rda"), nrow(ln_census), meta$wall_minutes)
}
