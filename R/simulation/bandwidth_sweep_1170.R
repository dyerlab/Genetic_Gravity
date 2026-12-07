# R/simulation/bandwidth_sweep_1170.R
#
# Supplement S8 (bandwidth) rerun on the 100-lineage run (gstudio 1.17.0), following
# R/analysis/bandwidth_gamma_sweep.R. Graphs are rebuilt from the census snapshots
# (R/simulation/lineages_1170_snapshots.R).
#
# Settings: NN (gamma = 1e-6, nearest retained neighbour), gamma = 2^(-2, -1.5, ..., 1)
#   (0.25, 0.35, 0.50, 0.71, 1.00, 1.41, 2.00) and flat (gamma = Inf, w = 1/k), and the
#   per-graph root gamma* of cor(S(gamma), S0) = 0 on log2 gamma in [-2, 1] (S8.2; as
#   R/simulation/lineages_1170_gamma_star.R).
# Per census and setting: source_sink_test() (B = 999, the same seed for every setting of a
#   census), r(S, x), cor(S, k), cor(S, S0), degree share, mean Delta, sign agreement and
#   Spearman correlation of Delta with Delta at gamma = 1/2 (the reference), ibgd(mode =
#   "dcGD") (R^2 cGD, adj R^2 dcGD, slope ratio), and against the true matrix: rho of w_{j|i}
#   and the share of retained stepping-stone links whose forward weight exceeds the reverse.
# Censuses: burn-in 1500-2000 every 50 (11 per lineage); the five symmetric branches every 100
#   generations 2100-4000 (20 each); Redistributed and Obstructed every 50, 2050-4000
#   (up to 40 each, for phase cores); 100 lineages.
#
# Run from the repository root (resumable; each lineage cached):
#   Rscript R/simulation/bandwidth_sweep_1170.R
# Output: data/derived/lineages_1170/bandwidth_sweep.rda (`sweep`, one row per census x setting;
#   `meta`); cache in data/derived/lineages_1170/bandwidth_sweep_cache/

source("R/simulation/lineages_1170.R")                    # gstudio 1.17 (load_all), CFG, helpers
suppressPackageStartupMessages(library(dplyr))
SNAP <- file.path(CFG$out, "snapshots")
CACHE <- file.path(CFG$out, "bandwidth_sweep_cache"); dir.create(CACHE, showWarnings = FALSE)
GAMMA <- setNames(2^seq(-2, 1, 0.5), c("0.25", "0.35", "0.50", "0.71", "1.00", "1.41", "2.00"))
GSET <- c(NN = 1e-6, GAMMA, flat = Inf)
RATES <- c(SCENARIOS$scenario, "Symmetric (m = 0.050)")
MRATE <- rbind(SCENARIOS, data.frame(scenario = "Symmetric (m = 0.050)", m_fwd = 0.05, m_rev = 0.05))
GRID <- seq(-2, 1, 0.1)

find_root <- function(fn) {
  v <- vapply(GRID, fn, 0)
  if (all(is.na(v))) return(list(lg = NA_real_, flag = "na"))
  s <- sign(v); cr <- which(s[-1] * s[-length(s)] <= 0 & !is.na(s[-1]) & !is.na(s[-length(s)]))
  if (!length(cr)) return(list(lg = GRID[which.min(abs(v))], flag = "no_root"))
  i <- max(cr)
  lg <- if (v[i + 1] == 0) GRID[i + 1] else if (v[i] == 0) GRID[i] else
    uniroot(fn, c(GRID[i], GRID[i + 1]), f.lower = v[i], f.upper = v[i + 1], tol = 1e-4)$root
  list(lg = lg, flag = if (length(cr) > 1) "multi_root" else "")
}
gamma_star <- function(g) {
  sc0 <- source_sink_scores(g); ok <- sc0$degree > 0; S0c <- sc0$S0
  if (max(abs(S0c[ok])) < 1e-12) return(list(g = 0.5, flag = "flat_degree"))
  r <- find_root(function(lg) suppressWarnings(cor(source_sink_scores(g, 2^lg)$S[ok], S0c[ok])))
  list(g = 2^r$lg, flag = r$flag)
}

one_census <- function(x, lin, scen, gen) {
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0L) return(data.frame(lineage = lin, sample = scen, generation = gen, setting = NA, failed = TRUE, err = "no graph"))
  xx <- setNames(as.numeric(sub("Pop", "", V(g)$name)), V(g)$name)
  mr <- if (scen == "Burn-in") c(CFG$m_burn, CFG$m_burn) else unlist(MRATE[MRATE$scenario == scen, c("m_fwd", "m_rev")])
  T0 <- true_T(mr[1], mr[2]); TrT <- t(T0 / max(T0[OFF]))
  gs <- gamma_star(g)
  sets <- c(GSET, star = gs$g)
  seed <- CFG$seed_base + 7919L * lin + 101L * (match(scen, c("Burn-in", RATES)) - 1L) + gen   # the run's test seed
  d05 <- gravity_edges(g, 0.5, xx)$Delta
  rows <- lapply(names(sets), function(s) tryCatch({
    gam <- sets[[s]]
    set.seed(seed); tst <- source_sink_test(g, xx, gam, nperm = 999L)
    sc <- tst$scores; S <- signif(sc$S, 12); ed <- gravity_edges(g, gam, xx)
    ib <- tryCatch(ibgd(g, xx, mode = "dcGD", gamma = gam)$estimate, error = function(e) NULL)
    W <- neighbourhood_weights(g, gam)
    Wf <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES)); Wf[rownames(W), colnames(W)] <- W; diag(Wf) <- NA
    fw <- Wf[cbind(I1 + 1L, I1)]; rv <- Wf[cbind(I1, I1 + 1L)]; ret <- fw > 0 & rv > 0
    data.frame(setting = s, gamma = gam, r_S = unname(tst$statistic), p = tst$p.value,
               cor_Sk = suppressWarnings(cor(S, sc$degree, method = "spearman")),
               cor_SS0 = attr(sc, "cor_S_S0"), degree_share = attr(sc, "degree_share"),
               dbar = mean(ed$Delta), mean_abs_delta = mean(abs(ed$Delta)),
               sign_agree05 = mean(sign(ed$Delta) == sign(d05)),
               rho_d05 = suppressWarnings(cor(ed$Delta, d05, method = "spearman")),
               r2_cgd = if (is.null(ib)) NA else ib[["R2 cGD"]], r2_dcgd = if (is.null(ib)) NA else ib[["adj R2 dcGD"]],
               dR2 = if (is.null(ib)) NA else ib[["adj R2 dcGD"]] - ib[["R2 cGD"]], rel_fwd = if (is.null(ib)) NA else ib[["slope ratio"]],
               w_rho_tr = suppressWarnings(cor((Wf / max(Wf[OFF], na.rm = TRUE))[OFF], TrT[OFF], method = "spearman")),
               w_fwd_gt = if (any(ret)) mean(fw[ret] > rv[ret]) else NA, failed = FALSE)
  }, error = function(e) data.frame(setting = s, failed = TRUE, err = conditionMessage(e))))
  bind_rows(rows) |> mutate(lineage = lin, sample = scen, generation = gen, edges = ecount(g),
                            n_comp = components(g)$no, gamma_star_flag = gs$flag)
}

want <- function(scen, gen) {
  if (scen == "Burn-in") return(gen >= 1500)
  if (scen %in% c("Redistributed", "Obstructed")) return(TRUE)
  gen %% 100L == 0L
}
run_lineage <- function(lin) {
  f <- file.path(CACHE, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(readRDS(f))
  P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", lin)))$pops
  key <- do.call(rbind, strsplit(names(P), "|", fixed = TRUE))
  out <- list()
  for (i in seq_along(P)) {
    scen <- key[i, 1]; gen <- as.integer(key[i, 2])
    if (want(scen, gen)) out[[length(out) + 1L]] <- one_census(P[[i]], lin, scen, gen)
  }
  r <- bind_rows(out); saveRDS(r, f); r
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  res <- mclapply(CFG$lineages, function(l) {
    r <- try(run_lineage(l))
    cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l, if (inherits(r, "try-error")) paste("FAILED:", r) else "ok"))
    r }, mc.cores = CFG$cores, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, NA, "try-error")
  sweep <- bind_rows(res[!bad])
  meta <- list(settings = names(c(GSET, star = NA)), date = as.character(Sys.Date()), gstudio = as.character(packageVersion("gstudio")),
               failed_lineages = CFG$lineages[bad], wall_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  save(sweep, meta, file = file.path(CFG$out, "bandwidth_sweep.rda"))
  cat(sprintf("wrote bandwidth_sweep.rda: %d rows, %.1f min\n", nrow(sweep), meta$wall_min))
}
