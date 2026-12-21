# R/simulation/lineages_1170_replay_auc.R
#
# Replay of the two asymmetric branches of lineages_1170.R to score how well w_{j|i}
# (gamma = 1/2) and divMigrate's relative Nm separate the 48 stepping-stone links from the
# 552 other ordered pairs (AUC, ties counted half). Links in both directions count as true,
# so AUC measures finding the links, not orienting them. Each branch restarts from the saved
# generation-2000 population with set.seed(s + 1) and the run's stop rule, as in
# lineages_1170_replay_S_nm.R; the Spearman rhos are recomputed and checked against
# results.rda. (Symmetric branches need no replay: with a binary truth, AUC follows exactly
# from the saved rho and edge count.)
#
# Run from the repository root:  Rscript R/simulation/lineages_1170_replay_auc.R
# Output: data/derived/lineages_1170/replay_auc/lineage_###.rds (resumable) and
#         data/derived/lineages_1170/replay_auc.rda: `auc_links`

source("R/simulation/lineages_1170.R")                    # functions and CFG only (main is guarded)
OUT4 <- file.path(CFG$out, "replay_auc"); dir.create(OUT4, showWarnings = FALSE)
RS <- SCENARIOS[SCENARIOS$scenario %in% c("Redistributed", "Obstructed"), ]
LINK <- (abs(row(diag(CFG$K)) - col(diag(CFG$K))) == 1)[OFF]

auc_link <- function(M) {
  r <- rank(M[OFF]); n1 <- sum(LINK); n0 <- sum(!LINK)
  (sum(r[LINK]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
rho <- function(M, Tr) suppressWarnings(cor((M / max(M[OFF]))[OFF], (Tr / max(Tr[OFF]))[OFF], method = "spearman"))

score_w <- function(g, T0) {
  na <- c(auc_w = NA, rho_w = NA)
  W <- if (is.null(g)) NULL else tryCatch(neighbourhood_weights(g, 0.5), error = function(e) NULL)
  if (is.null(W)) return(na)
  Wf <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES)); Wf[rownames(W), colnames(W)] <- W
  c(auc_w = auc_link(Wf), rho_w = rho(Wf, t(T0)))
}
score_nm <- function(x, T0) {
  na <- c(nm_ok = 0, auc_nm = NA, rho_nm = NA)
  path <- tempfile(fileext = ".gen"); on.exit(unlink(path)); writeLines(to_genepop(x), path)
  dm <- tryCatch({ invisible(capture.output(r <- suppressWarnings(diveRsity::divMigrate(infile = path, stat = "Nm", boots = 0,
                                                                        plot_network = FALSE)))); r },
                 error = function(e) NULL)
  if (is.null(dm)) return(na)
  M <- as.matrix(dm$nmRelMig); if (is.null(rownames(M))) dimnames(M) <- list(POP_NAMES, POP_NAMES)
  M <- M[POP_NAMES, POP_NAMES]
  if (!(all(is.finite(M[OFF])) && all(M[OFF] >= 0))) return(na)
  c(nm_ok = 1, auc_nm = auc_link(M), rho_nm = rho(M, T0))
}
hook <- function(state, T0) function(x, generation) {
  state$n_poly_global <- markers(x)[["n_poly_global"]]
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0L) { state$fails <- state$fails + 1L; g <- NULL } else state$fails <- 0L
  c(generation = CFG$burn + generation, score_w(g, T0), score_nm(x, T0))
}
run_replay <- function(lin) {
  f <- file.path(OUT4, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return("done")
  s <- CFG$seed_base + 1000L * lin
  saved <- readRDS(file.path(CFG$out, "gen_burnin_end", sprintf("lineage_%03d_gen%04d.rds", lin, CFG$burn)))
  out <- lapply(seq_len(nrow(RS)), function(k) {
    sc <- RS[k, ]; st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
    set.seed(s + 1L)
    r <- simulate_pop(saved, ngen = CFG$max_gen - CFG$burn, mating = "wright_fisher",
                      migration = migration_event(stepping_stone(sc$m_fwd, sc$m_rev)),
                      engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                      on_census = hook(st, true_T(sc$m_fwd, sc$m_rev)), stop_when = stop_rule(st), verbose = FALSE)
    as_rows(attr(r, "census"), lin, sc$scenario)
  })
  saveRDS(do.call(rbind, out), f); "ok"
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  if (nzchar(Sys.getenv("AUC_TEST"))) CFG$lineages <- 1L
  res <- mclapply(CFG$lineages, function(l) { r <- try(run_replay(l))
    cat(format(Sys.time(), "%H:%M:%S"), "lineage", l, r, "\n"); r }, mc.cores = CFG$cores, mc.preschedule = FALSE)
  if (any(vapply(res, function(r) is.null(r) || inherits(r, "try-error"), NA))) stop("some lineages failed")
  auc_links <- do.call(rbind, lapply(file.path(OUT4, sprintf("lineage_%03d.rds", CFG$lineages)), readRDS))
  e <- new.env(); load(file.path(CFG$out, "results.rda"), envir = e)
  want <- e$ln_census[e$ln_census$scenario %in% RS$scenario & e$ln_census$generation > CFG$burn & e$ln_census$lineage %in% CFG$lineages, ]
  m <- merge(auc_links, want[, c("lineage", "scenario", "generation", "w_rho_tr_g05", "nm_rho_run")], by = c("lineage", "scenario", "generation"))
  cat(sprintf("check: %d replayed, %d in run, %d matched; max |rho_w diff| %.2g, max |rho_nm diff| %.2g; NA mismatches %d / %d\n",
              nrow(auc_links), nrow(want), nrow(m), max(abs(m$rho_w - m$w_rho_tr_g05), na.rm = TRUE), max(abs(m$rho_nm - m$nm_rho_run), na.rm = TRUE),
              sum(is.na(m$rho_w) != is.na(m$w_rho_tr_g05)), sum(is.na(m$rho_nm) != is.na(m$nm_rho_run))))
  if (!nzchar(Sys.getenv("AUC_TEST"))) save(auc_links, file = file.path(CFG$out, "replay_auc.rda"))
  cat(sprintf("finished in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
