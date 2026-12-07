# R/simulation/lineages_1170_replay_S_nm.R
#
# Replay of three branches of the 100 lineages of lineages_1170.R, keeping what the run
# summarised away (local/v2_figures_tables_todo.md, Figure 3 top and the divMigrate table):
#   - the source-sink score S of every deme at gamma = 1/2, at every census from generation
#     1800 (end of the burn-in) to 4000, for Symmetric (m = 0.025), Redistributed and
#     Obstructed;
#   - divMigrate's relative Nm on the 24 forward (i -> i + 1) and 24 reverse links, for
#     Redistributed and Obstructed, so forward:reverse ratios can be set against the true
#     4:1 and 2.5:1.
# The burn-in is rerun from the lineage seed s and checked against the saved generation-2000
# population; each branch restarts from it with set.seed(s + 1) and the same stop rule, so
# the populations are exactly those of the run (simulate_pop() runs hooks with the random
# state preserved). Graph edges are stored to check the replay against results.rda.
#
# Run from the repository root:  Rscript R/simulation/lineages_1170_replay_S_nm.R
# Output: data/derived/lineages_1170/replay_S_nm/lineage_###.rds (resumable) and
#         data/derived/lineages_1170/replay_S_nm.rda: `S_deme` (lineage, scenario,
#         generation, deme 1-25, S) and `nm_links` (lineage, scenario, generation, nm_ok,
#         nm_fwd_mean, nm_rev_mean, nm_ratio = fwd_mean / rev_mean, nm_ratio_med = median of
#         the 24 per-link ratios), `edges_chk`.

source("R/simulation/lineages_1170.R")                    # functions and CFG only (main is guarded)
OUT3 <- file.path(CFG$out, "replay_S_nm"); dir.create(OUT3, showWarnings = FALSE)
RS <- SCENARIOS[SCENARIOS$scenario %in% c("Symmetric (m = 0.025)", "Redistributed", "Obstructed"), ]
NM_SCEN <- c("Redistributed", "Obstructed")
FROM <- 1800L

nm_links <- function(x) {
  path <- tempfile(fileext = ".gen"); on.exit(unlink(path)); writeLines(to_genepop(x), path)
  dm <- tryCatch({ invisible(capture.output(r <- suppressWarnings(diveRsity::divMigrate(infile = path, stat = "Nm", boots = 0,
                                                                        plot_network = FALSE)))); r },
                 error = function(e) NULL)
  na <- c(nm_ok = 0, nm_fwd_mean = NA, nm_rev_mean = NA, nm_ratio = NA, nm_ratio_med = NA)
  if (is.null(dm)) return(na)
  M <- as.matrix(dm$nmRelMig); if (is.null(rownames(M))) dimnames(M) <- list(POP_NAMES, POP_NAMES)
  M <- M[POP_NAMES, POP_NAMES]
  if (!(all(is.finite(M[OFF])) && all(M[OFF] >= 0))) return(na)
  f <- M[cbind(I1, I1 + 1L)]; r <- M[cbind(I1 + 1L, I1)]; ok <- r > 0
  c(nm_ok = 1, nm_fwd_mean = mean(f), nm_rev_mean = mean(r),
    nm_ratio = if (mean(r) > 0) mean(f) / mean(r) else NA, nm_ratio_med = if (any(ok)) median(f[ok] / r[ok]) else NA)
}

hook <- function(offset, scen, state, want_nm) function(x, generation) {
  gen <- offset + generation
  mk <- markers(x); state$n_poly_global <- mk[["n_poly_global"]]
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0L) { state$fails <- state$fails + 1L; g <- NULL } else state$fails <- 0L
  if (gen < FROM) return(NULL)
  S <- rep(NA_real_, CFG$K)
  if (!is.null(g)) {
    W <- tryCatch(neighbourhood_weights(g, 0.5), error = function(e) NULL)
    if (!is.null(W)) { sc <- source_sink_scores(g, 0.5, X, weights = W); S <- sc$S[match(POP_NAMES, sc$Stratum)] }
  }
  list(generation = gen, edges = if (is.null(g)) NA else ecount(g), S = S,
       nm = if (want_nm) nm_links(x) else NULL)
}

run_replay <- function(lin) {
  f <- file.path(OUT3, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(invisible("done"))
  s <- CFG$seed_base + 1000L * lin
  set.seed(s); pop <- start_population()
  st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
  burn <- simulate_pop(pop, ngen = CFG$burn, mating = "wright_fisher",
                       migration = migration_event(stepping_stone(CFG$m_burn, CFG$m_burn)),
                       engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                       on_census = hook(0L, "Burn-in", st, FALSE), verbose = FALSE)
  saved <- readRDS(file.path(CFG$out, "gen_burnin_end", sprintf("lineage_%03d_gen%04d.rds", lin, CFG$burn)))
  same <- identical(unclass(burn)[c("a1", "a2")], unclass(saved)[c("a1", "a2")])
  if (!same) stop("lineage ", lin, ": replayed burn-in differs from the saved generation-2000 population")
  out <- list(list(scenario = "Burn-in", census = Filter(Negate(is.null), attr(burn, "census"))))
  for (k in seq_len(nrow(RS))) {
    sc <- RS[k, ]; st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
    set.seed(s + 1L)
    r <- simulate_pop(saved, ngen = CFG$max_gen - CFG$burn, mating = "wright_fisher",
                      migration = migration_event(stepping_stone(sc$m_fwd, sc$m_rev)),
                      engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                      on_census = hook(CFG$burn, sc$scenario, st, sc$scenario %in% NM_SCEN),
                      stop_when = stop_rule(st), verbose = FALSE)
    out[[length(out) + 1L]] <- list(scenario = sc$scenario, census = attr(r, "census"))
  }
  rows_S <- do.call(rbind, lapply(out, function(o) do.call(rbind, lapply(o$census, function(c)
    data.frame(lineage = lin, scenario = o$scenario, generation = c$generation, deme = seq_len(CFG$K), S = c$S)))))
  rows_nm <- do.call(rbind, lapply(out, function(o) do.call(rbind, lapply(o$census, function(c)
    if (is.null(c$nm)) NULL else data.frame(lineage = lin, scenario = o$scenario, generation = c$generation, t(c$nm))))))
  rows_e <- do.call(rbind, lapply(out, function(o) do.call(rbind, lapply(o$census, function(c)
    data.frame(lineage = lin, scenario = o$scenario, generation = c$generation, edges = c$edges)))))
  saveRDS(list(S = rows_S, nm = rows_nm, edges = rows_e), f)
  invisible("ok")
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  cat(sprintf("[%s] replay: lineages %s, %d cores -> %s\n", format(Sys.time(), "%H:%M:%S"),
              deparse(range(CFG$lineages)), CFG$cores, OUT3))
  res <- mclapply(CFG$lineages, function(l) {
    r <- try(run_replay(l))
    cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l,
                if (inherits(r, "try-error")) paste("FAILED:", r) else r))
    r
  }, mc.cores = CFG$cores, mc.preschedule = FALSE)
  bad <- CFG$lineages[vapply(res, inherits, NA, "try-error")]
  if (length(bad)) stop("failed lineages: ", paste(bad, collapse = ", "))
  parts <- lapply(file.path(OUT3, sprintf("lineage_%03d.rds", CFG$lineages)), readRDS)
  S_deme <- do.call(rbind, lapply(parts, `[[`, "S"))
  nm_links <- do.call(rbind, lapply(parts, `[[`, "nm"))
  edges_chk <- do.call(rbind, lapply(parts, `[[`, "edges"))
  e <- new.env(); load(file.path(CFG$out, "results.rda"), envir = e)
  m <- merge(edges_chk, e$ln_census[, c("lineage", "scenario", "generation", "edges")],
             by = c("lineage", "scenario", "generation"), suffixes = c("", "_run"))
  cat(sprintf("edge check: %d censuses compared, %d differ\n", nrow(m),
              sum(xor(is.na(m$edges), is.na(m$edges_run)) | (!is.na(m$edges) & m$edges != m$edges_run), na.rm = TRUE)))
  save(S_deme, nm_links, edges_chk, file = file.path(CFG$out, "replay_S_nm.rda"))
  cat(sprintf("[%s] wrote replay_S_nm.rda (%.1f min)\n", format(Sys.time(), "%H:%M:%S"),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
