# R/simulation/lineages_1170_snapshots.R
#
# Census genotypes for the supplement reruns (S3, S5.4, S8, S10, the Araptus design
# calibration and the null-generator check), regenerated from the 100 lineages of
# lineages_1170.R and lineages_1170_sym050.R rather than saved during the run.
#   Burn-in   generations 1000-2000, every 50 (21 censuses)
#   Branches  all seven (six of lineages_1170.R plus Symmetric (m = 0.050)), generations
#             2050-4000, every 50 (40 censuses; fewer for Redistributed branches that stopped
#             with every locus fixed)
# The burn-in is rerun from the lineage seed s and checked against the saved generation-2000
# population; every branch restarts from it with set.seed(s + 1) and the run's stop rule, so
# the populations are those of the run (simulate_pop() runs the hooks with the random state
# preserved). Edge counts are stored to check against results.rda.
#
# Run from the repository root:  Rscript R/simulation/lineages_1170_snapshots.R
# Output: data/derived/lineages_1170/snapshots/lineage_###.rds (resumable): a list with
#   `pops` (named "<scenario>|<generation>" -> genotype_matrix) and `edges` (check table).

source("R/simulation/lineages_1170.R")                    # functions and CFG only (main is guarded)
OUT4 <- file.path(CFG$out, "snapshots"); dir.create(OUT4, showWarnings = FALSE)
SC7 <- rbind(SCENARIOS, data.frame(scenario = "Symmetric (m = 0.050)", m_fwd = 0.050, m_rev = 0.050))
EVERY <- 50L; BURN_FROM <- 1000L

snap_hook <- function(offset, scen, state, keep) function(x, generation) {
  gen <- offset + generation
  mk <- markers(x); state$n_poly_global <- mk[["n_poly_global"]]
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0L) { state$fails <- state$fails + 1L; g <- NULL } else state$fails <- 0L
  if (gen %% EVERY == 0L && gen >= BURN_FROM) keep[[paste(scen, gen, sep = "|")]] <- x
  data.frame(scenario = scen, generation = gen, edges = if (is.null(g)) NA_real_ else ecount(g))
}

run_snap <- function(lin) {
  f <- file.path(OUT4, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(invisible("done"))
  s <- CFG$seed_base + 1000L * lin; keep <- new.env()
  set.seed(s); pop <- start_population()
  st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
  burn <- simulate_pop(pop, ngen = CFG$burn, mating = "wright_fisher",
                       migration = migration_event(stepping_stone(CFG$m_burn, CFG$m_burn)),
                       engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                       on_census = snap_hook(0L, "Burn-in", st, keep), verbose = FALSE)
  saved <- readRDS(file.path(CFG$out, "gen_burnin_end", sprintf("lineage_%03d_gen%04d.rds", lin, CFG$burn)))
  if (!identical(unclass(burn)[c("a1", "a2")], unclass(saved)[c("a1", "a2")]))
    stop("lineage ", lin, ": replayed burn-in differs from the saved generation-2000 population")
  ed <- list(do.call(rbind, attr(burn, "census")))
  for (k in seq_len(nrow(SC7))) {
    sc <- SC7[k, ]; st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
    set.seed(s + 1L)
    r <- simulate_pop(saved, ngen = CFG$max_gen - CFG$burn, mating = "wright_fisher",
                      migration = migration_event(stepping_stone(sc$m_fwd, sc$m_rev)),
                      engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                      on_census = snap_hook(CFG$burn, sc$scenario, st, keep), stop_when = stop_rule(st),
                      verbose = FALSE)
    ed[[length(ed) + 1L]] <- do.call(rbind, attr(r, "census"))
  }
  pops <- mget(sort(ls(keep)), envir = keep)
  pops <- lapply(pops, function(x) { attr(x, "census") <- NULL; x })
  saveRDS(list(pops = pops, edges = cbind(lineage = lin, do.call(rbind, ed))), f, compress = "xz")
  invisible("ok")
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  res <- mclapply(CFG$lineages, function(l) {
    r <- try(run_snap(l))
    cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l,
                if (inherits(r, "try-error")) paste("FAILED:", r) else r))
    r
  }, mc.cores = CFG$cores, mc.preschedule = FALSE)
  bad <- CFG$lineages[vapply(res, inherits, NA, "try-error")]
  if (length(bad)) stop("failed lineages: ", paste(bad, collapse = ", "))
  ed <- do.call(rbind, lapply(file.path(OUT4, sprintf("lineage_%03d.rds", CFG$lineages)), function(f) readRDS(f)$edges))
  e <- new.env(); load(file.path(CFG$out, "results.rda"), envir = e); e2 <- new.env(); load(file.path(CFG$out, "results_sym050.rda"), envir = e2)
  run <- rbind(e$ln_census, e2$ln_census)[, c("lineage", "scenario", "generation", "edges")]
  m <- merge(ed, run, by = c("lineage", "scenario", "generation"), suffixes = c("", "_run"))
  cat(sprintf("edge check: %d censuses, %d differ; %.1f min\n", nrow(m),
              sum(xor(is.na(m$edges), is.na(m$edges_run)) | (!is.na(m$edges) & m$edges != m$edges_run), na.rm = TRUE),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
