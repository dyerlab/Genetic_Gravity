# R/simulation/lineages_1170_sym050.R
#
# Adds a seventh branch, Symmetric (m = 0.050), to the 100 lineages of lineages_1170.R
# (requested 2026-12-04). Every setting and census measure is taken from that script
# (sourced below); the branch starts from each lineage's saved generation-2000 population
# with the branch seed s + 1, so it shares the random stream of the other six branches
# and its contrasts with them are paired. Census tests use scenario index 7.
#
# Run from the repository root after lineages_1170.R (resumable):
#   Rscript R/simulation/lineages_1170_sym050.R
# Output: data/derived/lineages_1170/sym050/lineage_###.rds, and
#         data/derived/lineages_1170/results_sym050.rda (`ln_census`, `ln_stops`, `meta`),
#         rows in the same columns as results.rda, to be bound to them.

source("R/simulation/lineages_1170.R")                    # functions and CFG only (main is guarded)

EXTRA <- data.frame(scenario = "Symmetric (m = 0.050)", m_fwd = 0.050, m_rev = 0.050,
                    stringsAsFactors = FALSE)
EXTRA_IDX <- 7L
OUT2 <- file.path(CFG$out, "sym050"); dir.create(OUT2, showWarnings = FALSE)

run_extra <- function(lin) {
  f <- file.path(OUT2, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(invisible("done"))
  t0 <- Sys.time(); s <- CFG$seed_base + 1000L * lin
  burn <- readRDS(file.path(CFG$out, "gen_burnin_end", sprintf("lineage_%03d_gen%04d.rds", lin, CFG$burn)))
  sc <- EXTRA[1, ]; T0 <- true_T(sc$m_fwd, sc$m_rev)
  st <- new.env(); st$fails <- 0L; st$n_poly_global <- CFG$L
  set.seed(s + 1L)                                         # the lineage's shared branch stream
  r <- simulate_pop(burn, ngen = CFG$max_gen - CFG$burn, mating = "wright_fisher",
                    migration = migration_event(stepping_stone(sc$m_fwd, sc$m_rev)),
                    engine = "matrix", migration_model = "parental", census_interval = CFG$every,
                    on_census = make_hook(lin, EXTRA_IDX, CFG$burn, T0, st), stop_when = stop_rule(st),
                    verbose = FALSE)
  sa <- attr(r, "stopped_at")
  saveRDS(list(census = as_rows(attr(r, "census"), lin, sc$scenario),
               stops = data.frame(lineage = lin, scenario = sc$scenario,
                                  stop_gen = if (is.null(sa)) NA_integer_ else CFG$burn + sa,
                                  reason = if (is.null(sa)) "reached max_gen"
                                           else if (st$n_poly_global == 0) "all loci fixed" else "no graph"),
               minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), f)
  invisible("ok")
}

t0 <- Sys.time()
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
log("Symmetric (m = 0.050) branch: lineages %s; %d cores -> %s", deparse(range(CFG$lineages)), CFG$cores, OUT2)
res <- mclapply(CFG$lineages, function(l) {
  r <- try(run_extra(l))
  cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l,
              if (inherits(r, "try-error")) paste("FAILED:", r) else r))
  r
}, mc.cores = CFG$cores, mc.preschedule = FALSE)
bad <- CFG$lineages[vapply(res, inherits, NA, "try-error")]
if (length(bad)) stop("failed lineages: ", paste(bad, collapse = ", "))
parts <- lapply(file.path(OUT2, sprintf("lineage_%03d.rds", CFG$lineages)), readRDS)
ln_census <- do.call(rbind, lapply(parts, `[[`, "census"))
ln_stops  <- do.call(rbind, lapply(parts, `[[`, "stops"))
meta <- list(date = as.character(Sys.Date()), cfg = CFG, scenarios = EXTRA, scen_idx = EXTRA_IDX,
             gstudio = as.character(packageVersion("gstudio")),
             diveRsity = as.character(packageVersion("diveRsity")), R = R.version.string,
             lineage_minutes = vapply(parts, `[[`, 0, "minutes"),
             wall_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
save(ln_census, ln_stops, meta, file = file.path(CFG$out, "results_sym050.rda"))
log("wrote %s (%d census rows, %.1f min)", file.path(CFG$out, "results_sym050.rda"), nrow(ln_census), meta$wall_minutes)
