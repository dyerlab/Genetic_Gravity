# R/simulation/rebuild_graphs.R
#
# Rebuilds the simulated Population Graphs from the deposited genotypes. The deposit holds
# only the genotypes (GG_SIM_DIR/replicate<k>/rep<k>-genotypes-*.rda); every census's
# graph is gstudio::popgraph() on those genotypes, exactly as the simulator built it
# (build_graph() in R/simulate.R), and is written beside them as
# rep<k>-graph-*.rda (object `graph`), the file the analysis scripts read.
# Rebuilt graphs are identical to the simulator's (same edges and edge weights; checked
# on burn-in and all six forward scenarios with gstudio 1.16.0).
#
# Run once, before any other script that reads GG_SIM_DIR, from the repository root:
#   GG_SIM_DIR=/path/to/simulations Rscript R/simulation/rebuild_graphs.R
# Existing graph files are kept (the script resumes). About 80,000 graphs; on 13 cores this
# takes about 1.7 minutes per lineage, or 1.5 hours for all 50.
suppressPackageStartupMessages({ library(gstudio); library(parallel) })
stopifnot(packageVersion("gstudio") >= "1.16.0")
SIM   <- Sys.getenv("GG_SIM_DIR", "/Users/rodney/Documents/Research/PopulationGenetics/AsymmetricPopGraphs/data")
REPS  <- 1:50
CORES <- as.integer(Sys.getenv("MC_CORES", unset = max(1L, detectCores() - 1L)))

build_one <- function(f_geno) {
  f_graph <- sub("-genotypes-", "-graph-", f_geno, fixed = TRUE)
  if (file.exists(f_graph)) return(0L)
  e <- new.env(); load(f_geno, envir = e); pop <- e$genotypes
  mv <- to_mv(pop[, setdiff(names(pop), c("Population", "ID"))])
  graph <- popgraph(mv, groups = as.factor(pop$Population))
  save(graph, file = f_graph)
  1L
}

t0 <- Sys.time(); made <- 0L
for (r in REPS) {
  fs <- list.files(file.path(SIM, sprintf("replicate%d", r)), pattern = "-genotypes-.*\\.rda$", full.names = TRUE)
  if (!length(fs)) { warning(sprintf("no genotypes for replicate %d", r)); next }
  n <- unlist(mclapply(fs, build_one, mc.cores = CORES, mc.preschedule = FALSE))
  made <- made + sum(n)
  cat(sprintf("replicate %2d: %d genotype files, %d graphs built\n", r, length(fs), sum(n)))
}
cat(sprintf("Built %d graphs in %.1f min\n", made, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
