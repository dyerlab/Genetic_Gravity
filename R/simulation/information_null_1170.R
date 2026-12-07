# R/simulation/information_null_1170.R
#
# Supplement S3.4 (information loss and the asymmetry signal) on the 100-lineage run, as
# R/simulation/extract_information_null.R did for the preprint lineages: Symmetric
# (m = 0.025) censuses at generations 2500 and 3000 (snapshots of
# R/simulation/lineages_1170_snapshots.R) rebuilt from k randomly chosen metapopulation-
# polymorphic loci (k = 2, 3, 4, 5, 6, 8, 10, 12; 3 subsets per k and census), recording the
# graph-mean signed and absolute Delta at gamma = 1/2 and the mean number of the chosen loci
# polymorphic within demes, the x-axis of Figure S1. Every Redistributed census of
# results.rda is then set against this null at its own level of polymorphism.
#
# Run: Rscript R/simulation/information_null_1170.R
# Output: data/derived/lineages_1170/information_null.rds

source("R/simulation/lineages_1170.R")
suppressPackageStartupMessages(library(dplyr))
SNAP <- file.path(CFG$out, "snapshots"); KS <- c(2L, 3L, 4L, 5L, 6L, 8L, 10L, 12L)
one_lineage <- function(lin) {
  P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", lin)))$pops
  set.seed(20261209L + lin); out <- list()
  for (gen in c(2500L, 3000L)) {
    x <- P[[paste("Symmetric (m = 0.025)", gen, sep = "|")]]
    loci <- colnames(x$a1); poly <- loci[vapply(loci, function(l) length(unique(c(x$a1[, l], x$a2[, l]))) > 1, TRUE)]
    for (k in KS[KS <= length(poly)]) for (d in 1:3) {
      L <- sample(poly, k)
      y <- list(a1 = x$a1[, L, drop = FALSE], a2 = x$a2[, L, drop = FALSE], alleles = x$alleles[L], strata = x$strata,
                stratum = x$stratum, columns = c(x$stratum, L)); class(y) <- "genotype_matrix"
      g <- tryCatch(suppressWarnings(population_graph(y)), error = function(e) NULL)
      if (is.null(g) || ecount(g) == 0L) next
      ed <- tryCatch(gravity_edges(g, 0.5, X[V(g)$name]), error = function(e) NULL); if (is.null(ed)) next
      out[[length(out) + 1L]] <- data.frame(lineage = lin, generation = gen, k = k, draw = d,
                                            n_poly_pop = markers(y)[["n_poly_pop"]], dbar = mean(ed$Delta),
                                            mean_abs_delta = mean(abs(ed$Delta)), edges = ecount(g))
    }
  }
  bind_rows(out)
}
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  inf <- bind_rows(mclapply(CFG$lineages, function(l) tryCatch(one_lineage(l), error = function(e) NULL), mc.cores = CFG$cores))
  saveRDS(inf, file.path(CFG$out, "information_null.rds"))
  cat(sprintf("information null: %d graphs, %.1f min\n", nrow(inf), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
