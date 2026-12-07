# R/analysis/popgraph_null_validation_1170.R
#
# Null-generator check rerun on the 100-lineage run: gstudio's Wright-Fisher frequency generator
# (wf_frequencies(), wf_genotypes(); the generator behind popgraph_null()) against the
# individual-based run, as R/analysis/popgraph_null_validation.R did for the preprint lineages.
# The generator runs this run's design: 25 demes of 100 (the deme size is passed to the
# generator's size argument), symmetric stepping stone at 0.025 per direction (the end demes
# keep what they cannot send), 20 biallelic loci with p ~ N(0.5, 0.1) clipped to [0.01, 0.99],
# sampled after 2000 + (50..2000) generations (the Symmetric (m = 0.025) window). Each state is
# subsampled as in the panels and the null distributions of Delta R^2 compared:
#   araptus  K = 14 spread, n = the Araptus per-site sizes in axis order, L = 8 polymorphic
#            (panel: R/case_study/araptus_design_calibration_1170.R)
#   K25n30   K = 25, n = 30, all loci (panel: R/simulation/sampling_intensity_1170.R)
#   K12n30   K = 12 spread, n = 30, all loci
# Run: Rscript R/analysis/popgraph_null_validation_1170.R (env B, default 500)
# Output: data/derived/lineages_1170/popgraph_null_validation.rda (`val`); printed comparison.

source("R/simulation/lineages_1170.R")                    # gstudio 1.17, CFG, stepping_stone()
suppressPackageStartupMessages(library(dplyr))
B <- as.integer(Sys.getenv("B", "500")); OUT <- file.path(CFG$out, "popgraph_null_validation.rda")
M <- stepping_stone(0.025, 0.025)
load(file.path(CFG$out, "araptus_design_calibration.rda"))     # n_axis, cal
load(file.path(CFG$out, "sampling_intensity.rda"))             # res
draw_spread <- function(k) vapply(split(1:25, cut(1:25, k, labels = FALSE)), function(b) b[sample.int(length(b), 1L)], 1L)
dR2_of <- function(P, demes, n, L) {
  x <- wf_genotypes(P[L], n = rep_len(n, length(demes)), strata = POP_NAMES[demes])
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g)) return(c(dR2 = NA, n_comp = NA))
  xx <- setNames(as.numeric(sub("\\D+", "", V(g)$name)), V(g)$name)
  ib <- tryCatch(ibgd(g, xx, mode = "dcGD", gamma = 0.5), error = function(e) NULL)
  c(dR2 = if (is.null(ib)) NA else unname(ib$statistic), n_comp = components(g)$no)
}
one <- function(b) {
  set.seed(20261208L + b)
  p <- pmin(pmax(rnorm(20, 0.5, 0.1), 0.01), 0.99); p0 <- lapply(p, function(q) c(q, 1 - q)); names(p0) <- LOCUS_NAMES
  ngen <- 2000L + sample(seq(50L, 2000L, 50L), 1L)
  P <- wf_frequencies(p0, M, Ne = CFG$N, ngen = ngen)
  poly <- names(P)[vapply(unclass(P), function(Pl) any(colMeans(Pl) > 0 & colMeans(Pl) < 1), TRUE)]
  rbind(data.frame(design = "araptus", t(dR2_of(P, sort(draw_spread(14L)), n_axis, sample(poly, min(8L, length(poly)))))),
        data.frame(design = "K25n30", t(dR2_of(P, 1:25, 30L, names(P)))),
        data.frame(design = "K12n30", t(dR2_of(P, sort(draw_spread(12L)), 30L, names(P))))) |>
    mutate(b = b, ngen = ngen, n_poly = length(poly))
}
if (sys.nframe() == 0L) {
  t0 <- Sys.time(); val <- bind_rows(mclapply(seq_len(B), one, mc.cores = CFG$cores))
  save(val, file = OUT); cat(sprintf("wrote %s in %.1f min\n", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
