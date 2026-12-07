# R/simulation/sampling_intensity_1170.R
#
# Supplement S10 (sampling intensity) rerun on the 100-lineage run (gstudio 1.17.0), as
# R/simulation/density_power_full.R did for the preprint lineages: power and false-positive
# rates of the two tests against the sampling design, by subsampling census genotypes and
# rebuilding the Population Graph. Genotypes come from the snapshots written by
# R/simulation/lineages_1170_snapshots.R (every 50 generations).
#
# Censuses (seed 20261206), the preprint panel's numbers per lineage, on 100 lineages:
#   Symmetric (m = 0.025)   6 per lineage, generations 2050-4000 (the symmetric null)
#   Symmetric (m = 0.005)   4 per lineage, same window (drift check of the cutoff; the
#                           preprint's "sym-low")
#   Redistributed, Obstructed  4 per lineage from the plateau core (phases from
#                           R/analysis/results_v2.R), every lineage with a plateau census on the
#                           50-generation grid
# Schemes per census (x = original deme index throughout), as the preprint:
#   spread      K in 25, 21, 18, 15, 12, 10, 8, 5 x n in 100, 50, 30, 20, 10, all loci; demes
#               1..25 cut into K contiguous blocks, one deme drawn per block
#   contiguous  K in 15, 10, 8 x n in 100, 30, all loci; K adjacent demes at a random start
#               (not for m = 0.005)
#   loci        L in 10, 8 x K in 25, 18, 12, 8, n = 30, spread; L loci drawn from those
#               polymorphic in the census (not for m = 0.005)
#   3 draws per cell (1 for K = 25, n = 100, all loci)
# Per graph: edges, mean degree, components, largest component, leaves; at gamma = 1/2 the
#   degree share and cor(S, S0), source_sink_test() (B = 999) and ibgd(mode = "dcGD")
#   (Delta R^2, slope ratio) on the whole graph and, if it is disconnected, on its largest
#   component (>= 4 nodes). Per census: G_ST (ratio of means over loci) and polymorphic loci.
#
# Run from the repository root (resumable; each census cached):
#   Rscript R/simulation/sampling_intensity_1170.R
# Output: data/derived/lineages_1170/sampling_intensity.rda (`res`, one row per graph;
#   `cens`; `meta`); cache in data/derived/lineages_1170/sampling_intensity_cache/

source("R/analysis/results_v2.R")                         # phases (PB, core_lims), D
source("R/simulation/lineages_1170.R")                    # gstudio 1.17 (load_all), CFG, markers()
suppressPackageStartupMessages(library(dplyr))
SNAP <- file.path(CFG$out, "snapshots")
CACHE <- file.path(CFG$out, "sampling_intensity_cache"); dir.create(CACHE, showWarnings = FALSE)
GAMMA <- 0.5
K_MAIN <- c(25L, 21L, 18L, 15L, 12L, 10L, 8L, 5L); N_MAIN <- c(100L, 50L, 30L, 20L, 10L)
K_CONT <- c(15L, 10L, 8L); N_CONT <- c(100L, 30L)
K_LOCI <- c(25L, 18L, 12L, 8L); L_SUB <- c(10L, 8L); N_DRAW <- 3L
G50 <- seq(2050L, 4000L, 50L)

## ---- censuses -------------------------------------------------------------------------------
set.seed(20261206L)
pick_sym <- function(s, m) bind_rows(lapply(LIN, function(l) data.frame(scenario = s, lineage = l, generation = sort(sample(G50, m)))))
pick_core <- function(s, m) {
  p <- PB |> filter(scenario == s, pl_ok)
  bind_rows(lapply(seq_len(nrow(p)), function(i) {
    lim <- core_lims(p$pl_a[i], p$pl_b[i]); g <- G50[G50 >= lim[1] & G50 <= lim[2]]
    if (!length(g)) return(NULL)
    data.frame(scenario = s, lineage = p$lineage[i], generation = if (length(g) <= m) g else sort(sample(g, m))) }))
}
cens <- bind_rows(pick_sym("Symmetric (m = 0.025)", 6L), pick_sym("Symmetric (m = 0.005)", 4L),
                  pick_core("Redistributed", 4L), pick_core("Obstructed", 4L))

## ---- graphs and tests -----------------------------------------------------------------------
gm_sub <- function(x, rows, loci) {
  y <- list(a1 = x$a1[rows, loci, drop = FALSE], a2 = x$a2[rows, loci, drop = FALSE], alleles = x$alleles[loci],
            strata = x$strata[rows], stratum = x$stratum, columns = c(x$stratum, loci))
  class(y) <- "genotype_matrix"; y
}
draw_spread <- function(K) if (K >= 25L) 1:25 else
  vapply(split(1:25, cut(1:25, K, labels = FALSE)), function(b) b[sample.int(length(b), 1L)], 1L)
draw_contig <- function(K) { s <- sample.int(25L - K + 1L, 1L); s:(s + K - 1L) }
xg <- function(g) setNames(as.numeric(sub("Pop", "", V(g)$name)), V(g)$name)

TEST_NAMES <- c("deg_share", "cor_S_S0", "r_S", "p_S", "r2_cgd", "r2_dcgd", "dR2", "ratio")
tests_on <- function(g) {
  v <- setNames(rep(NA_real_, length(TEST_NAMES)), TEST_NAMES)
  if (vcount(g) < 4 || ecount(g) < 2) return(v)
  x <- xg(g)
  t_s <- tryCatch(source_sink_test(g, x, GAMMA, nperm = 999L), error = function(e) NULL)
  if (!is.null(t_s)) v[1:4] <- c(attr(t_s$scores, "degree_share"), attr(t_s$scores, "cor_S_S0"), unname(t_s$statistic), t_s$p.value)
  ib <- tryCatch(ibgd(g, x, mode = "dcGD", gamma = GAMMA)$estimate, error = function(e) NULL)
  if (!is.null(ib)) v[5:8] <- c(ib[["R2 cGD"]], ib[["adj R2 dcGD"]], ib[["adj R2 dcGD"]] - ib[["R2 cGD"]], ib[["slope ratio"]])
  v
}
one_graph <- function(x, loci, demes, n) {
  pops <- sprintf("Pop%02d", demes)
  rows <- unlist(lapply(pops, function(p) { i <- which(x$strata == p); if (n < length(i)) sample(i, n) else i }))
  y <- gm_sub(x, rows, loci)
  g <- popgraph(to_mv(y), groups = as.factor(y$strata))
  k <- degree(g); cm <- components(g)
  v <- c(n_edges = ecount(g), mean_deg = mean(k), n_comp = cm$no, lc_size = max(cm$csize), n_leaf = sum(k == 1),
         ends = all(c(1, 25) %in% demes), span = diff(range(demes)), tests_on(g))
  lc <- setNames(rep(NA_real_, length(TEST_NAMES)), paste0(TEST_NAMES, "_lc"))
  if (cm$no > 1 && max(cm$csize) >= 4) lc[] <- tests_on(induced_subgraph(g, which(cm$membership == which.max(cm$csize))))
  c(v, lc)
}
snap_cache <- new.env()
get_pop <- function(lin, scen, gen) readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", lin)))$pops[[paste(scen, gen, sep = "|")]]

run_census <- function(i) {
  cz <- cens[i, ]
  f <- file.path(CACHE, sprintf("%s_%03d_%d.rds", gsub("[^A-Za-z0-9]", "", cz$scenario), cz$lineage, cz$generation))
  if (file.exists(f)) return(readRDS(f))
  set.seed(20261206L + i)
  x <- get_pop(cz$lineage, cz$scenario, cz$generation)
  if (is.null(x)) stop("no snapshot for ", paste(cz, collapse = " "))
  all_loci <- colnames(x$a1)
  poly <- all_loci[vapply(all_loci, function(l) length(unique(c(x$a1[, l], x$a2[, l]))) > 1, TRUE)]
  mk <- markers(x)
  cells <- expand.grid(scheme = "spread", K = K_MAIN, n = N_MAIN, L = 20L, stringsAsFactors = FALSE)
  if (cz$scenario != "Symmetric (m = 0.005)") cells <- rbind(cells,
    expand.grid(scheme = "contiguous", K = K_CONT, n = N_CONT, L = 20L, stringsAsFactors = FALSE),
    expand.grid(scheme = "loci", K = K_LOCI, n = 30L, L = L_SUB, stringsAsFactors = FALSE))
  rows <- list()
  for (c_ in seq_len(nrow(cells))) {
    ce <- cells[c_, ]; nd <- if (ce$scheme == "spread" && ce$K == 25L && ce$n == 100L) 1L else N_DRAW
    for (d in seq_len(nd)) {
      demes <- if (ce$scheme == "contiguous") draw_contig(ce$K) else draw_spread(ce$K)
      loci <- if (ce$scheme == "loci") sample(poly, min(ce$L, length(poly))) else all_loci
      v <- tryCatch(one_graph(x, loci, demes, ce$n), error = function(e) NULL)
      if (!is.null(v)) rows[[length(rows) + 1L]] <- data.frame(cz, ce, draw = d, L_eff = length(intersect(loci, poly)),
                                                              demes = paste(demes, collapse = "-"), t(v))
    }
  }
  out <- bind_rows(rows) |> mutate(Gst = mk[["Gst"]], n_poly = length(poly), n_poly_pop = mk[["n_poly_pop"]])
  saveRDS(out, f); out
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  cat(sprintf("[%s] %d censuses on %d cores\n", format(Sys.time(), "%H:%M:%S"), nrow(cens), CFG$cores))
  print(table(cens$scenario))
  res <- bind_rows(mclapply(seq_len(nrow(cens)), function(i) {
    r <- tryCatch(run_census(i), error = function(e) data.frame(cens[i, ], err = conditionMessage(e)))
    if (i %% 50 == 0) cat(sprintf("[%s] census %d\n", format(Sys.time(), "%H:%M:%S"), i))
    r }, mc.cores = CFG$cores, mc.preschedule = FALSE))
  meta <- list(gamma = GAMMA, K_MAIN = K_MAIN, N_MAIN = N_MAIN, K_CONT = K_CONT, N_CONT = N_CONT, K_LOCI = K_LOCI,
               L_SUB = L_SUB, N_DRAW = N_DRAW, date = as.character(Sys.Date()), gstudio = as.character(packageVersion("gstudio")),
               wall_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  save(res, cens, meta, file = file.path(CFG$out, "sampling_intensity.rda"))
  cat(sprintf("wrote sampling_intensity.rda: %d graphs, %d censuses, %d errors, %.1f min\n", nrow(res), nrow(cens),
              if ("err" %in% names(res)) sum(!is.na(res$err)) else 0L, meta$wall_min))
}
