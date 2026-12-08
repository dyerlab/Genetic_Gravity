# R/simulation/permutation_nulls_1170.R
#
# Supplement S5.4 (permutation nulls for Delta) rerun on the 100-lineage run (gstudio 1.17.0),
# as R/simulation/permutation_nulls_1145.R did for the preprint lineages, from the census
# snapshots (R/simulation/lineages_1170_snapshots.R).
#   Rewiring null (asymmetry_network(rewire = "degree"), nperm = 99): statistic mean |Delta|;
#     one-sided upper tail. Censuses: burn-in 1550-2000 every 50 (10 per lineage) and
#     Symmetric (m = 0.025), Redistributed, Obstructed every 200 generations 2200-4000.
#   Label-permutation null (asymmetry_permutation(), nperm = 499): individuals' population
#     labels permuted, popgraph refit, per-edge null; p centred on each edge's null mean (as
#     gstudio reports it) and uncentred. Censuses: burn-in 1600-2000 every 100 (5 per lineage, 500).
# Both at gstudio's default bandwidth for these functions (graph_asymmetries()).
#
# Run: Rscript R/simulation/permutation_nulls_1170.R   (PART=rewiring or PART=label for one)
# SAMPLE=full: rewiring branches every 100 generations 2100-4000; label null on burn-in 1550-2000
#   every 50 (1,000 censuses); output permutation_nulls_full.rda, cache permutation_nulls_full_cache/
# Output: data/derived/lineages_1170/permutation_nulls.rda (`rew`, `loc_edges`); cache per
#   lineage in data/derived/lineages_1170/permutation_nulls_cache/

source("R/simulation/lineages_1170.R")
source("R/simulation/asymmetry_nulls.R")   # asymmetry_network(), asymmetry_permutation(): removed from gstudio 1.17.0
suppressPackageStartupMessages(library(dplyr))
SNAP <- file.path(CFG$out, "snapshots")
FULL <- identical(Sys.getenv("SAMPLE"), "full")     # SAMPLE=full: every 50 (burn-in) / 100 (branches) generations
CACHE <- file.path(CFG$out, if (FULL) "permutation_nulls_full_cache" else "permutation_nulls_cache"); dir.create(file.path(CACHE, "rewiring"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(CACHE, "label"), showWarnings = FALSE)
REW_S <- c("Symmetric (m = 0.025)", "Redistributed", "Obstructed")

rewire_one <- function(g, seed) {
  set.seed(seed)
  a <- tryCatch(asymmetry_network(g, nperm = 99L, rewire = "degree", return_null = TRUE), error = function(e) NULL)
  if (is.null(a)) return(c(failed = 1))
  ok <- a$null_distribution[!is.na(a$null_distribution)]
  c(failed = 0, edges = ecount(g), obs = unname(a$statistic), n_null = length(ok), null_mean = mean(ok), null_sd = sd(ok),
    z = (unname(a$statistic) - mean(ok)) / sd(ok), p = a$p.value)
}
label_one <- function(x, g, seed) {
  set.seed(seed)
  a <- suppressWarnings(asymmetry_permutation(g, to_mv(x), as.factor(x$strata), nperm = 499L, return_null = TRUE))
  null <- attr(a, "null_distribution"); B <- rowSums(!is.na(null)); centre <- rowMeans(null, na.rm = TRUE)
  k <- degree(g)
  data.frame(from = a$from, to = a$to, delta = a$delta, null_mean = centre, null_sd = apply(null, 1, sd, na.rm = TRUE), B = B,
             p_centred = a$p.value, p_uncentred = (1 + rowSums(abs(null) >= abs(a$delta), na.rm = TRUE)) / (1 + B),
             k_from = k[a$from], k_to = k[a$to], stringsAsFactors = FALSE)
}
run_lineage <- function(lin, part) {
  f <- file.path(CACHE, part, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(readRDS(f))
  P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", lin)))$pops
  key <- do.call(rbind, strsplit(names(P), "|", fixed = TRUE)); gen <- as.integer(key[, 2])
  out <- list()
  for (i in seq_along(P)) {
    scen <- key[i, 1]; burn <- scen == "Burn-in" && gen[i] >= 1550L
    if (part == "label" && !(burn && (FULL || (gen[i] >= 1600L && gen[i] %% 100L == 0L)))) next
    if (part == "rewiring" && !(burn || (scen %in% REW_S && gen[i] %% (if (FULL) 100L else 200L) == 0L))) next
    g <- tryCatch(suppressWarnings(population_graph(P[[i]])), error = function(e) NULL)
    if (is.null(g) || ecount(g) == 0L) next
    seed <- CFG$seed_base + 31L * lin + gen[i] + 7L * match(scen, c("Burn-in", REW_S))
    out[[length(out) + 1L]] <- if (part == "rewiring")
      data.frame(lineage = lin, sample = scen, generation = gen[i], t(rewire_one(g, seed)))
    else data.frame(lineage = lin, generation = gen[i], label_one(P[[i]], g, seed))
  }
  r <- bind_rows(out); saveRDS(r, f); r
}
if (sys.nframe() == 0L) {
  part <- Sys.getenv("PART"); parts <- if (nzchar(part)) part else c("rewiring", "label")
  out <- list()
  for (pt in parts) {
    t0 <- Sys.time()
    out[[pt]] <- bind_rows(mclapply(CFG$lineages, function(l) tryCatch(run_lineage(l, pt), error = function(e) NULL),
                                    mc.cores = CFG$cores, mc.preschedule = FALSE))
    cat(sprintf("%s: %d rows, %.1f min\n", pt, nrow(out[[pt]]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  rew <- bind_rows(lapply(CFG$lineages, function(l) { f <- file.path(CACHE, "rewiring", sprintf("lineage_%03d.rds", l)); if (file.exists(f)) readRDS(f) }))
  loc_edges <- bind_rows(lapply(CFG$lineages, function(l) { f <- file.path(CACHE, "label", sprintf("lineage_%03d.rds", l)); if (file.exists(f)) readRDS(f) }))
  save(rew, loc_edges, file = file.path(CFG$out, if (FULL) "permutation_nulls_full.rda" else "permutation_nulls.rda"))
}
