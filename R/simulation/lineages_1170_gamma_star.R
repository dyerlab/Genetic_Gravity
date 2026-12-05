# R/simulation/lineages_1170_gamma_star.R  (run from the repository root after lineages_1170.R)
# Replay Symmetric (m = 0.025) branches (generations 2025-4000) from the generation-2000
# snapshots with the run's seeds; record gamma*, cor(S, S0) at gamma 1/2 and 1, and
# edges/Gst to check the replay matches ln_census.
suppressMessages(pkgload::load_all("/Users/rodney/Coding/gstudio", quiet = TRUE))
suppressPackageStartupMessages({ library(igraph); library(parallel) })
K <- 25L; POP <- sprintf("Pop%02d", 1:K)
ss <- function(mf, mr) { M <- matrix(0, K, K, dimnames = list(POP, POP)); i <- 1:(K-1)
  M[cbind(i, i+1)] <- mf; M[cbind(i+1, i)] <- mr; diag(M) <- 1 - rowSums(M); M }
GRID <- seq(-2, 1, 0.1)
find_root <- function(fn) {
  v <- vapply(GRID, fn, 0)
  if (all(is.na(v))) return(list(lg = NA_real_, flag = "na"))
  s <- sign(v); cr <- which(s[-1] * s[-length(s)] <= 0 & !is.na(s[-1]) & !is.na(s[-length(s)]))
  if (!length(cr)) return(list(lg = GRID[which.min(abs(v))], flag = "no_root"))
  i <- max(cr)
  lg <- if (v[i+1] == 0) GRID[i+1] else if (v[i] == 0) GRID[i] else
    uniroot(fn, c(GRID[i], GRID[i+1]), f.lower = v[i], f.upper = v[i+1], tol = 1e-4)$root
  list(lg = lg, flag = if (length(cr) > 1) "multi_root" else "")
}
gs_of <- function(g) {
  sc0 <- source_sink_scores(g); ok <- sc0$degree > 0; S0c <- sc0$S0
  rp <- if (max(abs(S0c[ok])) < 1e-12) list(lg = log2(0.5), flag = "flat_degree") else
    find_root(function(lg) suppressWarnings(cor(source_sink_scores(g, 2^lg)$S[ok], S0c[ok])))
  c(gamma_star = 2^rp$lg, flag = rp$flag,
    cor_S_S0_g05 = attr(source_sink_scores(g, 0.5), "cor_S_S0"),
    cor_S_S0_g1  = attr(source_sink_scores(g, 1), "cor_S_S0"))
}
hook <- function(x, generation) {
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0) return(c(generation = 2000 + generation, edges = NA))
  c(generation = 2000 + generation, edges = ecount(g), gs_of(g))
}
one <- function(lin) {
  s <- 20261204L + 1000L * lin
  burn <- readRDS(sprintf("data/derived/lineages_1170/gen_burnin_end/lineage_%03d_gen2000.rds", lin))
  set.seed(s + 1L)
  r <- simulate_pop(burn, ngen = 2000, mating = "wright_fisher",
                    migration = migration_event(ss(0.025, 0.025)), engine = "matrix",
                    migration_model = "parental", census_interval = 25, on_census = hook, verbose = FALSE)
  d <- as.data.frame(do.call(rbind, lapply(attr(r, "census"), function(v) as.list(v))), stringsAsFactors = FALSE)
  d <- as.data.frame(lapply(d, unlist), stringsAsFactors = FALSE)
  d$lineage <- lin; d
}
t0 <- Sys.time()
res <- do.call(rbind, mclapply(1:100, one, mc.cores = 13, mc.preschedule = FALSE))
for (v in c("generation", "edges", "gamma_star", "cor_S_S0_g05", "cor_S_S0_g1")) res[[v]] <- as.numeric(res[[v]])
saveRDS(res, "data/derived/lineages_1170/gamma_star_sym025.rds")
load("data/derived/lineages_1170/results.rda")
ref <- ln_census[ln_census$scenario == "Symmetric (m = 0.025)", c("lineage", "generation", "edges")]
m <- merge(ref, res[, c("lineage", "generation", "edges")], by = c("lineage", "generation"))
cat(sprintf("replay: %d censuses, %d matched to stored rows, edges identical in %d; %.1f min\n",
            nrow(res), nrow(m), sum(m$edges.x == m$edges.y, na.rm = TRUE), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
res$half <- ifelse(res$lineage <= 50, "1-50", "51-100")
summ <- function(d) c(n = nrow(d), gstar_med = median(d$gamma_star, na.rm = TRUE),
  gstar_med_rootonly = median(d$gamma_star[d$flag != "no_root"], na.rm = TRUE),
  no_root = mean(d$flag == "no_root", na.rm = TRUE),
  corS0_g05 = median(d$cor_S_S0_g05, na.rm = TRUE), corS0_g1 = median(d$cor_S_S0_g1, na.rm = TRUE))
print(round(do.call(rbind, lapply(split(res, res$half), summ)), 3))
cat("\nper-lineage medians, then median across lineages\n")
pl <- aggregate(cbind(gamma_star, cor_S_S0_g05, cor_S_S0_g1) ~ lineage + half, res, median)
print(round(do.call(rbind, lapply(split(pl, pl$half), function(d) sapply(d[, 3:5], median))), 3))
