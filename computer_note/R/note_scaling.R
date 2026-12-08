#' Computer Note (Molecular Ecology Resources, gstudio 1.17): evaluation E4.
#' Run time of the main Population Graph and genetic gravity functions as the
#' numbers of populations and loci grow.
#'
#' Data: one-dimensional stepping-stone demes (m = 0.05 to each neighbour,
#' Ne = 50, 200 generations from p ~ U(0.1, 0.9)) simulated with
#' wf_frequencies(), and 20 diploids sampled per deme with wf_genotypes();
#' K = 10, 25, 50 populations and L = 20, 100, 500, 1,000, 5,000 biallelic loci.
#' Timed (elapsed seconds, median of 3 runs, or one run when the first takes
#' over 60 s; one core; BLAS limited to one
#' thread through VECLIB_MAXIMUM_THREADS / OPENBLAS_NUM_THREADS set by the
#' caller, see below):
#'   population_graph()            genotypes to Population Graph
#'   gravity_field()               neighbourhood weights, S, edge asymmetries (gamma = 1/2)
#'   source_sink_test()            S against deme position, MSR null, 999 replicates
#'   ibgd(mode = "dcGD")           directional isolation by graph distance
#'   popgraph_null()               design-matched null, nsim = 19 (calibration of m
#'                                 included); per-data-set time = total / 19
#' A cell is skipped when the same function took more than `cap` seconds at the
#' next smaller number of loci for that K.
#'
#' Output: data/scaling_timings.csv, media/fig5-scaling.png,
#' data/note_scaling_log.txt.
#' Run from the computer_note/ folder:
#'   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript R/note_scaling.R

suppressPackageStartupMessages({
  library(gstudio)
  library(igraph)
  library(dplyr)
  library(ggplot2)
})

set.seed(4242)
sink("data/note_scaling_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")), "|", R.version.string, "\n")
cat("machine:", system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
    "|", round(as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 2^30), "GB RAM |",
    Sys.info()[["sysname"]], Sys.info()[["release"]], "\n")
cat("BLAS:", sessionInfo()$BLAS, "| VECLIB_MAXIMUM_THREADS =",
    Sys.getenv("VECLIB_MAXIMUM_THREADS"), "| OPENBLAS_NUM_THREADS =",
    Sys.getenv("OPENBLAS_NUM_THREADS"), "\n\n")

Ks <- c(10, 25, 50)
Ls <- c(20, 100, 500, 1000, 5000)
reps <- 3
cap <- 600
one_run <- 60
nsim_null <- 19

make_data <- function(K, L, n = 20) {
  pops <- sprintf("Pop%02d", 1:K)
  M <- matrix(0, K, K, dimnames = list(pops, pops))
  i <- 1:(K - 1); M[cbind(i, i + 1)] <- M[cbind(i + 1, i)] <- 0.05
  diag(M) <- 1 - rowSums(M)
  p0 <- setNames(lapply(runif(L, 0.1, 0.9), function(q) c("01" = q, "02" = 1 - q)),
                 sprintf("L%05d", 1:L))
  wf_genotypes(wf_frequencies(p0, M, Ne = 50, ngen = 200), n = n)
}

# Median of `reps` runs; a call that takes longer than `one_run` seconds the
# first time is timed once.
time_it <- function(expr_fun) {
  t <- system.time(expr_fun())[["elapsed"]]
  if (t <= one_run)
    t <- c(t, vapply(seq_len(reps - 1), function(r) system.time(expr_fun())[["elapsed"]], numeric(1)))
  c(median = median(t), min = min(t), max = max(t), runs = length(t))
}

res <- list()
slow <- list()   # function x K -> TRUE once over cap
for (K in Ks) {
  ax <- setNames(seq_len(K), sprintf("Pop%02d", 1:K))
  for (L in Ls) {
    x <- make_data(K, L)
    g <- population_graph(x)
    xg <- ax[V(g)$name]
    fns <- list(
      population_graph = function() population_graph(x),
      gravity_field    = function() gravity_field(g, gamma = 0.5),
      source_sink_test = function() source_sink_test(g, xg, nperm = 999),
      ibgd_dcGD        = function() ibgd(g, xg, mode = "dcGD"),
      popgraph_null    = function() suppressWarnings(
        popgraph_null(x, axis = ax, graph = g, nsim = nsim_null))
    )
    for (f in names(fns)) {
      key <- paste(f, K)
      if (isTRUE(slow[[key]])) {
        cat(sprintf("K = %2d  L = %4d  %-17s skipped (over %d s at smaller L)\n", K, L, f, cap))
        next
      }
      tt <- time_it(fns[[f]])
      if (tt[["median"]] > cap) slow[[key]] <- TRUE
      res[[length(res) + 1]] <- data.frame(
        Function = f, K = K, L = L, individuals = nrow(x), edges = ecount(g),
        components = components(g)$no,
        median_s = tt[["median"]], min_s = tt[["min"]], max_s = tt[["max"]], runs = tt[["runs"]])
      cat(sprintf("K = %2d  L = %4d  %-17s %9.3f s  (%d run%s; edges %d)\n",
                  K, L, f, tt[["median"]], tt[["runs"]], if (tt[["runs"]] > 1) "s" else "", ecount(g)))
    }
  }
}
tab <- bind_rows(res)
tab$per_unit_s <- ifelse(tab$Function == "popgraph_null", tab$median_s / nsim_null, tab$median_s)
write.csv(tab, "data/scaling_timings.csv", row.names = FALSE)

cat("\nMedian seconds (popgraph_null: total for", nsim_null, "null data sets)\n")
print(tidyr::pivot_wider(tab, id_cols = c(Function, K), names_from = L,
                         values_from = median_s, names_prefix = "L=") |> as.data.frame(),
      digits = 3, row.names = FALSE)
cat("\nSeconds per design-matched null data set (popgraph_null total / nsim)\n")
print(tab |> filter(Function == "popgraph_null") |>
        select(K, L, per_unit_s) |> as.data.frame(), digits = 3, row.names = FALSE)

# Log-log slopes of time on loci and on populations
fit <- tab |> group_by(Function, K) |> filter(n() >= 3) |>
  summarise(slope_L = coef(lm(log(median_s) ~ log(L)))[2], .groups = "drop")
cat("\nlog-log slope of time on L (by function and K):\n")
print(as.data.frame(fit), digits = 3, row.names = FALSE)

lab <- c(population_graph = "population_graph()", gravity_field = "gravity_field()",
         source_sink_test = "source_sink_test()\n(999 MSR replicates)",
         ibgd_dcGD = "ibgd(mode = \"dcGD\")",
         popgraph_null = paste0("popgraph_null()\n(", nsim_null, " null data sets)"))
tab$Function <- factor(lab[tab$Function], levels = lab)
p <- ggplot(tab, aes(L, median_s, colour = factor(K), group = factor(K))) +
  geom_line() + geom_point(size = 1.6) +
  scale_x_log10(breaks = Ls, labels = scales::comma) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_colour_manual(values = c("10" = "#56B4E9", "25" = "#0072B2", "50" = "#D55E00"),
                      name = "Populations") +
  facet_wrap(~Function, nrow = 1) +
  labs(x = "Biallelic loci", y = "Seconds") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("media/fig5-scaling.png", p, width = 11, height = 3.8, dpi = 300, bg = "white")
sink()
