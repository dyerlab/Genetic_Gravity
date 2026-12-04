#' Diagnostic for note_simulator.R, part B: is the realized migration rate in
#' simulate_pop() the nominal m, and is F_ST at equilibrium?
#'
#' note_simulator.R found drift in isolated demes matching theory (Ne = 102 vs
#' 2N - 1 = 99 with equal family sizes; Ne = 48.6 vs N = 50 when parents are
#' drawn with replacement), but island-model F_ST higher than Takahata (1983)
#' in both settings, as if N m were about half its nominal value.  This script
#' separates the two explanations:
#'   1. migrate() moves fewer individuals than m, or offspring of immigrants
#'      are under-represented after mating;
#'   2. F_ST was not at equilibrium after 300 generations.
#' Run from computer_note/:  Rscript R/check_migration.R   (about 2 minutes)

suppressPackageStartupMessages({ library(gstudio); library(dplyr); library(tidyr) })
set.seed(2009)
sink("data/check_migration_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")), "\n\n")

K <- 20; N <- 50; L <- 20
demes <- sprintf("Pop%02d", seq_len(K))
start <- expand_grid(Population = demes, Locus = sprintf("L%02d", seq_len(L)),
                     Allele = c("01", "02")) |>
  mutate(Frequency = 0.5) |>
  make_populations(N = N)
start$Population <- as.character(start$Population)

# ---- 1a. migrate() alone: fraction of individuals that change deme -------------
cat("1a. migrate(): realized fraction of individuals moved (200 calls each)\n")
for (m in c(0.01, 0.04, 0.08)) {
  mm <- migration_matrix(demes, model = "island", m = m)
  moved <- replicate(200, {
    x <- start; x$Origin <- x$Population
    y <- migrate(x, stratum = "Population", m = mm)
    mean(y$Population != y$Origin)
  })
  cat(sprintf("  nominal m = %.2f: realized %.4f (sd %.4f)\n", m, mean(moved), sd(moved)))
}

# ---- 1b. one generation of simulate_pop(): offspring with an immigrant mother -
# mixed_mating() carries the mother's non-locus columns, so Origin is the deme
# the mother was born in; Population is the deme the offspring is born in.
cat("\n1b. simulate_pop(), one generation: fraction of offspring whose mother was an immigrant (100 runs each)\n")
for (s in c(0, 1e-6)) for (m in c(0.01, 0.04, 0.08)) {
  evt <- migration_matrix(demes, model = "island", m = m) |> migration_event(start = 1)
  f <- replicate(100, {
    x <- start; x$Origin <- x$Population
    y <- simulate_pop(x, ngen = 1, migration = evt, selfing_rate = s, verbose = FALSE)
    mean(as.character(y$Population) != y$Origin)
  })
  cat(sprintf("  selfing_rate = %g, nominal m = %.2f: realized %.4f (sd %.4f)\n", s, m, mean(f), sd(f)))
}

# ---- 2. F_ST trajectory, Nm = 1, parents drawn with replacement ------------------
hs_ht <- function(pop) {
  fr <- frequencies(pop, stratum = "Population")
  hs <- fr |> group_by(Stratum, Locus) |> summarise(h = 1 - sum(Frequency^2), .groups = "drop") |>
    group_by(Locus) |> summarise(hs = mean(h), .groups = "drop")
  ht <- fr |> group_by(Locus, Allele) |> summarise(pbar = mean(Frequency), .groups = "drop") |>
    group_by(Locus) |> summarise(ht = 1 - sum(pbar^2), .groups = "drop")
  left_join(hs, ht, by = "Locus")
}
m <- 1 / N
evt <- migration_matrix(demes, model = "island", m = m) |> migration_event(start = 1)
cK <- (K / (K - 1))^2
cat(sprintf("\n2. F_ST trajectory, Nm = 1 (m = %.2f), selfing_rate = 1e-6; Takahata expectation %.3f\n",
            m, 1 / (1 + 4 * N * m * cK)))
pop <- start
for (g in seq(50, 800, by = 50)) {
  pop <- simulate_pop(pop, ngen = 50, migration = evt, selfing_rate = 1e-6, verbose = FALSE)
  x <- hs_ht(pop)
  cat(sprintf("  generation %3d: Hs = %.3f, Ht = %.3f, F_ST = %.3f\n",
              g, mean(x$hs), mean(x$ht), (mean(x$ht) - mean(x$hs)) / mean(x$ht)))
}
sink()
