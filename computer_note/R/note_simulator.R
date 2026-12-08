#' gstudio 1.17 software paper (Molecular Ecology Resources): checks of the forward-time,
#' individual-based simulator against population-genetic expectations.
#'
#' The simulator (make_populations(), migration_matrix(), migration_event(),
#' simulate_pop()) has not been described in print before, so this script
#' tests it against results with known expectations and times it:
#'
#'   A. Drift.  Isolated demes lose heterozygosity as
#'      H_t = H_0 (1 - 1/(2 Ne))^t  (Wright 1931).
#'   B. Finite island model.  F_ST against the exact finite-island moment
#'      recursion (copied from gstudio/validation/simulate_pop_engines.R),
#'      with Ne = N for wright_fisher and Ne = 2N - 1 for equal_family, and
#'      the realized migration rate against the nominal one.
#'   C. Speed.  Seconds per generation at the scale of the Genetic Gravity
#'      simulations, and seconds to build one Population Graph from a census.
#'
#' Arms (gstudio >= 1.17.0):
#'   mating          = "wright_fisher"  parents drawn independently with
#'                                      replacement (expected Ne = N)
#'                     "equal_family"   every adult the mother, and father, of
#'                                      the same number of offspring
#'                                      (expected Ne = 2N - 1)
#'   migration_model = "individual"     adults move, then mate
#'                     "parental"       each parent drawn from the source deme
#'                                      given by the migration matrix
#'   engine          = "data.frame"     locus columns (input a data.frame)
#'                     "matrix"         genotype_matrix (input a genotype_matrix)
#' Drift in isolated demes does not involve the migration model.
#'
#' Output: computer_note/data/simulator_drift.csv, simulator_island.csv,
#' simulator_timing.csv, note_simulator_log.txt and
#' computer_note/media/fig3-simulator-checks.png.
#' Run from the computer_note/ folder:  Rscript R/note_simulator.R
#' (about 10 minutes on 12 cores; NOTE_SIM_QUICK=1 for a short test run).

suppressPackageStartupMessages({
  library(gstudio)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(parallel)
})

if (packageVersion("gstudio") < "1.17.0" ||
    !all(c("mating", "engine", "migration_model") %in% names(formals(simulate_pop))))
  stop("This script needs gstudio 1.17.0 (simulate_pop() with mating =, engine = and migration_model =).")

SEED <- 1931
set.seed(SEED)
dir.create("data", showWarnings = FALSE)
dir.create("media", showWarnings = FALSE)
sink("data/note_simulator_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")),
    "| ggplot2", as.character(packageVersion("ggplot2")),
    "|", R.version.string, "\n\n")

quick <- nzchar(Sys.getenv("NOTE_SIM_QUICK"))
cores <- if (quick) 2L else max(1L, detectCores() - 2L)
REPS  <- if (quick) 2L else 10L

# Settings compared throughout
mating <- tibble(
  Mating = c("Equal family sizes", "Wright-Fisher"),
  rule   = c("equal_family", "wright_fisher")
)
ENGINES <- c("data.frame", "matrix")
MODELS  <- c("individual", "parental")
mlab    <- setNames(mating$Mating, mating$rule)

# run tasks in parallel, each with its own fixed seed (results do not depend on scheduling)
run_tasks <- function(n, fun, base)
  mclapply(seq_len(n), function(i) { set.seed(base + i); fun(i) },
           mc.cores = cores, mc.preschedule = FALSE)

# ---- helpers -----------------------------------------------------------------

# K demes of N diploids at L biallelic loci, all starting at p = 0.5
start_pops <- function(K, N, L) {
  expand_grid(Population = sprintf("Pop%02d", seq_len(K)),
              Locus      = sprintf("L%02d", seq_len(L)),
              Allele     = c("01", "02")) |>
    mutate(Frequency = 0.5) |>
    make_populations(N = N)
}
# the natural input for each engine
as_engine <- function(pop, engine) if (engine == "matrix") as_genotype_matrix(pop) else pop

# Hs (mean over demes of 1 - sum p^2) and Ht (1 - sum pbar^2) for each locus,
# from the genotypes of the whole population (no sampling error).  A
# genotype_matrix is read directly (allele indices per locus), so a locus
# fixed in every deme stays aligned.
hs_ht <- function(pop) {
  if (inherits(pop, "genotype_matrix")) {
    g <- unclass(pop)
    p <- rowsum(((g$a1 == 1L) + (g$a2 == 1L)) / 2, g$strata) / as.vector(table(g$strata))
    pb <- colMeans(p)
    return(tibble(Locus = colnames(g$a1), hs = colMeans(2 * p * (1 - p)), ht = 2 * pb * (1 - pb)))
  }
  fr <- frequencies(pop, stratum = "Population")
  hs <- fr |> group_by(Stratum, Locus) |>
    summarise(h = 1 - sum(Frequency^2), .groups = "drop") |>
    group_by(Locus) |> summarise(hs = mean(h), .groups = "drop")
  ht <- fr |> group_by(Locus, Allele) |>
    summarise(pbar = mean(Frequency), .groups = "drop") |>
    group_by(Locus) |> summarise(ht = 1 - sum(pbar^2), .groups = "drop")
  left_join(hs, ht, by = "Locus")
}
fst_of <- function(x) (mean(x$ht) - mean(x$hs)) / mean(x$ht)

# Exact finite-island expectation: the moment recursion of
# gstudio/validation/simulate_pop_engines.R (copied, not sourced).
# Returns F_ST after ngen generations from p = 0.5 in every deme.
.fst_island <- function(K, Ne, m, ngen) {
  M <- matrix(m / (K - 1), K, K)
  diag(M) <- 1 - m
  u <- 0.5
  S <- matrix(u^2, K, K)
  for (t in seq_len(ngen)) {
    S <- M %*% S %*% t(M)
    d <- diag(S)
    diag(S) <- d + (u - d) / (2 * Ne)
  }
  hs <- 2 * (u - mean(diag(S)))
  ht <- 2 * (u - mean(S))
  (ht - hs) / ht
}
ne_expected <- function(rule, N) if (rule == "wright_fisher") N else 2 * N - 1

# realized migration over one generation (as in the validation script): each
# deme starts fixed for its own allele at a marker locus; the realized rate is
# the share of foreign alleles among the offspring
realized_m <- function(arm, K, N, m) {
  evt <- migration_event(migration_matrix(sprintf("Pop%02d", seq_len(K)), model = "island", m = m))
  pop <- start_pops(K, N, 1)
  own <- sprintf("%03d", seq_len(K))
  pop$Marker <- locus(paste(own, own, sep = ":")[as.integer(factor(pop$Population))], type = "separated")
  y <- simulate_pop(pop, ngen = 1, mating = arm$rule, migration = evt, engine = arm$engine,
                    migration_model = arm$model, verbose = FALSE)
  home <- sprintf("%03d", as.integer(factor(y$Population)))
  a <- do.call(rbind, strsplit(as.character(unclass(y$Marker)), ":"))
  mean(c(a[, 1] != home, a[, 2] != home))
}

# ---- A. Drift in isolated demes ------------------------------------------------
K_A <- if (quick) 10 else 40
N_A <- 50
L_A <- 20
T_A <- if (quick) 40 else 100
step_A <- 10

cat(sprintf("A. Drift: %d isolated demes of %d diploids, %d biallelic loci, %d generations, censuses every %d; %d replicates per arm\n",
            K_A, N_A, L_A, T_A, step_A, REPS))
arms_A <- expand_grid(rule = mating$rule, engine = ENGINES, rep = seq_len(REPS))
drift_raw <- run_tasks(nrow(arms_A), function(i) {
  a <- arms_A[i, ]
  pop <- as_engine(start_pops(K_A, N_A, L_A), a$engine)
  H <- mean(hs_ht(pop)$hs); gen <- 0
  for (g in seq(step_A, T_A, by = step_A)) {
    pop <- simulate_pop(pop, ngen = step_A, mating = a$rule, engine = a$engine, verbose = FALSE)
    H <- c(H, mean(hs_ht(pop)$hs)); gen <- c(gen, g)
  }
  # Ne implied by the decay: log(H_t / H_0) = t log(1 - 1/(2 Ne))
  b <- coef(lm(log(H / H[1]) ~ 0 + gen))[["gen"]]
  tibble(rule = a$rule, engine = a$engine, rep = a$rep, gen = gen, H = H, ratio = H / H[1],
         Ne_implied = 1 / (2 * (1 - exp(b))))
}, base = SEED * 10L)
drift <- bind_rows(drift_raw) |> mutate(Mating = mlab[rule])
drift_ne <- drift |> distinct(Mating, rule, engine, rep, Ne_implied) |>
  group_by(Mating, rule, engine) |>
  summarise(Ne = mean(Ne_implied), Ne_se = sd(Ne_implied) / sqrt(n()), reps = n(), .groups = "drop")
for (i in seq_len(nrow(drift_ne))) {
  r <- drift_ne[i, ]
  fin <- drift |> filter(rule == r$rule, engine == r$engine, gen == T_A)
  cat(sprintf("  %-20s %-10s H_%d/H_0 = %.3f; expected %.3f (Ne = N) or %.3f (Ne = 2N - 1); implied Ne = %.1f (SE %.1f) against N = %d and 2N - 1 = %d\n",
              r$Mating, r$engine, T_A, mean(fin$ratio),
              (1 - 1 / (2 * N_A))^T_A, (1 - 1 / (2 * (2 * N_A - 1)))^T_A, r$Ne, r$Ne_se, N_A, 2 * N_A - 1))
}
write.csv(drift, "data/simulator_drift.csv", row.names = FALSE)

# ---- B. Finite island model ----------------------------------------------------
K_B <- if (quick) 10 else 20
N_B <- 50
L_B <- 20
Nm_B <- if (quick) c(1, 4) else c(0.5, 1, 2, 4)
burn_B <- if (quick) 100 else 300
samples_B <- if (quick) 3 else 10
gap_B <- 20
REPS_M <- 2L * REPS

cat(sprintf("\nB. Finite island: %d demes of %d diploids, %d biallelic loci; %d generations to equilibrium, then F_ST every %d generations (%d samples); %d replicates per arm and Nm\n",
            K_B, N_B, L_B, burn_B, gap_B, samples_B, REPS))
cat("   Expectation: exact finite-island recursion with Ne = N (wright_fisher) or 2N - 1 (equal_family), averaged over the census generations.\n")
arms_B <- expand_grid(rule = mating$rule, model = MODELS, engine = ENGINES, Nm = Nm_B, rep = seq_len(REPS))
island_raw <- run_tasks(nrow(arms_B), function(i) {
  a <- arms_B[i, ]; m <- a$Nm / N_B
  evt <- migration_matrix(sprintf("Pop%02d", seq_len(K_B)), model = "island", m = m) |>
    migration_event(start = 1)
  sim <- function(pop, ng) simulate_pop(pop, ngen = ng, migration = evt, mating = a$rule, engine = a$engine,
                                        migration_model = a$model, verbose = FALSE)
  pop <- sim(as_engine(start_pops(K_B, N_B, L_B), a$engine), burn_B)
  f <- numeric(samples_B)
  for (j in seq_len(samples_B)) { pop <- sim(pop, gap_B); f[j] <- fst_of(hs_ht(pop)) }
  ex <- mean(sapply(burn_B + gap_B * seq_len(samples_B),
                    function(t) .fst_island(K_B, ne_expected(a$rule, N_B), m, t)))
  tibble(rule = a$rule, model = a$model, engine = a$engine, Nm = a$Nm, m = m, rep = a$rep,
         Fst = mean(f), expected = ex, ratio = mean(f) / ex)
}, base = SEED * 100L)
arms_M <- expand_grid(rule = mating$rule, model = MODELS, engine = ENGINES, Nm = Nm_B, rep = seq_len(REPS_M))
mig_raw <- run_tasks(nrow(arms_M), function(i) {
  a <- arms_M[i, ]
  tibble(rule = a$rule, model = a$model, engine = a$engine, Nm = a$Nm, rep = a$rep,
         m_realized = realized_m(a, K_B, N_B, a$Nm / N_B))
}, base = SEED * 1000L)
mig <- bind_rows(mig_raw) |> group_by(rule, model, engine, Nm) |>
  summarise(m_realized_se = sd(m_realized) / sqrt(n()), m_realized = mean(m_realized), .groups = "drop")
island <- bind_rows(island_raw) |> mutate(Mating = mlab[rule])
island_sum <- island |> group_by(Mating, rule, model, engine, Nm, m) |>
  summarise(Fst_mean = mean(Fst), expected = mean(expected), ratio_mean = mean(ratio),
            ratio_se = sd(ratio) / sqrt(n()), reps = n(), .groups = "drop") |>
  left_join(mig, by = c("rule", "model", "engine", "Nm")) |>
  mutate(m_ratio = m_realized / m)
for (i in seq_len(nrow(island_sum))) {
  r <- island_sum[i, ]
  cat(sprintf("  %-20s %-10s %-10s Nm = %.1f: F_ST = %.4f; exact %.4f; ratio %.3f (SE %.3f); realized m %.4f (SE %.4f) against %.4f\n",
              r$Mating, r$model, r$engine, r$Nm, r$Fst_mean, r$expected, r$ratio_mean, r$ratio_se,
              r$m_realized, r$m_realized_se, r$m))
}
arm_sum <- island |> group_by(Mating, model, engine) |>
  summarise(ratio_se = sd(ratio) / sqrt(n()), ratio = mean(ratio), .groups = "drop") |>
  left_join(island_sum |> group_by(Mating, model, engine) |> summarise(m_ratio = mean(m_ratio), .groups = "drop"),
            by = c("Mating", "model", "engine"))
cat("\n  Mean F_ST ratio by arm (over Nm and replicates) and mean realized / nominal m:\n")
for (i in seq_len(nrow(arm_sum))) {
  r <- arm_sum[i, ]
  cat(sprintf("  %-20s %-10s %-10s ratio %.3f (SE %.3f)%s; realized/nominal m %.3f\n", r$Mating, r$model, r$engine,
              r$ratio, r$ratio_se, if (abs(r$ratio - 1) > 0.05) "  [> 5% from 1]" else "", r$m_ratio))
}
write.csv(island |> left_join(mig, by = c("rule", "model", "engine", "Nm")), "data/simulator_island.csv", row.names = FALSE)

# ---- C. Speed ------------------------------------------------------------------
# run serially, after the parallel work, so the timings are not contended
K_C <- 25; N_C <- 100; L_C <- 20
gen_C <- if (quick) 20 else 100
runs_C <- if (quick) 2 else 5
cat(sprintf("\nC. Speed: %d demes of %d diploids, %d biallelic loci, wright_fisher, stepping stone m = 0.025 each way; median of %d runs of %d generations\n",
            K_C, N_C, L_C, runs_C, gen_C))
set.seed(SEED + 3L)
pop_C <- start_pops(K_C, N_C, L_C)
evt_C <- migration_event(migration_matrix(sprintf("Pop%02d", seq_len(K_C)), model = "stepping_stone_1d_asym",
                                          m_fwd = 0.025, m_rev = 0.025))
timing <- list()
for (engine in ENGINES) for (model in MODELS) {
  x <- as_engine(pop_C, engine)
  s <- replicate(runs_C, system.time(
    simulate_pop(x, ngen = gen_C, mating = "wright_fisher", migration = evt_C, engine = engine,
                 migration_model = model, verbose = FALSE))[["elapsed"]] / gen_C)
  timing[[length(timing) + 1]] <- tibble(task = "Simulate one generation", engine = engine, model = model,
                                         seconds = median(s))
}
census_df <- simulate_pop(pop_C, ngen = 50, mating = "wright_fisher", migration = evt_C, verbose = FALSE)
census_gm <- as_genotype_matrix(census_df)
for (engine in ENGINES) {
  x <- if (engine == "matrix") census_gm else census_df
  s <- replicate(runs_C, system.time(population_graph(x))[["elapsed"]])
  timing[[length(timing) + 1]] <- tibble(task = "Build one Population Graph", engine = engine, model = NA, seconds = median(s))
}
timing <- bind_rows(timing)
for (i in seq_len(nrow(timing)))
  cat(sprintf("  %-28s %-10s %-10s %.4f s\n", timing$task[i], timing$engine[i],
              ifelse(is.na(timing$model[i]), "", timing$model[i]), timing$seconds[i]))
sp <- timing |> group_by(task, model) |> summarise(speedup = seconds[engine == "data.frame"] / seconds[engine == "matrix"], .groups = "drop")
for (i in seq_len(nrow(sp)))
  cat(sprintf("  speed-up of the matrix engine, %s%s: %.0fx\n", sp$task[i],
              ifelse(is.na(sp$model[i]), "", paste0(" (", sp$model[i], ")")), sp$speedup[i]))
write.csv(timing, "data/simulator_timing.csv", row.names = FALSE)

# ---- Figure 3 --------------------------------------------------------------------
cols_mating <- c("Equal family sizes" = "#1b6ca8", "Wright-Fisher" = "#d1495b")
cols_model  <- c(individual = "#2a9d8f", parental = "#e9a03b")
shp_engine  <- c(data.frame = 16, matrix = 17)
th <- theme_minimal(base_size = 10) + theme(legend.position = "bottom", legend.box = "horizontal",
                                           plot.title = element_text(face = "bold"))

curve_A <- expand_grid(gen = 0:T_A, Expectation = c("Ne = N", "Ne = 2N - 1")) |>
  mutate(ratio = ifelse(Expectation == "Ne = N", (1 - 1 / (2 * N_A))^gen, (1 - 1 / (2 * (2 * N_A - 1)))^gen))
drift_mean <- drift |> group_by(Mating, engine, gen) |> summarise(ratio = mean(ratio), .groups = "drop")
pA <- ggplot(drift_mean, aes(gen, ratio)) +
  geom_line(data = curve_A, aes(linetype = Expectation), colour = "grey40") +
  geom_point(aes(colour = Mating, shape = engine), size = 2,
             position = position_dodge(width = 2.5)) +
  scale_colour_manual(values = cols_mating, name = "Mating") +
  scale_shape_manual(values = shp_engine, name = "Engine") +
  scale_linetype_manual(values = c("Ne = N" = "solid", "Ne = 2N - 1" = "dashed"), name = "Expected") +
  labs(x = "Generation", y = expression(H[t] / H[0]), title = "A") + th

pB <- ggplot(island_sum, aes(Nm, ratio_mean, colour = model, shape = engine)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = ratio_mean - 2 * ratio_se, ymax = ratio_mean + 2 * ratio_se),
                 position = position_dodge(width = 0.25), show.legend = FALSE) +
  geom_point(size = 2, position = position_dodge(width = 0.25)) +
  facet_wrap(~ Mating) +
  scale_x_log10(breaks = Nm_B) +
  scale_colour_manual(values = cols_model, name = "Migration") +
  scale_shape_manual(values = shp_engine, name = "Engine") +
  labs(x = "Nm (migrants per deme per generation)", y = expression("Simulated / expected " * F[ST]), title = "B") + th

tC <- timing |> mutate(label = ifelse(is.na(model), "Population Graph", paste0("Generation, ", model)),
                       label = factor(label, rev(c("Generation, individual", "Generation, parental", "Population Graph"))))
pC <- ggplot(tC, aes(seconds, label, shape = engine)) +
  geom_line(aes(group = label), colour = "grey70") +
  geom_point(size = 2) +
  scale_x_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1),
                labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  scale_shape_manual(values = shp_engine, name = "Engine") +
  expand_limits(x = 0.001) +
  labs(x = "Seconds (log scale)", y = NULL, title = "C") + th

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- patchwork::wrap_plots(pA, pB, pC, ncol = 3, widths = c(1, 1.5, 1)) +
    patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
  ggsave("media/fig3-simulator-checks.png", fig, width = 12, height = 4.6, dpi = 300, bg = "white")
} else {
  ggsave("media/fig3a-simulator-drift.png", pA, width = 4, height = 4.4, dpi = 300, bg = "white")
  ggsave("media/fig3b-simulator-island.png", pB, width = 5, height = 4.4, dpi = 300, bg = "white")
  ggsave("media/fig3c-simulator-timing.png", pC, width = 4, height = 4.4, dpi = 300, bg = "white")
  cat("\n(patchwork not installed: panels saved as fig3a, fig3b and fig3c)\n")
}

cat("\n")
print(sessionInfo())
sink()
