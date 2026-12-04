#' Computer Note (Heredity, gstudio 1.16): checks of the forward-time,
#' individual-based simulator against population-genetic expectations.
#'
#' The simulator (make_populations(), migration_matrix(), migration_event(),
#' simulate_pop()) has not been described in print before, so this script
#' tests it against three results with known expectations and times it:
#'
#'   A. Drift.  Isolated demes lose heterozygosity as
#'      H_t = H_0 (1 - 1/(2 Ne))^t  (Wright 1931).
#'   B. Finite island model.  At migration-drift equilibrium,
#'      F_ST = 1 / (1 + 4 Ne m (K / (K - 1))^2)  (Takahata 1983),
#'      with m the total emigration rate and K the number of demes.
#'
#' Each check is run under both built-in mating rules of simulate_pop()
#' (gstudio >= 1.17.0, where mating = is required):
#'   mating = "wright_fisher"  parents drawn independently with replacement
#'                             (expected Ne = N)
#'   mating = "equal_family"   every adult the mother, and father, of the same
#'                             number of offspring (expected Ne = 2N - 1)
#' Both expectations are printed beside every result, with the Ne implied by
#' the simulated data.
#'
#' Output: computer_note/data/simulator_drift.csv, simulator_island.csv,
#' note_simulator_log.txt and
#' computer_note/media/fig3-simulator-checks.png.
#' Run from the computer_note/ folder:  Rscript R/note_simulator.R
#' (a few minutes; set NOTE_SIM_QUICK=1 for a short test run).

suppressPackageStartupMessages({
  library(gstudio)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

if (!"mating" %in% names(formals(simulate_pop)))
  stop("This script needs the gstudio version in which simulate_pop() takes mating = (1.17.0).")

set.seed(1931)
dir.create("data", showWarnings = FALSE)
dir.create("media", showWarnings = FALSE)
sink("data/note_simulator_log.txt", split = TRUE)
cat("gstudio", as.character(packageVersion("gstudio")),
    "| ggplot2", as.character(packageVersion("ggplot2")),
    "|", R.version.string, "\n\n")

quick <- nzchar(Sys.getenv("NOTE_SIM_QUICK"))

# Mating settings compared throughout
mating <- tibble(
  Mating = c("Equal family sizes", "Wright-Fisher"),
  rule   = c("equal_family", "wright_fisher")
)

# ---- helpers -----------------------------------------------------------------

# K demes of N diploids at L biallelic loci, all starting at p = 0.5
start_pops <- function(K, N, L) {
  expand_grid(Population = sprintf("Pop%02d", seq_len(K)),
              Locus      = sprintf("L%02d", seq_len(L)),
              Allele     = c("01", "02")) |>
    mutate(Frequency = 0.5) |>
    make_populations(N = N)
}

# Hs (mean over demes of 1 - sum p^2) and Ht (1 - sum pbar^2) for each locus,
# from the frequencies of the whole population (no sampling error)
hs_ht <- function(pop) {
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

# ---- A. Drift in isolated demes ------------------------------------------------
K_A <- if (quick) 10 else 40
N_A <- 50
L_A <- 20
T_A <- if (quick) 40 else 100
step_A <- 10

cat(sprintf("A. Drift: %d isolated demes of %d diploids, %d biallelic loci, %d generations\n",
            K_A, N_A, L_A, T_A))
drift <- list()
for (i in seq_len(nrow(mating))) {
  rule <- mating$rule[i]
  pop <- start_pops(K_A, N_A, L_A)
  rows <- list(tibble(gen = 0, H = mean(hs_ht(pop)$hs)))
  for (g in seq(step_A, T_A, by = step_A)) {
    pop <- simulate_pop(pop, ngen = step_A, mating = rule, verbose = FALSE)
    rows[[length(rows) + 1]] <- tibble(gen = g, H = mean(hs_ht(pop)$hs))
  }
  d <- bind_rows(rows) |> mutate(Mating = mating$Mating[i], ratio = H / H[1])
  # Ne implied by the decay: log(H_t / H_0) = t log(1 - 1/(2 Ne))
  b <- coef(lm(log(ratio) ~ 0 + gen, data = d))[["gen"]]
  ne_hat <- 1 / (2 * (1 - exp(b)))
  cat(sprintf("  %-40s H_%d/H_0 = %.3f; expected %.3f (Ne = N) or %.3f (Ne = 2N - 1); implied Ne = %.1f\n",
              mating$Mating[i], T_A, tail(d$ratio, 1),
              (1 - 1 / (2 * N_A))^T_A, (1 - 1 / (2 * (2 * N_A - 1)))^T_A, ne_hat))
  drift[[i]] <- d |> mutate(Ne_implied = ne_hat)
}
drift <- bind_rows(drift)
write.csv(drift, "data/simulator_drift.csv", row.names = FALSE)

# ---- B. Finite island model ----------------------------------------------------
K_B <- if (quick) 10 else 20
N_B <- 50
L_B <- 20
Nm_B <- if (quick) c(1, 4) else c(0.5, 1, 2, 4)
burn_B <- if (quick) 100 else 300
samples_B <- if (quick) 3 else 10
gap_B <- 20
cK <- (K_B / (K_B - 1))^2
takahata <- function(Ne, m) 1 / (1 + 4 * Ne * m * cK)

cat(sprintf("\nB. Finite island: %d demes of %d diploids, %d biallelic loci; %d generations to equilibrium, then F_ST every %d generations (%d samples)\n",
            K_B, N_B, L_B, burn_B, gap_B, samples_B))
island <- list()
for (i in seq_len(nrow(mating))) {
  rule <- mating$rule[i]
  for (Nm in Nm_B) {
    m <- Nm / N_B
    pop <- start_pops(K_B, N_B, L_B)
    evt <- migration_matrix(sprintf("Pop%02d", seq_len(K_B)), model = "island", m = m) |>
      migration_event(start = 1)
    pop <- simulate_pop(pop, ngen = burn_B, migration = evt, mating = rule, verbose = FALSE)
    f <- numeric(samples_B)
    for (j in seq_len(samples_B)) {
      pop <- simulate_pop(pop, ngen = gap_B, migration = evt, mating = rule, verbose = FALSE)
      f[j] <- fst_of(hs_ht(pop))
    }
    fbar <- mean(f)
    island[[length(island) + 1]] <- tibble(
      Mating = mating$Mating[i], Nm = Nm, m = m,
      Fst = fbar, Fst_sd = sd(f),
      expected_WF = takahata(N_B, m),
      expected_equal = takahata(2 * N_B - 1, m),
      Ne_implied = (1 / fbar - 1) / (4 * m * cK))
    cat(sprintf("  %-40s Nm = %.1f: F_ST = %.3f (sd %.3f); expected %.3f (Ne = N) or %.3f (Ne = 2N - 1); implied Ne = %.1f\n",
                mating$Mating[i], Nm, fbar, sd(f), takahata(N_B, m),
                takahata(2 * N_B - 1, m), (1 / fbar - 1) / (4 * m * cK)))
  }
}
island <- bind_rows(island)
write.csv(island, "data/simulator_island.csv", row.names = FALSE)

# ---- Figure 3 --------------------------------------------------------------------
cols <- c("#1b6ca8", "#d1495b")
names(cols) <- mating$Mating

curve_A <- expand_grid(gen = 0:T_A,
                       Expectation = c("Ne = N", "Ne = 2N - 1")) |>
  mutate(ratio = ifelse(Expectation == "Ne = N",
                        (1 - 1 / (2 * N_A))^gen,
                        (1 - 1 / (2 * (2 * N_A - 1)))^gen))
pA <- ggplot(drift, aes(gen, ratio)) +
  geom_line(data = curve_A, aes(linetype = Expectation), colour = "grey40") +
  geom_point(aes(colour = Mating), size = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = c("Ne = N" = "solid", "Ne = 2N - 1" = "dashed"),
                        name = "Expected") +
  labs(x = "Generation", y = expression(H[t] / H[0]),
       title = sprintf("A. Drift in isolated demes (N = %d)", N_A)) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical")

curve_B <- expand_grid(Nm = exp(seq(log(min(Nm_B) * 0.8), log(max(Nm_B) * 1.25), length.out = 100)),
                       Expectation = c("Ne = N", "Ne = 2N - 1")) |>
  mutate(Fst = ifelse(Expectation == "Ne = N",
                      takahata(N_B, Nm / N_B), takahata(2 * N_B - 1, Nm / N_B)))
pB <- ggplot(island, aes(Nm, Fst)) +
  geom_line(data = curve_B, aes(linetype = Expectation), colour = "grey40") +
  geom_pointrange(aes(ymin = Fst - Fst_sd, ymax = Fst + Fst_sd, colour = Mating),
                  position = position_dodge(width = 0.08)) +
  scale_x_log10(breaks = Nm_B) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = c("Ne = N" = "solid", "Ne = 2N - 1" = "dashed"),
                        name = "Expected") +
  labs(x = "Nm (migrants per deme per generation)", y = expression(F[ST]),
       title = sprintf("B. Finite island model (K = %d, N = %d)", K_B, N_B)) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical")

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- patchwork::wrap_plots(pA, pB, ncol = 2) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave("media/fig3-simulator-checks.png", fig, width = 9, height = 4.8, dpi = 300)
} else {
  ggsave("media/fig3a-simulator-drift.png", pA, width = 4.8, height = 4.8, dpi = 300)
  ggsave("media/fig3b-simulator-island.png", pB, width = 4.8, height = 4.8, dpi = 300)
  cat("\n(patchwork not installed: panels saved as fig3a and fig3b)\n")
}

cat("\n")
print(sessionInfo())
sink()
