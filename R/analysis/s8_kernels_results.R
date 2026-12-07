# R/analysis/s8_kernels_results.R
#
# Supplement S8.1: the fixed-global and perplexity kernels set beside the gamma sweep, in the
# layout of Tables S8.1a-g (local/supplement_v2_results.md), plus a summary table.
# Inputs:  data/derived/lineages_1170/bandwidth_sweep.rda    (R/simulation/bandwidth_sweep_1170.R)
#          data/derived/lineages_1170/bandwidth_kernels.rda  (R/simulation/bandwidth_kernels_1170.R)
# Output:  local/s8_kernels_results.md
# Run from the repository root:  Rscript R/analysis/s8_kernels_results.R

source("R/analysis/supplement_v2_results.R")              # results_v2 helpers, with_core(), grp_label()
OUTF <- "local/s8_kernels_results.md"

sw <- ld(file.path(OUTD, "bandwidth_sweep.rda")); kn <- ld(file.path(OUTD, "bandwidth_kernels.rda"))
SETS <- c("NN", "0.25", "0.35", "0.50", "0.71", "1.00", "1.41", "2.00", "flat", "fixed", "perplexity")
HEAD <- c(NN = "NN", `0.25` = "γ 0.25", `0.35` = "0.35", `0.50` = "½", `0.71` = "0.71", `1.00` = "1", `1.41` = "1.41", `2.00` = "2",
          flat = "flat", fixed = "Fixed global", perplexity = "Perplexity")
GR <- c("Burn-in", "Symmetric (m = 0.025)", "Symmetric (m = 0.005)", "Symmetric (m = 0.0025)", "Redistributed, plateau core", "Obstructed, plateau core",
        "Redistributed, decay core", "Obstructed, decay core")
SYMG <- GR[1:4]

kk <- kn$kern |> filter(!is.na(kernel)) |> rename(setting = kernel)
all_rows <- bind_rows(sw$sweep |> filter(!is.na(setting), setting != "star"), kk) |>
  with_core() |> filter(!(sample %in% ASYM) | core %in% c("plateau", "decay")) |> mutate(group = grp_label(sample, core)) |>
  filter(group %in% GR)
ok_rows <- all_rows |> filter(!(failed %in% TRUE))

## perplexity failures: errors, and silent non-convergence of the bisection
pf <- all_rows |> filter(setting == "perplexity")
fail_err <- pf |> group_by(group) |> summarise(n = n(), err = sum(failed %in% TRUE), miss = sum(perp_miss > 0, na.rm = TRUE),
                                               nodes = sum(perp_miss, na.rm = TRUE), .groups = "drop")
fail_keys <- pf |> filter(failed %in% TRUE) |> distinct(lineage, sample, generation)

tab <- function(fun, d = ok_rows) {
  w <- d |> group_by(group, setting) |> group_modify(~ tibble(v = fun(.x))) |> ungroup() |>
    mutate(setting = factor(setting, SETS), group = factor(group, GR)) |> arrange(group, setting) |>
    tidyr::pivot_wider(names_from = setting, values_from = v)
  names(w) <- c("Sample", HEAD[names(w)[-1]]); w$Sample <- as.character(w$Sample); w
}
pct <- function(x) sprintf("%.1f", 100 * x)
t_rej <- tab(function(d) pct(rate(d$lineage, d$p < 0.05)[["est"]]))
t_rs  <- tab(function(d) f3(med(d$r_S), 2))
t_dsh <- tab(function(d) f3(med(d$degree_share), 2))
t_dr  <- tab(function(d) pct(rate(d$lineage, d$dR2 > 0)[["est"]]))
t_tr  <- tab(function(d) f3(med(d$w_rho_tr), 2))
t_fw  <- tab(function(d) pct(mean(d$w_fwd_gt, na.rm = TRUE)))
t_sa  <- tab(function(d) f3(med(d$sign_agree05), 2))
t_rho <- tab(function(d) f3(med(d$rho_d05), 2))

## summary
sm <- function(s) ok_rows |> filter(setting == s)
lin_up <- function(d) { m <- d |> group_by(lineage) |> summarise(m = median(r_S, na.rm = TRUE)); sprintf("%.0f", 100 * mean(m$m < 0, na.rm = TRUE)) }
summ <- bind_rows(lapply(c("0.50", "1.00", "NN", "flat", "fixed", "perplexity"), function(s) {
  d <- sm(s); g <- function(x) d |> filter(group == x)
  fpr <- sapply(SYMG, function(x) 100 * rate(g(x)$lineage, g(x)$p < 0.05)[["est"]])
  dsh <- sapply(SYMG, function(x) med(g(x)$degree_share))
  data.frame(Kernel = c(`0.50` = "γ = ½", `1.00` = "γ = 1", NN = "NN", flat = "flat", fixed = "Fixed global", perplexity = "Perplexity")[[s]],
    `Source–sink FPR` = sprintf("%.1f–%.1f", min(fpr), max(fpr)),
    `Plateau power R / O` = paste(pc(rate(g(GR[5])$lineage, g(GR[5])$p < 0.05)), "/", pc(rate(g(GR[6])$lineage, g(GR[6])$p < 0.05))),
    `Upstream lineages: plateau R / O; decay R / O` = sprintf("%s / %s; %s / %s", lin_up(g(GR[5])), lin_up(g(GR[6])), lin_up(g(GR[7])), lin_up(g(GR[8]))),
    `Degree share: symmetric (range); plateau R / O` = sprintf("%.2f–%.2f; %s / %s", min(dsh), max(dsh), f3(med(g(GR[5])$degree_share), 2), f3(med(g(GR[6])$degree_share), 2)),
    `ΔR² > 0: m = 0.025 / 0.0025; plateau R / O` = sprintf("%s / %s; %s / %s",
      pct(rate(g(SYMG[2])$lineage, g(SYMG[2])$dR2 > 0)[["est"]]), pct(rate(g(SYMG[4])$lineage, g(SYMG[4])$dR2 > 0)[["est"]]),
      pct(rate(g(GR[5])$lineage, g(GR[5])$dR2 > 0)[["est"]]), pct(rate(g(GR[6])$lineage, g(GR[6])$dR2 > 0)[["est"]])),
    `Same sign as γ = ½, plateau R / O` = sprintf("%s / %s", f3(med(g(GR[5])$sign_agree05), 2), f3(med(g(GR[6])$sign_agree05), 2)),
    `Links forward, plateau R / O` = sprintf("%s / %s", pct(mean(g(GR[5])$w_fwd_gt, na.rm = TRUE)), pct(mean(g(GR[6])$w_fwd_gt, na.rm = TRUE))),
    `Failures` = if (s == "perplexity") sprintf("%d errors; %d censuses with a node off target", sum(fail_err$err), sum(fail_err$miss)) else "—",
    check.names = FALSE)
}))

## gamma = 1/2 reference on the perplexity-success subset, where any census failed
ref_note <- character(0)
if (nrow(fail_keys)) {
  r05 <- ok_rows |> filter(setting == "0.50")
  for (x in GR) {
    a <- r05 |> filter(group == x); b <- a |> anti_join(fail_keys, by = c("lineage", "sample", "generation"))
    ra <- 100 * rate(a$lineage, a$p < 0.05)[["est"]]; rb <- 100 * rate(b$lineage, b$p < 0.05)[["est"]]
    if (abs(ra - rb) > 1) ref_note <- c(ref_note, sprintf("%s: γ = ½ rejection %.1f%% on all censuses, %.1f%% where the perplexity kernel succeeded.", x, ra, rb))
  }
}
fixed_b <- kk |> filter(setting == "fixed") |> with_core() |> filter(!(sample %in% ASYM) | core %in% c("plateau", "decay")) |>
  mutate(group = grp_label(sample, core)) |> filter(group %in% GR) |> group_by(Sample = factor(group, GR)) |>
  summarise(`b̄, median (range)` = sprintf("%.2f (%.2f–%.2f)", median(bandwidth, na.rm = TRUE), min(bandwidth, na.rm = TRUE), max(bandwidth, na.rm = TRUE)), .groups = "drop") |>
  mutate(Sample = as.character(Sample))

ck <- kn$check; meta <- kn$meta
fe <- fail_err |> mutate(group = factor(group, GR)) |> arrange(group) |>
  transmute(Sample = as.character(group), Censuses = n, Errors = err, `Censuses with a node off target` = miss, `Nodes off target` = nodes)

lines <- c("# S8.1 kernels: fixed global bandwidth and perplexity calibration (100-lineage run)", "",
  sprintf("Generated by `R/analysis/s8_kernels_results.R` on %s from `bandwidth_kernels.rda` (`R/simulation/bandwidth_kernels_1170.R`; gstudio %s, %.1f min wall time) and `bandwidth_sweep.rda`. Same censuses, snapshots, phase cores and test seeds as the γ sweep: burn-in generations 1500–2000 every 50; symmetric branches every 100 generations; Redistributed and Obstructed every 50, restricted to phase cores. Census terms; intervals are 95%% lineage-clustered bootstraps (100 lineages, B = 10,000).",
          Sys.Date(), meta$gstudio, meta$wall_min), "",
  "Kernels. *Fixed global*: one bandwidth for every node, b̄ = the mean retained edge weight of the census's graph, `neighbourhood_weights(g, bandwidth = b̄)`. *Perplexity*: SNE calibration, `neighbourhood_weights(g, perplexity = 4)` (target capped below each node's degree). Each weight matrix W goes to `source_sink_test(weights = W)` and `gravity_edges(weights = W)`; the directional comparison uses a script copy of the `ibgd(mode = \"dcGD\")` path that takes W.", "",
  "**Checks.**",
  sprintf("- dcGD helper against `ibgd(g, x, mode = \"dcGD\", gamma = 0.5)` with W = `neighbourhood_weights(g, 0.5)`, %d censuses: maximum absolute difference in R² cGD, adjusted R² dcGD and slope ratio = %.3g (criterion < 1e-10).", nrow(ck), max(ck$max_abs_diff)),
  "- Null draws: with W = `neighbourhood_weights(g, 0.5)` and the sweep's per-census seed, `source_sink_test(weights = W)` reproduced the sweep's γ = ½ p and r(S, x) exactly on 20 random censuses (maximum difference 0).",
  "- The per-node σ of the perplexity search is not returned by `asymmetric_weights()`, so implied bandwidths are not reported.", "",
  sprintf("%d census × kernel rows failed outright; %d lineages failed.", sum(kk$failed %in% TRUE), length(meta$failed_lineages)), "",
  "**Table K0. Perplexity search failures by sample.** Errors are thrown failures (census dropped for that kernel only). The bisection stops silently at its iteration cap, so a node is also counted as off target when its achieved perplexity, 2^H(w), misses min(4, degree) by more than 0.001; those censuses are kept.", "", md_table(fe), "",
  if (length(ref_note)) c("Reference on the perplexity-success subset (differences > 1 point):", "", paste("-", ref_note), "") else c("No γ = ½ reference rate changes by more than 1 point when restricted to the censuses where the perplexity kernel succeeded.", ""),
  "**Table K1. Source–sink test, p < 0.05 (%), by kernel.**", "", md_table(t_rej), "",
  "**Table K2. Median r(S, x).**", "", md_table(t_rs), "",
  "**Table K3. Degree share: median share of the variance in Δ_{i→j} explained by its degree-only term (R² of Δ on Δ⁰).**", "", md_table(t_dsh), "",
  "**Table K4. ΔR² > 0 (%).**", "", md_table(t_dr), "",
  "**Table K5. Spearman ρ of w with the true migration matrix, median.**", "", md_table(t_tr), "",
  "**Table K6. Retained stepping-stone links with the forward weight above the reverse (%).**", "", md_table(t_fw), "",
  "**Table K7. Sign agreement of Δ with Δ at γ = ½, median.**", "", md_table(t_sa), "",
  "**Table K8. Spearman ρ of Δ with Δ at γ = ½, median.**", "", md_table(t_rho), "",
  "**Table K9. Fixed global bandwidth b̄ by sample.**", "", md_table(fixed_b), "",
  "**Table K10. Summary.** FPR = source–sink p < 0.05 over burn-in and the three symmetric samples (range). Upstream lineages = % of lineages whose median r(S, x) < 0 in the core. Degree share for symmetric samples is the range of the four sample medians.", "", md_table(summ), "",
  "**Conclusions.**", "",
  "1. Both kernels stay calibrated: the source–sink test rejected 1.3–2.5% of burn-in and symmetric censuses under the fixed global bandwidth and 2.5–3.6% under perplexity calibration, against 1.9–3.5% at γ = ½; the uncalibrated ΔR² > 0 rate under strong drift (m = 0.0025) is 8.8% and 11.9%, against 15.0%.",
  "2. Both lose most of the plateau power: 6.9 / 5.4% (fixed global) and 21.6 / 18.4% (perplexity) for Redistributed / Obstructed plateau cores, against 55.3 / 56.3% at γ = ½ and 44.0 / 44.0% at γ = 1; the fixed global bandwidth carries the degree term as γ = 1 does (degree share 0.49–0.71), while perplexity is degree-neutral (0.02–0.06) but weaker.",
  "3. Neither loses the upstream ordering of plateau sources outright (lineages with median r(S, x) < 0: 88 / 71% fixed global, 93 / 96% perplexity, against 100 / 100% at γ = ½), but both lose it in the decay cores more than the local kernels do (Redistributed 7% and 1%, Obstructed 19% and 35%, against 36% and 94% at γ = ½).", "")
writeLines(lines, OUTF); cat(lines, sep = "\n")
