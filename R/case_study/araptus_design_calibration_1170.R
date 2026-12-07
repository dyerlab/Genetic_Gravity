# R/case_study/araptus_design_calibration_1170.R
#
# Supplement S10.6 rerun on the 100-lineage run (gstudio 1.17.0): design-specific calibration
# of the directional isolation comparison for the Araptus central component, as
# R/case_study/araptus_design_calibration.R did on the preprint lineages. The design:
#   K = 14 demes, stratified spread draw along the 25-deme chain;
#   n per deme = the 14 Araptus sample sizes in axis order (refuge outward), assigned to the
#     drawn demes in index order;
#   L = 8 loci drawn from those polymorphic in the census.
# Censuses: the sampling-intensity census list (R/simulation/sampling_intensity_1170.R): the
# Symmetric (m = 0.025) censuses are the null, Symmetric (m = 0.005) the strong-drift check,
# and the Redistributed and Obstructed plateau cores give power. N_DRAW draws per census.
# Cutoff = 95th percentile of the Symmetric Delta R^2 (floored at 0); one-sided empirical
# p = (1 + #{null >= obs}) / (1 + B).
#
# Run: Rscript R/case_study/araptus_design_calibration_1170.R   (env N_DRAW, default 5)
# Output: data/derived/lineages_1170/araptus_design_calibration.rda (`cal`, `n_axis`,
#   `dR2_obs`); printed summary.

source("R/simulation/sampling_intensity_1170.R")           # cens, gm_sub(), draw_spread(), get_pop(), gstudio 1.17
N_DRAW <- as.integer(Sys.getenv("N_DRAW", "5"))
OUT <- file.path(CFG$out, "araptus_design_calibration.rda")

ar <- new.env(); load("data/case_study_arapat.rda", envir = ar)
sub <- ar$results$South$graph; nm <- V(sub)$name
n_axis <- as.integer(table(as.character(ar$peninsula$Population))[nm[order(ar$d[nm])]])
obs <- ibgd(sub, mode = "dcGD", distance = abs(outer(ar$d[nm], ar$d[nm], "-")),
            forward = outer(ar$d[nm], ar$d[nm], function(di, dj) dj > di), gamma = GAMMA)
dR2_obs <- unname(obs$statistic)
cat(sprintf("Araptus central component: K = %d, n = %s, L = 8; observed Delta R^2 = %.4f\n",
            length(nm), paste(n_axis, collapse = ","), dR2_obs))

one_cal <- function(i) {
  cz <- cens[i, ]; set.seed(20261207L + i)
  x <- get_pop(cz$lineage, cz$scenario, cz$generation)
  loci <- colnames(x$a1); poly <- loci[vapply(loci, function(l) length(unique(c(x$a1[, l], x$a2[, l]))) > 1, TRUE)]
  bind_rows(lapply(seq_len(N_DRAW), function(d) {
    demes <- sort(draw_spread(14L)); pops <- sprintf("Pop%02d", demes)
    rows <- unlist(mapply(function(p, n) sample(which(x$strata == p), n), pops, n_axis, SIMPLIFY = FALSE))
    y <- gm_sub(x, rows, sample(poly, min(8L, length(poly))))
    g <- tryCatch(popgraph(to_mv(y), groups = as.factor(y$strata)), error = function(e) NULL)
    if (is.null(g)) return(NULL)
    xx <- xg(g); ib <- tryCatch(ibgd(g, xx, mode = "dcGD", gamma = GAMMA), error = function(e) NULL)
    t_s <- tryCatch(source_sink_test(g, xx, GAMMA, nperm = 999L), error = function(e) NULL)
    data.frame(cz, draw = d, n_edges = ecount(g), mean_deg = mean(degree(g)), n_comp = components(g)$no,
               dR2 = if (is.null(ib)) NA else unname(ib$statistic), ratio = if (is.null(ib)) NA else ib$estimate[["slope ratio"]],
               p_S = if (is.null(t_s)) NA else t_s$p.value, r_S = if (is.null(t_s)) NA else unname(t_s$statistic),
               deg_share = if (is.null(t_s)) NA else attr(t_s$scores, "degree_share"))
  }))
}
if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  cal <- bind_rows(mclapply(seq_len(nrow(cens)), function(i) tryCatch(one_cal(i), error = function(e) NULL),
                            mc.cores = CFG$cores, mc.preschedule = FALSE))
  save(cal, n_axis, dR2_obs, file = OUT)
  cat(sprintf("wrote %s: %d graphs in %.1f min\n", OUT, nrow(cal), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
