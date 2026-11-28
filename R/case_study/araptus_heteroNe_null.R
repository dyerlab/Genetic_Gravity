# R/case_study/araptus_heteroNe_null.R
# Symmetric design-matched nulls with and without diversity differences among sites
# (Supplemental S10.8, Table S21), for the central and northern Araptus components.
# Every null is gstudio::popgraph_null() with the settings of the default calibration
# (R/case_study/case_study_arapat_calibration.R): the component's own sites, sample sizes
# and loci; a Sinkhorn-balanced kernel exp(-|d_i - d_j|/s); 400 generations; mean Ne 100;
# migration tuned to the component's observed Gst; 999 data sets; seed 20261129.
#
#  equalNe    -- Ne = 100 at every site (the default, regenerated);
#  gradientNe -- Ne log-linear in distance from the refuge, slope chosen so that the
#                null slope of site Hs on d matches the observed slope
#                (gstudio::tune_Ne(profile = "gradient"));
#  siteNe     -- Ne fitted (damped) to each site's relative Hs
#                (gstudio::tune_Ne(profile = "site")).
# Relative Hs is matched: at mean Ne = 100 the equal-Ne null sits below the observed mean
# Hs (0.296 vs 0.337 in the central component).
#
# Output: data/derived/araptus_heteroNe_null.rda and the summaries printed below.
suppressPackageStartupMessages({ library(gstudio); library(igraph) })
stopifnot(packageVersion("gstudio") >= "1.16.0")
load("data/case_study_arapat.rda")
cores <- max(1L, parallel::detectCores() - 1L)
RNGkind("L'Ecuyer-CMRG")
NGEN <- 400L; NSIM <- 999L; SEED <- 20261129L

# One column of Table S21 from a popgraph_null() result
null_summary <- function(z) {
  nl <- z$null; o <- z$observed
  q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
  c(frag = mean(nl$n_comp > 1, na.rm = TRUE), cutoff = z$cutoff[["all"]], cutoff_conn = z$cutoff[["connected"]],
    fpr_rule = z$fpr_rule, dR2_obs = o[["dR2"]], p_dR2 = z$p.value[["dR2"]], rS_obs = o[["r_S"]], p_rS = z$p.value[["r_S"]],
    frac_rS_neg = mean(nl$r_S < 0, na.rm = TRUE), frac_ratio_lt1 = mean(nl$slope_ratio < 1, na.rm = TRUE),
    ds_obs = o[["degree_share"]], ds_med = median(nl$degree_share, na.rm = TRUE),
    ds_q05 = q(nl$degree_share, 0.05), ds_q95 = q(nl$degree_share, 0.95), ds_pct = z$structure[["degree_share"]],
    cSS0_obs = o[["cor_S_S0"]], cSS0_med = median(nl$cor_S_S0, na.rm = TRUE),
    cSS0_q05 = q(nl$cor_S_S0, 0.05), cSS0_q95 = q(nl$cor_S_S0, 0.95), cSS0_pct = z$structure[["cor_S_S0"]],
    vark_obs = o[["var_degree"]], vark_med = median(nl$var_degree, na.rm = TRUE), vark_pct = z$structure[["var_degree"]],
    mmk_obs = o[["max_mean_degree"]], mmk_pct = z$structure[["max_mean_degree"]],
    hs_r = cor(z$strata$hs_observed, z$strata$hs_null), m = z$tuning[["m"]],
    gst_target = z$tuning[["gst_target"]], gst_null = z$tuning[["gst_null"]], hs_null = z$tuning[["hs_null"]])
}

run_component <- function(h) {
  sub <- results[[h]]$graph; nm <- V(sub)$name
  dd  <- droplevels(peninsula[peninsula$Population %in% nm, ])
  dk  <- d[nm]; sep <- abs(outer(dk, dk, "-")); fwd <- outer(dk, dk, function(di, dj) dj > di)
  set.seed(SEED); t_g <- system.time(tg <- tune_Ne(dd, axis = dk, profile = "gradient", ngen = NGEN))[["elapsed"]]
  set.seed(SEED); t_s <- system.time(ts <- tune_Ne(dd, axis = dk, profile = "site", ngen = NGEN))[["elapsed"]]
  cat(sprintf("%s: tuning gradient %.0f s, per-site %.0f s\n", h, t_g, t_s))
  nes <- list(equalNe = 100L, gradientNe = tg, siteNe = ts)
  nulls <- lapply(nes, function(ne) { set.seed(SEED)
    popgraph_null(dd, axis = dk, distance = sep, forward = fwd, graph = sub, Ne = ne, ngen = NGEN,
                  nsim = NSIM, cores = cores) })
  site <- data.frame(site = nulls$equalNe$strata$Stratum, d_km = round(dk[nulls$equalNe$strata$Stratum]),
                     n = nulls$equalNe$strata$n, Ne_gradient = nulls$gradientNe$strata$Ne, Ne_site = nulls$siteNe$strata$Ne,
                     Hs_obs = nulls$equalNe$strata$hs_observed, Hs_null_equal = nulls$equalNe$strata$hs_null,
                     Hs_null_gradient = nulls$gradientNe$strata$hs_null, Hs_null_site = nulls$siteNe$strata$hs_null)
  site <- site[order(site$d_km), ]; rownames(site) <- NULL
  hs_fit <- sapply(c(equalNe = "Hs_null_equal", gradientNe = "Hs_null_gradient", siteNe = "Hs_null_site"), function(v)
    c(pearson = cor(site$Hs_obs, site[[v]]), spearman = cor(site$Hs_obs, site[[v]], method = "spearman"),
      slope = unname(coef(lm(site[[v]] ~ site$d_km))[2])))
  list(gradient = tg, site_tune = ts, site = site, hs_fit = hs_fit, nulls = nulls,
       slope_obs = unname(coef(lm(site$Hs_obs ~ site$d_km))[2]),
       summary = do.call(rbind, lapply(nulls, null_summary)), times = c(tune_gradient = t_g, tune_site = t_s))
}

out <- lapply(c(South = "South", North = "North"), run_component)
options(width = 220)
for (h in names(out)) {
  o <- out[[h]]
  cat("\n=====", h, "=====\n")
  print(o$gradient); cat("\n"); print(o$site_tune)
  cat("\n"); print(o$site, digits = 3); cat("observed Hs~d slope", signif(o$slope_obs, 3), "\n"); print(round(o$hs_fit, 5))
  print(t(round(o$summary, 4)))
}
save(out, file = "data/derived/araptus_heteroNe_null.rda")
