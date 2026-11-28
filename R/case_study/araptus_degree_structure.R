# R/case_study/araptus_degree_structure.R
# Degree structure of the Araptus components (Supplemental S10.8): per-site degree,
# strength, Hs and scores with their rank correlations, and the central component's
# observed degree statistics (degree share, cor(S, S0), variance and max/mean of degree)
# against the default design-matched null of R/case_study/case_study_arapat_calibration.R
# (gstudio::popgraph_null(): Ne = 100, 400 generations, 999 data sets, seed 20261129),
# which records them for every null graph.
# Needs data/case_study_arapat_calibration.rda and data/derived/araptus_locus_jackknife.rda.
suppressPackageStartupMessages({ library(gstudio); library(igraph) })
stopifnot(packageVersion("gstudio") >= "1.16.0")
load("data/case_study_arapat.rda")
load("data/derived/araptus_locus_jackknife.rda")      # info: per-site Hs (Table B1a/b)

## 1-3. Per-site table and correlations ----------------------------------------------------------
site_table <- function(h) {
  sub <- results[[h]]$graph; sc <- source_sink_scores(sub, 0.5)
  tb <- data.frame(site = sc$Stratum, d_km = round(d[sc$Stratum]), k = sc$degree,
                   s = strength(sub)[sc$Stratum], Hs = info[[h]]$sites$Hs_mean[match(sc$Stratum, info[[h]]$sites$site)],
                   n = info[[h]]$sites$n[match(sc$Stratum, info[[h]]$sites$site)],
                   S = sc$S, S0 = sc$S0, inv_k = -1 / sc$degree, balance = sc$balance)
  tb <- tb[order(tb$d_km), ]; rownames(tb) <- NULL; tb
}
sp <- function(a, b) { ct <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE)); c(rho = unname(ct$estimate), p = ct$p.value) }
tabs <- lapply(c(South = "South", North = "North"), site_table)
cors <- do.call(rbind, lapply(names(tabs), function(h) { t <- tabs[[h]]
  rbind(data.frame(component = h, pair = "k ~ d", t(sp(t$k, t$d_km))),
        data.frame(component = h, pair = "k ~ Hs", t(sp(t$k, t$Hs))),
        data.frame(component = h, pair = "S ~ S0", t(sp(t$S, t$S0))),
        data.frame(component = h, pair = "S ~ Hs", t(sp(t$S, t$Hs))),
        data.frame(component = h, pair = "s ~ Hs", t(sp(t$s, t$Hs))),
        data.frame(component = h, pair = "Hs ~ d", t(sp(t$Hs, t$d_km)))) }))
rank_info <- lapply(tabs, function(t) { o <- t[order(-t$S), ]
  list(sources = head(o[, c("site", "k", "S")], 3), sinks = tail(o[, c("site", "k", "S")], 3),
       k_rank_desc = setNames(rank(-t$k, ties.method = "min"), t$site)) })

## 4. Central null comparison (default design-matched null) -------------------------------------
load("data/case_study_arapat_calibration.rda")    # cal$default
null_eq <- cal$default
eq_summary <- with(null_eq, c(
  n_valid = sum(!is.na(null$dR2)), frag = mean(null$n_comp > 1, na.rm = TRUE),
  ds_obs = observed[["degree_share"]], ds_med = median(null$degree_share, na.rm = TRUE), ds_pct = structure[["degree_share"]],
  cSS0_obs = observed[["cor_S_S0"]], cSS0_med = median(null$cor_S_S0, na.rm = TRUE), cSS0_pct = structure[["cor_S_S0"]],
  vark_obs = observed[["var_degree"]], vark_med = median(null$var_degree, na.rm = TRUE), vark_pct = structure[["var_degree"]],
  vark_exceeded = mean(null$var_degree < observed[["var_degree"]], na.rm = TRUE),
  mmk_obs = observed[["max_mean_degree"]], mmk_med = median(null$max_mean_degree, na.rm = TRUE),
  mmk_pct = structure[["max_mean_degree"]]))

options(width = 200)
for (h in names(tabs)) { cat("\n==", h, "==\n"); print(tabs[[h]], digits = 3) }
cat("\n"); print(cors, digits = 3)
for (h in names(rank_info)) { cat("\n--", h, "sources / sinks (k rank among sites, 1 = highest) --\n")
  r <- rank_info[[h]]; print(cbind(r$sources, k_rank = r$k_rank_desc[r$sources$site]), digits = 3)
  print(cbind(r$sinks, k_rank = r$k_rank_desc[r$sinks$site]), digits = 3) }
cat("\n-- central, default design-matched null --\n"); print(round(eq_summary, 4))
save(tabs, cors, rank_info, eq_summary, file = "data/derived/araptus_degree_structure.rda")
