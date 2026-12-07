# R/simulation/bandwidth_kernels_1170.R
#
# Supplement S8.1: the fixed-global and perplexity kernels on the 100-lineage run
# (local/s8_kernels_instructions.md), with the same censuses, snapshots and test seeds as the
# gamma sweep (R/simulation/bandwidth_sweep_1170.R), so the null draws match it exactly.
#   fixed       one bandwidth for every node, b = mean retained edge weight of the census's
#               graph: neighbourhood_weights(g, bandwidth = mean(E(g)$weight))
#   perplexity  SNE calibration: neighbourhood_weights(g, perplexity = 4) (gstudio default;
#               the target is capped below each node's degree); failures recorded two ways:
#               errors (failed = TRUE) and perp_miss, the number of nodes (degree >= 2) whose
#               achieved perplexity misses the target by > 1e-3 (the bisection stops silently)
# Each kernel's weight matrix W is passed to source_sink_test(weights = W) and
# gravity_edges(weights = W). ibgd() has no weights argument, so dcgd_w() below reproduces the
# ibgd(mode = "dcGD") path with W; check_dcgd() verifies it against ibgd(gamma = 0.5) with
# W = neighbourhood_weights(g, 0.5) on 20 censuses (max abs difference must be < 1e-10).
# asymmetric_weights() does not return the per-node sigma, so the implied bandwidths are not
# recorded.
#
# Run from the repository root (resumable; each lineage cached):
#   Rscript R/simulation/bandwidth_kernels_1170.R
# Output: data/derived/lineages_1170/bandwidth_kernels.rda (`kern`, one row per census x
#   kernel; `check`, the dcGD helper check; `meta`); cache in
#   data/derived/lineages_1170/bandwidth_kernels_cache/

source("R/simulation/bandwidth_sweep_1170.R")             # helpers, want(), MRATE, RATES, gstudio 1.17 (main guarded)
KCACHE <- file.path(CFG$out, "bandwidth_kernels_cache"); dir.create(KCACHE, showWarnings = FALSE)

## ---- dcGD comparison with a supplied weight matrix (the ibgd(mode = "dcGD") path) ---------------
dcgd_w <- function(graph, x, W) {
  nodes <- igraph::V(graph)$name
  W <- W[nodes, nodes, drop = FALSE]
  xv <- x[nodes]; X <- abs(outer(xv, xv, "-")); Fw <- outer(xv, xv, function(a, b) b > a)
  C <- igraph::distances(graph, v = nodes, to = nodes, weights = igraph::E(graph)$weight)
  ok <- upper.tri(C) & is.finite(C); r_obs <- stats::cor(C[ok], X[ok])
  el <- igraph::as_edgelist(graph, names = TRUE); e <- igraph::E(graph)$weight
  wa <- W[el]; wt <- W[el[, 2:1, drop = FALSE]]
  fr <- ifelse(wa + wt > 0, wa / (wa + wt), 0.5)
  dg <- igraph::graph_from_data_frame(data.frame(from = c(el[, 1], el[, 2]), to = c(el[, 2], el[, 1]), weight = c(e * fr, e * (1 - fr))),
                                      directed = TRUE, vertices = data.frame(name = nodes))
  P <- igraph::distances(dg, v = nodes, to = nodes, mode = "out")
  ok_o <- row(P) != col(P) & is.finite(P) & (Fw | t(Fw))
  d_o <- data.frame(p = P[ok_o], X = X[ok_o], rev = as.numeric(!Fw[ok_o]))
  fit <- stats::lm(p ~ X + X:rev, d_o); cf <- stats::coef(fit)
  b_fwd <- unname(cf["X"]); b_rev <- unname(cf["X"] + cf["X:rev"])
  c(`R2 cGD` = r_obs^2, `adj R2 dcGD` = summary(fit)$adj.r.squared, `slope ratio` = b_fwd / b_rev)
}
check_dcgd <- function(n = 20L) {
  set.seed(20261211L); lins <- sample(CFG$lineages, n, replace = TRUE)
  bind_rows(lapply(lins, function(l) {
    P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", l)))$pops; nm <- sample(names(P), 1)
    g <- tryCatch(suppressWarnings(population_graph(P[[nm]])), error = function(e) NULL); if (is.null(g) || ecount(g) == 0) return(NULL)
    xx <- setNames(as.numeric(sub("Pop", "", V(g)$name)), V(g)$name)
    a <- ibgd(g, xx, mode = "dcGD", gamma = 0.5)$estimate[c("R2 cGD", "adj R2 dcGD", "slope ratio")]
    b <- dcgd_w(g, xx, neighbourhood_weights(g, 0.5))
    data.frame(lineage = l, census = nm, max_abs_diff = max(abs(a - b)))
  }))
}

## ---- one census, both kernels --------------------------------------------------------------------
kern_census <- function(x, lin, scen, gen) {
  g <- tryCatch(suppressWarnings(population_graph(x)), error = function(e) NULL)
  if (is.null(g) || ecount(g) == 0L) return(data.frame(lineage = lin, sample = scen, generation = gen, kernel = NA, failed = TRUE, err = "no graph"))
  xx <- setNames(as.numeric(sub("Pop", "", V(g)$name)), V(g)$name)
  mr <- if (scen == "Burn-in") c(CFG$m_burn, CFG$m_burn) else unlist(MRATE[MRATE$scenario == scen, c("m_fwd", "m_rev")])
  T0 <- true_T(mr[1], mr[2]); TrT <- t(T0 / max(T0[OFF]))
  seed <- CFG$seed_base + 7919L * lin + 101L * (match(scen, c("Burn-in", RATES)) - 1L) + gen   # as the sweep
  d05 <- gravity_edges(g, 0.5, xx)$Delta
  bbar <- mean(E(g)$weight)
  KW <- list(fixed = function() neighbourhood_weights(g, bandwidth = bbar),
             perplexity = function() neighbourhood_weights(g, perplexity = 4))
  rows <- lapply(names(KW), function(k) tryCatch({
    W <- KW[[k]]()
    perp_miss <- NA_integer_
    if (k == "perplexity") {                                       # bisection never errors: check convergence per node
      deg <- igraph::degree(g)[rownames(W)]
      ach <- apply(W, 1, function(w) { w <- w[!is.na(w) & w > 0]; if (length(w) < 2) NA else 2^(-sum(w * log2(w))) })
      tgt <- pmin(4, deg - 1e-5)
      perp_miss <- sum(deg >= 2 & abs(ach - tgt) > 1e-3, na.rm = TRUE)
    }
    set.seed(seed); tst <- source_sink_test(g, xx, weights = W, nperm = 999L)
    sc <- tst$scores; S <- signif(sc$S, 12); ed <- gravity_edges(g, x = xx, weights = W)
    ib <- tryCatch(dcgd_w(g, xx, W), error = function(e) NULL)
    Wf <- matrix(0, CFG$K, CFG$K, dimnames = list(POP_NAMES, POP_NAMES)); Wf[rownames(W), colnames(W)] <- W; diag(Wf) <- NA
    fw <- Wf[cbind(I1 + 1L, I1)]; rv <- Wf[cbind(I1, I1 + 1L)]; ret <- fw > 0 & rv > 0
    data.frame(kernel = k, bandwidth = if (k == "fixed") bbar else NA_real_, r_S = unname(tst$statistic), p = tst$p.value,
               cor_Sk = suppressWarnings(cor(S, sc$degree, method = "spearman")),
               cor_SS0 = attr(sc, "cor_S_S0"), degree_share = attr(sc, "degree_share"),
               dbar = mean(ed$Delta), mean_abs_delta = mean(abs(ed$Delta)),
               sign_agree05 = mean(sign(ed$Delta) == sign(d05)),
               rho_d05 = suppressWarnings(cor(ed$Delta, d05, method = "spearman")),
               r2_cgd = if (is.null(ib)) NA else ib[["R2 cGD"]], r2_dcgd = if (is.null(ib)) NA else ib[["adj R2 dcGD"]],
               dR2 = if (is.null(ib)) NA else ib[["adj R2 dcGD"]] - ib[["R2 cGD"]], rel_fwd = if (is.null(ib)) NA else ib[["slope ratio"]],
               w_rho_tr = suppressWarnings(cor((Wf / max(Wf[OFF], na.rm = TRUE))[OFF], TrT[OFF], method = "spearman")),
               w_fwd_gt = if (any(ret)) mean(fw[ret] > rv[ret]) else NA, perp_miss = perp_miss, failed = FALSE)
  }, error = function(e) data.frame(kernel = k, failed = TRUE, err = conditionMessage(e))))
  bind_rows(rows) |> mutate(lineage = lin, sample = scen, generation = gen, edges = ecount(g), n_comp = components(g)$no)
}
run_kern_lineage <- function(lin) {
  f <- file.path(KCACHE, sprintf("lineage_%03d.rds", lin)); if (file.exists(f)) return(readRDS(f))
  P <- readRDS(file.path(SNAP, sprintf("lineage_%03d.rds", lin)))$pops
  key <- do.call(rbind, strsplit(names(P), "|", fixed = TRUE))
  out <- list()
  for (i in seq_along(P)) { scen <- key[i, 1]; gen <- as.integer(key[i, 2])
    if (want(scen, gen)) out[[length(out) + 1L]] <- kern_census(P[[i]], lin, scen, gen) }
  r <- bind_rows(out); saveRDS(r, f); r
}

if (sys.nframe() == 0L) {
  check <- check_dcgd()
  cat(sprintf("dcGD helper check: %d censuses, max abs difference %.3g\n", nrow(check), max(check$max_abs_diff)))
  if (!nzchar(Sys.getenv("CHECK_ONLY"))) {
    stopifnot(max(check$max_abs_diff) < 1e-10)
    t0 <- Sys.time()
    res <- mclapply(CFG$lineages, function(l) {
      r <- try(run_kern_lineage(l))
      cat(sprintf("[%s] lineage %d %s\n", format(Sys.time(), "%H:%M:%S"), l, if (inherits(r, "try-error")) paste("FAILED:", r) else "ok"))
      r }, mc.cores = CFG$cores, mc.preschedule = FALSE)
    bad <- vapply(res, inherits, NA, "try-error")
    kern <- bind_rows(res[!bad])
    meta <- list(date = as.character(Sys.Date()), gstudio = as.character(packageVersion("gstudio")), failed_lineages = CFG$lineages[bad],
                 wall_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
    save(kern, check, meta, file = file.path(CFG$out, "bandwidth_kernels.rda"))
    cat(sprintf("wrote bandwidth_kernels.rda: %d rows, %.1f min, gstudio %s\n", nrow(kern), meta$wall_min, meta$gstudio))
  }
}
