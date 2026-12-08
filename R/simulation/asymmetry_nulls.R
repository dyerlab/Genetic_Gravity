# R/simulation/asymmetry_nulls.R
#
# Two within-graph permutation nulls for the edge asymmetry Delta, kept here so
# that Supplement S5.4 (R/simulation/permutation_nulls_1170.R) can be rerun:
#
#   asymmetry_network()      rewiring null for the graph-level mean |Delta|
#   asymmetry_permutation()  label-permutation null, per edge
#
# Both were exported by gstudio 1.16.0-1.16.1 (never on CRAN) and removed in
# 1.17.0, because they are anti-conservative under symmetric migration: drift
# builds a spatially smooth node potential into Delta that no null exchangeable
# within one graph reproduces (Supplement S5.4).  The code is copied unchanged
# from gstudio (tag v1.16.1, 4b3413a; identical at 1.17.0 commit 2145013),
# except that it calls gstudio's internal graph_asymmetries(), the Delta
# computation behind gstudio's neighbourhood weights.  randomize_graph(),
# popgraph() and to_matrix() are exported by gstudio.
#
# Usage: library(gstudio); source("R/simulation/asymmetry_nulls.R")

graph_asymmetries <- gstudio:::graph_asymmetries

# Every node of 'graph' must be a level of 'groups'; otherwise resampled graphs
# can never be matched back to the observed edges.
.validate_asymmetry_groups <- function(graph, groups) {
  missing_nodes <- setdiff(igraph::V(graph)$name, unique(as.character(groups)))
  if (length(missing_nodes))
    stop("'groups' has no individuals for these graph nodes: ",
         paste(missing_nodes[seq_len(min(10, length(missing_nodes)))],
               collapse = ", "),
         if (length(missing_nodes) > 10) ", ..." else "",
         ". 'groups' must be the stratum variable used to build 'graph'.")
  invisible(TRUE)
}

asymmetry_network <- function(graph, nperm = 999,
                              rewire = c("degree", "full"), return_null = FALSE, ...) {

  rewire   <- match.arg(rewire)
  dname    <- deparse1(substitute(graph))
  g_obs    <- graph_asymmetries(graph)
  obs_stat <- mean(abs(igraph::E(g_obs)$delta))
  w        <- igraph::E(graph)$weight

  null <- numeric(nperm)
  for (p in seq_len(nperm)) {
    gr <- tryCatch(randomize_graph(graph, mode = rewire),
                   error = function(e) NULL)
    if (is.null(gr)) { null[p] <- NA_real_; next }

    if (is.null(igraph::V(gr)$name))
      igraph::V(gr)$name <- as.character(seq_len(igraph::vcount(gr)))

    ne <- igraph::ecount(gr)
    igraph::E(gr)$weight <- sample(w, size = ne, replace = (length(w) != ne))
    class(gr) <- c("popgraph", "igraph")

    # Rewiring (especially rewire = "full") can leave isolated nodes, for which
    # the bandwidth is undefined; record those graphs as NA rather than abort.
    null[p] <- tryCatch(mean(abs(igraph::E(graph_asymmetries(gr))$delta)),
                        error = function(e) NA_real_)
  }

  # Add-one (biased-up) permutation p-value; see asymmetry_permutation() and
  # Phipson & Smyth (2010, Stat. Appl. Genet. Mol. Biol. 9:Article39).
  B       <- sum(!is.na(null))
  if (B == 0)
    stop("None of the ", nperm, " rewired graphs yielded a valid asymmetry ",
         "statistic",
         if (rewire == "full") "; try rewire = \"degree\"" else "", ".")
  p_value <- (1 + sum(null >= obs_stat, na.rm = TRUE)) / (1 + B)

  out <- structure(list(
    statistic   = c(`mean |Delta|` = obs_stat),
    parameter   = c(edges = igraph::ecount(graph), nperm = B),
    p.value     = p_value,
    estimate    = c(`null mean |Delta|` = mean(null, na.rm = TRUE)),
    alternative = "greater",
    method      = sprintf("Graph-level asymmetry test (%s rewiring null)",
                          if (rewire == "degree") "degree-preserving" else "full"),
    data.name   = dname),
    class = "htest")
  if (return_null) out$null_distribution <- null[!is.na(null)]
  out
}

asymmetry_permutation <- function(graph, data, groups, nperm = 999, return_null = FALSE, ...) {

  .validate_asymmetry_groups(graph, groups)
  groups    <- factor(as.character(groups))
  g_obs     <- graph_asymmetries(graph)
  el        <- igraph::as_edgelist(g_obs, names = TRUE)
  delta_obs <- igraph::E(g_obs)$delta
  ne        <- nrow(el)

  dots <- list(...)
  if (!is.null(dots$alpha)) {
    warning("'alpha' is ignored: the fixed-topology test always uses alpha = 1 ",
            "so that every observed edge receives a permuted weight.")
    dots$alpha <- NULL
  }

  null <- matrix(NA_real_, nrow = ne, ncol = nperm)

  for (p in seq_len(nperm)) {
    perm_groups <- sample(groups)

    # alpha = 1 retains every pair, so the weighted adjacency is the full
    # conditional-distance matrix under the permuted labels.  A permutation
    # that fails leaves its column NA and is dropped from B below.
    delta_p <- tryCatch({
      g_full <- suppressWarnings(do.call(popgraph,
                                         c(list(data, perm_groups, alpha = 1), dots)))
      Wp     <- to_matrix(g_full, mode = "edge weight")

      g_null <- graph
      # Index the permuted distance matrix by the OBSERVED endpoint names so
      # the adjacency of 'graph' is preserved exactly.
      igraph::E(g_null)$weight <- Wp[el]

      igraph::E(graph_asymmetries(g_null))$delta
    }, error = function(e) NULL)

    if (!is.null(delta_p)) null[, p] <- delta_p
  }

  # With the topology fixed, each edge's null is centred on its topological
  # component (roughly 1/k_i - 1/k_j), not on zero, so deviations are measured
  # from the per-edge null mean.  Comparing raw |Delta| instead sends observed
  # values lying between zero and that centre to p ~ 1.
  centre    <- rowMeans(null, na.rm = TRUE)
  stat_obs  <- delta_obs - centre

  # Add-one (biased-up) permutation p-value:
  # (1 + #{|null - centre| >= |obs - centre|}) / (1 + B).
  # Including the observed configuration in the reference set keeps the estimator
  # valid and bounded away from zero, avoiding the anti-conservative bias of the
  # raw fraction (Phipson & Smyth 2010, Stat. Appl. Genet. Mol. Biol. 9:Article39).
  n_ge    <- rowSums(abs(null - centre) >= abs(stat_obs), na.rm = TRUE)
  B       <- rowSums(!is.na(null))
  p_value <- (1 + n_ge) / (1 + B)

  ret <- data.frame(
    from      = el[, 1],
    to        = el[, 2],
    delta     = delta_obs,
    statistic = stat_obs,
    p.value   = p_value,
    stringsAsFactors = FALSE
  )
  if (return_null)
    attr(ret, "null_distribution") <- null[, colSums(!is.na(null)) > 0, drop = FALSE]
  ret
}

