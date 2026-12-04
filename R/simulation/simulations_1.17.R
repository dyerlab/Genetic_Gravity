# 100-Lineage, 4,000-Generation Driver for gstudio 1.17.0
# Load local uninstalled gstudio 1.17.0 cleanly without touching installed 1.16.1
suppressPackageStartupMessages({
  library(pkgload)
  library(dplyr)
  library(tibble)
})

gstudio_dev_path <- "/path/to/gstudio" # update to local gstudio 1.17.0 checkout
pkgload::load_all(gstudio_dev_path, quiet = TRUE)

# Optional: load diveRsity only when running divMigrate comparisons
has_diversiry <- requireNamespace("diveRsity", quietly = TRUE)

# ---------------------------------------------------------------------------
# 1. Configuration & Scenarios
# ---------------------------------------------------------------------------
cfg <- list(
  n_lineages      = 100L,
  n_demes         = 25L,
  n_diploids      = 100L,
  n_loci          = 20L,
  burnin_gens     = 2000L,
  max_gen         = 4000L,
  save_every      = 5L,
  test_every      = 50L,       # run heavier tests/divMigrate on a consistent cadence
  gamma_dir       = 0.5,       # degree-neutral bandwidth for directional inference
  gamma_net       = 1.0,       # local-mean bandwidth for network weight
  horizon_loci    = 4.5,       # informative horizon heuristic (mean polymorphic loci/deme)
  chaos_streak    = 3L,        # consecutive chaotic/degenerate test censuses to stop branch
  seed_base       = 20261204L,
  out_dir         = "sim_100lineages_4000gen"
)

dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$out_dir, "burnin_2000"), recursive = TRUE, showWarnings = FALSE)

# Helper to build 1D stepping-stone migration matrices (forward = i -> i+1)
make_stepping_stone_m <- function(K, m_fwd, m_rev) {
  mat <- matrix(0, nrow = K, ncol = K)
  for (i in seq_len(K - 1L)) {
    mat[i, i + 1L] <- m_fwd
    mat[i + 1L, i] <- m_rev
  }
  mat
}

scenarios <- list(
  Symmetric      = make_stepping_stone_m(cfg$n_demes, 0.0250, 0.0250),
  Redistributed  = make_stepping_stone_m(cfg$n_demes, 0.0400, 0.0100),
  Obstructed     = make_stepping_stone_m(cfg$n_demes, 0.0250, 0.0100),
  sym_mid        = make_stepping_stone_m(cfg$n_demes, 0.0100, 0.0100),
  sym_low        = make_stepping_stone_m(cfg$n_demes, 0.0050, 0.0050),
  sym_verylow    = make_stepping_stone_m(cfg$n_demes, 0.0025, 0.0025)
)

# ---------------------------------------------------------------------------
# 2. On-the-fly Census Summary Hook (no per-census disk bloat)
# ---------------------------------------------------------------------------
make_census_hook <- function(gamma_dir = 0.5, gamma_net = 1.0) {
  function(x, generation) {
    # Fast lightweight graph & diversity summary at each census
    pg <- tryCatch(
      population_graph(x, stratum = "Stratum"),
      error = function(e) NULL
    )
    if (is.null(pg)) {
      return(tibble(
        generation = generation,
        pg_ok = FALSE,
        n_components = NA_integer_,
        n_edges = NA_integer_,
        mean_abs_delta = NA_real_,
        mean_s_dir = NA_real_,
        mean_s_net = NA_real_,
        degree_share_dir = NA_real_
      ))
    }

    gf_dir <- tryCatch(gravity_field(pg, gamma = gamma_dir), error = function(e) NULL)
    gf_net <- tryCatch(gravity_field(pg, gamma = gamma_net), error = function(e) NULL)

    n_comp <- tryCatch(igraph::components(pg)$no, error = function(e) NA_integer_)
    n_edge <- tryCatch(igraph::ecount(pg), error = function(e) NA_integer_)

    tibble(
      generation       = generation,
      pg_ok            = TRUE,
      n_components     = n_comp,
      n_edges          = n_edge,
      mean_abs_delta   = if (!is.null(gf_dir)) mean(abs(gf_dir$edges$delta), na.rm = TRUE) else NA_real_,
      mean_s_dir       = if (!is.null(gf_dir)) mean(gf_dir$nodes$S, na.rm = TRUE) else NA_real_,
      mean_s_net       = if (!is.null(gf_net)) mean(gf_net$nodes$S, na.rm = TRUE) else NA_real_,
      degree_share_dir = if (!is.null(gf_dir)) gf_dir$degree_share %||% NA_real_ else NA_real_
    )
  }
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---------------------------------------------------------------------------
# 3. Chaos / Degeneracy Evaluators (Graph/Gravity & divMigrate)
# ---------------------------------------------------------------------------
eval_graph_chaos <- function(pg, gf) {
  if (is.null(pg) || is.null(gf)) return("pg_or_gravity_failed")
  if (igraph::ecount(pg) < 1L) return("empty_edge_set")
  if (any(!is.finite(gf$nodes$S)) || any(!is.finite(gf$edges$delta))) {
    return("non_finite_gravity")
  }
  NULL
}

eval_divmigrate_chaos <- function(dm_res) {
  if (is.null(dm_res)) return("divmigrate_error")
  # Extract relative migration matrix if present
  mat <- if (is.matrix(dm_res)) dm_res else if (is.list(dm_res) && !is.null(dm_res$relMig)) dm_res$relMig else NULL
  if (is.null(mat)) return("divmigrate_missing_matrix")
  off_diag <- mat[row(mat) != col(mat)]
  if (length(off_diag) == 0L || any(!is.finite(off_diag)) || any(is.infinite(off_diag)) || any(off_diag < 0)) {
    return("divmigrate_na_inf_or_neg")
  }
  NULL
}

# ---------------------------------------------------------------------------
# 4. Run Burn-in (1..2000) for All 100 Lineages & Save Gen-2000 Snapshots
# ---------------------------------------------------------------------------
burnin_m <- make_stepping_stone_m(cfg$n_demes, 0.025, 0.025)
burnin_logs <- vector("list", cfg$n_lineages)

for (lin in seq_len(cfg$n_lineages)) {
  set.seed(cfg$seed_base + lin * 1000L)

  pop0 <- make_populations(
    n_demes    = cfg$n_demes,
    n_ind      = cfg$n_diploids,
    n_loci     = cfg$n_loci,
    ploidy     = 2L,
    engine     = "matrix"
  )

  sim_bi <- simulate_pop(
    x              = pop0,
    migration      = burnin_m,
    generations    = cfg$burnin_gens,
    mating         = "wright_fisher",
    migration_model = "parental",
    engine         = "matrix",
    census_every   = cfg$save_every,
    on_census      = make_census_hook(cfg$gamma_dir, cfg$gamma_net)
  )

  snap_path <- file.path(cfg$out_dir, "burnin_2000", sprintf("lineage_%03d_gen2000.rds", lin))
  saveRDS(sim_bi, snap_path)

  cens_df <- attr(sim_bi, "census")
  if (!is.null(cens_df)) {
    cens_df$lineage <- lin
    burnin_logs[[lin]] <- cens_df
  }
}

saveRDS(dplyr::bind_rows(burnin_logs), file.path(cfg$out_dir, "burnin_census_summary.rds"))

# ---------------------------------------------------------------------------
# 5. Forward Branching (Gen 2001..4000) with Early "Chaotic" Termination
# ---------------------------------------------------------------------------
run_forward_branch <- function(lin, scen_name, m_mat, cfg, has_diversiry) {
  snap_path <- file.path(cfg$out_dir, "burnin_2000", sprintf("lineage_%03d_gen2000.rds", lin))
  state_2000 <- readRDS(snap_path)

  n_fwd_gens <- cfg$max_gen - cfg$burnin_gens
  scen_idx   <- match(scen_name, names(scenarios))
  set.seed(cfg$seed_base + lin * 1000L + scen_idx * 100L)

  # Step forward in blocks of `test_every` generations so we can inspect
  # chaos across BOTH population_graph/gravity and divMigrate and stop early.
  n_blocks <- n_fwd_gens %/% cfg$test_every
  curr_state <- state_2000
  curr_gen   <- cfg$burnin_gens

  chaos_streak_pg <- 0L
  chaos_streak_dm <- 0L
  stop_gen        <- cfg$max_gen
  stop_reason     <- "reached_max_gen"

  test_rows    <- list()
  census_rows  <- list()

  for (blk in seq_len(n_blocks)) {
    sim_blk <- simulate_pop(
      x               = curr_state,
      migration       = m_mat,
      generations     = cfg$test_every,
      mating          = "wright_fisher",
      migration_model = "parental",
      engine          = "matrix",
      census_every    = cfg$save_every,
      on_census       = make_census_hook(cfg$gamma_dir, cfg$gamma_net)
    )

    curr_gen   <- curr_gen + cfg$test_every
    curr_state <- sim_blk

    c_df <- attr(sim_blk, "census")
    if (!is.null(c_df)) {
      c_df$generation <- c_df$generation + (curr_gen - cfg$test_every)
      c_df$lineage    <- lin
      c_df$scenario   <- scen_name
      census_rows[[blk]] <- c_df
    }

    # Evaluate Population Graph + genetic gravity at `curr_gen`
    pg <- tryCatch(population_graph(curr_state, stratum = "Stratum"), error = function(e) NULL)
    gf <- if (!is.null(pg)) tryCatch(gravity_field(pg, gamma = cfg$gamma_dir), error = function(e) NULL) else NULL
    pg_chaos <- eval_graph_chaos(pg, gf)

    if (!is.null(pg_chaos)) {
      chaos_streak_pg <- chaos_streak_pg + 1L
    } else {
      chaos_streak_pg <- 0L
    }

    # Evaluate divMigrate at `curr_gen` (if available)
    dm_chaos <- NULL
    if (has_diversiry) {
      dm_res <- tryCatch(
        diveRsity::divMigrate(curr_state, boots = 0L, stat = "Nm", plot = FALSE, para = FALSE),
        error = function(e) NULL
      )
      dm_chaos <- eval_divmigrate_chaos(dm_res)
      if (!is.null(dm_chaos)) {
        chaos_streak_dm <- chaos_streak_dm + 1L
      } else {
        chaos_streak_dm <- 0L
      }
    }

    # Run asymmetry tests when PG/gravity is valid
    ss_p <- NA_real_
    ss_r <- NA_real_
    dibgd_dr2 <- NA_real_
    dibgd_ratio <- NA_real_

    if (is.null(pg_chaos)) {
      x_axis <- seq_len(cfg$n_demes)
      ss_out <- tryCatch(source_sink_test(gf, x = x_axis), error = function(e) NULL)
      if (!is.null(ss_out)) {
        ss_p <- ss_out$p.value %||% NA_real_
        ss_r <- ss_out$estimate %||% NA_real_
      }

      d_out <- tryCatch(ibgd(pg, mode = "dcGD", dx = outer(x_axis, x_axis, function(a, b) abs(a - b))), error = function(e) NULL)
      if (!is.null(d_out)) {
        dibgd_dr2   <- d_out$delta_r2 %||% NA_real_
        dibgd_ratio <- d_out$slope_ratio %||% NA_real_
      }
    }

    test_rows[[blk]] <- tibble(
      lineage      = lin,
      scenario     = scen_name,
      generation   = curr_gen,
      pg_chaos     = pg_chaos %||% "ok",
      dm_chaos     = dm_chaos %||% "ok",
      ss_rho       = ss_r,
      ss_p         = ss_p,
      dibgd_delta_r2 = dibgd_dr2,
      dibgd_ratio  = dibgd_ratio
    )

    # Terminate lineage early if either pipeline hits sustained chaos
    if (chaos_streak_pg >= cfg$chaos_streak) {
      stop_gen    <- curr_gen
      stop_reason <- paste0("chaos_popgraph_gravity:", pg_chaos)
      break
    }
    if (chaos_streak_dm >= cfg$chaos_streak) {
      stop_gen    <- curr_gen
      stop_reason <- paste0("chaos_divmigrate:", dm_chaos)
      break
    }
  }

  list(
    log = tibble(
      lineage     = lin,
      scenario    = scen_name,
      stop_gen    = stop_gen,
      stop_reason = stop_reason,
      n_blocks_completed = length(test_rows)
    ),
    census = dplyr::bind_rows(census_rows),
    tests  = dplyr::bind_rows(test_rows)
  )
}

# Execute across all 100 lineages and all scenarios
all_logs   <- list()
all_census <- list()
all_tests  <- list()
idx <- 1L

for (scen_name in names(scenarios)) {
  m_mat <- scenarios[[scen_name]]
  for (lin in seq_len(cfg$n_lineages)) {
    res <- run_forward_branch(lin, scen_name, m_mat, cfg, has_diversiry)
    all_logs[[idx]]   <- res$log
    all_census[[idx]] <- res$census
    all_tests[[idx]]  <- res$tests
    idx <- idx + 1L
  }
}

saveRDS(dplyr::bind_rows(all_logs),   file.path(cfg$out_dir, "lineage_termination_log.rds"))
saveRDS(dplyr::bind_rows(all_census), file.path(cfg$out_dir, "forward_census_summary.rds"))
saveRDS(dplyr::bind_rows(all_tests),  file.path(cfg$out_dir, "forward_asymmetry_tests.rds"))
