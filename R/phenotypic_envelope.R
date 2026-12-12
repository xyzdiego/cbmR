# Internal helpers for grid sweeps and phase-plane regimes ----

.check_grid_threads <- function(n_threads) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L ||
      !is.finite(n_threads) || n_threads < 1L) {
    stop("`n_threads` must be a positive finite integer.", call. = FALSE)
  }
  as.integer(n_threads)
}

.check_grid_count <- function(val, arg_name) {
  if (!is.numeric(val) || length(val) != 1L ||
      !is.finite(val) || val < 2L) {
    stop(
      sprintf("`%s` must be a finite integer >= 2.", arg_name),
      call. = FALSE
    )
  }
  as.integer(val)
}

.check_flux_range <- function(rng, arg_name) {
  if (!is.numeric(rng) || length(rng) != 2L ||
      any(!is.finite(rng)) || rng[[1L]] > rng[[2L]]) {
    stop(
      sprintf(
        "`%s` must be a length-2 finite numeric vector with min <= max.",
        arg_name
      ),
      call. = FALSE
    )
  }
  as.numeric(rng)
}

.single_rxn_range <- function(model, rxn_idx) {
  c_unit <- numeric(ncol(model$S))
  c_unit[[rxn_idx]] <- 1.0
  sol_min <- cpp_solve_fba(model$S, model$lb, model$ub, c_unit, FALSE)
  sol_max <- cpp_solve_fba(model$S, model$lb, model$ub, c_unit, TRUE)
  v_min <- if (identical(sol_min$status, "Optimal")) {
    as.numeric(sol_min$obj_val)
  } else {
    NA_real_
  }
  v_max <- if (identical(sol_max$status, "Optimal")) {
    as.numeric(sol_max$obj_val)
  } else {
    NA_real_
  }
  c(v_min, v_max)
}

.assign_phpp_regimes <- function(sp1, sp2, status, tol = 1e-3) {
  n <- length(status)
  regime <- integer(n)
  ok_idx <- which(
    status == "Optimal" & is.finite(sp1) & is.finite(sp2)
  )
  if (length(ok_idx) == 0L) {
    return(regime)
  }

  # Order feasible cells canonically so regime assignment is invariant to
  # input row ordering, then merge shadow-price pairs within `tol`.
  ord <- ok_idx[order(sp1[ok_idx], sp2[ok_idx])]
  rep_sp1 <- numeric(0)
  rep_sp2 <- numeric(0)
  raw_id <- integer(length(ord))

  for (k in seq_along(ord)) {
    i <- ord[[k]]
    if (length(rep_sp1) == 0L) {
      rep_sp1 <- sp1[[i]]
      rep_sp2 <- sp2[[i]]
      raw_id[[k]] <- 1L
      next
    }
    dists <- pmax(abs(sp1[[i]] - rep_sp1), abs(sp2[[i]] - rep_sp2))
    best <- which.min(dists)
    if (dists[[best]] <= tol) {
      raw_id[[k]] <- as.integer(best)
    } else {
      rep_sp1 <- c(rep_sp1, sp1[[i]])
      rep_sp2 <- c(rep_sp2, sp2[[i]])
      raw_id[[k]] <- as.integer(length(rep_sp1))
    }
  }

  # Relabel regimes by descending cell count (ties broken by canonical order).
  counts <- tabulate(raw_id, nbins = length(rep_sp1))
  rank_ord <- order(-counts, rep_sp1, rep_sp2)
  remap <- integer(length(rep_sp1))
  remap[rank_ord] <- seq_along(rank_ord)
  regime[ord] <- as.integer(remap[raw_id])
  regime
}

# 1D production envelope analysis ----

#' Compute a 1D Phenotypic Production Envelope
#'
#' Evaluates the minimum and maximum achievable flux of `target_rxn` across
#' `n_points` evenly spaced values of `primary_rxn` (defaulting to the active
#' biomass objective reaction), computes theoretical yields, and classifies
#' growth coupling.
#'
#' @param model A `MetabolicModel` instance.
#' @param target_rxn Character ID or 1-based index of the target product
#'   reaction.
#' @param primary_rxn Optional character ID or 1-based index of the primary
#'   axis reaction (defaults to the active objective reaction where `c != 0`).
#' @param n_points Number of grid points along the feasible range of
#'   `primary_rxn` (default `25L`).
#' @param n_threads Number of OpenMP threads (default `2L`).
#' @return A `data.frame` with columns `primary_flux`, `min_flux`, `max_flux`,
#'   `yield`, `status`, and `coupling` (`"growth_coupled"`, `"potential"`, or
#'   `"blocked"`). Attributes `"primary_rxn"`, `"target_rxn"`, and `"coupling"`
#'   store metadata for plotting.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' env <- production_envelope(
#'   mod, target_rxn = "EX_ac_e", n_points = 10L, n_threads = 1L
#' )
#' head(env)
production_envelope <- function(model,
                                target_rxn,
                                primary_rxn = NULL,
                                n_points = 25L,
                                n_threads = 2L) {
  check_model(model)
  n_pts <- .check_grid_count(n_points, "n_points")
  nt <- .check_grid_threads(n_threads)

  targ_idx <- resolve_rxn_idx(model, target_rxn)
  if (length(targ_idx) != 1L) {
    stop("`target_rxn` must identify a single reaction.", call. = FALSE)
  }

  if (is.null(primary_rxn)) {
    obj_idx <- which(abs(model$c) > 0.0)
    if (length(obj_idx) == 0L) {
      stop(
        "Model has no active objective reaction; specify `primary_rxn`.",
        call. = FALSE
      )
    }
    prim_idx <- obj_idx[which.max(abs(model$c[obj_idx]))]
  } else {
    prim_idx <- resolve_rxn_idx(model, primary_rxn)
    if (length(prim_idx) != 1L) {
      stop("`primary_rxn` must identify a single reaction.", call. = FALSE)
    }
  }

  rng_prim <- .single_rxn_range(model, prim_idx)
  v_min <- rng_prim[[1L]]
  v_max <- rng_prim[[2L]]
  if (!is.finite(v_min) || !is.finite(v_max)) {
    stop(
      "Primary reaction has an unbounded or infeasible FVA range.",
      call. = FALSE
    )
  }

  prim_grid <- seq(v_min, v_max, length.out = n_pts)
  pert_cols <- matrix(as.integer(prim_idx - 1L), nrow = n_pts, ncol = 1L)
  grid_lb <- matrix(prim_grid, nrow = n_pts, ncol = 1L)
  grid_ub <- matrix(prim_grid, nrow = n_pts, ncol = 1L)

  # Relax boundary endpoints slightly to avoid numerical infeasibility at FVA
  # extremes (e.g., exact maximum biomass).
  eps_end <- 1e-9 * max(1.0, abs(v_max - v_min))
  grid_lb[1L, 1L] <- max(model$lb[[prim_idx]], v_min - eps_end)
  grid_ub[1L, 1L] <- min(model$ub[[prim_idx]], v_min + eps_end)
  grid_lb[n_pts, 1L] <- max(model$lb[[prim_idx]], v_max - eps_end)
  grid_ub[n_pts, 1L] <- min(model$ub[[prim_idx]], v_max + eps_end)

  res <- cpp_batch_lp_grid(
    s_p = model$S@p,
    s_i = model$S@i,
    s_x = model$S@x,
    n_row = nrow(model$S),
    n_col = ncol(model$S),
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    maximize = TRUE,
    pert_cols = pert_cols,
    grid_lb = grid_lb,
    grid_ub = grid_ub,
    target_idx = as.integer(targ_idx - 1L),
    eval_range = TRUE,
    n_threads = nt
  )

  min_v <- as.numeric(res$min_flux)
  max_v <- as.numeric(res$max_flux)
  st_vec <- as.character(res$status)
  ok_idx <- which(
    st_vec == "Optimal" & is.finite(min_v) & is.finite(max_v)
  )

  has_pos_flux <- length(ok_idx) > 0L && any(max_v[ok_idx] > 1e-6)
  has_neg_flux <- length(ok_idx) > 0L && !has_pos_flux &&
    any(min_v[ok_idx] < -1e-6)

  yld_num <- if (has_neg_flux) abs(min_v) else max_v
  yld <- ifelse(
    abs(prim_grid) > 1e-9 & is.finite(yld_num),
    yld_num / abs(prim_grid),
    NA_real_
  )

  coupling_cls <- "blocked"
  if (length(ok_idx) > 0L) {
    opt_i <- if (identical(model$obj_sense, "min") && is.null(primary_rxn)) {
      ok_idx[which.min(prim_grid[ok_idx])]
    } else {
      ok_idx[which.max(prim_grid[ok_idx])]
    }
    if (has_pos_flux) {
      coupling_cls <- if (min_v[[opt_i]] > 1e-6) {
        "growth_coupled"
      } else {
        "potential"
      }
    } else if (has_neg_flux) {
      coupling_cls <- if (max_v[[opt_i]] < -1e-6) {
        "growth_coupled"
      } else {
        "potential"
      }
    }
  }

  prim_id <- model$rxn_ids[[prim_idx]]
  is_bio_prim <- grepl("biomass", prim_id, ignore.case = TRUE)

  out <- data.frame(
    primary_flux = prim_grid,
    min_flux = min_v,
    max_flux = max_v,
    yield = yld,
    status = st_vec,
    coupling = rep(coupling_cls, n_pts),
    stringsAsFactors = FALSE
  )
  attr(out, "primary_rxn") <- prim_id
  attr(out, "primary_is_biomass") <- is_bio_prim
  attr(out, "target_rxn") <- model$rxn_ids[[targ_idx]]
  attr(out, "coupling") <- coupling_cls
  out
}

# 2D phenotypic phase plane analysis (PhPP) ----

#' Compute a 2D Phenotypic Phase Plane (PhPP)
#'
#' Evaluates optimal objective flux and reaction shadow prices across a 2D
#' Cartesian grid of fixed fluxes for two exchange or control reactions
#' (`rxn1`, `rxn2`), grouping feasible cells with equivalent shadow prices
#' into metabolic regimes (`regime_id`).
#'
#' @details Feasible cells are sorted canonically and clustered when both
#'   shadow prices agree within `1e-3`, then numbered in descending order of
#'   cell count. Grid points falling directly on a facet boundary between two
#'   metabolic phases may exhibit dual degeneracy and form a thin boundary
#'   regime.
#'
#' @param model A `MetabolicModel` instance.
#' @param rxn1 Character ID or 1-based index of the first reaction (x-axis).
#' @param rxn2 Character ID or 1-based index of the second reaction (y-axis).
#' @param rxn1_range Numeric vector `c(min, max)` defining the sweep range for
#'   `rxn1`.
#' @param rxn2_range Numeric vector `c(min, max)` defining the sweep range for
#'   `rxn2`.
#' @param n_grid Number of grid points per axis (`n_grid x n_grid` solves,
#'   default `20L`).
#' @param n_threads Number of OpenMP threads (default `2L`).
#' @return A `data.frame` with columns `rxn1_flux`, `rxn2_flux`, `obj_val`,
#'   `shadow_price_1`, `shadow_price_2`, `status`, and integer `regime_id`
#'   (`0L` denotes infeasible cells; positive integers group cells with shadow
#'   prices matching within `1e-3`).
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' phpp <- phenotypic_phase_plane(
#'   mod,
#'   rxn1 = "EX_glc__D_e",
#'   rxn2 = "EX_o2_e",
#'   rxn1_range = c(-10, 0),
#'   rxn2_range = c(-20, 0),
#'   n_grid = 8L,
#'   n_threads = 1L
#' )
#' head(phpp)
phenotypic_phase_plane <- function(model,
                                   rxn1,
                                   rxn2,
                                   rxn1_range,
                                   rxn2_range,
                                   n_grid = 20L,
                                   n_threads = 2L) {
  check_model(model)
  n_g <- .check_grid_count(n_grid, "n_grid")
  nt <- .check_grid_threads(n_threads)
  r1 <- .check_flux_range(rxn1_range, "rxn1_range")
  r2 <- .check_flux_range(rxn2_range, "rxn2_range")

  idx1 <- resolve_rxn_idx(model, rxn1)
  idx2 <- resolve_rxn_idx(model, rxn2)
  if (length(idx1) != 1L || length(idx2) != 1L) {
    stop("`rxn1` and `rxn2` must each identify a single reaction.",
         call. = FALSE)
  }
  if (idx1 == idx2) {
    stop("`rxn1` and `rxn2` must refer to distinct reactions.", call. = FALSE)
  }

  maximize <- resolve_maximize(model, NULL)
  g1 <- seq(r1[[1L]], r1[[2L]], length.out = n_g)
  g2 <- seq(r2[[1L]], r2[[2L]], length.out = n_g)
  grid_df <- expand.grid(rxn1_flux = g1, rxn2_flux = g2)
  n_cells <- nrow(grid_df)

  pert_cols <- cbind(
    rep(as.integer(idx1 - 1L), n_cells),
    rep(as.integer(idx2 - 1L), n_cells)
  )
  bounds_mat <- cbind(
    as.numeric(grid_df$rxn1_flux),
    as.numeric(grid_df$rxn2_flux)
  )

  res <- cpp_batch_lp_grid(
    s_p = model$S@p,
    s_i = model$S@i,
    s_x = model$S@x,
    n_row = nrow(model$S),
    n_col = ncol(model$S),
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    maximize = maximize,
    pert_cols = pert_cols,
    grid_lb = bounds_mat,
    grid_ub = bounds_mat,
    target_idx = -1L,
    eval_range = FALSE,
    n_threads = nt
  )

  sp1 <- as.numeric(res$shadow_prices[, 1L])
  sp2 <- as.numeric(res$shadow_prices[, 2L])
  st_vec <- as.character(res$status)
  regimes <- .assign_phpp_regimes(sp1, sp2, st_vec, tol = 1e-3)

  out <- data.frame(
    rxn1_flux = as.numeric(grid_df$rxn1_flux),
    rxn2_flux = as.numeric(grid_df$rxn2_flux),
    obj_val = as.numeric(res$obj_val),
    shadow_price_1 = sp1,
    shadow_price_2 = sp2,
    status = st_vec,
    regime_id = regimes,
    stringsAsFactors = FALSE
  )
  attr(out, "rxn1") <- model$rxn_ids[[idx1]]
  attr(out, "rxn2") <- model$rxn_ids[[idx2]]
  attr(out, "obj_sense") <- model$obj_sense
  out
}

# 1D robustness analysis ----

#' Run 1D Flux Robustness Analysis
#'
#' Sweeps the fixed flux of `control_rxn` across `range` (or its full feasible
#' FVA range when `range` is `NULL`) and returns the optimal objective value
#' and marginal shadow price at each grid point.
#'
#' @param model A `MetabolicModel` instance.
#' @param control_rxn Character ID or 1-based index of the reaction to vary.
#' @param range Optional numeric vector `c(min, max)` specifying the sweep
#'   interval. When `NULL`, uses the full feasible FVA range of `control_rxn`.
#' @param n_points Number of grid points (default `25L`).
#' @param n_threads Number of OpenMP threads (default `2L`).
#' @return A `data.frame` with columns `control_flux`, `obj_val`,
#'   `shadow_price`, and `status`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' rob <- run_robustness_analysis(
#'   mod,
#'   control_rxn = "EX_o2_e",
#'   range = c(-25, 0),
#'   n_points = 12L,
#'   n_threads = 1L
#' )
#' head(rob)
run_robustness_analysis <- function(model,
                                    control_rxn,
                                    range = NULL,
                                    n_points = 25L,
                                    n_threads = 2L) {
  check_model(model)
  n_pts <- .check_grid_count(n_points, "n_points")
  nt <- .check_grid_threads(n_threads)

  ctrl_idx <- resolve_rxn_idx(model, control_rxn)
  if (length(ctrl_idx) != 1L) {
    stop("`control_rxn` must identify a single reaction.", call. = FALSE)
  }

  from_fva <- is.null(range)
  if (from_fva) {
    rng_ctrl <- .single_rxn_range(model, ctrl_idx)
    v_min <- rng_ctrl[[1L]]
    v_max <- rng_ctrl[[2L]]
    if (!is.finite(v_min) || !is.finite(v_max)) {
      stop(
        "Control reaction has an unbounded or infeasible FVA range.",
        call. = FALSE
      )
    }
  } else {
    rng <- .check_flux_range(range, "range")
    v_min <- rng[[1L]]
    v_max <- rng[[2L]]
  }

  maximize <- resolve_maximize(model, NULL)
  ctrl_grid <- seq(v_min, v_max, length.out = n_pts)
  pert_cols <- matrix(as.integer(ctrl_idx - 1L), nrow = n_pts, ncol = 1L)
  grid_lb <- matrix(ctrl_grid, nrow = n_pts, ncol = 1L)
  grid_ub <- matrix(ctrl_grid, nrow = n_pts, ncol = 1L)

  if (from_fva) {
    eps_end <- 1e-9 * max(1.0, abs(v_max - v_min))
    grid_lb[1L, 1L] <- max(model$lb[[ctrl_idx]], v_min - eps_end)
    grid_ub[1L, 1L] <- min(model$ub[[ctrl_idx]], v_min + eps_end)
    grid_lb[n_pts, 1L] <- max(model$lb[[ctrl_idx]], v_max - eps_end)
    grid_ub[n_pts, 1L] <- min(model$ub[[ctrl_idx]], v_max + eps_end)
  }

  res <- cpp_batch_lp_grid(
    s_p = model$S@p,
    s_i = model$S@i,
    s_x = model$S@x,
    n_row = nrow(model$S),
    n_col = ncol(model$S),
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    maximize = maximize,
    pert_cols = pert_cols,
    grid_lb = grid_lb,
    grid_ub = grid_ub,
    target_idx = -1L,
    eval_range = FALSE,
    n_threads = nt
  )

  out <- data.frame(
    control_flux = ctrl_grid,
    obj_val = as.numeric(res$obj_val),
    shadow_price = as.numeric(res$shadow_prices[, 1L]),
    status = as.character(res$status),
    stringsAsFactors = FALSE
  )
  attr(out, "control_rxn") <- model$rxn_ids[[ctrl_idx]]
  out
}
