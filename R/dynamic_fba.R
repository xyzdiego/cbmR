# Dynamic Flux Balance Analysis (dFBA) ----

#' Run Dynamic Flux Balance Analysis (dFBA) with Michaelis-Menten uptake
#'
#' Integrates batch bioreactor dynamics coupling extracellular substrate
#' concentrations, biomass growth, and optional secreted byproducts via either
#' the Static Optimization Approach (`"soa"`, forward Euler) or 4th-order
#' Runge-Kutta via `deSolve` (`"desolve"`).
#'
#' @param model A `MetabolicModel` instance.
#' @param bio_rxn Biomass reaction ID or 1-based index.
#' @param sub_rxns Character IDs or 1-based indices of substrate uptake
#'   exchange reactions.
#' @param init_biomass Initial biomass concentration (`gDW/L`).
#' @param init_substrates Numeric vector of initial substrate concentrations
#'   (`mM`).
#' @param vmax Numeric vector of maximum substrate uptake rates
#'   (`mmol/gDW/h`).
#' @param km Numeric vector of Michaelis-Menten half-saturation constants
#'   (`mM`).
#' @param time_grid Strictly increasing numeric vector of simulation times
#'   (`h`).
#' @param method Integration scheme: `"soa"` (Euler) or `"desolve"` (RK4 via
#'   `deSolve::ode()`).
#' @param track_rxns Optional character IDs or 1-based indices of additional
#'   secreted exchange reactions (e.g., `"EX_ac_e"`) whose extracellular
#'   accumulation (`mM`) and flux are recorded over time.
#' @param init_tracked Optional numeric vector of initial concentrations (`mM`)
#'   for `track_rxns` (defaults to zeros).
#' @param use_pfba Logical; if `TRUE`, resolves alternate optimal flux states
#'   at each time step via `run_pfba()` for reproducible byproduct trajectories
#'   (default `FALSE`).
#' @return A `data.frame` containing `time`, `biomass`, `mu`, substrate
#'   concentrations, uptake fluxes (`flux_<rxn_id>`), and tracked byproduct
#'   concentrations/fluxes if requested.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' sim <- run_dfba(
#'   mod,
#'   bio_rxn = "Biomass_Ecoli_core",
#'   sub_rxns = "EX_glc__D_e",
#'   init_biomass = 0.1,
#'   init_substrates = 10.0,
#'   vmax = 10.0,
#'   km = 0.5,
#'   time_grid = seq(0, 4, by = 0.5)
#' )
#' tail(sim, 3)
run_dfba <- function(model,
                     bio_rxn,
                     sub_rxns,
                     init_biomass,
                     init_substrates,
                     vmax,
                     km,
                     time_grid,
                     method = "soa",
                     track_rxns = NULL,
                     init_tracked = NULL,
                     use_pfba = FALSE) {
  check_model(model)
  if (!is.character(method) || length(method) != 1L ||
      !(method %in% c("soa", "desolve"))) {
    stop("`method` must be 'soa' or 'desolve'.", call. = FALSE)
  }
  if (!is.logical(use_pfba) || length(use_pfba) != 1L || is.na(use_pfba)) {
    stop("`use_pfba` must be a single logical value.", call. = FALSE)
  }

  bio_idx <- resolve_rxn_idx(model, bio_rxn)
  sub_idx <- resolve_rxn_idx(model, sub_rxns)
  if (anyDuplicated(sub_idx) > 0L) {
    stop("`sub_rxns` must not contain duplicate reactions.", call. = FALSE)
  }
  sub_names <- model$rxn_ids[sub_idx]
  n_sub <- length(sub_idx)

  trk_idx <- setdiff(
    unique(resolve_rxn_idx(model, track_rxns, allow_empty = TRUE)),
    sub_idx
  )
  trk_names <- model$rxn_ids[trk_idx]
  n_trk <- length(trk_idx)

  if (is.null(init_tracked)) {
    init_tracked <- rep(0.0, n_trk)
  }

  stopifnot(
    length(bio_idx) == 1L,
    n_sub >= 1L,
    is.numeric(init_biomass),
    length(init_biomass) == 1L,
    is.finite(init_biomass),
    init_biomass > 0.0,
    is.numeric(init_substrates),
    length(init_substrates) == n_sub,
    all(is.finite(init_substrates) & init_substrates >= 0.0),
    is.numeric(vmax),
    length(vmax) == n_sub,
    all(is.finite(vmax) & vmax >= 0.0),
    is.numeric(km),
    length(km) == n_sub,
    all(is.finite(km) & km > 0.0),
    is.numeric(time_grid),
    length(time_grid) >= 2L,
    all(is.finite(time_grid)),
    all(diff(time_grid) > 0.0),
    is.numeric(init_tracked),
    length(init_tracked) == n_trk,
    all(is.finite(init_tracked) & init_tracked >= 0.0)
  )

  if (method == "desolve" && !requireNamespace("deSolve", quietly = TRUE)) {
    stop(
      "Package 'deSolve' is required when `method = 'desolve'`. ",
      "Install it with install.packages('deSolve') or use `method = 'soa'`.",
      call. = FALSE
    )
  }

  sim_mod <- model$clone(deep = TRUE)
  sim_mod$set_objective(bio_idx, 1.0, clear = TRUE)
  orig_lb <- model$lb[sub_idx]
  orig_ub <- model$ub[sub_idx]
  sub_col_sums <- as.numeric(
    Matrix::colSums(model$S[, sub_idx, drop = FALSE])
  )
  # Negative stoichiometry (BiGG convention) means uptake is negative flux.
  pos_uptake <- sub_col_sums > 0.0
  trk_pos_import <- if (n_trk > 0L) {
    as.numeric(Matrix::colSums(model$S[, trk_idx, drop = FALSE])) > 0.0
  } else {
    logical(0)
  }

  eval_step <- function(x_curr, s_curr, dt_val) {
    s_pos <- pmax(0.0, s_curr)
    x_pos <- max(1e-12, x_curr)
    v_uptake_max <- vmax * s_pos / (km + s_pos)
    v_phys <- if (dt_val > 0.0) s_pos / (x_pos * dt_val) else v_uptake_max
    v_cap <- pmin(v_uptake_max, v_phys)

    for (k in seq_len(n_sub)) {
      if (pos_uptake[[k]]) {
        ub_new <- if (orig_ub[[k]] > 0.0) {
          min(orig_ub[[k]], v_cap[[k]])
        } else {
          orig_ub[[k]]
        }
        lb_new <- min(orig_lb[[k]], ub_new)
        sim_mod$set_bounds(sub_idx[[k]], lb = lb_new, ub = ub_new)
      } else {
        lb_new <- if (orig_lb[[k]] < 0.0) {
          max(orig_lb[[k]], -v_cap[[k]])
        } else {
          orig_lb[[k]]
        }
        ub_new <- max(orig_ub[[k]], lb_new)
        sim_mod$set_bounds(sub_idx[[k]], lb = lb_new, ub = ub_new)
      }
    }

    fba_sol <- if (isTRUE(use_pfba)) {
      run_pfba(sim_mod, sense = "max")
    } else {
      run_fba(sim_mod, sense = "max")
    }
    if (fba_sol$status != "Optimal") {
      return(list(
        mu = 0.0,
        v_sub = rep(0.0, n_sub),
        ds = rep(0.0, n_sub),
        v_trk = rep(0.0, n_trk),
        dp = rep(0.0, n_trk)
      ))
    }

    flx <- fba_sol$fluxes$flux
    mu_val <- max(0.0, flx[bio_idx])
    v_sub <- flx[sub_idx]
    v_trk <- if (n_trk > 0L) flx[trk_idx] else numeric(0)
    ds_vec <- ifelse(pos_uptake, -v_sub * x_pos, v_sub * x_pos)
    dp_vec <- if (n_trk > 0L) {
      ifelse(trk_pos_import, -v_trk * x_pos, v_trk * x_pos)
    } else {
      numeric(0)
    }

    list(
      mu = mu_val,
      v_sub = v_sub,
      ds = ds_vec,
      v_trk = v_trk,
      dp = dp_vec
    )
  }

  n_t <- length(time_grid)
  x_hist <- numeric(n_t)
  mu_hist <- numeric(n_t)
  s_hist <- matrix(0.0, nrow = n_t, ncol = n_sub)
  v_hist <- matrix(0.0, nrow = n_t, ncol = n_sub)
  p_hist <- matrix(0.0, nrow = n_t, ncol = n_trk)
  vp_hist <- matrix(0.0, nrow = n_t, ncol = n_trk)

  if (method == "desolve") {
    # Pure grid-independent Michaelis-Menten ODE right-hand side for RK4.
    ode_fn <- function(t_val, state, parms) {
      x_c <- max(0.0, state[1L])
      s_c <- pmax(0.0, state[1L + seq_len(n_sub)])
      p_c <- if (n_trk > 0L) {
        pmax(0.0, state[1L + n_sub + seq_len(n_trk)])
      } else {
        numeric(0)
      }
      st <- eval_step(x_c, s_c, 0.0)
      dx <- st$mu * x_c
      ds <- ifelse(s_c <= 0.0 & st$ds < 0.0, 0.0, st$ds)
      dp <- if (n_trk > 0L) {
        ifelse(p_c <= 0.0 & st$dp < 0.0, 0.0, st$dp)
      } else {
        numeric(0)
      }
      list(c(dx, ds, dp))
    }
    y0 <- c(
      as.numeric(init_biomass),
      as.numeric(init_substrates),
      as.numeric(init_tracked)
    )
    ode_out <- deSolve::ode(
      y = y0,
      times = as.numeric(time_grid),
      func = ode_fn,
      parms = NULL,
      method = "rk4"
    )
    x_hist <- pmax(0.0, as.numeric(ode_out[, 2L]))
    for (i in seq_len(n_t)) {
      s_i <- pmax(0.0, as.numeric(ode_out[i, 2L + seq_len(n_sub)]))
      s_hist[i, ] <- s_i
      if (n_trk > 0L) {
        p_hist[i, ] <- pmax(
          0.0, as.numeric(ode_out[i, 2L + n_sub + seq_len(n_trk)])
        )
      }
      st_i <- eval_step(x_hist[i], s_i, 0.0)
      mu_hist[i] <- st_i$mu
      v_hist[i, ] <- st_i$v_sub
      if (n_trk > 0L) {
        vp_hist[i, ] <- st_i$v_trk
      }
    }
  } else {
    x_curr <- as.numeric(init_biomass)
    s_curr <- as.numeric(init_substrates)
    p_curr <- as.numeric(init_tracked)

    for (i in seq_len(n_t)) {
      dt_i <- if (i < n_t) {
        time_grid[i + 1L] - time_grid[i]
      } else {
        time_grid[n_t] - time_grid[n_t - 1L]
      }
      st_i <- eval_step(x_curr, s_curr, dt_i)
      x_hist[i] <- x_curr
      mu_hist[i] <- st_i$mu
      s_hist[i, ] <- s_curr
      v_hist[i, ] <- st_i$v_sub
      if (n_trk > 0L) {
        p_hist[i, ] <- p_curr
        vp_hist[i, ] <- st_i$v_trk
      }

      if (i < n_t) {
        x_curr <- x_curr + st_i$mu * x_curr * dt_i
        s_curr <- pmax(0.0, s_curr + st_i$ds * dt_i)
        if (n_trk > 0L) {
          p_curr <- pmax(0.0, p_curr + st_i$dp * dt_i)
        }
      }
    }
  }

  out_df <- data.frame(
    time = as.numeric(time_grid),
    biomass = x_hist,
    mu = mu_hist,
    stringsAsFactors = FALSE
  )
  for (k in seq_len(n_sub)) {
    out_df[[sub_names[k]]] <- s_hist[, k]
    out_df[[paste0("flux_", sub_names[k])]] <- v_hist[, k]
  }
  for (k in seq_len(n_trk)) {
    out_df[[trk_names[k]]] <- p_hist[, k]
    out_df[[paste0("flux_", trk_names[k])]] <- vp_hist[, k]
  }

  out_df
}
