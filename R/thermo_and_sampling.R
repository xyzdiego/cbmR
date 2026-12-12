# Thermodynamic-based Metabolic Flux Analysis (TMFA) ----

#' Run Thermodynamic-based Metabolic Flux Analysis (TMFA)
#'
#' Solves a two-binary MILP coupling reaction flux directionality with
#' transformed Gibbs free energy
#' (\eqn{\Delta_r G' = \Delta_r G'^0 + R T \sum_i S_{ij} \ln c_i}).
#' Reactions carrying zero flux are permitted at thermodynamic
#' equilibrium (\eqn{\Delta_r G' = 0}), and fixed-activity aqueous species
#' (water and protons by default) are excluded from the concentration term.
#'
#' @param model A `MetabolicModel` instance.
#' @param th_rxns Optional character IDs or 1-based indices of reactions with
#'   thermodynamic constraints. If both `th_rxns` and `dg0` are `NULL`, values
#'   attached via `model$set_thermo()` are used.
#' @param dg0 Optional numeric vector of standard transformed Gibbs free
#'   energies (\eqn{\Delta_r G'^0} in kJ/mol) matching `th_rxns`, or lower
#'   bounds when `dg0_max` is also supplied.
#' @param dg0_max Optional numeric vector of upper standard transformed Gibbs
#'   free energy bounds (\eqn{\Delta_r G'^0_{\max}} in kJ/mol) encoding
#'   uncertainty (\eqn{[\Delta_r G'^0_{\min}, \Delta_r G'^0_{\max}]}).
#'   Defaults to `dg0` (point estimate). When reading from `model$set_thermo()`,
#'   the attached `dg_min` and `dg_max` bounds are enforced directly.
#' @param conc_min Lower metabolite concentration bound in molar units (scalar
#'   or vector of length `nrow(S)`).
#' @param conc_max Upper metabolite concentration bound in molar units (scalar
#'   or vector of length `nrow(S)`).
#' @param exclude_mets Metabolites excluded from the \eqn{R T \sum S_{ij}
#'   \ln c_i} activity term. When `NULL` (default), water (`h2o`) and protons
#'   (`h`) across compartments are excluded automatically. To retain proton
#'   gradients on transmembrane transport reactions, exclude only water (e.g.,
#'   `grep("^h2o", model$met_ids, value = TRUE)`) and provide compartmental pH
#'   concentration bounds. Pass `character(0)` to include all metabolites.
#' @param rt Gas constant times temperature in kJ/mol (`2.479` at 298.15 K).
#' @param big_k Minimum Big-M constant for thermodynamic coupling (automatically
#'   expanded internally if a reaction's worst-case \eqn{|\Delta_r G'|} exceeds
#'   `big_k`).
#' @param eps_dg Minimum thermodynamic driving force (kJ/mol) for nonzero flux.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `obj_val`, `fluxes`, `thermo`, `metabolites`,
#'   `delta_g`, `ln_conc`, `excluded_mets`, and `mip_gap`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, 0, 0, 1, -1),
#'   nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = c(0, -10, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
#'   rxn_ids = c("in_A", "A_to_B", "out_B"), met_ids = c("A_c", "B_c")
#' )
#' res <- run_tmfa(mod, th_rxns = "A_to_B", dg0 = -5.0)
#' res$thermo
run_tmfa <- function(model,
                     th_rxns = NULL,
                     dg0 = NULL,
                     dg0_max = NULL,
                     conc_min = 1e-5,
                     conc_max = 0.02,
                     exclude_mets = NULL,
                     rt = 2.479,
                     big_k = 1000.0,
                     eps_dg = 1e-3,
                     time_limit = 60.0,
                     mip_gap = 1e-4,
                     sense = NULL,
                     n_threads = 1L) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  check_milp_opts(time_limit, mip_gap, n_threads)

  n_met <- nrow(model$S)
  n_rxn <- ncol(model$S)

  if (is.null(th_rxns) && is.null(dg0)) {
    if (is.null(model$thermo)) {
      stop(
        "`th_rxns` and `dg0` must be given or set via `model$set_thermo()`.",
        call. = FALSE
      )
    }
    valid <- is.finite(model$thermo$dg_min) & is.finite(model$thermo$dg_max)
    th_idx1 <- which(valid)
    if (length(th_idx1) == 0L) {
      stop(
        "No finite thermodynamic bounds found in `model$thermo`.",
        call. = FALSE
      )
    }
    dg0_min_vec <- as.numeric(model$thermo$dg_min[th_idx1])
    dg0_max_vec <- as.numeric(model$thermo$dg_max[th_idx1])
    if (missing(conc_min) && missing(conc_max) &&
        !is.null(model$thermo$conc_bounds)) {
      cb <- model$thermo$conc_bounds
      if (is.matrix(cb) || is.data.frame(cb)) {
        conc_min <- as.numeric(cb[, 1L])
        conc_max <- as.numeric(cb[, 2L])
      } else if (is.list(cb)) {
        conc_min <- as.numeric(cb[[1L]])
        conc_max <- as.numeric(cb[[2L]])
      }
    }
  } else {
    if (is.null(th_rxns) || is.null(dg0)) {
      stop("Both `th_rxns` and `dg0` must be provided together.", call. = FALSE)
    }
    th_idx1 <- resolve_rxn_idx(model, th_rxns)
    if (anyDuplicated(th_idx1) > 0L) {
      stop("`th_rxns` must not contain duplicate reactions.", call. = FALSE)
    }
    dg0_min_vec <- as.numeric(dg0)
    dg0_max_vec <- if (is.null(dg0_max)) dg0_min_vec else as.numeric(dg0_max)
  }

  stopifnot(
    is.numeric(dg0_min_vec),
    is.numeric(dg0_max_vec),
    length(dg0_min_vec) == length(th_idx1),
    length(dg0_max_vec) == length(th_idx1),
    all(is.finite(dg0_min_vec)),
    all(is.finite(dg0_max_vec)),
    all(dg0_min_vec <= dg0_max_vec),
    is.numeric(conc_min),
    length(conc_min) == 1L || length(conc_min) == n_met,
    all(is.finite(conc_min) & conc_min > 0.0),
    is.numeric(conc_max),
    length(conc_max) == 1L || length(conc_max) == n_met,
    all(is.finite(conc_max) & conc_min <= conc_max),
    is.numeric(rt),
    length(rt) == 1L,
    is.finite(rt),
    rt > 0.0,
    is.numeric(big_k),
    length(big_k) == 1L,
    is.finite(big_k),
    big_k > 0.0,
    is.numeric(eps_dg),
    length(eps_dg) == 1L,
    is.finite(eps_dg),
    eps_dg >= 0.0
  )

  excl_idx1 <- if (is.null(exclude_mets)) {
    grep("^(h2o|h)([_\\[][A-Za-z0-9]+\\]?)?$", model$met_ids,
         ignore.case = TRUE)
  } else if (length(exclude_mets) == 0L) {
    integer(0)
  } else if (is.character(exclude_mets)) {
    idx <- match(exclude_mets, model$met_ids)
    idx[!is.na(idx)]
  } else {
    idx <- as.integer(exclude_mets)
    idx[!is.na(idx) & idx >= 1L & idx <= n_met]
  }
  excl_idx1 <- sort(unique(as.integer(excl_idx1)))

  ln_min <- if (length(conc_min) == 1L) {
    rep(log(as.numeric(conc_min)), n_met)
  } else {
    log(as.numeric(conc_min))
  }
  ln_max <- if (length(conc_max) == 1L) {
    rep(log(as.numeric(conc_max)), n_met)
  } else {
    log(as.numeric(conc_max))
  }

  res <- cpp_solve_tmfa(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    th_rxn_idx = as.integer(th_idx1 - 1L),
    dg0_min = dg0_min_vec,
    dg0_max = dg0_max_vec,
    ln_c_min = ln_min,
    ln_c_max = ln_max,
    exclude_met_idx = as.integer(excl_idx1 - 1L),
    rt = as.numeric(rt),
    big_k = as.numeric(big_k),
    eps_dg = as.numeric(eps_dg),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    maximize = maximize,
    n_threads = as.integer(n_threads)
  )

  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }
  dg_vec <- if (length(res$delta_g) == length(th_idx1)) {
    as.numeric(res$delta_g)
  } else {
    rep(NA_real_, length(th_idx1))
  }
  lnx_vec <- if (length(res$ln_conc) == n_met) {
    as.numeric(res$ln_conc)
  } else {
    rep(NA_real_, n_met)
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    stringsAsFactors = FALSE
  )
  thermo_df <- data.frame(
    rxn_id = model$rxn_ids[th_idx1],
    dg0 = 0.5 * (dg0_min_vec + dg0_max_vec),
    dg0_min = dg0_min_vec,
    dg0_max = dg0_max_vec,
    delta_g = dg_vec,
    stringsAsFactors = FALSE
  )
  metabolites_df <- data.frame(
    met_id = model$met_ids,
    ln_conc = lnx_vec,
    conc = exp(lnx_vec),
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    obj_val = as.numeric(res$obj_val),
    fluxes = fluxes_df,
    thermo = thermo_df,
    metabolites = metabolites_df,
    delta_g = dg_vec,
    ln_conc = lnx_vec,
    excluded_mets = model$met_ids[excl_idx1],
    mip_gap = as.numeric(res$mip_gap)
  )
}

# Uniform flux sampling via Artificial Centering Hit-and-Run (ACHRS) ----

#' Run Artificial Centering Hit-and-Run (ACHRS) flux sampling
#'
#' Generates feasible steady-state flux samples from the solution polytope
#' \eqn{\{v : S v = 0,\; lb \le v \le ub,\; c^T v \ge f \cdot z^*\}} using
#' parallel Hit-and-Run chains with an explicit objective half-space bound.
#'
#' @param model A `MetabolicModel` instance.
#' @param n_samples Number of flux samples to return.
#' @param thinning Number of Hit-and-Run steps between stored samples.
#' @param opt_frac Required fraction of optimal FBA objective (`0` to `1`).
#' @param n_threads Number of OpenMP threads.
#' @param seed Integer random seed for reproducibility.
#' @param n_warm Optional number of warmup LP points; `NULL` selects a
#'   network-scaled default (`max(200, min(2 * n_rxn, 6000))`).
#' @param burn_in Optional number of discarded burn-in steps per chain; `NULL`
#'   defaults to `max(50L, thinning)`.
#' @param sense Optimization direction (`"max"` or `"min"`) when `opt_frac > 0`.
#'   If `NULL`, uses `model$obj_sense`.
#' @return Numeric matrix (`ncol(S) x n_samples`) with reaction IDs as rownames.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' smp <- run_achrs(mod, n_samples = 40L, thinning = 10L, opt_frac = 0.9)
#' dim(smp)
run_achrs <- function(model,
                      n_samples = 1000L,
                      thinning = 100L,
                      opt_frac = 0.0,
                      n_threads = 1L,
                      seed = 42L,
                      n_warm = NULL,
                      burn_in = NULL,
                      sense = NULL) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(
    is.numeric(n_samples),
    length(n_samples) == 1L,
    is.finite(n_samples),
    n_samples >= 1L,
    is.numeric(thinning),
    length(thinning) == 1L,
    is.finite(thinning),
    thinning >= 1L,
    is.numeric(opt_frac),
    length(opt_frac) == 1L,
    is.finite(opt_frac),
    opt_frac >= 0.0,
    opt_frac <= 1.0,
    is.numeric(seed),
    length(seed) == 1L,
    is.finite(seed)
  )
  check_threads(n_threads)

  n_warm_val <- if (is.null(n_warm)) {
    0L
  } else {
    stopifnot(
      is.numeric(n_warm),
      length(n_warm) == 1L,
      is.finite(n_warm),
      n_warm >= 1L
    )
    val <- as.integer(n_warm)
    if (val < ncol(model$S)) {
      warning(
        "`n_warm` < ncol(model$S); ACHRS nullspace coverage may degrade.",
        call. = FALSE
      )
    }
    val
  }
  burn_val <- if (is.null(burn_in)) {
    max(50L, as.integer(thinning))
  } else {
    stopifnot(
      is.numeric(burn_in),
      length(burn_in) == 1L,
      is.finite(burn_in),
      burn_in >= 0L
    )
    as.integer(burn_in)
  }

  warm <- cpp_generate_warmup_pts(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    opt_frac = as.numeric(opt_frac),
    n_warm = n_warm_val,
    n_threads = as.integer(n_threads),
    seed = as.integer(seed),
    maximize = maximize
  )

  samples <- cpp_sample_achrs(
    S = model$S,
    warmup_pts = warm$warmup_pts,
    lb = model$lb,
    ub = model$ub,
    c_obj = model$c,
    req_obj = as.numeric(warm$req_obj),
    n_samples = as.integer(n_samples),
    thinning = as.integer(thinning),
    n_threads = as.integer(n_threads),
    seed = as.integer(seed),
    burn_in = burn_val,
    maximize = maximize
  )

  rownames(samples) <- model$rxn_ids
  samples
}
