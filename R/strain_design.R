# Metabolic adjustment under perturbations (MOMA and ROOM) ----

#' Run Minimization of Metabolic Adjustment (MOMA)
#'
#' Solves the quadratic program minimizing the squared Euclidean distance
#' \eqn{\|v - v_{wt}\|_2^2} between a perturbed metabolic model and a reference
#' wild-type flux distribution.
#'
#' @param model A `MetabolicModel` instance representing the perturbed network.
#' @param wt_fluxes Numeric wild-type flux vector or output list from
#'   `run_fba()` / `run_pfba()`.
#' @return A list with `obj_val`, `distance` (Euclidean distance), `status`,
#'   `fluxes` (`data.frame` with `rxn_id`, `flux`, `wt_flux`, `delta_flux`,
#'   `reduced_cost`), and `metabolites` (`data.frame` with `met_id`,
#'   `shadow_price`).
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' wt <- run_pfba(mod)
#' mut <- mod$clone(deep = TRUE)
#' mut$set_bounds("PFK", lb = 0, ub = 0)
#' res <- run_moma(mut, wt)
#' res$distance
run_moma <- function(model, wt_fluxes) {
  check_model(model)
  wt_vec <- extract_wt_flux_vector(model, wt_fluxes)

  sol <- cpp_solve_moma(model$S, model$lb, model$ub, wt_vec)
  tabs <- extract_lp_tables(model, sol)

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = tabs$flux_vec,
    wt_flux = wt_vec,
    delta_flux = tabs$flux_vec - wt_vec,
    reduced_cost = tabs$fluxes$reduced_cost,
    stringsAsFactors = FALSE
  )

  list(
    obj_val = as.numeric(sol$obj_val),
    distance = as.numeric(sol$distance),
    status = as.character(sol$status),
    fluxes = fluxes_df,
    metabolites = tabs$metabolites
  )
}

#' Run Regulatory On/Off Minimization (ROOM)
#'
#' Solves the MILP minimizing the number of reactions whose flux departs from
#' the wild-type tolerance window \eqn{[v_{wt} - \delta|v_{wt}| - \epsilon,
#' v_{wt} + \delta|v_{wt}| + \epsilon]}.
#'
#' @param model A `MetabolicModel` instance representing the perturbed network.
#' @param wt_fluxes Numeric wild-type flux vector or output list from
#'   `run_fba()` / `run_pfba()`.
#' @param delta Relative tolerance around wild-type flux (default `0.03`).
#' @param eps Absolute tolerance around wild-type flux (default `1e-3`).
#' @param time_limit MILP solver time limit in seconds (`<= 0` disables limit).
#' @param mip_gap Relative optimality gap tolerance (`< 0` uses HiGHS default).
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `room_changes`, `changed_rxns`,
#'   `changed_indices`, `fluxes`, and `mip_gap`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, -1, 0, 0, 1, 1, -1),
#'   nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = c(0, 0, 0, 0), ub = c(10, 10, 10, 10),
#'   c = c(0, 0, 0, 1), rxn_ids = c("v1", "v2", "v3", "v4"),
#'   met_ids = c("A", "B")
#' )
#' wt <- c(10, 10, 0, 10)
#' mod$set_bounds("v2", lb = 0, ub = 0)
#' res <- run_room(mod, wt)
#' res$room_changes
run_room <- function(model,
                     wt_fluxes,
                     delta = 0.03,
                     eps = 1e-3,
                     time_limit = 60.0,
                     mip_gap = 1e-4,
                     n_threads = 1L) {
  check_model(model)
  wt_vec <- extract_wt_flux_vector(model, wt_fluxes)
  stopifnot(
    is.numeric(delta),
    length(delta) == 1L,
    is.finite(delta),
    delta >= 0.0,
    is.numeric(eps),
    length(eps) == 1L,
    is.finite(eps),
    eps >= 0.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  res <- cpp_solve_room(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    wt_flux = wt_vec,
    delta = as.numeric(delta),
    eps = as.numeric(eps),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  n_rxn <- length(model$rxn_ids)
  chg_idx1 <- as.integer(res$changed_rxns) + 1L
  chg_rxns <- model$rxn_ids[chg_idx1]

  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    wt_flux = wt_vec,
    delta_flux = flux_vec - wt_vec,
    changed = seq_len(n_rxn) %in% chg_idx1,
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    room_changes = as.numeric(res$room_changes),
    changed_rxns = chg_rxns,
    changed_indices = chg_idx1,
    fluxes = fluxes_df,
    mip_gap = as.numeric(res$mip_gap)
  )
}

# Strain design via OptKnock, OptForce, and Minimal Cut Sets ----

#' Run OptKnock bilevel strain design via strong duality MILP
#'
#' Identifies up to `max_ko` reaction deletions from `candidate_rxns` that
#' maximize `target_rxn` when the inner problem maximizes `bio_rxn`.
#'
#' @param model A `MetabolicModel` instance.
#' @param bio_rxn Reaction ID or 1-based index of the biomass reaction.
#' @param target_rxn Reaction ID or 1-based index of the chemical production
#'   target.
#' @param candidate_rxns Character IDs or 1-based indices of reactions eligible
#'   for knockout (each must include zero in its `[lb, ub]` interval).
#' @param max_ko Maximum number of simultaneous knockouts (`K`).
#' @param min_bio Minimum required biomass flux.
#' @param big_m Big-M upper bound for dual knockout variables.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `target_flux`, `biomass_flux`, `ko_rxns`,
#'   `ko_indices`, `fluxes`, and `mip_gap`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(
#'     1, -1, -1,  0,  0,
#'     0,  1,  0, -1,  0,
#'     0,  0,  1,  0, -1
#'   ),
#'   nrow = 3, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S,
#'   lb = rep(0, 5), ub = c(10, 10, 10, 10, 10),
#'   c = c(0, 0, 0, 1, 0),
#'   rxn_ids = c("uptake", "to_bio", "to_prod", "biomass", "product"),
#'   met_ids = c("S", "B", "P")
#' )
#' res <- run_optknock(
#'   mod, bio_rxn = "biomass", target_rxn = "product",
#'   candidate_rxns = c("to_bio", "to_prod"), max_ko = 1L, min_bio = 0.0
#' )
#' res$ko_rxns
run_optknock <- function(model,
                         bio_rxn,
                         target_rxn,
                         candidate_rxns,
                         max_ko = 2L,
                         min_bio = 0.1,
                         big_m = 1000.0,
                         time_limit = 60.0,
                         mip_gap = 1e-4,
                         n_threads = 1L) {
  check_model(model)
  bio_idx1 <- resolve_rxn_idx(model, bio_rxn)
  target_idx1 <- resolve_rxn_idx(model, target_rxn)
  cand_idx1 <- unique(resolve_rxn_idx(model, candidate_rxns))

  stopifnot(
    length(bio_idx1) == 1L,
    length(target_idx1) == 1L,
    length(cand_idx1) >= 1L,
    is.numeric(max_ko),
    length(max_ko) == 1L,
    is.finite(max_ko),
    max_ko >= 0L,
    is.numeric(min_bio),
    length(min_bio) == 1L,
    is.finite(min_bio),
    is.numeric(big_m),
    length(big_m) == 1L,
    is.finite(big_m),
    big_m > 0.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  bad_cand <- cand_idx1[model$lb[cand_idx1] > 0.0 | model$ub[cand_idx1] < 0.0]
  if (length(bad_cand) > 0L) {
    stop(
      "Candidate reactions must allow zero flux (lb <= 0 <= ub). Invalid: ",
      paste(model$rxn_ids[bad_cand], collapse = ", "),
      call. = FALSE
    )
  }

  res <- cpp_solve_optknock(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    bio_idx = as.integer(bio_idx1 - 1L),
    target_idx = as.integer(target_idx1 - 1L),
    cand_idx = as.integer(cand_idx1 - 1L),
    max_ko = as.integer(max_ko),
    min_bio = as.numeric(min_bio),
    big_m = as.numeric(big_m),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  n_rxn <- ncol(model$S)
  ko_idx1 <- as.integer(res$ko_indices) + 1L
  ko_rxns <- model$rxn_ids[ko_idx1]

  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    target_flux = as.numeric(res$target_flux),
    biomass_flux = as.numeric(res$biomass_flux),
    ko_rxns = ko_rxns,
    ko_indices = ko_idx1,
    fluxes = fluxes_df,
    mip_gap = as.numeric(res$mip_gap)
  )
}

#' Identify first- and second-order MUST sets for OptForce
#'
#' Compares wild-type and overproducing FVA flux ranges to identify single
#' reactions (`MUST_U`, `MUST_L`) and reaction pairs (`MUST_UU`, `MUST_LL`,
#' `MUST_UL`) whose fluxes must shift to achieve the overproduction phenotype.
#'
#' @param model A `MetabolicModel` instance.
#' @param wt_fva `data.frame` from `run_fva()` for the wild-type phenotype.
#' @param op_fva `data.frame` from `run_fva()` for the overproducing phenotype.
#' @param second_order Logical; if `TRUE`, also computes second-order pairs
#'   (`MUST_UU`, `MUST_LL`, `MUST_UL`).
#' @param tol Numerical tolerance for interval comparisons.
#' @param n_threads Number of OpenMP threads for second-order LP pairs.
#' @return A list with `must_u`, `must_l`, `must_u_idx`, `must_l_idx`,
#'   `must_u_val`, `must_l_val`, `must_uu`, `must_ll`, `must_ul`, `op_min`,
#'   and `op_max`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' wt_fva <- run_fva(mod, opt_frac = 0.9)
#' op_mod <- mod$clone(deep = TRUE)
#' op_mod$set_bounds("EX_ac_e", lb = 2.0)
#' op_fva <- run_fva(op_mod, opt_frac = 0.5)
#' must <- find_must_sets(mod, wt_fva, op_fva, second_order = FALSE)
#' head(must$must_u)
find_must_sets <- function(model,
                           wt_fva,
                           op_fva,
                           second_order = TRUE,
                           tol = 1e-6,
                           n_threads = 1L) {
  check_model(model)
  n_rxn <- ncol(model$S)
  stopifnot(
    is.data.frame(wt_fva),
    is.data.frame(op_fva),
    all(c("min_flux", "max_flux") %in% names(wt_fva)),
    all(c("min_flux", "max_flux") %in% names(op_fva)),
    nrow(wt_fva) == n_rxn,
    nrow(op_fva) == n_rxn,
    is.logical(second_order),
    length(second_order) == 1L,
    !is.na(second_order),
    is.numeric(tol),
    length(tol) == 1L,
    is.finite(tol),
    tol >= 0.0
  )
  check_threads(n_threads)

  extract_fva_bounds <- function(df, arg_name) {
    if ("rxn_id" %in% names(df)) {
      ids <- as.character(df$rxn_id)
      if (anyNA(ids) || anyDuplicated(ids) > 0L) {
        stop(
          paste0("`", arg_name, "$rxn_id` must have unique non-NA IDs."),
          call. = FALSE
        )
      }
      ord <- match(model$rxn_ids, ids)
      if (anyNA(ord)) {
        stop(
          paste0("`", arg_name, "$rxn_id` does not match `model$rxn_ids`."),
          call. = FALSE
        )
      }
      min_v <- as.numeric(df$min_flux[ord])
      max_v <- as.numeric(df$max_flux[ord])
    } else {
      min_v <- as.numeric(df$min_flux)
      max_v <- as.numeric(df$max_flux)
    }
    if (!all(is.finite(min_v)) || !all(is.finite(max_v))) {
      stop(
        paste0("`", arg_name, "` contains non-finite min_flux/max_flux."),
        call. = FALSE
      )
    }
    list(min_v = min_v, max_v = max_v)
  }

  wt_b <- extract_fva_bounds(wt_fva, "wt_fva")
  op_b <- extract_fva_bounds(op_fva, "op_fva")
  wt_min <- wt_b$min_v
  wt_max <- wt_b$max_v
  op_min <- op_b$min_v
  op_max <- op_b$max_v

  res <- cpp_find_must_sets(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    wt_min = wt_min,
    wt_max = wt_max,
    op_min = op_min,
    op_max = op_max,
    tol = as.numeric(tol),
    second_order = as.logical(second_order),
    n_threads = as.integer(n_threads)
  )

  u_idx1 <- as.integer(res$must_u) + 1L
  l_idx1 <- as.integer(res$must_l) + 1L

  uu_df <- data.frame(
    rxn1 = model$rxn_ids[as.integer(res$must_uu$rxn1) + 1L],
    rxn2 = model$rxn_ids[as.integer(res$must_uu$rxn2) + 1L],
    stringsAsFactors = FALSE
  )
  ll_df <- data.frame(
    rxn1 = model$rxn_ids[as.integer(res$must_ll$rxn1) + 1L],
    rxn2 = model$rxn_ids[as.integer(res$must_ll$rxn2) + 1L],
    stringsAsFactors = FALSE
  )
  ul_df <- data.frame(
    rxn_up = model$rxn_ids[as.integer(res$must_ul$rxn_up) + 1L],
    rxn_down = model$rxn_ids[as.integer(res$must_ul$rxn_down) + 1L],
    stringsAsFactors = FALSE
  )

  list(
    must_u = model$rxn_ids[u_idx1],
    must_l = model$rxn_ids[l_idx1],
    must_u_idx = u_idx1,
    must_l_idx = l_idx1,
    must_u_val = op_min[u_idx1],
    must_l_val = op_max[l_idx1],
    must_uu = uu_df,
    must_ll = ll_df,
    must_ul = ul_df,
    op_min = op_min,
    op_max = op_max
  )
}

#' Run OptForce FORCE-set selection via strong duality MILP
#'
#' Selects up to `max_k` interventions (up-regulations, down-regulations, and
#' optional knockouts) that maximize the worst-case guaranteed production of
#' `target_rxn` under biomass maximization.
#'
#' @param model A `MetabolicModel` instance.
#' @param bio_rxn Biomass reaction ID or 1-based index.
#' @param target_rxn Target production reaction ID or 1-based index.
#' @param must_sets List returned by `find_must_sets()`.
#' @param max_k Maximum number of simultaneous interventions (`K`).
#' @param min_bio Minimum required biomass flux.
#' @param ko_candidates Optional character or 1-based integer vector of
#'   knockout candidates.
#' @param use_second_order Logical; if `TRUE`, reactions appearing in
#'   second-order `must_uu`, `must_ll`, and `must_ul` sets are also included as
#'   candidate up-/down-regulations when `op_min`/`op_max` are available.
#' @param big_m Big-M constant for dual and McCormick linearization.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `guaranteed_target_flux`, `up_regulated`,
#'   `down_regulated`, `knockouts`, `fluxes`, and `mip_gap`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(
#'     1, -1, -1,  0,  0,
#'     0,  1,  0, -1,  0,
#'     0,  0,  1,  0, -1
#'   ),
#'   nrow = 3, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = rep(0, 5), ub = rep(10, 5), c = c(0, 0, 0, 1, 0),
#'   rxn_ids = c("in", "r_bio", "r_prod", "bio", "prod"),
#'   met_ids = c("A", "B", "P")
#' )
#' wt_fva <- run_fva(mod, opt_frac = 0.9)
#' op_mod <- mod$clone(deep = TRUE)
#' op_mod$set_bounds("prod", lb = 5.0)
#' op_fva <- run_fva(op_mod, opt_frac = 0.0)
#' must <- find_must_sets(mod, wt_fva, op_fva, second_order = FALSE)
#' res <- run_optforce(mod, "bio", "prod", must, max_k = 1L, min_bio = 0.0)
#' res$guaranteed_target_flux
run_optforce <- function(model,
                         bio_rxn,
                         target_rxn,
                         must_sets,
                         max_k = 2L,
                         min_bio = 0.1,
                         ko_candidates = NULL,
                         use_second_order = TRUE,
                         big_m = 1000.0,
                         time_limit = 60.0,
                         mip_gap = 1e-4,
                         n_threads = 1L) {
  check_model(model)
  if (!is.list(must_sets)) {
    stop("`must_sets` must be a list returned by `find_must_sets()`.",
         call. = FALSE)
  }
  stopifnot(
    is.numeric(max_k),
    length(max_k) == 1L,
    is.finite(max_k),
    max_k >= 0L,
    is.numeric(min_bio),
    length(min_bio) == 1L,
    is.finite(min_bio),
    is.logical(use_second_order),
    length(use_second_order) == 1L,
    !is.na(use_second_order),
    is.numeric(big_m),
    length(big_m) == 1L,
    is.finite(big_m),
    big_m > 0.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  bio_idx1 <- resolve_rxn_idx(model, bio_rxn)
  target_idx1 <- resolve_rxn_idx(model, target_rxn)
  ko_idx1 <- unique(resolve_rxn_idx(model, ko_candidates, allow_empty = TRUE))

  u_idx1 <- if (!is.null(must_sets$must_u_idx)) {
    as.integer(must_sets$must_u_idx)
  } else {
    resolve_rxn_idx(model, must_sets$must_u, allow_empty = TRUE)
  }
  l_idx1 <- if (!is.null(must_sets$must_l_idx)) {
    as.integer(must_sets$must_l_idx)
  } else {
    resolve_rxn_idx(model, must_sets$must_l, allow_empty = TRUE)
  }

  u_val <- if (!is.null(must_sets$must_u_val)) {
    as.numeric(must_sets$must_u_val)
  } else if (!is.null(must_sets$op_min)) {
    as.numeric(must_sets$op_min[u_idx1])
  } else {
    numeric(0)
  }
  l_val <- if (!is.null(must_sets$must_l_val)) {
    as.numeric(must_sets$must_l_val)
  } else if (!is.null(must_sets$op_max)) {
    as.numeric(must_sets$op_max[l_idx1])
  } else {
    numeric(0)
  }

  if (isTRUE(use_second_order) &&
      !is.null(must_sets$op_min) && !is.null(must_sets$op_max)) {
    extra_u_names <- character(0)
    extra_l_names <- character(0)
    if (is.data.frame(must_sets$must_uu) && nrow(must_sets$must_uu) > 0L) {
      extra_u_names <- c(extra_u_names, must_sets$must_uu$rxn1,
                         must_sets$must_uu$rxn2)
    }
    if (is.data.frame(must_sets$must_ll) && nrow(must_sets$must_ll) > 0L) {
      extra_l_names <- c(extra_l_names, must_sets$must_ll$rxn1,
                         must_sets$must_ll$rxn2)
    }
    if (is.data.frame(must_sets$must_ul) && nrow(must_sets$must_ul) > 0L) {
      extra_u_names <- c(extra_u_names, must_sets$must_ul$rxn_up)
      extra_l_names <- c(extra_l_names, must_sets$must_ul$rxn_down)
    }

    if (length(extra_u_names) > 0L) {
      ex_u <- setdiff(
        unique(resolve_rxn_idx(model, unique(extra_u_names),
                               allow_empty = TRUE)),
        u_idx1
      )
      ex_u <- ex_u[is.finite(must_sets$op_min[ex_u])]
      if (length(ex_u) > 0L) {
        u_idx1 <- c(u_idx1, ex_u)
        u_val <- c(u_val, as.numeric(must_sets$op_min[ex_u]))
      }
    }
    if (length(extra_l_names) > 0L) {
      ex_l <- setdiff(
        unique(resolve_rxn_idx(model, unique(extra_l_names),
                               allow_empty = TRUE)),
        l_idx1
      )
      ex_l <- ex_l[is.finite(must_sets$op_max[ex_l])]
      if (length(ex_l) > 0L) {
        l_idx1 <- c(l_idx1, ex_l)
        l_val <- c(l_val, as.numeric(must_sets$op_max[ex_l]))
      }
    }
  }

  if (length(u_idx1) > 0L) {
    keep_u <- !duplicated(u_idx1)
    u_idx1 <- u_idx1[keep_u]
    u_val <- u_val[keep_u]
  }
  if (length(l_idx1) > 0L) {
    keep_l <- !duplicated(l_idx1)
    l_idx1 <- l_idx1[keep_l]
    l_val <- l_val[keep_l]
  }

  res <- cpp_solve_optforce(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    bio_idx = as.integer(bio_idx1 - 1L),
    target_idx = as.integer(target_idx1 - 1L),
    min_bio = as.numeric(min_bio),
    must_u_idx = as.integer(u_idx1 - 1L),
    must_u_val = u_val,
    must_l_idx = as.integer(l_idx1 - 1L),
    must_l_val = l_val,
    ko_cand_idx = as.integer(ko_idx1 - 1L),
    max_interventions = as.integer(max_k),
    big_m = as.numeric(big_m),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  n_rxn <- ncol(model$S)
  up_idx1 <- as.integer(res$up_regulated) + 1L
  dn_idx1 <- as.integer(res$down_regulated) + 1L
  ko_out1 <- as.integer(res$knockouts) + 1L

  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    guaranteed_target_flux = as.numeric(res$guaranteed_target_flux),
    up_regulated = model$rxn_ids[up_idx1],
    down_regulated = model$rxn_ids[dn_idx1],
    knockouts = model$rxn_ids[ko_out1],
    fluxes = fluxes_df,
    mip_gap = as.numeric(res$mip_gap)
  )
}

#' Compute a Minimal Cut Set (MCS) via the Farkas dual system
#'
#' Finds a minimum-cardinality set of reactions whose deletion makes achieving
#' `v[target_rxn] >= min_flux` infeasible.
#'
#' @param model A `MetabolicModel` instance.
#' @param target_rxn Reaction ID or 1-based index to block.
#' @param min_flux Minimum target flux threshold to render infeasible.
#' @param candidate_rxns Optional character or 1-based integer vector of
#'   candidate cut reactions (defaults to all reactions).
#' @param max_size Maximum allowed cut set size.
#' @param big_m Big-M bound on dual Farkas variables.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param max_solutions Maximum number of distinct minimal cut sets to enumerate
#'   via iterative integer no-good cuts (default `1L`).
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `cut_size`, `cut_rxns`, `cut_indices`,
#'   `all_cuts` (list of character reaction vectors), and `mip_gap`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, -1, 0, 0, 1, 1, -1),
#'   nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = rep(0, 4), ub = rep(10, 4), c = c(0, 0, 0, 1),
#'   rxn_ids = c("v1", "v2", "v3", "v4"), met_ids = c("A", "B")
#' )
#' mcs <- find_mcs(mod, target_rxn = "v4", candidate_rxns = c("v2", "v3"))
#' mcs$cut_rxns
find_mcs <- function(model,
                     target_rxn,
                     min_flux = 1.0,
                     candidate_rxns = NULL,
                     max_size = 3L,
                     big_m = 1000.0,
                     time_limit = 60.0,
                     mip_gap = 1e-4,
                     max_solutions = 1L,
                     n_threads = 1L) {
  check_model(model)
  n_rxn <- ncol(model$S)
  target_idx1 <- resolve_rxn_idx(model, target_rxn)
  cand_idx1 <- if (is.null(candidate_rxns)) {
    which(model$lb <= 0.0 & model$ub >= 0.0)
  } else {
    unique(resolve_rxn_idx(model, candidate_rxns))
  }

  stopifnot(
    length(target_idx1) == 1L,
    length(cand_idx1) >= 1L,
    is.numeric(min_flux),
    length(min_flux) == 1L,
    is.finite(min_flux),
    min_flux > 0.0,
    is.numeric(max_size),
    length(max_size) == 1L,
    is.finite(max_size),
    max_size >= 1L,
    is.numeric(big_m),
    length(big_m) == 1L,
    is.finite(big_m),
    big_m > 0.0,
    is.numeric(max_solutions),
    length(max_solutions) == 1L,
    is.finite(max_solutions),
    max_solutions >= 1L
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  bad_cand <- cand_idx1[model$lb[cand_idx1] > 0.0 | model$ub[cand_idx1] < 0.0]
  if (length(bad_cand) > 0L) {
    stop(
      "Candidate cut reactions must allow zero flux (lb <= 0 <= ub). Invalid: ",
      paste(model$rxn_ids[bad_cand], collapse = ", "),
      call. = FALSE
    )
  }

  res <- cpp_find_mcs(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    target_idx = as.integer(target_idx1 - 1L),
    min_target_flux = as.numeric(min_flux),
    cand_idx = as.integer(cand_idx1 - 1L),
    max_cut_size = as.integer(max_size),
    big_m = as.numeric(big_m),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    max_solutions = as.integer(max_solutions),
    n_threads = as.integer(n_threads)
  )

  cut_idx1 <- as.integer(res$cut_rxn_indices) + 1L
  cut_rxns <- model$rxn_ids[cut_idx1]
  all_cuts_rxns <- lapply(res$all_cuts, function(ix0) {
    model$rxn_ids[as.integer(ix0) + 1L]
  })

  list(
    status = as.character(res$status),
    cut_size = as.integer(res$cut_size),
    cut_rxns = cut_rxns,
    cut_indices = cut_idx1,
    all_cuts = all_cuts_rxns,
    mip_gap = as.numeric(res$mip_gap)
  )
}
