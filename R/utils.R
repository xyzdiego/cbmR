# Internal validation and indexing helpers ----

check_model <- function(model) {
  if (!inherits(model, "MetabolicModel")) {
    stop("`model` must be a `MetabolicModel` instance.", call. = FALSE)
  }
  invisible(TRUE)
}

resolve_maximize <- function(model, sense = NULL) {
  if (is.null(sense)) {
    sense <- model$obj_sense
  }
  if (!is.character(sense) || length(sense) != 1L ||
      !(sense %in% c("max", "min", "maximize", "minimize"))) {
    stop("`sense` must be 'max' or 'min'.", call. = FALSE)
  }
  sense %in% c("max", "maximize")
}

resolve_rxn_idx <- function(model, rxn, allow_empty = FALSE) {
  if (is.null(rxn) || length(rxn) == 0L) {
    if (allow_empty) {
      return(integer(0))
    }
    stop("Reaction identifier or index cannot be empty.", call. = FALSE)
  }
  n_rxn <- ncol(model$S)
  idx <- if (is.character(rxn)) {
    match(rxn, model$rxn_ids)
  } else {
    as.integer(rxn)
  }
  if (anyNA(idx) || any(idx < 1L | idx > n_rxn)) {
    stop("Reaction identifier or index not found in model.", call. = FALSE)
  }
  as.integer(idx)
}

check_threads <- function(n_threads) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L ||
      !is.finite(n_threads) || n_threads < 1L) {
    stop("`n_threads` must be a positive finite integer.", call. = FALSE)
  }
  invisible(TRUE)
}

check_milp_opts <- function(time_limit, mip_gap, n_threads = 1L) {
  if (!is.numeric(time_limit) || length(time_limit) != 1L ||
      !is.finite(time_limit) || time_limit < 0.0) {
    stop("`time_limit` must be a non-negative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(mip_gap) || length(mip_gap) != 1L ||
      !is.finite(mip_gap) || mip_gap < 0.0) {
    stop("`mip_gap` must be a non-negative finite scalar.", call. = FALSE)
  }
  check_threads(n_threads)
  invisible(TRUE)
}

extract_lp_tables <- function(model, sol) {
  n_rxn <- length(model$rxn_ids)
  n_met <- length(model$met_ids)

  flux_vec <- if (length(sol$primal) == n_rxn) {
    as.numeric(sol$primal)
  } else {
    rep(NA_real_, n_rxn)
  }
  rc_vec <- if (length(sol$col_duals) == n_rxn) {
    as.numeric(sol$col_duals)
  } else {
    rep(NA_real_, n_rxn)
  }
  sp_vec <- if (length(sol$row_duals) == n_met) {
    as.numeric(sol$row_duals)
  } else {
    rep(NA_real_, n_met)
  }

  list(
    flux_vec = flux_vec,
    fluxes = data.frame(
      rxn_id = model$rxn_ids,
      flux = flux_vec,
      reduced_cost = rc_vec,
      stringsAsFactors = FALSE
    ),
    metabolites = data.frame(
      met_id = model$met_ids,
      shadow_price = sp_vec,
      stringsAsFactors = FALSE
    )
  )
}

extract_wt_flux_vector <- function(model, wt_fluxes) {
  wt_vec <- if (is.list(wt_fluxes) && !is.null(wt_fluxes$fluxes$flux)) {
    as.numeric(wt_fluxes$fluxes$flux)
  } else if (is.numeric(wt_fluxes)) {
    as.numeric(wt_fluxes)
  } else {
    stop(
      "`wt_fluxes` must be numeric or output from `run_fba()` / `run_pfba()`.",
      call. = FALSE
    )
  }
  if (length(wt_vec) != ncol(model$S)) {
    stop(
      "Length of `wt_fluxes` does not match number of reactions.",
      call. = FALSE
    )
  }
  if (!all(is.finite(wt_vec))) {
    stop("`wt_fluxes` must contain only finite numeric values.", call. = FALSE)
  }
  wt_vec
}
