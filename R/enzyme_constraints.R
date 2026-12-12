# Enzyme-constrained sMOMENT solver ----

#' Run Enzyme-Constrained Flux Balance Analysis (sMOMENT)
#'
#' Embeds catalytic capacity constraints into a `MetabolicModel` using the
#' sMOMENT formulation (short MOMENT; Bekiaris and Klamt, 2020). Reversible
#' kinetic reactions are split internally into non-negative forward and reverse
#' fluxes so absolute enzyme usage `|v_j| = v_fwd + v_rev` is constrained by a
#' single global proteome budget `sum(cost_j * |v_j|) <= p_tot`, where
#' `cost_j = mw_kda / (sigma * kcat_per_sec * 3600.0)` in `g_enz / (mmol/h)`.
#'
#' @details By default, reversible reactions with kinetic parameters use a
#'   symmetric turnover number (`kcat_per_sec`) in both directions, matching
#'   the standard sMOMENT formulation. If `kinetics_df` includes an optional
#'   `kcat_rev_per_sec` column (`> 0`, with `NA` falling back to
#'   `kcat_per_sec`), reverse fluxes are weighted by directional reverse
#'   turnover instead. When `method = "pfba"`, the L1 flux minimization
#'   excludes the auxiliary proteome pool variable so only metabolic reaction
#'   fluxes are minimized.
#'
#' @param model A `MetabolicModel` instance.
#' @param kinetics_df A `data.frame` containing `rxn_id`, `kcat_per_sec` (> 0),
#'   `mw_kda` (> 0), and optionally `kcat_rev_per_sec` (> 0) and `pathway`
#'   (or `subsystem`).
#' @param p_tot Total allocatable metabolic enzyme pool in `g / gDW`
#'   (default `0.25`).
#' @param sigma Average enzyme saturation factor in `(0, 1]` (default `0.5`).
#' @param method Linear solver mode: `"fba"` (default) or `"pfba"` (minimum
#'   L1 flux norm at optimal objective).
#' @return A list with `obj_val`, `status`, `method`, `sigma`, `fluxes`
#'   (`data.frame` with `rxn_id`, `flux`, `enzyme_conc_mmol`,
#'   `proteome_mass_g`, `proteome_fraction`, and `pathway`),
#'   `proteome_used`, `proteome_pool`, and `proteome_shadow_price`.
#' @export
#' @examples
#' mod_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' kin_path <- system.file("extdata", "ecoli_kinetics.csv", package = "cbmR")
#' mod <- read_model(mod_path)
#' kin <- utils::read.csv(kin_path, stringsAsFactors = FALSE)
#' res <- run_smoment(mod, kin, p_tot = 0.25, sigma = 0.5)
#' res$proteome_used
run_smoment <- function(model,
                        kinetics_df,
                        p_tot = 0.25,
                        sigma = 0.5,
                        method = c("fba", "pfba")) {
  check_model(model)
  method <- match.arg(method)

  if (!is.numeric(p_tot) || length(p_tot) != 1L ||
      !is.finite(p_tot) || p_tot <= 0.0) {
    stop("`p_tot` must be a strictly positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) != 1L ||
      !is.finite(sigma) || sigma <= 0.0 || sigma > 1.0) {
    stop("`sigma` must be a finite scalar in (0, 1].", call. = FALSE)
  }

  req_cols <- c("rxn_id", "kcat_per_sec", "mw_kda")
  if (!is.data.frame(kinetics_df) || !all(req_cols %in% names(kinetics_df))) {
    stop(
      "`kinetics_df` must be a data.frame with 'rxn_id', ",
      "'kcat_per_sec', and 'mw_kda'.",
      call. = FALSE
    )
  }

  kin_ids <- as.character(kinetics_df$rxn_id)
  if (length(kin_ids) == 0L || anyNA(kin_ids) || any(!nzchar(kin_ids))) {
    stop("`kinetics_df$rxn_id` must contain non-empty IDs.", call. = FALSE)
  }
  if (anyDuplicated(kin_ids) > 0L) {
    stop("`kinetics_df$rxn_id` cannot contain duplicate entries.",
         call. = FALSE)
  }

  kcat_all <- as.numeric(kinetics_df$kcat_per_sec)
  mw_all <- as.numeric(kinetics_df$mw_kda)
  if (any(!is.finite(kcat_all) | kcat_all <= 0.0)) {
    stop("`kinetics_df$kcat_per_sec` must contain finite values > 0.",
         call. = FALSE)
  }
  if (any(!is.finite(mw_all) | mw_all <= 0.0)) {
    stop("`kinetics_df$mw_kda` must contain finite values > 0.",
         call. = FALSE)
  }

  kcat_rev_all <- kcat_all
  if ("kcat_rev_per_sec" %in% names(kinetics_df)) {
    raw_rev <- as.numeric(kinetics_df$kcat_rev_per_sec)
    has_rev_val <- !is.na(raw_rev)
    if (any(!is.finite(raw_rev[has_rev_val]) | raw_rev[has_rev_val] <= 0.0)) {
      stop(
        "`kinetics_df$kcat_rev_per_sec` must contain finite values > 0 or NA.",
        call. = FALSE
      )
    }
    kcat_rev_all[has_rev_val] <- raw_rev[has_rev_val]
  }

  n_met <- nrow(model$S)
  n_rxn <- ncol(model$S)
  hit <- match(kin_ids, model$rxn_ids)
  valid_hit <- !is.na(hit)
  if (!any(valid_hit)) {
    stop("No `kinetics_df$rxn_id` entries match `model$rxn_ids`.",
         call. = FALSE)
  }

  rxn_idx_kin <- hit[valid_hit]
  kcat_vec <- rep(NA_real_, n_rxn)
  kcat_rev_vec <- rep(NA_real_, n_rxn)
  mw_vec <- rep(NA_real_, n_rxn)
  cost_vec <- rep(0.0, n_rxn)
  cost_rev_vec <- rep(0.0, n_rxn)
  has_kin <- rep(FALSE, n_rxn)

  kcat_vec[rxn_idx_kin] <- kcat_all[valid_hit]
  kcat_rev_vec[rxn_idx_kin] <- kcat_rev_all[valid_hit]
  mw_vec[rxn_idx_kin] <- mw_all[valid_hit]
  cost_vec[rxn_idx_kin] <-
    mw_all[valid_hit] / (sigma * kcat_all[valid_hit] * 3600.0)
  cost_rev_vec[rxn_idx_kin] <-
    mw_all[valid_hit] / (sigma * kcat_rev_all[valid_hit] * 3600.0)
  has_kin[rxn_idx_kin] <- TRUE

  pathway_vec <- rep("Unassigned", n_rxn)
  if ("pathway" %in% names(kinetics_df)) {
    pw <- as.character(kinetics_df$pathway[valid_hit])
    pw[is.na(pw) | !nzchar(pw)] <- "Unassigned"
    pathway_vec[rxn_idx_kin] <- pw
  } else if ("subsystem" %in% names(kinetics_df)) {
    pw <- as.character(kinetics_df$subsystem[valid_hit])
    pw[is.na(pw) | !nzchar(pw)] <- "Unassigned"
    pathway_vec[rxn_idx_kin] <- pw
  }

  # Split reversible kinetic reactions into v_fwd >= 0 and v_rev >= 0,
  # reorient strictly negative kinetic reactions to v_rev >= 0, and append a
  # proteome-pool pseudometabolite row (sum cost_j * v_j - v_pool = 0).
  rev_split <- which(has_kin & model$lb < 0.0 & model$ub > 0.0)
  neg_only <- which(has_kin & model$ub <= 0.0 & model$lb < 0.0)
  n_rev <- length(rev_split)
  n_cols_aug <- n_rxn + n_rev + 1L
  pool_col <- n_cols_aug
  pool_row <- n_met + 1L

  lb_aug <- numeric(n_cols_aug)
  ub_aug <- numeric(n_cols_aug)
  c_aug <- numeric(n_cols_aug)

  lb_aug[seq_len(n_rxn)] <- model$lb
  ub_aug[seq_len(n_rxn)] <- model$ub
  c_aug[seq_len(n_rxn)] <- model$c

  if (n_rev > 0L) {
    lb_aug[rev_split] <- 0.0
    ub_aug[rev_split] <- model$ub[rev_split]
    rev_cols <- n_rxn + seq_len(n_rev)
    lb_aug[rev_cols] <- 0.0
    ub_aug[rev_cols] <- -model$lb[rev_split]
    c_aug[rev_cols] <- -model$c[rev_split]
  }
  if (length(neg_only) > 0L) {
    lb_aug[neg_only] <- -model$ub[neg_only]
    ub_aug[neg_only] <- -model$lb[neg_only]
    c_aug[neg_only] <- -model$c[neg_only]
  }

  lb_aug[[pool_col]] <- 0.0
  ub_aug[[pool_col]] <- as.numeric(p_tot)
  c_aug[[pool_col]] <- 0.0

  s_trip <- Matrix::summary(model$S)
  i_base <- as.integer(s_trip$i)
  j_base <- as.integer(s_trip$j)
  x_base <- as.numeric(s_trip$x)

  if (length(neg_only) > 0L) {
    neg_mask <- j_base %in% neg_only
    x_base[neg_mask] <- -x_base[neg_mask]
  }

  i_rev <- integer(0)
  j_rev <- integer(0)
  x_rev <- numeric(0)
  if (n_rev > 0L) {
    rev_map <- match(j_base, rev_split)
    keep_r <- !is.na(rev_map)
    if (any(keep_r)) {
      i_rev <- i_base[keep_r]
      j_rev <- as.integer(n_rxn + rev_map[keep_r])
      x_rev <- -x_base[keep_r]
    }
  }

  kin_base_cols <- which(has_kin)
  j_cost_base <- as.integer(kin_base_cols)
  base_costs <- cost_vec
  if (length(neg_only) > 0L) {
    base_costs[neg_only] <- cost_rev_vec[neg_only]
  }
  x_cost_base <- as.numeric(base_costs[kin_base_cols])

  j_cost_rev <- if (n_rev > 0L) {
    as.integer(n_rxn + seq_len(n_rev))
  } else {
    integer(0)
  }
  x_cost_rev <- if (n_rev > 0L) {
    as.numeric(cost_rev_vec[rev_split])
  } else {
    numeric(0)
  }

  n_pool_nz <- length(j_cost_base) + length(j_cost_rev) + 1L
  i_pool <- rep(as.integer(pool_row), n_pool_nz)
  j_pool <- c(j_cost_base, j_cost_rev, as.integer(pool_col))
  x_pool <- c(x_cost_base, x_cost_rev, -1.0)

  s_aug <- Matrix::sparseMatrix(
    i = c(i_base, i_rev, i_pool),
    j = c(j_base, j_rev, j_pool),
    x = c(x_base, x_rev, x_pool),
    dims = c(pool_row, n_cols_aug),
    repr = "C"
  )

  maximize <- resolve_maximize(model, NULL)
  sol <- if (method == "pfba") {
    cpp_solve_pfba(
      s_aug, lb_aug, ub_aug, c_aug, maximize, 1e-9,
      as.integer(n_cols_aug - 1L)
    )
  } else {
    cpp_solve_fba(s_aug, lb_aug, ub_aug, c_aug, maximize)
  }

  status_str <- as.character(sol$status)
  is_opt <- identical(status_str, "Optimal") &&
    length(sol$primal) == n_cols_aug

  if (!is_opt) {
    fluxes_df <- data.frame(
      rxn_id = model$rxn_ids,
      flux = rep(NA_real_, n_rxn),
      enzyme_conc_mmol = rep(NA_real_, n_rxn),
      proteome_mass_g = rep(NA_real_, n_rxn),
      proteome_fraction = rep(NA_real_, n_rxn),
      pathway = pathway_vec,
      stringsAsFactors = FALSE
    )
    return(list(
      obj_val = NA_real_,
      status = status_str,
      method = method,
      sigma = as.numeric(sigma),
      fluxes = fluxes_df,
      proteome_used = NA_real_,
      proteome_pool = as.numeric(p_tot),
      proteome_shadow_price = NA_real_
    ))
  }

  v_aug <- as.numeric(sol$primal)
  v_net <- v_aug[seq_len(n_rxn)]
  v_fwd_use <- pmax(v_net, 0.0)
  v_rev_use <- pmax(-v_net, 0.0)

  if (n_rev > 0L) {
    v_fwd <- v_aug[rev_split]
    v_rev <- v_aug[n_rxn + seq_len(n_rev)]
    v_net[rev_split] <- v_fwd - v_rev
    v_fwd_use[rev_split] <- v_fwd
    v_rev_use[rev_split] <- v_rev
  }
  if (length(neg_only) > 0L) {
    v_neg <- v_aug[neg_only]
    v_net[neg_only] <- -v_neg
    v_fwd_use[neg_only] <- 0.0
    v_rev_use[neg_only] <- v_neg
  }

  prot_mass <- ifelse(
    has_kin,
    cost_vec * v_fwd_use + cost_rev_vec * v_rev_use,
    0.0
  )
  enz_conc <- ifelse(
    has_kin,
    v_fwd_use / (sigma * kcat_vec * 3600.0) +
      v_rev_use / (sigma * kcat_rev_vec * 3600.0),
    0.0
  )
  prot_frac <- prot_mass / as.numeric(p_tot)
  prot_used <- sum(prot_mass)

  # Shadow price of the proteome pool constraint (d obj / d p_tot)
  p1_duals <- if (method == "pfba" && !is.null(sol$phase1_col_duals)) {
    sol$phase1_col_duals
  } else {
    sol$col_duals
  }
  prot_sp <- if (length(p1_duals) == n_cols_aug) {
    as.numeric(p1_duals[[pool_col]])
  } else {
    NA_real_
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = v_net,
    enzyme_conc_mmol = enz_conc,
    proteome_mass_g = prot_mass,
    proteome_fraction = prot_frac,
    pathway = pathway_vec,
    stringsAsFactors = FALSE
  )

  list(
    obj_val = as.numeric(sol$obj_val),
    status = status_str,
    method = method,
    sigma = as.numeric(sigma),
    fluxes = fluxes_df,
    proteome_used = as.numeric(prot_used),
    proteome_pool = as.numeric(p_tot),
    proteome_shadow_price = prot_sp
  )
}

# Proteome allocation diagnostics ----

#' Summarize Proteome Usage by Reaction and Subsystem
#'
#' Ranks catalytic bottlenecks and aggregates enzyme mass allocation across
#' metabolic pathways or subsystems from the output of `run_smoment()`.
#'
#' @param smoment_res List returned by `run_smoment()`.
#' @param model Optional `MetabolicModel` object supplying reaction subsystem
#'   annotations (`model$subsystems`) if present.
#' @param top_n Maximum number of top enzyme-consuming reactions to return
#'   (default `15L`).
#' @return A list with `top_reactions` (`data.frame`), `subsystems`
#'   (`data.frame`), and `summary` (list of pool usage and saturation metrics).
#' @export
#' @examples
#' mod_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' kin_path <- system.file("extdata", "ecoli_kinetics.csv", package = "cbmR")
#' mod <- read_model(mod_path)
#' kin <- utils::read.csv(kin_path, stringsAsFactors = FALSE)
#' res <- run_smoment(mod, kin, p_tot = 0.25, sigma = 0.5)
#' diag <- analyze_proteome_allocation(res, top_n = 10L)
#' head(diag$subsystems)
analyze_proteome_allocation <- function(smoment_res,
                                        model = NULL,
                                        top_n = 15L) {
  if (!is.list(smoment_res) || !is.data.frame(smoment_res$fluxes)) {
    stop("`smoment_res` must be a result list from `run_smoment()`.",
         call. = FALSE)
  }
  req_cols <- c(
    "rxn_id", "flux", "enzyme_conc_mmol",
    "proteome_mass_g", "proteome_fraction"
  )
  if (!all(req_cols %in% names(smoment_res$fluxes))) {
    stop("`smoment_res$fluxes` is missing required proteome columns.",
         call. = FALSE)
  }
  if (!is.numeric(top_n) || length(top_n) != 1L ||
      !is.finite(top_n) || top_n < 1L) {
    stop("`top_n` must be a positive finite integer.", call. = FALSE)
  }

  df <- smoment_res$fluxes
  n_rxn <- nrow(df)

  df_pw <- if ("pathway" %in% names(df)) {
    as.character(df$pathway)
  } else if ("subsystem" %in% names(df)) {
    as.character(df$subsystem)
  } else {
    rep("Unassigned", n_rxn)
  }
  df_pw[is.na(df_pw) | !nzchar(df_pw)] <- "Unassigned"

  sub_vec <- if (!is.null(model) && inherits(model, "MetabolicModel") &&
                 !is.null(model$subsystems) &&
                 length(model$subsystems) == n_rxn) {
    m_sub <- as.character(model$subsystems)
    m_sub[is.na(m_sub)] <- ""
    ifelse(nzchar(m_sub), m_sub, df_pw)
  } else {
    df_pw
  }
  sub_vec[is.na(sub_vec) | !nzchar(sub_vec)] <- "Unassigned"

  mass_v <- as.numeric(df$proteome_mass_g)
  frac_v <- as.numeric(df$proteome_fraction)
  active <- is.finite(mass_v) & is.finite(frac_v) & mass_v > 1e-12

  rxn_tbl <- data.frame(
    rxn_id = as.character(df$rxn_id[active]),
    subsystem = sub_vec[active],
    flux = as.numeric(df$flux[active]),
    enzyme_conc_mmol = as.numeric(df$enzyme_conc_mmol[active]),
    proteome_mass_g = mass_v[active],
    proteome_fraction = frac_v[active],
    proteome_pct = 100.0 * frac_v[active],
    stringsAsFactors = FALSE
  )

  if (nrow(rxn_tbl) > 0L) {
    ord <- order(rxn_tbl$proteome_fraction, decreasing = TRUE)
    rxn_tbl <- rxn_tbl[ord, , drop = FALSE]
    rxn_tbl$cumulative_pct <- cumsum(rxn_tbl$proteome_pct)
    rxn_tbl$is_bottleneck <- rxn_tbl$proteome_fraction >= 0.05
    rownames(rxn_tbl) <- NULL
  } else {
    rxn_tbl$cumulative_pct <- numeric(0)
    rxn_tbl$is_bottleneck <- logical(0)
  }

  n_show <- min(as.integer(top_n), nrow(rxn_tbl))
  top_rxns <- if (n_show > 0L) {
    rxn_tbl[seq_len(n_show), , drop = FALSE]
  } else {
    rxn_tbl
  }

  if (nrow(rxn_tbl) > 0L) {
    agg_mass <- stats::aggregate(
      proteome_mass_g ~ subsystem, data = rxn_tbl, FUN = sum
    )
    agg_frac <- stats::aggregate(
      proteome_fraction ~ subsystem, data = rxn_tbl, FUN = sum
    )
    agg_cnt <- stats::aggregate(
      rxn_id ~ subsystem, data = rxn_tbl, FUN = length
    )
    sub_tbl <- data.frame(
      subsystem = as.character(agg_mass$subsystem),
      n_rxns = as.integer(agg_cnt$rxn_id),
      proteome_mass_g = as.numeric(agg_mass$proteome_mass_g),
      proteome_fraction = as.numeric(agg_frac$proteome_fraction),
      proteome_pct = 100.0 * as.numeric(agg_frac$proteome_fraction),
      stringsAsFactors = FALSE
    )
    sub_tbl <- sub_tbl[order(sub_tbl$proteome_fraction, decreasing = TRUE), ,
                       drop = FALSE]
    rownames(sub_tbl) <- NULL
  } else {
    sub_tbl <- data.frame(
      subsystem = character(0),
      n_rxns = integer(0),
      proteome_mass_g = numeric(0),
      proteome_fraction = numeric(0),
      proteome_pct = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  p_used <- as.numeric(smoment_res$proteome_used)
  p_pool <- as.numeric(smoment_res$proteome_pool)
  p_sp <- as.numeric(smoment_res$proteome_shadow_price)
  util_pct <- if (is.finite(p_used) && is.finite(p_pool) && p_pool > 0.0) {
    100.0 * p_used / p_pool
  } else {
    NA_real_
  }
  is_sat <- is.finite(p_used) && is.finite(p_pool) &&
    (p_used >= 0.999 * p_pool || (is.finite(p_sp) && abs(p_sp) > 1e-6))

  list(
    top_reactions = top_rxns,
    subsystems = sub_tbl,
    summary = list(
      proteome_used = p_used,
      proteome_pool = p_pool,
      utilization_pct = util_pct,
      proteome_shadow_price = p_sp,
      is_saturated = is_sat
    )
  )
}
