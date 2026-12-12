# Quantitative GPR expression mapping ----

.resolve_gene_expr <- function(model, gene_expr) {
  if (is.null(gene_expr)) {
    if (is.null(model$omics)) {
      stop(
        "`gene_expr` must be supplied or attached via `model$set_omics()`.",
        call. = FALSE
      )
    }
    gene_expr <- model$omics
    if (is.matrix(gene_expr)) {
      if (ncol(gene_expr) != 1L || is.null(rownames(gene_expr))) {
        stop(
          "Stored `model$omics` matrix must have 1 column and gene rownames.",
          call. = FALSE
        )
      }
      gene_expr <- stats::setNames(
        as.numeric(gene_expr[, 1L]),
        rownames(gene_expr)
      )
    }
  }
  if (!is.numeric(gene_expr) || is.null(names(gene_expr))) {
    stop(
      "`gene_expr` must be a named numeric vector of gene expression values.",
      call. = FALSE
    )
  }
  gene_expr
}

#' Map gene expression values onto reactions using GPR rules
#'
#' Evaluates boolean Gene-Protein-Reaction (GPR) expressions quantitatively,
#' applying `min` across `AND` enzyme complexes and either `max` (`sum_or =
#' FALSE`, GIMME/iMAT convention) or `sum` (`sum_or = TRUE`, E-Flux convention)
#' across `OR` isoenzymes.
#'
#' @param model A `MetabolicModel` instance.
#' @param gene_expr Optional named numeric vector of gene expression values. If
#'   `NULL`, uses `model$omics` when attached via `model$set_omics()`.
#' @param sum_or Logical; if `TRUE`, sums isoenzyme branches in `OR` rules;
#'   otherwise takes their maximum.
#' @param na_rm Logical; if `TRUE`, missing subunits in an `AND` complex are
#'   ignored rather than propagating `NA` to the whole complex.
#' @return A named numeric vector of reaction-level expression scores (length
#'   `ncol(model$S)`).
#' @importFrom stats setNames
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' csv <- system.file("extdata", "ecoli_transcriptomics.csv", package = "cbmR")
#' df <- utils::read.csv(csv)
#' expr <- stats::setNames(df$aerobic, df$gene_id)
#' rxn_scores <- map_gene_expression(mod, expr)
#' head(rxn_scores[!is.na(rxn_scores)])
map_gene_expression <- function(model,
                                gene_expr = NULL,
                                sum_or = FALSE,
                                na_rm = FALSE) {
  check_model(model)
  gene_expr <- .resolve_gene_expr(model, gene_expr)
  stopifnot(
    is.logical(sum_or),
    length(sum_or) == 1L,
    is.logical(na_rm),
    length(na_rm) == 1L
  )

  n_rxn <- ncol(model$S)
  if (is.null(model$gpr)) {
    res <- rep(NA_real_, n_rxn)
    names(res) <- model$rxn_ids
    return(res)
  }

  res <- as.numeric(
    cpp_map_gpr_expression(model$gpr, gene_expr, isTRUE(sum_or), isTRUE(na_rm))
  )
  names(res) <- model$rxn_ids
  res
}

# Continuous transcriptomic integration (E-Flux and GIMME) ----

#' Run E-Flux expression-scaled flux balance analysis
#'
#' Scales reaction flux capacities proportionally to mapped gene expression
#' without ever expanding bounds beyond the model's original `[lb, ub]` limits.
#'
#' @param model A `MetabolicModel` instance.
#' @param gene_expr Optional named numeric vector of gene expression values
#'   (falls back to `model$omics` when `NULL`).
#' @param max_bound Maximum flux bound assigned to the most highly expressed
#'   reaction.
#' @param sum_or Logical; `OR` aggregation mode (`TRUE` by default for E-Flux).
#' @param na_rm Logical; ignore missing subunits in `AND` complexes.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @return A list with `obj_val`, `status`, `rxn_expr`, `fluxes`, and
#'   `metabolites`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' csv <- system.file("extdata", "ecoli_transcriptomics.csv", package = "cbmR")
#' df <- utils::read.csv(csv)
#' expr <- stats::setNames(df$aerobic, df$gene_id)
#' res <- run_eflux(mod, expr, max_bound = 20)
#' res$obj_val
run_eflux <- function(model,
                      gene_expr = NULL,
                      max_bound = 1000.0,
                      sum_or = TRUE,
                      na_rm = FALSE,
                      sense = NULL) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(
    is.numeric(max_bound),
    length(max_bound) == 1L,
    is.finite(max_bound),
    max_bound > 0.0
  )

  rxn_expr <- map_gene_expression(
    model, gene_expr, sum_or = sum_or, na_rm = na_rm
  )
  sol <- cpp_solve_eflux(
    model$S,
    model$lb,
    model$ub,
    model$c,
    rxn_expr,
    as.numeric(max_bound),
    maximize
  )
  tabs <- extract_lp_tables(model, sol)

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = tabs$flux_vec,
    rxn_expr = rxn_expr,
    reduced_cost = tabs$fluxes$reduced_cost,
    stringsAsFactors = FALSE
  )

  list(
    obj_val = as.numeric(sol$obj_val),
    status = as.character(sol$status),
    rxn_expr = rxn_expr,
    fluxes = fluxes_df,
    metabolites = tabs$metabolites
  )
}

#' Run Gene Inactivity Moderated by Metabolism and Expression (GIMME)
#'
#' Finds a steady-state flux distribution maintaining at least `obj_frac` of the
#' optimal objective while minimizing inconsistency with low-expression
#' reactions below `cutoff`.
#'
#' @param model A `MetabolicModel` instance.
#' @param gene_expr Optional named numeric vector of gene expression values
#'   (falls back to `model$omics` when `NULL`).
#' @param cutoff Expression threshold below which flux is penalized.
#' @param obj_frac Required fraction of optimal FBA objective (`0` to `1`).
#' @param sum_or Logical; `OR` aggregation mode (`FALSE` by default for GIMME).
#' @param na_rm Logical; ignore missing subunits in `AND` complexes.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @return A list with `obj_val`, `inconsistency_score`, `status`, `rxn_expr`,
#'   `fluxes`, and `metabolites`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' csv <- system.file("extdata", "ecoli_transcriptomics.csv", package = "cbmR")
#' df <- utils::read.csv(csv)
#' expr <- stats::setNames(df$anaerobic, df$gene_id)
#' res <- run_gimme(mod, expr, cutoff = 25, obj_frac = 0.8)
#' res$inconsistency_score
run_gimme <- function(model,
                      gene_expr = NULL,
                      cutoff,
                      obj_frac = 0.8,
                      sum_or = FALSE,
                      na_rm = FALSE,
                      sense = NULL) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(
    is.numeric(cutoff),
    length(cutoff) == 1L,
    is.finite(cutoff),
    is.numeric(obj_frac),
    length(obj_frac) == 1L,
    is.finite(obj_frac),
    obj_frac >= 0.0,
    obj_frac <= 1.0
  )

  rxn_expr <- map_gene_expression(
    model, gene_expr, sum_or = sum_or, na_rm = na_rm
  )
  sol <- cpp_solve_gimme(
    model$S,
    model$lb,
    model$ub,
    model$c,
    rxn_expr,
    as.numeric(cutoff),
    as.numeric(obj_frac),
    maximize
  )
  tabs <- extract_lp_tables(model, sol)

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = tabs$flux_vec,
    rxn_expr = rxn_expr,
    reduced_cost = tabs$fluxes$reduced_cost,
    stringsAsFactors = FALSE
  )

  list(
    obj_val = as.numeric(sol$obj_val),
    inconsistency_score = as.numeric(sol$inconsistency_score),
    status = as.character(sol$status),
    rxn_expr = rxn_expr,
    fluxes = fluxes_df,
    metabolites = tabs$metabolites
  )
}

# Discrete transcriptomic integration (iMAT) ----

#' Run Integrative Metabolic Analysis Tool (iMAT)
#'
#' Classifies reactions into high-expression (`R_H`) and low-expression (`R_L`)
#' quantiles and solves a MILP maximizing consistency between expression state
#' and active/inactive metabolic fluxes.
#'
#' @param model A `MetabolicModel` instance.
#' @param gene_expr Optional named numeric vector of gene expression values
#'   (falls back to `model$omics` when `NULL`).
#' @param low_quant Lower quantile threshold defining `R_L`.
#' @param high_quant Upper quantile threshold defining `R_H`.
#' @param eps Minimum absolute flux required to count an `R_H` reaction active.
#' @param sum_or Logical; `OR` aggregation mode.
#' @param na_rm Logical; ignore missing subunits in `AND` complexes.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `imat_score`, `states`, `rxn_expr`, `fluxes`,
#'   and `mip_gap`.
#' @importFrom stats quantile
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' csv <- system.file("extdata", "ecoli_transcriptomics.csv", package = "cbmR")
#' df <- utils::read.csv(csv)
#' expr <- stats::setNames(df$aerobic, df$gene_id)
#' res <- run_imat(mod, expr, time_limit = 10)
#' res$imat_score
run_imat <- function(model,
                     gene_expr = NULL,
                     low_quant = 0.25,
                     high_quant = 0.75,
                     eps = 1.0,
                     sum_or = FALSE,
                     na_rm = FALSE,
                     time_limit = 60.0,
                     mip_gap = 1e-4,
                     n_threads = 1L) {
  check_model(model)
  stopifnot(
    is.numeric(low_quant),
    length(low_quant) == 1L,
    is.finite(low_quant),
    low_quant >= 0.0,
    low_quant <= 1.0,
    is.numeric(high_quant),
    length(high_quant) == 1L,
    is.finite(high_quant),
    high_quant >= low_quant,
    high_quant <= 1.0,
    is.numeric(eps),
    length(eps) == 1L,
    is.finite(eps),
    eps > 0.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  rxn_expr <- map_gene_expression(
    model, gene_expr, sum_or = sum_or, na_rm = na_rm
  )
  valid_expr <- rxn_expr[!is.na(rxn_expr)]

  if (length(valid_expr) == 0L) {
    rh_idx0 <- integer(0)
    rl_idx0 <- integer(0)
  } else {
    q_vals <- stats::quantile(
      valid_expr,
      probs = c(low_quant, high_quant),
      na.rm = TRUE,
      names = FALSE
    )
    if (q_vals[2L] <= q_vals[1L]) {
      rh_mask <- !is.na(rxn_expr) & (rxn_expr > q_vals[2L])
      rl_mask <- !is.na(rxn_expr) & (rxn_expr < q_vals[1L]) & !rh_mask
    } else {
      rh_mask <- !is.na(rxn_expr) & (rxn_expr >= q_vals[2L])
      rl_mask <- !is.na(rxn_expr) & (rxn_expr <= q_vals[1L]) & !rh_mask
    }
    rh_idx0 <- as.integer(which(rh_mask) - 1L)
    rl_idx0 <- as.integer(which(rl_mask) - 1L)
  }

  res <- cpp_solve_imat(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    rh_idx = rh_idx0,
    rl_idx = rl_idx0,
    eps = as.numeric(eps),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  n_rxn <- length(model$rxn_ids)
  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }
  state_vec <- if (length(res$states) == n_rxn) {
    as.integer(res$states)
  } else {
    rep(NA_integer_, n_rxn)
  }

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    state = state_vec,
    rxn_expr = rxn_expr,
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    imat_score = as.numeric(res$imat_score),
    states = state_vec,
    rxn_expr = rxn_expr,
    fluxes = fluxes_df,
    mip_gap = as.numeric(res$mip_gap)
  )
}
