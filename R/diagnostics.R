# Structural diagnostics and minimal media ----

#' Detect Dead-End Metabolites and Reactions
#'
#' Iteratively prunes metabolites that cannot be both produced and consumed
#' (or have degree <= 1) until reaching a topological fixed point.
#'
#' @param model A `MetabolicModel` object.
#' @return A list with `dead_end_mets`, `dead_end_rxns`, `dead_end_met_idx`,
#'   `dead_end_rxn_idx`, `root_no_production`, `root_no_consumption`, and
#'   `iterations`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' de <- find_dead_ends(mod)
#' length(de$dead_end_mets)
find_dead_ends <- function(model) {
  check_model(model)

  res <- cpp_find_dead_ends(
    S = model$S,
    lb = model$lb,
    ub = model$ub
  )

  met_idx1 <- as.integer(res$dead_end_mets) + 1L
  rxn_idx1 <- as.integer(res$dead_end_rxns) + 1L
  no_prod1 <- as.integer(res$root_no_production) + 1L
  no_cons1 <- as.integer(res$root_no_consumption) + 1L

  list(
    dead_end_mets = model$met_ids[met_idx1],
    dead_end_rxns = model$rxn_ids[rxn_idx1],
    dead_end_met_idx = met_idx1,
    dead_end_rxn_idx = rxn_idx1,
    root_no_production = model$met_ids[no_prod1],
    root_no_consumption = model$met_ids[no_cons1],
    iterations = as.integer(res$iterations)
  )
}

#' Detect Flux-Blocked Reactions
#'
#' Runs unconstrained FVA (`opt_frac = 0`) and flags reactions whose minimum
#' and maximum feasible fluxes are both within `tol` of zero.
#'
#' @param model A `MetabolicModel` object.
#' @param tol Absolute tolerance for zero flux.
#' @param n_threads Number of OpenMP threads.
#' @return A list with `blocked_rxns`, `blocked_indices`, `n_blocked`, and
#'   `fva`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' blk <- find_blocked_reactions(mod, n_threads = 1L)
#' blk$n_blocked
find_blocked_reactions <- function(model, tol = 1e-9, n_threads = 1L) {
  check_model(model)
  stopifnot(
    is.numeric(tol),
    length(tol) == 1L,
    is.finite(tol),
    tol >= 0.0
  )
  check_threads(n_threads)

  fva_df <- run_fva(
    model = model,
    opt_frac = 0.0,
    n_threads = as.integer(n_threads)
  )
  blocked_mask <- !is.na(fva_df$min_flux) &
    !is.na(fva_df$max_flux) &
    abs(fva_df$min_flux) <= tol &
    abs(fva_df$max_flux) <= tol

  blk_idx <- which(blocked_mask)
  list(
    blocked_rxns = model$rxn_ids[blk_idx],
    blocked_indices = as.integer(blk_idx),
    n_blocked = length(blk_idx),
    fva = fva_df
  )
}

#' Double-Gene Deletion and Synthetic Lethality Screen
#'
#' Screens all non-essential gene pairs in parallel using compiled RPN GPR
#' evaluation, dual-basis warm-starts, and OpenMP. Also computes multiplicative
#' fitness epistasis (`f_12 - f_1 * f_2`).
#'
#' @param model A `MetabolicModel` object with GPR rules.
#' @param genes Optional character vector of genes to screen; defaults to
#'   `model$genes`.
#' @param lethal_frac Growth fraction relative to wild-type below which a
#'   knockout is classified as lethal.
#' @param n_threads Number of OpenMP threads.
#' @param only_lethal Logical; if `TRUE`, return only synthetic lethal pairs
#'   (recommended for genome-scale networks to keep output compact).
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @return A `data.frame` with `gene_1`, `gene_2`, `obj_val`, `epistasis`, and
#'   `is_synthetic_lethal`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' dko <- simulate_double_gene_ko(
#'   mod,
#'   genes = mod$genes[1:15],
#'   n_threads = 1L,
#'   only_lethal = TRUE
#' )
#' head(dko)
simulate_double_gene_ko <- function(model,
                                    genes = NULL,
                                    lethal_frac = 0.01,
                                    n_threads = 1L,
                                    only_lethal = FALSE,
                                    sense = NULL) {
  check_model(model)
  if (is.null(model$gpr)) {
    stop("Model does not contain GPR rules.", call. = FALSE)
  }
  maximize <- resolve_maximize(model, sense)

  gene_vec <- if (is.null(genes)) {
    if (is.null(model$genes)) {
      stop(
        "Model defines no genes and `genes` was not supplied.",
        call. = FALSE
      )
    }
    as.character(model$genes)
  } else {
    as.character(genes)
  }
  gene_vec <- unique(gene_vec[!is.na(gene_vec) & nzchar(gene_vec)])

  stopifnot(
    is.numeric(lethal_frac),
    length(lethal_frac) == 1L,
    is.finite(lethal_frac),
    lethal_frac >= 0.0,
    lethal_frac <= 1.0,
    is.logical(only_lethal),
    length(only_lethal) == 1L,
    !is.na(only_lethal)
  )
  check_threads(n_threads)

  cpp_double_gene_ko(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    gpr_rules = model$gpr,
    genes = gene_vec,
    lethal_frac = as.numeric(lethal_frac),
    n_threads = as.integer(n_threads),
    only_lethal = as.logical(only_lethal),
    maximize = maximize
  )
}

#' Minimal Growth Medium via MILP
#'
#' Identifies the minimum number of external exchange substrates required to
#' sustain at least `min_bio_frac` of optimal biomass production.
#'
#' @param model A `MetabolicModel` object.
#' @param bio_rxn Reaction ID or 1-based index of the biomass reaction. If
#'   `NULL`, uses the first reaction with positive objective coefficient.
#' @param min_bio_frac Minimum fraction of optimal biomass growth (`0` to `1`).
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative MIP optimality gap tolerance.
#' @param exch_rxns Optional vector of exchange reaction IDs or 1-based
#'   indices. If `NULL`, exchange reactions are detected automatically
#'   (preferring `EX_*` prefixes and excluding `DM_*` / `SK_*` demand and sink
#'   reactions).
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `n_substrates`, `substrates`,
#'   `active_exch_indices`, `media`, `fluxes`, `min_bio`, and `mip_gap`.
#'
#' @importFrom Matrix colSums
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' mm <- find_minimal_media(mod, min_bio_frac = 0.9)
#' mm$substrates
find_minimal_media <- function(model,
                               bio_rxn = NULL,
                               min_bio_frac = 0.9,
                               time_limit = 60.0,
                               mip_gap = 1e-4,
                               exch_rxns = NULL,
                               n_threads = 1L) {
  check_model(model)
  stopifnot(
    is.numeric(min_bio_frac),
    length(min_bio_frac) == 1L,
    is.finite(min_bio_frac),
    min_bio_frac >= 0.0,
    min_bio_frac <= 1.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  n_rxn <- ncol(model$S)
  bio_idx1 <- if (is.null(bio_rxn)) {
    hit <- which(model$c > 0.0)
    if (length(hit) == 0L) {
      stop("No reaction with c > 0 found; specify `bio_rxn`.", call. = FALSE)
    }
    as.integer(hit[[1L]])
  } else {
    idx <- resolve_rxn_idx(model, bio_rxn)
    if (length(idx) != 1L) {
      stop("`bio_rxn` must identify a single reaction.", call. = FALSE)
    }
    idx
  }

  c_bio <- numeric(n_rxn)
  c_bio[[bio_idx1]] <- 1.0
  wt_sol <- cpp_solve_fba(model$S, model$lb, model$ub, c_bio, TRUE)
  if (wt_sol$status != "Optimal") {
    stop(
      "Base model did not reach an optimal solution for `bio_rxn`.",
      call. = FALSE
    )
  }
  min_bio <- as.numeric(min_bio_frac) * as.numeric(wt_sol$obj_val)

  exch_idx1 <- if (is.null(exch_rxns)) {
    ex_named <- grepl("^(R_)?EX_", model$rxn_ids)
    nnz_col <- Matrix::colSums(model$S != 0)
    not_dm_sk <- !grepl("^(R_)?(DM|SK)_", model$rxn_ids)
    boundary <- (nnz_col == 1L) & not_dm_sk
    as.integer(which(ex_named | boundary))
  } else {
    unique(resolve_rxn_idx(model, exch_rxns))
  }

  if (length(exch_idx1) == 0L) {
    stop("No exchange reactions detected in model.", call. = FALSE)
  }

  res <- cpp_find_minimal_media(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    bio_idx = as.integer(bio_idx1 - 1L),
    min_bio = as.numeric(min_bio),
    exch_idx = as.integer(exch_idx1 - 1L),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  act_idx1 <- as.integer(res$active_exch_indices) + 1L
  sub_ids <- model$rxn_ids[act_idx1]

  flux_vec <- if (length(res$fluxes) == n_rxn) {
    as.numeric(res$fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }

  col_sums_act <- if (length(act_idx1) > 0L) {
    as.numeric(Matrix::colSums(model$S[, act_idx1, drop = FALSE]))
  } else {
    numeric(0)
  }
  uptake_vals <- ifelse(
    col_sums_act > 0.0, flux_vec[act_idx1], -flux_vec[act_idx1]
  )

  media_df <- data.frame(
    rxn_id = sub_ids,
    flux = flux_vec[act_idx1],
    uptake = uptake_vals,
    stringsAsFactors = FALSE
  )
  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = flux_vec,
    stringsAsFactors = FALSE
  )

  list(
    status = res$status,
    n_substrates = as.integer(res$n_substrates),
    substrates = sub_ids,
    active_exch_indices = act_idx1,
    media = media_df,
    fluxes = fluxes_df,
    min_bio = min_bio,
    mip_gap = as.numeric(res$mip_gap)
  )
}
