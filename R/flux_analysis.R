# Core FBA, pFBA, FVA, gene KO, and loopless solvers ----

#' Flux Balance Analysis (FBA)
#'
#' Solves the steady-state linear program `S v = 0`, `lb <= v <= ub` optimizing
#' `c^T v` using the HiGHS LP solver.
#'
#' @param model A `MetabolicModel` object.
#' @param sense Optimization direction: `"max"` (default) or `"min"`. If `NULL`,
#'   uses `model$obj_sense`.
#' @return A list with components `obj_val`, `status`, `fluxes` (data.frame of
#'   `rxn_id`, `flux`, `reduced_cost`), and `metabolites` (data.frame of
#'   `met_id`, `shadow_price`).
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' sol <- run_fba(mod)
#' sol$obj_val
run_fba <- function(model, sense = NULL) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  sol <- cpp_solve_fba(model$S, model$lb, model$ub, model$c, maximize)
  tabs <- extract_lp_tables(model, sol)

  list(
    obj_val = sol$obj_val,
    status = sol$status,
    fluxes = tabs$fluxes,
    metabolites = tabs$metabolites
  )
}

#' Parsimonious Flux Balance Analysis (pFBA)
#'
#' Minimizes the total absolute flux (L1 norm) subject to maintaining the
#' optimal FBA objective value within tolerance `tol`.
#'
#' @param model A `MetabolicModel` object.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @param tol Numerical tolerance when fixing the optimal objective value.
#' @return A list with `obj_val`, `l1_norm`, `status`, `fluxes`, and
#'   `metabolites`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' pfba <- run_pfba(mod)
#' pfba$l1_norm
run_pfba <- function(model, sense = NULL, tol = 1e-9) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  sol <- cpp_solve_pfba(
    model$S,
    model$lb,
    model$ub,
    model$c,
    maximize,
    as.numeric(tol)
  )
  tabs <- extract_lp_tables(model, sol)

  list(
    obj_val = sol$obj_val,
    l1_norm = sum(abs(tabs$flux_vec)),
    status = sol$status,
    fluxes = tabs$fluxes,
    metabolites = tabs$metabolites
  )
}

#' Flux Variability Analysis (FVA)
#'
#' Computes minimum and maximum feasible fluxes for every reaction in parallel
#' using OpenMP, Primal Simplex warm-starts, and lock-free bound pruning.
#'
#' @param model A `MetabolicModel` object.
#' @param opt_frac Fraction of the optimal objective value to enforce (`0` to
#'   `1`). Use `0` to omit the objective constraint altogether.
#' @param n_threads Number of OpenMP threads.
#' @param sense Optimization direction of the base objective (`"max"` or
#'   `"min"`). If `NULL`, uses `model$obj_sense`.
#' @return A `data.frame` with columns `rxn_id`, `min_flux`, `max_flux`, and
#'   `span`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' fva <- run_fva(mod, opt_frac = 0.95, n_threads = 1L)
#' head(fva[order(fva$span, decreasing = TRUE), ])
run_fva <- function(model, opt_frac = 1.0, n_threads = 1L, sense = NULL) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(
    is.numeric(opt_frac),
    length(opt_frac) == 1L,
    is.finite(opt_frac),
    opt_frac >= 0.0,
    opt_frac <= 1.0
  )
  check_threads(n_threads)

  fva_res <- cpp_solve_fva(
    model$S,
    model$lb,
    model$ub,
    model$c,
    as.numeric(opt_frac),
    as.integer(n_threads),
    maximize
  )

  min_v <- as.numeric(fva_res$min_flux)
  max_v <- as.numeric(fva_res$max_flux)

  data.frame(
    rxn_id = model$rxn_ids,
    min_flux = min_v,
    max_flux = max_v,
    span = max_v - min_v,
    stringsAsFactors = FALSE
  )
}

#' Single-Gene Deletion Analysis
#'
#' Evaluates single-gene knockouts by compiling GPR rules to flat RPN bytecode,
#' identifying inactivated reactions, and solving the resulting FBA problems in
#' parallel with OpenMP and dual-basis warm-starts.
#'
#' @param model A `MetabolicModel` object with GPR rules.
#' @param genes Optional character vector of genes to knock out; defaults to
#'   `model$genes`.
#' @param n_threads Number of OpenMP threads.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @return A `data.frame` with columns `gene_id`, `obj_val`, and `status`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' ko <- simulate_gene_ko(mod, genes = mod$genes[1:10], n_threads = 1L)
#' head(ko)
simulate_gene_ko <- function(model,
                             genes = NULL,
                             n_threads = 1L,
                             sense = NULL) {
  check_model(model)
  if (is.null(model$gpr)) {
    stop("Model does not contain GPR rules.", call. = FALSE)
  }
  maximize <- resolve_maximize(model, sense)
  check_threads(n_threads)

  target_genes <- if (is.null(genes)) model$genes else as.character(genes)
  target_genes <- unique(
    target_genes[!is.na(target_genes) & nzchar(target_genes)]
  )
  if (length(target_genes) == 0L) {
    stop(
      "No genes provided for single-gene knockout simulation.",
      call. = FALSE
    )
  }

  ko_res <- cpp_single_gene_ko(
    model$S,
    model$lb,
    model$ub,
    model$c,
    model$gpr,
    target_genes,
    as.integer(n_threads),
    maximize
  )

  data.frame(
    gene_id = as.character(ko_res$gene),
    obj_val = as.numeric(ko_res$obj_val),
    status = as.character(ko_res$status),
    stringsAsFactors = FALSE
  )
}

# Helper to detect internal (non-boundary) reactions for loopless analysis
.detect_internal_rxns <- function(model, internal_rxns = NULL) {
  if (!is.null(internal_rxns)) {
    return(unique(resolve_rxn_idx(model, internal_rxns)))
  }
  s_mat <- model$S
  has_neg <- Matrix::colSums(s_mat < 0) > 0
  has_pos <- Matrix::colSums(s_mat > 0) > 0
  not_boundary_name <- !grepl("^(R_)?(EX|DM|SK)_", model$rxn_ids)
  as.integer(which(has_neg & has_pos & not_boundary_name))
}

#' Loopless Flux Balance Analysis (CycleFreeFlux)
#'
#' Computes a thermodynamically loop-free optimal flux distribution using the
#' LP-based CycleFreeFlux algorithm (Desouki et al., 2015). Eliminates internal
#' futile cycles in a single linear program while preserving all exchange fluxes
#' and the optimal FBA objective value.
#'
#' @details CycleFreeFlux assumes the linear objective `model$c` does not place
#'   nonzero weight on reactions participating in internal futile cycles (which
#'   holds for standard biomass and exchange objectives).
#'
#' @param model A `MetabolicModel` object.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @param internal_rxns Optional character IDs or 1-based indices of internal
#'   reactions. When `NULL`, automatically selects non-exchange reactions that
#'   both consume and produce metabolites in `model$S`.
#' @param tol Numerical tolerance when preserving the optimal objective value.
#' @return A list with `obj_val`, `l1_internal`, `fba_l1_internal`, `status`,
#'   `fluxes`, and `metabolites`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, 1, 0, 0, 1, -1, -1),
#'   nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = c(0, 0, 0, 0), ub = c(10, 100, 100, 10),
#'   c = c(0, 0, 0, 1), rxn_ids = c("v1", "v2", "v3", "v4"),
#'   met_ids = c("A", "B")
#' )
#' sol <- run_loopless_fba(mod)
#' sol$fluxes[, c("rxn_id", "flux")]
run_loopless_fba <- function(model,
                             sense = NULL,
                             internal_rxns = NULL,
                             tol = 1e-9) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(is.numeric(tol), length(tol) == 1L, is.finite(tol), tol >= 0.0)

  int_idx1 <- .detect_internal_rxns(model, internal_rxns)
  sol <- cpp_solve_loopless_fba(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    internal_idx = as.integer(int_idx1 - 1L),
    maximize = maximize,
    tol = as.numeric(tol)
  )
  tabs <- extract_lp_tables(model, sol)

  list(
    obj_val = as.numeric(sol$obj_val),
    l1_internal = as.numeric(sol$l1_internal),
    fba_l1_internal = as.numeric(sol$fba_l1_internal),
    status = as.character(sol$status),
    fluxes = tabs$fluxes,
    metabolites = tabs$metabolites
  )
}

#' Loopless Flux Variability Analysis (Fast-ll-FVA)
#'
#' Computes thermodynamically loop-free flux variability bounds across all
#' reactions by combining parallel FVA, CycleFreeFlux LP certification, and a
#' compact chemical-potential MILP restricted strictly to reactions belonging
#' to internal stoichiometric cycles.
#'
#' @details CycleFreeFlux assumes the linear objective `model$c` does not place
#'   nonzero weight on reactions participating in internal futile cycles (which
#'   holds for standard biomass and exchange objectives).
#'
#' @param model A `MetabolicModel` object.
#' @param opt_frac Fraction of optimal objective to enforce (`0` to `1`).
#' @param n_threads Number of OpenMP threads.
#' @param sense Optimization direction (`"max"` or `"min"`). If `NULL`, uses
#'   `model$obj_sense`.
#' @param internal_rxns Optional character IDs or 1-based indices of internal
#'   reactions (detected automatically when `NULL`).
#' @param time_limit Per-solve MILP time limit in seconds for loop-inflated
#'   bounds.
#' @param mip_gap Relative optimality gap tolerance for MILP solves.
#' @return A `data.frame` with columns `rxn_id`, `min_flux`, `max_flux`,
#'   `span`, and `in_loop`.
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, 1, 0, 0, 1, -1, -1),
#'   nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S, lb = c(0, 0, 0, 0), ub = c(10, 100, 100, 10),
#'   c = c(0, 0, 0, 1), rxn_ids = c("v1", "v2", "v3", "v4"),
#'   met_ids = c("A", "B")
#' )
#' ll_fva <- run_loopless_fva(mod, opt_frac = 1.0)
#' ll_fva
run_loopless_fva <- function(model,
                             opt_frac = 1.0,
                             n_threads = 1L,
                             sense = NULL,
                             internal_rxns = NULL,
                             time_limit = 60.0,
                             mip_gap = 1e-4) {
  check_model(model)
  maximize <- resolve_maximize(model, sense)
  stopifnot(
    is.numeric(opt_frac),
    length(opt_frac) == 1L,
    is.finite(opt_frac),
    opt_frac >= 0.0,
    opt_frac <= 1.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  int_idx1 <- .detect_internal_rxns(model, internal_rxns)
  res <- cpp_solve_loopless_fva(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    c = model$c,
    internal_idx = as.integer(int_idx1 - 1L),
    opt_frac = as.numeric(opt_frac),
    n_threads = as.integer(n_threads),
    maximize = maximize,
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap)
  )

  n_fail <- if (!is.null(res$n_milp_failed)) {
    as.integer(res$n_milp_failed)
  } else {
    0L
  }
  if (n_fail > 0L) {
    warning(
      sprintf(
        "%d loopless MILP bound solve(s) did not converge and were set to NA.",
        n_fail
      ),
      call. = FALSE
    )
  }

  min_v <- as.numeric(res$min_flux)
  max_v <- as.numeric(res$max_flux)

  out <- data.frame(
    rxn_id = model$rxn_ids,
    min_flux = min_v,
    max_flux = max_v,
    span = max_v - min_v,
    in_loop = as.logical(res$in_loop),
    stringsAsFactors = FALSE
  )
  attr(out, "n_milp_solves") <- as.integer(res$n_milp_solves)
  out
}
