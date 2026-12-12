# Task-driven tissue reconstruction (tINIT) ----

#' Run task-driven context-specific reconstruction (tINIT)
#'
#' Extracts an active subnetwork using MILP by minimizing weighted reaction
#' inclusion (`weights < 0` favor retention, `weights > 0` penalize inclusion)
#' while enforcing nonzero steady-state flux through `task_rxns`.
#'
#' @param model A `MetabolicModel` instance.
#' @param weights Numeric vector of reaction weights (length `ncol(S)`).
#' @param task_rxns Optional character IDs or 1-based indices of essential task
#'   reactions required to carry flux `>= eps`.
#' @param eps Minimum flux threshold for an active reaction.
#' @param big_m Big-M flux upper bound.
#' @param time_limit MILP solver time limit in seconds.
#' @param mip_gap Relative optimality gap tolerance.
#' @param n_threads Number of solver threads for HiGHS MILP (default `1L`).
#' @return A list with `status`, `tinit_obj`, `active_rxns`, `active_rxn_ids`,
#'   `net_fluxes`, `fluxes`, and `mip_gap`.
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
#' res <- run_tinit(mod, weights = c(-1, 10, -5, -1), task_rxns = c("v1", "v4"))
#' res$active_rxn_ids
run_tinit <- function(model,
                      weights,
                      task_rxns = NULL,
                      eps = 1e-3,
                      big_m = 1000.0,
                      time_limit = 60.0,
                      mip_gap = 1e-4,
                      n_threads = 1L) {
  check_model(model)
  n_rxn <- ncol(model$S)
  stopifnot(
    is.numeric(weights),
    length(weights) == n_rxn,
    all(is.finite(weights)),
    is.numeric(eps),
    length(eps) == 1L,
    is.finite(eps),
    eps > 0.0,
    is.numeric(big_m),
    length(big_m) == 1L,
    is.finite(big_m),
    big_m > 0.0
  )
  check_milp_opts(time_limit, mip_gap, n_threads)

  task_idx1 <- unique(resolve_rxn_idx(model, task_rxns, allow_empty = TRUE))

  res <- cpp_solve_tinit(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    weights = as.numeric(weights),
    task_rxn_idx = as.integer(task_idx1 - 1L),
    eps = as.numeric(eps),
    big_m = as.numeric(big_m),
    time_limit = as.numeric(time_limit),
    mip_gap = as.numeric(mip_gap),
    n_threads = as.integer(n_threads)
  )

  net_v <- if (length(res$net_fluxes) == n_rxn) {
    as.numeric(res$net_fluxes)
  } else {
    rep(NA_real_, n_rxn)
  }
  act_v <- if (length(res$active_rxns) == n_rxn) {
    as.logical(res$active_rxns)
  } else {
    rep(FALSE, n_rxn)
  }
  names(act_v) <- model$rxn_ids

  fluxes_df <- data.frame(
    rxn_id = model$rxn_ids,
    flux = net_v,
    active = act_v,
    weight = as.numeric(weights),
    stringsAsFactors = FALSE
  )

  list(
    status = as.character(res$status),
    tinit_obj = as.numeric(res$tinit_obj),
    active_rxns = act_v,
    active_rxn_ids = model$rxn_ids[act_v],
    net_fluxes = net_v,
    fluxes = fluxes_df,
    mip_gap = as.numeric(res$mip_gap)
  )
}

# Metabolic network topology and proximity ----

#' Build a metabolic graph projection and optional shortest-path matrix
#'
#' Projects the stoichiometric network onto either a reaction-reaction or
#' metabolite-metabolite graph, optionally filtering currency metabolites and
#' computing all-pairs shortest paths via parallel Dijkstra.
#'
#' @param model A `MetabolicModel` instance.
#' @param exclude_mets Optional character IDs or 1-based indices of cofactor /
#'   currency metabolites to exclude from the projection.
#' @param projection Graph projection type: `"reaction"` or `"metabolite"`.
#' @param degree_weighted Logical; if `TRUE`, edge weights are set to
#'   `log1p(metabolite_degree)`.
#' @param directed Logical; if `TRUE`, preserves reaction directionality.
#' @param compute_distances Logical; if `TRUE`, computes the full all-pairs
#'   shortest-path distance matrix required by `calc_network_proximity()`.
#' @param n_threads Number of OpenMP threads for shortest-path calculation.
#' @return A list with `node_ids`, `projection`, `directed`, `edges`, `degree`,
#'   and `dist_mat` (or `NULL` when `compute_distances = FALSE`).
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' cur <- grep("^(h2o|h|atp|adp|nad|nadh)_", mod$met_ids, value = TRUE)
#' g <- build_metabolic_graph(mod, exclude_mets = cur)
#' nrow(g$edges)
build_metabolic_graph <- function(model,
                                  exclude_mets = NULL,
                                  projection = "reaction",
                                  degree_weighted = FALSE,
                                  directed = FALSE,
                                  compute_distances = TRUE,
                                  n_threads = 1L) {
  check_model(model)
  if (!is.character(projection) || length(projection) != 1L ||
      !(projection %in% c("reaction", "metabolite"))) {
    stop("`projection` must be 'reaction' or 'metabolite'.", call. = FALSE)
  }
  stopifnot(
    is.logical(degree_weighted),
    length(degree_weighted) == 1L,
    !is.na(degree_weighted),
    is.logical(directed),
    length(directed) == 1L,
    !is.na(directed),
    is.logical(compute_distances),
    length(compute_distances) == 1L,
    !is.na(compute_distances)
  )
  check_threads(n_threads)

  n_met <- nrow(model$S)
  excl_idx0 <- if (is.null(exclude_mets) || length(exclude_mets) == 0L) {
    integer(0)
  } else if (is.character(exclude_mets)) {
    idx <- match(exclude_mets, model$met_ids)
    idx <- idx[!is.na(idx)]
    as.integer(idx - 1L)
  } else {
    idx <- as.integer(exclude_mets)
    idx <- idx[!is.na(idx) & idx >= 1L & idx <= n_met]
    as.integer(idx - 1L)
  }

  g_raw <- cpp_build_metabolic_graph(
    S = model$S,
    lb = model$lb,
    ub = model$ub,
    exclude_mets = excl_idx0,
    projection = projection,
    degree_weighted = isTRUE(degree_weighted),
    directed = isTRUE(directed)
  )

  node_ids <- if (projection == "metabolite") model$met_ids else model$rxn_ids
  n_nodes <- length(node_ids)

  d_mat <- NULL
  if (isTRUE(compute_distances)) {
    d_mat <- cpp_all_pairs_shortest_paths(
      n_nodes = as.integer(n_nodes),
      edge_from = as.integer(g_raw$edges$from),
      edge_to = as.integer(g_raw$edges$to),
      edge_weight = as.numeric(g_raw$edges$weight),
      n_threads = as.integer(n_threads),
      directed = isTRUE(directed)
    )
    rownames(d_mat) <- node_ids
    colnames(d_mat) <- node_ids
  }

  edges_df <- data.frame(
    from = node_ids[as.integer(g_raw$edges$from) + 1L],
    to = node_ids[as.integer(g_raw$edges$to) + 1L],
    weight = as.numeric(g_raw$edges$weight),
    stringsAsFactors = FALSE
  )

  deg_vec <- as.integer(g_raw$degree)
  names(deg_vec) <- node_ids

  list(
    node_ids = node_ids,
    projection = projection,
    directed = isTRUE(directed),
    edges = edges_df,
    degree = deg_vec,
    dist_mat = d_mat
  )
}

#' Compute degree-stratified network proximity between two node sets
#'
#' Evaluates the topological distance between node sets `set_A` and `set_B` and
#' computes an empirical Z-score and Phipson-Smyth permutation p-value by
#' sampling random node sets without replacement within degree bins.
#'
#' @param graph List returned by `build_metabolic_graph()` with
#'   `compute_distances = TRUE`.
#' @param set_A Character node IDs or 1-based indices for set A.
#' @param set_B Character node IDs or 1-based indices for set B.
#' @param n_perm Number of degree-stratified null permutations.
#' @param metric Distance metric: `"closest"`, `"shortest"`, `"kernel"`, or
#'   `"centre"`.
#' @param n_bins Number of degree strata for null sampling.
#' @param n_threads Number of OpenMP threads.
#' @param seed Integer random seed.
#' @return A list with `d_obs`, `mu_perm`, `sd_perm`, `z_score`, `p_value`, and
#'   `metric`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' cur <- grep("^(h2o|h|atp|adp|nad|nadh)_", mod$met_ids, value = TRUE)
#' g <- build_metabolic_graph(mod, exclude_mets = cur)
#' prox <- calc_network_proximity(
#'   g, set_A = c("PFK", "FBA", "TPI"), set_B = c("PYK", "PDH"), n_perm = 200L
#' )
#' prox$z_score
calc_network_proximity <- function(graph,
                                   set_A,
                                   set_B,
                                   n_perm = 1000L,
                                   metric = "closest",
                                   n_bins = 1L,
                                   n_threads = 1L,
                                   seed = 42L) {
  if (!is.list(graph) || is.null(graph$node_ids) || is.null(graph$degree)) {
    stop("`graph` must be a list returned by `build_metabolic_graph()`.",
         call. = FALSE)
  }
  if (is.null(graph$dist_mat)) {
    stop(
      "Distance matrix missing; rebuild graph with `compute_distances = TRUE`.",
      call. = FALSE
    )
  }
  valid_metrics <- c("closest", "shortest", "kernel", "centre")
  if (!is.character(metric) || length(metric) != 1L ||
      !(metric %in% valid_metrics)) {
    stop(
      "`metric` must be 'closest', 'shortest', 'kernel', or 'centre'.",
      call. = FALSE
    )
  }
  stopifnot(
    is.numeric(n_perm),
    length(n_perm) == 1L,
    is.finite(n_perm),
    n_perm >= 1L,
    is.numeric(n_bins),
    length(n_bins) == 1L,
    is.finite(n_bins),
    n_bins >= 1L,
    is.numeric(seed),
    length(seed) == 1L,
    is.finite(seed)
  )
  check_threads(n_threads)

  node_ids <- graph$node_ids
  n_nodes <- length(node_ids)

  resolve_set <- function(s) {
    if (is.null(s) || length(s) == 0L) {
      stop("`set_A` and `set_B` must be non-empty.", call. = FALSE)
    }
    idx <- if (is.character(s)) {
      match(s, node_ids)
    } else {
      as.integer(s)
    }
    if (anyNA(idx) || any(idx < 1L | idx > n_nodes)) {
      stop("One or more nodes in `set_A` or `set_B` were not found in `graph`.",
           call. = FALSE)
    }
    as.integer(unique(idx) - 1L)
  }

  idx_a0 <- resolve_set(set_A)
  idx_b0 <- resolve_set(set_B)

  deg <- as.numeric(graph$degree)
  if (n_bins <= 1L || length(unique(deg)) <= 1L) {
    bins <- rep(0L, n_nodes)
  } else {
    rk <- rank(deg, ties.method = "average")
    bins <- as.integer(floor((rk - 1.0) / n_nodes * n_bins))
  }

  res <- cpp_network_proximity(
    dist_mat = graph$dist_mat,
    set_a = idx_a0,
    set_b = idx_b0,
    node_bins = bins,
    n_perm = as.integer(n_perm),
    metric = as.character(metric),
    n_threads = as.integer(n_threads),
    seed = as.integer(seed)
  )

  list(
    d_obs = as.numeric(res$d_obs),
    mu_perm = as.numeric(res$mu_perm),
    sd_perm = as.numeric(res$sd_perm),
    z_score = as.numeric(res$z_score),
    p_value = as.numeric(res$p_value),
    metric = as.character(res$metric)
  )
}
