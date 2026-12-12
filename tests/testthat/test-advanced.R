# Advanced solver tests (tINIT, network proximity, and dFBA) ----

test_that("run_tinit retains negative-weight pathway and prunes penalized path", {
  s_mat <- matrix(
    c(
      1, -1, -1,  0,
      0,  1,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )

  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0), ub = c(10, 10, 10, 10),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B")
  )

  weights <- c(-1.0, 10.0, -5.0, -1.0)
  tinit_res <- run_tinit(
    model = mod, weights = weights, task_rxns = c("v1", "v4"), eps = 0.1
  )

  expect_equal(tinit_res$status, "Optimal")
  expect_true(unname(tinit_res$active_rxns["v3"]))
  expect_false(unname(tinit_res$active_rxns["v2"]))
  expect_equal(tinit_res$fluxes$flux[2], 0.0, tolerance = 1e-6)
  expect_gte(tinit_res$fluxes$flux[3], 0.1 - 1e-6)
})

test_that("run_tinit enforces directional exclusivity on reversible task reactions", {
  # v1: <-> A (reversible), v2: A <-> B (reversible task), v3: B <-> (reversible)
  s_mat <- matrix(
    c(
      1, -1,  0,
      0,  1, -1
    ),
    nrow = 2, ncol = 3, byrow = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(-10, -10, -10), ub = c(10, 10, 10),
    c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"),
    met_ids = c("A", "B")
  )

  res <- run_tinit(
    mod, weights = c(1.0, 5.0, 1.0), task_rxns = "v2", eps = 0.5
  )
  expect_equal(res$status, "Optimal")
  expect_true(unname(res$active_rxns["v2"]))
  expect_gte(abs(res$net_fluxes[2]), 0.5 - 1e-6)
  expect_lt(max(abs(as.numeric(mod$S %*% res$net_fluxes))), 1e-7)

  # Essential trace cofactor reaction (flux = 2e-4 < eps = 1e-3) with negative
  # weight must stay feasible instead of causing false infeasibility
  s_tr <- matrix(
    c(
      1, -1,    0,  0,
      0,  1,   -1,  0,
      0,  0, -2e-4, 1
    ),
    nrow = 3, ncol = 4, byrow = TRUE
  )
  mod_tr <- MetabolicModel$new(
    S = s_tr, lb = c(0, 0, 0, 0), ub = c(1, 1, 1, 1), c = c(0, 0, 1, 0),
    rxn_ids = c("v_in", "v_mid", "v_bio", "v_trace"),
    met_ids = c("A", "B", "C")
  )
  res_tr <- run_tinit(
    mod_tr, weights = c(-1.0, -1.0, -1.0, -1.0),
    task_rxns = "v_bio", eps = 1e-3
  )
  expect_equal(res_tr$status, "Optimal")
  expect_gt(res_tr$net_fluxes[4], 1e-7)
  expect_true(unname(res_tr$active_rxns["v_trace"]))
})

test_that("build_metabolic_graph computes true undirected degree and proximity", {
  n_met <- 49L
  n_rxn <- 50L
  s_mat <- matrix(0.0, nrow = n_met, ncol = n_rxn)
  s_mat[1, 1] <- 1.0
  for (j in 2:(n_rxn - 1L)) {
    s_mat[j - 1L, j] <- -1.0
    s_mat[j, j] <- 1.0
  }
  s_mat[n_met, n_rxn] <- -1.0

  mod <- MetabolicModel$new(
    S = s_mat,
    lb = rep(0.0, n_rxn), ub = rep(10.0, n_rxn),
    c = c(rep(0.0, n_rxn - 1L), 1.0),
    rxn_ids = paste0("r", seq_len(n_rxn)),
    met_ids = paste0("m", seq_len(n_met))
  )

  graph <- build_metabolic_graph(mod, projection = "reaction", directed = FALSE)
  expect_false(graph$directed)
  # Undirected path of 50 nodes: endpoints have degree 1, interior nodes degree 2
  expect_equal(unname(graph$degree[1L]), 1L)
  expect_equal(unname(graph$degree[2L]), 2L)
  expect_equal(unname(graph$degree[50L]), 1L)
  expect_equal(nrow(graph$edges), 49L)

  # Optional distance skipping
  g_nodist <- build_metabolic_graph(mod, compute_distances = FALSE)
  expect_null(g_nodist$dist_mat)
  expect_error(calc_network_proximity(g_nodist, "r1", "r2"), "Distance matrix")

  prox_local <- calc_network_proximity(
    graph = graph,
    set_A = c("r1", "r2", "r3", "r4"),
    set_B = c("r1", "r2", "r3", "r4"),
    n_perm = 500L, metric = "closest", seed = 123L
  )
  expect_equal(prox_local$d_obs, 0.0, tolerance = 1e-9)
  expect_lt(prox_local$z_score, -1.9)
  expect_lt(prox_local$p_value, 0.05)
  # Phipson-Smyth empirical p-value is strictly positive
  expect_gt(prox_local$p_value, 0.0)

  prox_far <- calc_network_proximity(
    graph = graph,
    set_A = c("r1", "r2", "r3", "r4"),
    set_B = c("r47", "r48", "r49", "r50"),
    n_perm = 500L, metric = "closest", seed = 123L
  )
  expect_gt(prox_far$d_obs, prox_local$d_obs)
  expect_gt(prox_far$z_score, 0.0)

  # Directed graphs must yield symmetric proximity for 'shortest' and 'centre'
  g_dir <- build_metabolic_graph(mod, projection = "reaction", directed = TRUE)
  p_sh_ab <- calc_network_proximity(
    g_dir, set_A = c("r1", "r2"), set_B = c("r5", "r6"),
    n_perm = 20L, metric = "shortest", seed = 7L
  )
  p_sh_ba <- calc_network_proximity(
    g_dir, set_A = c("r5", "r6"), set_B = c("r1", "r2"),
    n_perm = 20L, metric = "shortest", seed = 7L
  )
  expect_equal(p_sh_ab$d_obs, p_sh_ba$d_obs, tolerance = 1e-9)

  p_ct_ab <- calc_network_proximity(
    g_dir, set_A = c("r1", "r2", "r3"), set_B = c("r6", "r7"),
    n_perm = 20L, metric = "centre", seed = 7L
  )
  p_ct_ba <- calc_network_proximity(
    g_dir, set_A = c("r6", "r7"), set_B = c("r1", "r2", "r3"),
    n_perm = 20L, metric = "centre", seed = 7L
  )
  expect_equal(p_ct_ab$d_obs, p_ct_ba$d_obs, tolerance = 1e-9)
})

test_that("run_dfba simulates batch growth with non-negative substrates (SOA and RK4)", {
  s_mat <- matrix(
    c(
      -1.0, -1.0,  0.0,
       0.0,  1.0, -1.0
    ),
    nrow = 2, ncol = 3, byrow = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(-3.0, 0.0, 0.0), ub = c(100.0, 100.0, 100.0),
    c = c(0.0, 0.0, 1.0),
    rxn_ids = c("EX_glc", "GLCpts", "BIOMASS"),
    met_ids = c("glc_e", "glc_c")
  )

  t_grid <- seq(0.0, 5.0, by = 0.25)
  dfba_soa <- run_dfba(
    model = mod, bio_rxn = "BIOMASS", sub_rxns = "EX_glc",
    init_biomass = 0.2, init_substrates = 1.5,
    vmax = 5.0, km = 0.5, time_grid = t_grid, method = "soa"
  )

  expect_equal(nrow(dfba_soa), length(t_grid))
  expect_true(all(dfba_soa$EX_glc >= 0.0))
  # Original model lb = -3.0 must never be exceeded even though vmax = 5.0
  expect_true(all(dfba_soa$flux_EX_glc >= -3.0 - 1e-7))
  expect_gt(dfba_soa$biomass[length(t_grid)], dfba_soa$biomass[1L])
  expect_equal(dfba_soa$EX_glc[length(t_grid)], 0.0, tolerance = 1e-4)
  expect_equal(dfba_soa$mu[length(t_grid)], 0.0, tolerance = 1e-4)

  if (requireNamespace("deSolve", quietly = TRUE)) {
    # Non-uniform grid tests grid-independent RK4 RHS
    t_nonunif <- c(0.0, 0.2, 0.7, 1.5, 3.0, 5.0)
    dfba_rk4 <- run_dfba(
      model = mod, bio_rxn = "BIOMASS", sub_rxns = "EX_glc",
      init_biomass = 0.2, init_substrates = 1.5,
      vmax = 5.0, km = 0.5, time_grid = t_nonunif, method = "desolve"
    )
    expect_equal(nrow(dfba_rk4), length(t_nonunif))
    expect_true(all(dfba_rk4$EX_glc >= 0.0))
    expect_gt(dfba_rk4$biomass[length(t_nonunif)], dfba_rk4$biomass[1L])
  }

  # Track secreted byproduct accumulation alongside substrate depletion
  s_sec <- matrix(
    c(
      -1.0, -1.0,  0.0,  0.0,
       0.0,  1.0, -1.0,  0.0,
       0.0,  0.5,  0.0, -1.0
    ),
    nrow = 3, ncol = 4, byrow = TRUE
  )
  mod_sec <- MetabolicModel$new(
    S = s_sec,
    lb = c(-3.0, 0.0, 0.0, 0.0), ub = c(100.0, 100.0, 100.0, 100.0),
    c = c(0.0, 0.0, 1.0, 0.0),
    rxn_ids = c("EX_glc", "GLCpts", "BIOMASS", "EX_ac"),
    met_ids = c("glc_e", "glc_c", "ac_c")
  )
  dfba_sec <- run_dfba(
    model = mod_sec, bio_rxn = "BIOMASS", sub_rxns = "EX_glc",
    init_biomass = 0.2, init_substrates = 1.5,
    vmax = 5.0, km = 0.5, time_grid = t_grid,
    track_rxns = "EX_ac", init_tracked = 0.0, method = "soa"
  )
  expect_true("EX_ac" %in% names(dfba_sec))
  expect_gt(dfba_sec$EX_ac[length(t_grid)], 0.5)

  # Import-positive tracked exchange (-> ac_c, S = +1) must accumulate positively
  s_imp <- s_sec
  s_imp[3L, 4L] <- 1.0
  mod_imp <- MetabolicModel$new(
    S = s_imp,
    lb = c(-3.0, 0.0, 0.0, -100.0), ub = c(100.0, 100.0, 100.0, 0.0),
    c = c(0.0, 0.0, 1.0, 0.0),
    rxn_ids = c("EX_glc", "GLCpts", "BIOMASS", "EX_ac"),
    met_ids = c("glc_e", "glc_c", "ac_c")
  )
  dfba_imp <- run_dfba(
    model = mod_imp, bio_rxn = "BIOMASS", sub_rxns = "EX_glc",
    init_biomass = 0.2, init_substrates = 1.5,
    vmax = 5.0, km = 0.5, time_grid = t_grid,
    track_rxns = "EX_ac", init_tracked = 0.0, method = "soa"
  )
  expect_equal(
    dfba_imp$EX_ac[length(t_grid)],
    dfba_sec$EX_ac[length(t_grid)],
    tolerance = 1e-6
  )

  expect_error(
    run_dfba(
      model = mod_sec, bio_rxn = "BIOMASS", sub_rxns = c("EX_glc", "EX_glc"),
      init_biomass = 0.2, init_substrates = c(1.5, 1.5),
      vmax = c(5.0, 5.0), km = c(0.5, 0.5), time_grid = t_grid
    ),
    "duplicate"
  )
})

test_that("run_achrs warns on tiny n_warm and calc_network_proximity is thread-invariant", {
  s_mat <- matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, ncol = 3, byrow = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0, 0), ub = c(10, 10, 10),
    c = c(0, 0, 1), rxn_ids = c("r1", "r2", "r3"), met_ids = c("A", "B")
  )
  expect_warning(
    run_achrs(mod, n_samples = 10L, thinning = 5L, n_warm = 2L, burn_in = 5L),
    "n_warm"
  )
  expect_error(
    run_achrs(mod, n_samples = 10L, thinning = 5L, burn_in = -1L)
  )

  eco <- read_model(system.file("extdata", "ecoli_core.json", package = "cbmR"))
  cur <- grep("^(h2o|h|atp|adp|nad|nadh)_", eco$met_ids, value = TRUE)
  g <- build_metabolic_graph(eco, exclude_mets = cur)
  p1 <- calc_network_proximity(
    g, set_A = c("PFK", "FBA"), set_B = c("PYK", "PDH"),
    n_perm = 40L, n_threads = 1L, seed = 99L
  )
  p2 <- calc_network_proximity(
    g, set_A = c("PFK", "FBA"), set_B = c("PYK", "PDH"),
    n_perm = 40L, n_threads = 2L, seed = 99L
  )
  expect_equal(p1$mu_perm, p2$mu_perm, tolerance = 1e-12)
  expect_equal(p1$z_score, p2$z_score, tolerance = 1e-12)
  expect_error(
    calc_network_proximity(g, set_A = "PFK", set_B = "PYK", metric = "bad")
  )
})
