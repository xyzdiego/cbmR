# Thermodynamic MFA (TMFA) and ACHRS flux sampling tests ----

test_that("run_tmfa eliminates an internal futile cycle active under FBA", {
  s_mat <- matrix(
    c(
      1, -1,  1,  0,
      0,  1, -1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )

  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0), ub = c(10, 100, 100, 10),
    c = c(0, 0.01, 0.01, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A_c", "B_c")
  )

  fba_res <- run_fba(mod)
  expect_equal(fba_res$status, "Optimal")
  expect_gt(fba_res$fluxes$flux[2], 50.0)
  expect_gt(fba_res$fluxes$flux[3], 50.0)

  tmfa_res <- run_tmfa(
    model = mod,
    th_rxns = c("v2", "v3"),
    dg0 = c(-10.0, 10.0),
    conc_min = 1e-5,
    conc_max = 0.02
  )

  expect_equal(tmfa_res$status, "Optimal")
  expect_equal(tmfa_res$fluxes$flux[2], 10.0, tolerance = 1e-5)
  expect_equal(tmfa_res$fluxes$flux[3], 0.0, tolerance = 1e-5)
  expect_lt(tmfa_res$delta_g[1], 0.0)
  expect_gt(tmfa_res$delta_g[2], 0.0)
})

test_that("run_tmfa permits v = 0 at equilibrium, excludes H2O/H+, and reads set_thermo", {
  # Reaction v2: A_c + h2o_c <-> B_c + h_c with dg0 = 0 and fixed equal A_c/B_c
  s_mat <- matrix(
    c(
       1, -1,  0,
       0,  1, -1,
       0, -1,  0,
       0,  1,  0
    ),
    nrow = 4, ncol = 3, byrow = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, -10, 0), ub = c(10, 10, 10),
    c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"),
    met_ids = c("A_c", "B_c", "h2o_c", "h_c")
  )

  # With fixed equal A_c = B_c = 1e-3 and H2O/H+ excluded, dG(v2) = 0 exactly,
  # so two-binary TMFA must allow v2 = 0 (feasible, Optimal with obj = 0)
  mod$set_thermo(
    dg_min = c(NA_real_, 0.0, NA_real_),
    dg_max = c(NA_real_, 0.0, NA_real_),
    conc_bounds = cbind(rep(1e-3, 4), rep(1e-3, 4))
  )
  res_eq <- run_tmfa(mod)
  expect_equal(res_eq$status, "Optimal")
  expect_equal(res_eq$fluxes$flux[2], 0.0, tolerance = 1e-6)
  expect_equal(res_eq$delta_g[1], 0.0, tolerance = 1e-6)
  expect_setequal(res_eq$excluded_mets, c("h2o_c", "h_c"))

  # Large stoichiometry (|dG| > 1000) must auto-scale big_k safely
  # With dg0 = 2500 and 100*RT*ln(2000) = 1884.2, dG in [615.8, 4384.2] > 0
  s_big <- Matrix::Matrix(c(1, -100, 0, 0, 100, -1), nrow = 2, byrow = TRUE, sparse = TRUE)
  mod_big <- MetabolicModel$new(
    S = s_big, lb = c(0, 0, 0), ub = c(100, 1, 100), c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"), met_ids = c("A_c", "B_c")
  )
  tmfa_big <- run_tmfa(
    mod_big, th_rxns = "v2", dg0 = 2500.0,
    conc_min = 1e-5, conc_max = 0.02, big_k = 1000.0
  )
  expect_equal(tmfa_big$status, "Optimal")
  expect_equal(tmfa_big$fluxes$flux[2], 0.0, tolerance = 1e-6)

  # sense = 'min' minimizes objective
  mod_min <- MetabolicModel$new(
    S = Matrix::Matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, byrow = TRUE, sparse = TRUE),
    lb = c(2, 2, 2), ub = c(10, 10, 10), c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"), met_ids = c("A_c", "B_c"),
    obj_sense = "min"
  )
  tmfa_min <- run_tmfa(mod_min, th_rxns = "v2", dg0 = -20.0)
  expect_equal(tmfa_min$status, "Optimal")
  expect_equal(tmfa_min$obj_val, 2.0, tolerance = 1e-5)

  # Uncertainty interval [dg_min = -2, dg_max = +10] (midpoint +4 > 0):
  # Fixed equal A_c = B_c = 1e-3 forbids forward flux at midpoint +4, but the
  # true uncertainty interval [-2, +10] allows dG = -2 < 0 so v2 = 10 is optimal.
  mod_unc <- MetabolicModel$new(
    S = Matrix::Matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, byrow = TRUE, sparse = TRUE),
    lb = c(0, 0, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"), met_ids = c("A_c", "B_c")
  )
  mod_unc$set_thermo(
    dg_min = c(NA_real_, -2.0, NA_real_),
    dg_max = c(NA_real_, 10.0, NA_real_),
    conc_bounds = cbind(c(1e-3, 1e-3), c(1e-3, 1e-3))
  )
  res_unc <- run_tmfa(mod_unc, n_threads = 2L)
  expect_equal(res_unc$status, "Optimal")
  expect_equal(res_unc$obj_val, 10.0, tolerance = 1e-5)
  expect_lte(res_unc$delta_g[1], -1e-3 + 1e-6)
  expect_gte(res_unc$delta_g[1], -2.0 - 1e-6)

  # Subsequent single-threaded FBA must work cleanly after multi-threaded MILP
  fba_after <- run_fba(mod_unc)
  expect_equal(fba_after$status, "Optimal")
  expect_equal(fba_after$obj_val, 10.0, tolerance = 1e-6)
})

test_that("run_achrs samples nullspace inside [lb, ub] and enforces opt_frac", {
  s_mat <- matrix(
    c(
      1, -1, -1,  0,
      0,  1,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )
  lb <- c(0, 0, 0, 0)
  ub <- c(10, 10, 10, 10)

  mod <- MetabolicModel$new(
    S = s_mat, lb = lb, ub = ub, c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"), met_ids = c("A", "B")
  )

  samples <- run_achrs(
    model = mod, n_samples = 150L, thinning = 30L,
    opt_frac = 0.0, n_threads = 2L, seed = 123L
  )
  expect_equal(dim(samples), c(4L, 150L))
  expect_lt(max(abs(as.matrix(mod$S %*% samples))), 1e-7)
  expect_true(all(samples >= lb - 1e-9))
  expect_true(all(samples <= ub + 1e-9))

  # With opt_frac = 0.9, every single sample must keep c^T v >= 0.9 * z*
  samples_opt <- run_achrs(
    model = mod, n_samples = 150L, thinning = 30L,
    opt_frac = 0.9, n_threads = 2L, seed = 123L
  )
  obj_vals <- as.numeric(mod$c %*% samples_opt)
  expect_true(all(obj_vals >= 9.0 - 1e-5))
  expect_lt(max(abs(as.matrix(mod$S %*% samples_opt))), 1e-7)

  # Minimization sense: with lb(v4) = 2, min z* = 2 and opt_frac = 0.9 keeps v4 <= 2.2
  mod_min <- mod$clone(deep = TRUE)
  mod_min$set_bounds("v4", lb = 2.0, ub = 10.0)
  mod_min$obj_sense <- "min"
  samples_min <- run_achrs(
    model = mod_min, n_samples = 100L, thinning = 20L,
    opt_frac = 0.9, n_threads = 2L, seed = 42L
  )
  expect_true(all(as.numeric(mod_min$c %*% samples_min) <= 2.2 + 1e-5))
  expect_lt(max(abs(as.matrix(mod_min$S %*% samples_min))), 1e-7)
})

test_that("run_tmfa rejects duplicate reaction indices in R and C++", {
  s_mat <- matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, ncol = 3, byrow = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
    rxn_ids = c("v1", "v2", "v3"), met_ids = c("A", "B")
  )
  expect_error(
    run_tmfa(mod, th_rxns = c("v2", "v2"), dg0 = c(-5, 50)),
    "duplicate"
  )
  expect_error(
    cbmR:::cpp_solve_tmfa(
      S = mod$S, lb = mod$lb, ub = mod$ub, c = mod$c,
      th_rxn_idx = c(1L, 1L), dg0_min = c(-5, -5), dg0_max = c(-5, -5),
      ln_c_min = rep(log(1e-5), 2), ln_c_max = rep(log(0.02), 2),
      exclude_met_idx = integer(0)
    ),
    "Duplicate"
  )
})
