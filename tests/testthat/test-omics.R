# Quantitative GPR expression mapping and omics solvers ----

build_omics_toy_model <- function() {
  s_mat <- matrix(
    c(
      1, -1, -1,  0,
      0,  1,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )

  MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0),
    ub = c(10, 10, 10, 10),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B"),
    gpr = c("", "g2", "g3", ""),
    genes = c("g2", "g3")
  )
}

test_that("map_gene_expression evaluates AND, OR (max/sum), na_rm, and model$omics", {
  s_mat <- Matrix::Diagonal(5)
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = rep(0, 5), ub = rep(10, 5), c = c(0, 0, 0, 0, 1),
    rxn_ids = c("r1", "r2", "r3", "r4", "r5"),
    met_ids = paste0("m", 1:5),
    gpr = c("g1 and g2", "g1 or g2", "", "g_missing", "g1 and g_missing"),
    genes = c("g1", "g2")
  )
  gene_expr <- c(g1 = 2.0, g2 = 8.0)

  rxn_max <- map_gene_expression(mod, gene_expr, sum_or = FALSE, na_rm = FALSE)
  rxn_sum <- map_gene_expression(mod, gene_expr, sum_or = TRUE, na_rm = FALSE)
  rxn_narm <- map_gene_expression(mod, gene_expr, sum_or = FALSE, na_rm = TRUE)

  expect_equal(unname(rxn_max[1:2]), c(2.0, 8.0))
  expect_equal(unname(rxn_sum[1:2]), c(2.0, 10.0))
  expect_true(is.na(rxn_max[3]))
  expect_true(is.na(rxn_max[4]))
  expect_true(is.na(rxn_max[5]))
  expect_equal(unname(rxn_narm[5]), 2.0)

  # Stored model$omics fallback
  mod$set_omics(gene_expr)
  expect_equal(map_gene_expression(mod), rxn_max)
})

test_that("E-Flux, GIMME, and iMAT redirect flux to v3 and suppress v2", {
  mod <- build_omics_toy_model()
  gene_expr <- c(g2 = 0.1, g3 = 10.0)

  eflux_res <- run_eflux(mod, gene_expr)
  expect_equal(eflux_res$status, "Optimal")
  expect_equal(eflux_res$fluxes$flux[2], 0.0, tolerance = 1e-5)
  expect_gt(eflux_res$fluxes$flux[3], 0.0)
  expect_equal(
    eflux_res$fluxes$flux[3], eflux_res$fluxes$flux[4], tolerance = 1e-5
  )

  gimme_res <- run_gimme(mod, gene_expr, cutoff = 5.0, obj_frac = 0.8)
  expect_equal(gimme_res$status, "Optimal")
  expect_equal(gimme_res$fluxes$flux[2], 0.0, tolerance = 1e-5)
  expect_gte(gimme_res$fluxes$flux[3], 8.0 - 1e-5)
  expect_equal(
    gimme_res$fluxes$flux[3], gimme_res$fluxes$flux[4], tolerance = 1e-5
  )
  expect_equal(gimme_res$inconsistency_score, 0.0, tolerance = 1e-5)

  imat_res <- run_imat(
    mod, gene_expr, low_quant = 0.25, high_quant = 0.75, eps = 1.0
  )
  expect_equal(imat_res$status, "Optimal")
  expect_equal(imat_res$imat_score, 2.0, tolerance = 1e-5)
  expect_equal(imat_res$fluxes$flux[2], 0.0, tolerance = 1e-5)
  expect_gte(imat_res$fluxes$flux[3], 1.0 - 1e-5)
  expect_equal(imat_res$states[2], 0L)
  expect_equal(imat_res$states[3], 1L)
})

test_that("run_eflux respects original bounds, lb > 0 floors, and reversible symmetry", {
  # v1: -> A [0, 5] (strict capacity cap = 5)
  # v2: A <-> B [-10, 10] (reversible, low expression g2 = 1)
  # v3: A -> B [0, 10] (high expression g3 = 10)
  # v4: B -> [2, 10] (mandatory lower floor lb = 2, objective)
  s_mat <- matrix(
    c(
      1, -1, -1,  0,
      0,  1,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, -10, 0, 2),
    ub = c(5, 10, 10, 10),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B"),
    gpr = c("g3", "g2", "g3", "g2"),
    genes = c("g2", "g3")
  )

  # Even with max_bound = 1000, v1 must stay <= 5 and v4 must keep lb >= 2
  # and reversible v2 must not be pushed to negative flux by L1 tie-breaking
  res <- run_eflux(mod, c(g2 = 1.0, g3 = 10.0), max_bound = 1000.0)
  expect_equal(res$status, "Optimal")
  expect_lte(res$fluxes$flux[1], 5.0 + 1e-6)
  expect_gte(res$fluxes$flux[4], 2.0 - 1e-6)
  expect_equal(res$fluxes$flux[2], 0.0, tolerance = 1e-5)
  expect_equal(res$fluxes$flux[3], 5.0, tolerance = 1e-5)
})

test_that("run_eflux and run_gimme respect obj_sense = 'min', and iMAT classifies sub-eps active rxns", {
  mod <- build_omics_toy_model()
  mod$set_bounds("v4", lb = 2.0, ub = 10.0)
  mod$obj_sense <- "min"

  gene_expr <- c(g2 = 0.5, g3 = 10.0)
  ef_min <- run_eflux(mod, gene_expr)
  expect_equal(ef_min$status, "Optimal")
  expect_equal(ef_min$obj_val, 2.0, tolerance = 1e-5)

  gm_min <- run_gimme(mod, gene_expr, cutoff = 5.0, obj_frac = 1.0)
  expect_equal(gm_min$status, "Optimal")
  expect_equal(gm_min$fluxes$flux[4], 2.0, tolerance = 1e-5)
  expect_equal(gm_min$fluxes$flux[2], 0.0, tolerance = 1e-5)

  # Unconstrained reaction v4 carrying 0 < flux < eps should be state 1 (active)
  mod_sub <- build_omics_toy_model()
  mod_sub$set_bounds("v4", lb = 0.0, ub = 0.5)
  imat_sub <- run_imat(
    mod_sub, c(g2 = 0.1, g3 = 10.0),
    low_quant = 0.25, high_quant = 0.75, eps = 1.0
  )
  expect_equal(imat_sub$status, "Optimal")
  # Force v4 active at 0.5 (< eps = 1.0)
  mod_sub$set_bounds("v4", lb = 0.5, ub = 0.5)
  imat_act <- run_imat(
    mod_sub, c(g2 = 0.1, g3 = 10.0),
    low_quant = 0.25, high_quant = 0.75, eps = 1.0
  )
  expect_equal(imat_act$status, "Optimal")
  expect_equal(imat_act$states[4], 1L)

  # Tied/zero-inflated quantiles must not classify zero-expr rxns into R_H
  mod_zero <- build_omics_toy_model()
  imat_zero <- run_imat(
    mod_zero, c(g2 = 0.0, g3 = 0.0),
    low_quant = 0.25, high_quant = 0.75, eps = 1.0
  )
  expect_equal(imat_zero$status, "Optimal")
  expect_equal(imat_zero$imat_score, 0.0, tolerance = 1e-6)
})
