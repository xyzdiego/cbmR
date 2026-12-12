# Phenotypic envelopes, phase planes, and robustness tests ----

test_that("production_envelope recovers FBA optimum and coupling classes", {
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  skip_if_not(nzchar(json_path) && file.exists(json_path))

  mod <- read_model(json_path)
  fba_wt <- run_fba(mod, sense = "max")

  # Acetate secretion is potential in aerobic E. coli core
  env_ac <- production_envelope(
    mod,
    target_rxn = "EX_ac_e",
    primary_rxn = NULL,
    n_points = 15L,
    n_threads = 2L
  )
  expect_true(is.data.frame(env_ac))
  expect_equal(nrow(env_ac), 15L)
  expect_true(all(c(
    "primary_flux", "min_flux", "max_flux", "yield", "status", "coupling"
  ) %in% names(env_ac)))
  expect_equal(attr(env_ac, "primary_rxn"), "Biomass_Ecoli_core")
  expect_equal(attr(env_ac, "target_rxn"), "EX_ac_e")
  expect_true(all(env_ac$status == "Optimal"))
  expect_equal(max(env_ac$primary_flux), fba_wt$obj_val, tolerance = 1e-5)
  expect_true(all(env_ac$min_flux <= env_ac$max_flux + 1e-7))
  expect_equal(unique(env_ac$coupling), "potential")

  nz_mask <- abs(env_ac$primary_flux) > 1e-9
  expect_equal(
    env_ac$yield[nz_mask],
    env_ac$max_flux[nz_mask] / abs(env_ac$primary_flux[nz_mask]),
    tolerance = 1e-8
  )

  # Single-thread and multi-thread runs match numerically
  env_ac_t1 <- production_envelope(
    mod,
    target_rxn = "EX_ac_e",
    n_points = 15L,
    n_threads = 1L
  )
  expect_equal(env_ac$min_flux, env_ac_t1$min_flux, tolerance = 1e-6)
  expect_equal(env_ac$max_flux, env_ac_t1$max_flux, tolerance = 1e-6)

  # CO2 secretion is strictly growth-coupled at maximal aerobic biomass
  env_co2 <- production_envelope(
    mod,
    target_rxn = "EX_co2_e",
    n_points = 10L,
    n_threads = 2L
  )
  expect_equal(unique(env_co2$coupling), "growth_coupled")
  expect_gt(env_co2$min_flux[[nrow(env_co2)]], 1e-6)

  # Synthetic blocked target reaction is classified as blocked
  s_blk <- Matrix::Matrix(
    c(1, -1, 0, 0, 0, 1),
    nrow = 2, byrow = TRUE, sparse = TRUE
  )
  mod_blk <- MetabolicModel$new(
    S = s_blk,
    lb = c(0, 0, 0),
    ub = c(10, 10, 10),
    c = c(0, 1, 0),
    rxn_ids = c("v_in", "v_bio", "v_dead"),
    met_ids = c("A", "B")
  )
  env_blk <- production_envelope(
    mod_blk,
    target_rxn = "v_dead",
    n_points = 6L,
    n_threads = 1L
  )
  expect_equal(unique(env_blk$coupling), "blocked")
  expect_true(all(abs(env_blk$max_flux) < 1e-9))

  # Negative-direction uptake target (EX_o2_e) is growth-coupled in aerobic WT
  env_o2 <- production_envelope(
    mod,
    target_rxn = "EX_o2_e",
    n_points = 10L,
    n_threads = 2L
  )
  expect_equal(unique(env_o2$coupling), "growth_coupled")
  expect_lt(env_o2$max_flux[[nrow(env_o2)]], -1e-6)
  expect_gt(env_o2$yield[[nrow(env_o2)]], 0.0)

  # Optional negative-direction target reaction is classified as potential
  s_neg <- Matrix::Matrix(
    c(1, 1, -1),
    nrow = 1, byrow = TRUE, sparse = TRUE
  )
  mod_neg <- MetabolicModel$new(
    S = s_neg,
    lb = c(0, -10, 0),
    ub = c(10, 0, 10),
    c = c(0, 0, 1),
    rxn_ids = c("v_pos_in", "v_neg_opt", "v_bio_out"),
    met_ids = "A"
  )
  env_neg <- production_envelope(
    mod_neg,
    target_rxn = "v_neg_opt",
    n_points = 6L,
    n_threads = 1L
  )
  expect_equal(unique(env_neg$coupling), "potential")
})

test_that("phenotypic_phase_plane computes shadow prices and regimes", {
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  skip_if_not(nzchar(json_path) && file.exists(json_path))

  mod <- read_model(json_path)
  phpp <- phenotypic_phase_plane(
    mod,
    rxn1 = "EX_glc__D_e",
    rxn2 = "EX_o2_e",
    rxn1_range = c(-10, 0),
    rxn2_range = c(-25, 0),
    n_grid = 11L,
    n_threads = 2L
  )

  expect_true(is.data.frame(phpp))
  expect_equal(nrow(phpp), 121L)
  expect_true(all(c(
    "rxn1_flux", "rxn2_flux", "obj_val",
    "shadow_price_1", "shadow_price_2", "status", "regime_id"
  ) %in% names(phpp)))

  # (0, 0) cannot satisfy ATPM >= 8.39 and must be infeasible (regime_id == 0)
  zero_row <- phpp[
    abs(phpp$rxn1_flux) < 1e-9 & abs(phpp$rxn2_flux) < 1e-9,
  ]
  expect_equal(nrow(zero_row), 1L)
  expect_true(zero_row$status != "Optimal")
  expect_true(is.na(zero_row$obj_val))
  expect_equal(zero_row$regime_id, 0L)

  # Interior feasible cell matches direct FBA and finite-difference duals
  cell <- phpp[
    abs(phpp$rxn1_flux - (-5.0)) < 1e-9 &
      abs(phpp$rxn2_flux - (-10.0)) < 1e-9,
  ]
  expect_equal(nrow(cell), 1L)
  expect_equal(cell$status, "Optimal")

  m_chk <- mod$clone(deep = TRUE)
  m_chk$set_bounds(
    c("EX_glc__D_e", "EX_o2_e"),
    lb = c(-5.0, -10.0),
    ub = c(-5.0, -10.0)
  )
  fba_chk <- run_fba(m_chk)
  expect_equal(cell$obj_val, fba_chk$obj_val, tolerance = 1e-7)

  eps <- 1e-4
  m_dx <- m_chk$clone(deep = TRUE)
  m_dx$set_bounds("EX_glc__D_e", lb = -5.0 + eps, ub = -5.0 + eps)
  fd_glc <- (run_fba(m_dx)$obj_val - fba_chk$obj_val) / eps
  expect_equal(cell$shadow_price_1, fd_glc, tolerance = 1e-4)
  expect_gt(abs(cell$shadow_price_1), 1e-3)
  expect_gt(abs(cell$shadow_price_2), 1e-3)

  # Multiple distinct feasible metabolic regimes must be detected
  pos_regimes <- unique(phpp$regime_id[phpp$regime_id > 0L])
  expect_gte(length(pos_regimes), 2L)

  expect_error(
    phenotypic_phase_plane(
      mod, "EX_o2_e", "EX_o2_e", c(-10, 0), c(-10, 0), n_grid = 4L
    ),
    "distinct"
  )
  expect_error(
    phenotypic_phase_plane(
      mod, "EX_glc__D_e", "EX_o2_e", c(0, -10), c(-10, 0), n_grid = 4L
    ),
    "min <= max"
  )
})

test_that("run_robustness_analysis sweeps control flux and recovers FBA", {
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  skip_if_not(nzchar(json_path) && file.exists(json_path))

  mod <- read_model(json_path)
  fba_wt <- run_fba(mod)

  rob <- run_robustness_analysis(
    mod,
    control_rxn = "EX_o2_e",
    range = c(-25, 0),
    n_points = 26L,
    n_threads = 2L
  )
  expect_true(is.data.frame(rob))
  expect_equal(nrow(rob), 26L)
  expect_true(all(c(
    "control_flux", "obj_val", "shadow_price", "status"
  ) %in% names(rob)))
  expect_equal(max(rob$obj_val, na.rm = TRUE), fba_wt$obj_val, tolerance = 2e-2)

  # Oxygen-limited region has nonzero shadow price; excess O2 reduces growth
  o2_lim <- rob[abs(rob$control_flux - (-10.0)) < 1e-9, ]
  expect_equal(o2_lim$status, "Optimal")
  expect_gt(abs(o2_lim$shadow_price), 1e-3)

  # Automatic FVA range sweep works when range = NULL
  rob_auto <- run_robustness_analysis(
    mod,
    control_rxn = "EX_glc__D_e",
    range = NULL,
    n_points = 10L,
    n_threads = 2L
  )
  expect_equal(nrow(rob_auto), 10L)
  expect_equal(
    max(rob_auto$obj_val, na.rm = TRUE),
    fba_wt$obj_val,
    tolerance = 1e-5
  )
})

# ggplot2 visualization tests for envelopes and phase planes ----

test_that("plot_production_envelope and plot_phase_plane build cleanly", {
  skip_if_not_installed("ggplot2")
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  skip_if_not(nzchar(json_path) && file.exists(json_path))

  mod <- read_model(json_path)
  fba_wt <- run_fba(mod)

  env_ac <- production_envelope(
    mod, target_rxn = "EX_ac_e", n_points = 12L, n_threads = 1L
  )
  p_env <- plot_production_envelope(env_ac)
  expect_s3_class(p_env, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_env))
  expect_match(p_env$labels$x, "\\(1/h\\)$")

  env_glc <- production_envelope(
    mod,
    target_rxn = "EX_ac_e",
    primary_rxn = "EX_glc__D_e",
    n_points = 8L,
    n_threads = 1L
  )
  p_glc <- plot_production_envelope(env_glc)
  expect_match(p_glc$labels$x, "\\(mmol/gDW/h\\)$")

  p_env_pts <- plot_production_envelope(
    env_ac,
    wt_point = c(fba_wt$obj_val, 0.0),
    mut_point = c(0.4, 5.0)
  )
  expect_s3_class(p_env_pts, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_env_pts))

  expect_error(
    plot_production_envelope(env_ac, wt_point = c(1.0)),
    "length-2"
  )

  phpp <- phenotypic_phase_plane(
    mod,
    rxn1 = "EX_glc__D_e",
    rxn2 = "EX_o2_e",
    rxn1_range = c(-10, 0),
    rxn2_range = c(-25, 0),
    n_grid = 9L,
    n_threads = 1L
  )
  p_phpp <- plot_phase_plane(phpp, show_contours = TRUE)
  expect_s3_class(p_phpp, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_phpp))

  p_phpp_nc <- plot_phase_plane(phpp, show_contours = FALSE)
  expect_s3_class(p_phpp_nc, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_phpp_nc))

  expect_error(
    plot_phase_plane(data.frame(a = 1)),
    "data.frame"
  )
})
