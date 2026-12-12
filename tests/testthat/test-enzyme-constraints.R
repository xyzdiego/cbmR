# Enzyme-constrained sMOMENT and proteome allocation tests ----

test_that("run_smoment enforces mass balance, proteome cap, and overflow", {
  mod_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  kin_path <- system.file("extdata", "ecoli_kinetics.csv", package = "cbmR")
  skip_if_not(nzchar(mod_path) && file.exists(mod_path))
  skip_if_not(nzchar(kin_path) && file.exists(kin_path))

  mod <- read_model(mod_path)
  kin <- utils::read.csv(kin_path, stringsAsFactors = FALSE)
  expect_lt(file.info(kin_path)$size, 12288)

  # Low glucose uptake (-5): aerobic respiration without proteome saturation
  mod_lo <- mod$clone(deep = TRUE)
  mod_lo$set_bounds("EX_glc__D_e", lb = -5.0)
  res_lo <- run_smoment(
    mod_lo, kin, p_tot = 0.25, sigma = 0.5, method = "pfba"
  )

  expect_equal(res_lo$status, "Optimal")
  expect_equal(nrow(res_lo$fluxes), ncol(mod_lo$S))
  expect_equal(res_lo$fluxes$rxn_id, mod_lo$rxn_ids)
  expect_true(all(c(
    "rxn_id", "flux", "enzyme_conc_mmol",
    "proteome_mass_g", "proteome_fraction"
  ) %in% names(res_lo$fluxes)))

  sv_lo <- max(abs(as.numeric(mod_lo$S %*% res_lo$fluxes$flux)))
  expect_lt(sv_lo, 1e-9)
  expect_lte(res_lo$proteome_used, 0.25 + 1e-9)
  expect_lt(res_lo$proteome_used, 0.24)
  ac_lo <- res_lo$fluxes$flux[res_lo$fluxes$rxn_id == "EX_ac_e"]
  expect_lt(ac_lo, 1e-6)
  expect_equal(res_lo$proteome_shadow_price, 0.0, tolerance = 1e-6)

  # High glucose (-15, -20): proteome saturation triggers acetate overflow
  mod_hi <- mod$clone(deep = TRUE)
  mod_hi$set_bounds("EX_glc__D_e", lb = -15.0)
  res_hi <- run_smoment(
    mod_hi, kin, p_tot = 0.25, sigma = 0.5, method = "pfba"
  )
  res_hi_fba <- run_smoment(
    mod_hi, kin, p_tot = 0.25, sigma = 0.5, method = "fba"
  )

  expect_equal(res_hi$status, "Optimal")
  expect_equal(res_hi_fba$status, "Optimal")
  expect_equal(res_hi$obj_val, res_hi_fba$obj_val, tolerance = 1e-6)

  sv_hi <- max(abs(as.numeric(mod_hi$S %*% res_hi$fluxes$flux)))
  expect_lt(sv_hi, 1e-9)
  expect_lte(res_hi$proteome_used, 0.25 + 1e-9)
  expect_equal(res_hi$proteome_used, 0.25, tolerance = 1e-5)

  ac_hi <- res_hi$fluxes$flux[res_hi$fluxes$rxn_id == "EX_ac_e"]
  expect_gt(ac_hi, 5.0)
  expect_gt(res_hi$proteome_shadow_price, 0.1)

  # Proteome shadow price matches finite-difference d(obj)/d(p_tot)
  eps_p <- 1e-4
  res_hi_dp <- run_smoment(
    mod_hi, kin, p_tot = 0.25 + eps_p, sigma = 0.5, method = "fba"
  )
  fd_sp <- (res_hi_dp$obj_val - res_hi_fba$obj_val) / eps_p
  expect_equal(res_hi_fba$proteome_shadow_price, fd_sp, tolerance = 1e-4)
  expect_equal(res_hi$proteome_shadow_price, fd_sp, tolerance = 1e-4)

  # At -20 mmol/gDW/h, proteome cap remains strictly satisfied with overflow
  mod_20 <- mod$clone(deep = TRUE)
  mod_20$set_bounds("EX_glc__D_e", lb = -20.0)
  res_20 <- run_smoment(
    mod_20, kin, p_tot = 0.25, sigma = 0.5, method = "pfba"
  )
  expect_equal(res_20$status, "Optimal")
  expect_lte(res_20$proteome_used, 0.25 + 1e-9)
  ac_20 <- res_20$fluxes$flux[res_20$fluxes$rxn_id == "EX_ac_e"]
  expect_gt(ac_20, 5.0)

  # Opening fructose uptake still respects the proteome cap (FRUpts2 covered)
  mod_fru <- mod$clone(deep = TRUE)
  mod_fru$set_bounds("EX_fru_e", lb = -15.0)
  res_fru <- run_smoment(
    mod_fru, kin, p_tot = 0.25, sigma = 0.5, method = "pfba"
  )
  expect_equal(res_fru$status, "Optimal")
  expect_lte(res_fru$proteome_used, 0.25 + 1e-9)
})

test_that("run_smoment penalizes reverse fluxes and handles infeasibility", {
  # Reversible reaction v2 running strictly in reverse (v2 < 0)
  s_mat <- Matrix::Matrix(
    c(1, 1, 0, 0, -1, -1),
    nrow = 2, byrow = TRUE, sparse = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, -100, 0),
    ub = c(100, 100, 100),
    c = c(0, 0, 1),
    rxn_ids = c("in_A", "rev_AB", "out_B"),
    met_ids = c("A", "B")
  )
  # cost = 36 / (0.5 * 20 * 3600) = 0.001 g/(mmol/h); p_tot = 0.01 => |v2| <= 10
  kin <- data.frame(
    rxn_id = "rev_AB",
    kcat_per_sec = 20.0,
    mw_kda = 36.0,
    pathway = "Toy",
    stringsAsFactors = FALSE
  )
  res <- run_smoment(mod, kin, p_tot = 0.01, sigma = 0.5, method = "fba")
  expect_equal(res$status, "Optimal")
  expect_equal(res$obj_val, 10.0, tolerance = 1e-7)
  expect_equal(res$fluxes$flux[[2L]], -10.0, tolerance = 1e-7)
  expect_equal(res$proteome_used, 0.01, tolerance = 1e-8)

  # Infeasible model returns NA values cleanly
  mod_inf <- mod$clone(deep = TRUE)
  mod_inf$set_bounds("out_B", lb = 50.0, ub = 100.0)
  res_inf <- run_smoment(mod_inf, kin, p_tot = 0.01, sigma = 0.5)
  expect_true(res_inf$status != "Optimal")
  expect_true(is.na(res_inf$obj_val))
  expect_true(is.na(res_inf$proteome_used))

  # Validation checks
  expect_error(run_smoment(mod, kin, p_tot = -0.1), "p_tot")
  expect_error(run_smoment(mod, kin, sigma = 1.5), "sigma")
  bad_kin <- kin
  bad_kin$kcat_per_sec <- -5.0
  expect_error(run_smoment(mod, bad_kin), "kcat_per_sec")

  # Directional asymmetric kcat_rev_per_sec weights reverse flux independently
  kin_asym <- data.frame(
    rxn_id = "rev_AB",
    kcat_per_sec = 100.0,
    kcat_rev_per_sec = 20.0,
    mw_kda = 36.0,
    pathway = "Toy",
    stringsAsFactors = FALSE
  )
  res_asym <- run_smoment(
    mod, kin_asym, p_tot = 0.01, sigma = 0.5, method = "pfba"
  )
  expect_equal(res_asym$status, "Optimal")
  expect_equal(res_asym$obj_val, 10.0, tolerance = 1e-7)
  expect_equal(res_asym$fluxes$flux[[2L]], -10.0, tolerance = 1e-7)
  expect_equal(res_asym$proteome_used, 0.01, tolerance = 1e-8)

  bad_rev <- kin_asym
  bad_rev$kcat_rev_per_sec <- 0.0
  expect_error(run_smoment(mod, bad_rev), "kcat_rev_per_sec")
})

# Proteome diagnostics and ggplot2 visualization tests ----

test_that("analyze_proteome_allocation and plot_proteome_allocation work", {
  mod_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  kin_path <- system.file("extdata", "ecoli_kinetics.csv", package = "cbmR")
  skip_if_not(nzchar(mod_path) && file.exists(mod_path))
  skip_if_not(nzchar(kin_path) && file.exists(kin_path))

  mod <- read_model(mod_path)
  mod$set_bounds("EX_glc__D_e", lb = -15.0)
  kin <- utils::read.csv(kin_path, stringsAsFactors = FALSE)
  res <- run_smoment(mod, kin, p_tot = 0.25, sigma = 0.5, method = "pfba")

  diag <- analyze_proteome_allocation(res, model = mod, top_n = 10L)
  expect_true(is.list(diag))
  expect_equal(nrow(diag$top_reactions), 10L)
  expect_true(all(diff(diag$top_reactions$proteome_fraction) <= 1e-12))
  expect_equal(
    sum(diag$subsystems$proteome_mass_g),
    res$proteome_used,
    tolerance = 1e-8
  )
  expect_true(isTRUE(diag$summary$is_saturated))

  skip_if_not_installed("ggplot2")
  p_rxn <- plot_proteome_allocation(res, top_n = 10L, by_subsystem = FALSE)
  expect_s3_class(p_rxn, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_rxn))

  p_sub <- plot_proteome_allocation(res, top_n = 10L, by_subsystem = TRUE)
  expect_s3_class(p_sub, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_sub))

  expect_error(
    plot_proteome_allocation(res, by_subsystem = "yes"),
    "logical"
  )

  # MetabolicModel$subsystems overrides/enriches pathway labels and round-trips
  mod_sub <- mod$clone(deep = TRUE)
  mod_sub$subsystems <- rep("Custom Subsystem", ncol(mod_sub$S))
  diag_sub <- analyze_proteome_allocation(res, model = mod_sub, top_n = 5L)
  expect_equal(unique(diag_sub$subsystems$subsystem), "Custom Subsystem")

  tmp_j <- tempfile(fileext = ".json")
  on.exit(unlink(tmp_j), add = TRUE)
  write_json_model(mod_sub, tmp_j)
  mod_j2 <- read_json_model(tmp_j)
  expect_equal(mod_j2$subsystems, mod_sub$subsystems)
})
