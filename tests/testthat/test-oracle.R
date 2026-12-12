# Synthetic analytical tests and MetabolicModel validation ----

test_that("FBA, pFBA, FVA, and single gene KO match analytical values", {
  s_dense <- matrix(
    c(
       1, -1, -1,  0,
       0,  1,  1, -1
    ),
    nrow = 2,
    byrow = TRUE
  )
  s_mat <- methods::as(Matrix::Matrix(s_dense, sparse = TRUE), "dgCMatrix")

  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0),
    ub = c(10, 6, 6, 100),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B"),
    gpr = c("g1", "g1 and g2", "g1 or g3", ""),
    genes = c("g1", "g2", "g3")
  )

  expect_output(print(mod), "<MetabolicModel>")

  res_fba <- run_fba(mod, sense = "max")
  expect_equal(res_fba$status, "Optimal")
  expect_equal(res_fba$obj_val, 10.0, tolerance = 1e-8)

  res_pfba <- run_pfba(mod)
  expect_equal(res_pfba$l1_norm, 30.0, tolerance = 1e-7)
  expect_equal(sum(abs(res_pfba$fluxes$flux)), 30.0, tolerance = 1e-7)

  res_fva <- run_fva(mod, opt_frac = 1.0, n_threads = 1L)
  idx_v2 <- match("v2", res_fva$rxn_id)
  expect_equal(res_fva$min_flux[idx_v2], 4.0, tolerance = 1e-7)
  expect_equal(res_fva$max_flux[idx_v2], 6.0, tolerance = 1e-7)

  res_ko <- simulate_gene_ko(mod, n_threads = 1L)
  expect_equal(res_ko$obj_val[res_ko$gene_id == "g1"], 0.0, tolerance = 1e-7)
  expect_equal(res_ko$obj_val[res_ko$gene_id == "g2"], 6.0, tolerance = 1e-7)
})

test_that("run_fva handles sense = 'min' and negative optimal objectives", {
  # v1 == v2 in [-10, -2]; maximizing v1 gives z* = -2, minimizing gives z* = -10
  s_mat <- Matrix::Matrix(c(1, -1), nrow = 1, sparse = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(-10, -10),
    ub = c(-2, -2),
    c = c(1, 0),
    rxn_ids = c("v1", "v2"),
    met_ids = "A"
  )

  # Maximization with z* = -2, opt_frac = 0.5 -> v1 >= -2 - 0.5 * |-2| = -3
  fva_max <- run_fva(mod, opt_frac = 0.5, sense = "max")
  expect_equal(fva_max$min_flux[1], -3.0, tolerance = 1e-6)
  expect_equal(fva_max$max_flux[1], -2.0, tolerance = 1e-6)

  # Minimization with z* = -10, opt_frac = 0.8 -> v1 <= -10 + 0.2 * |-10| = -8
  fva_min <- run_fva(mod, opt_frac = 0.8, sense = "min")
  expect_equal(fva_min$min_flux[1], -10.0, tolerance = 1e-6)
  expect_equal(fva_min$max_flux[1], -8.0, tolerance = 1e-6)

  # pFBA returns signed reduced costs on reversible reactions
  pfba_rev <- run_pfba(mod, sense = "max")
  expect_equal(pfba_rev$status, "Optimal")
  expect_equal(nrow(pfba_rev$fluxes), 2L)
  expect_true(all(is.finite(pfba_rev$fluxes$reduced_cost)))
})

test_that("MetabolicModel rejects non-finite S or NA bounds", {
  expect_error(
    MetabolicModel$new(
      S = matrix(c(1, NaN), nrow = 1),
      lb = c(0, 0), ub = c(1, 1), c = c(0, 1),
      rxn_ids = c("r1", "r2"), met_ids = "m1"
    )
  )
  expect_error(
    MetabolicModel$new(
      S = matrix(c(1, -1), nrow = 1),
      lb = c(NA_real_, 0), ub = c(1, 1), c = c(0, 1),
      rxn_ids = c("r1", "r2"), met_ids = "m1"
    )
  )
})

# Cross-validation against cobrapy oracle ----

test_that("cbmR reproduces the cobrapy oracle on E. coli core", {
  fix_dir <- test_path("fixtures", "oracle")
  meta_file <- file.path(fix_dir, "textbook_meta.json")
  ora_file <- file.path(fix_dir, "textbook_oracle.json")

  skip_if_not(
    file.exists(meta_file) && file.exists(ora_file),
    message = "cobrapy oracle fixture not found."
  )

  prefix <- file.path(fix_dir, "textbook")
  mod <- read_cbm_fixture(prefix)
  oracle <- jsonlite::fromJSON(ora_file)

  res_fba <- run_fba(mod, sense = "max")
  expect_equal(res_fba$obj_val, oracle$fba$obj_val, tolerance = 1e-7)

  res_pfba <- run_pfba(mod)
  expect_equal(res_pfba$l1_norm, oracle$pfba$total_flux_l1, tolerance = 1e-5)

  res_fva100 <- run_fva(mod, opt_frac = 1.0, n_threads = 2L)
  ora_min100 <- unlist(oracle$fva_100$min[res_fva100$rxn_id])
  ora_max100 <- unlist(oracle$fva_100$max[res_fva100$rxn_id])
  expect_equal(res_fva100$min_flux, unname(ora_min100), tolerance = 1e-5)
  expect_equal(res_fva100$max_flux, unname(ora_max100), tolerance = 1e-5)

  res_fva90 <- run_fva(mod, opt_frac = 0.9, n_threads = 2L)
  ora_min90 <- unlist(oracle$fva_90$min[res_fva90$rxn_id])
  ora_max90 <- unlist(oracle$fva_90$max[res_fva90$rxn_id])
  expect_equal(res_fva90$min_flux, unname(ora_min90), tolerance = 1e-5)
  expect_equal(res_fva90$max_flux, unname(ora_max90), tolerance = 1e-5)

  res_ko <- simulate_gene_ko(mod, n_threads = 2L)
  ora_ko <- unlist(oracle$single_gene_ko[res_ko$gene_id])
  expect_equal(res_ko$obj_val, unname(ora_ko), tolerance = 1e-5)
})

# MOMA identity and OptKnock oracle verification ----

test_that("run_moma recovers exact wild-type fluxes when unperturbed", {
  fix_dir <- test_path("fixtures", "oracle")
  prefix <- file.path(fix_dir, "textbook")
  if (!file.exists(paste0(prefix, "_meta.json"))) {
    prefix <- file.path(system.file("extdata", package = "cbmR"), "textbook")
  }

  mod <- read_cbm_fixture(prefix)
  fba_wt <- run_fba(mod)
  wt_fluxes <- fba_wt$fluxes$flux

  moma_res <- run_moma(mod, wt_fluxes)

  expect_equal(moma_res$status, "Optimal")
  expect_gte(moma_res$obj_val, -1e-9)
  expect_equal(moma_res$obj_val, 0.0, tolerance = 1e-4)
  expect_lt(moma_res$distance, 1e-4)
  expect_equal(moma_res$fluxes$flux, wt_fluxes, tolerance = 1e-4)

  # Perturbed MOMA obj_val must equal exact squared L2 distance
  mod_ko <- mod$clone(deep = TRUE)
  mod_ko$set_bounds("PFK", lb = 0.0, ub = 0.0)
  moma_ko <- run_moma(mod_ko, wt_fluxes)
  expect_equal(moma_ko$status, "Optimal")
  expect_gt(moma_ko$obj_val, 0.0)
  expect_equal(moma_ko$obj_val, moma_ko$distance^2, tolerance = 1e-5)
})

test_that("run_fva reports Inf on unbounded reactions", {
  # Unbounded internal cycle: v1 = v2 >= 0, no upper cap
  s_mat <- Matrix::Matrix(c(1, -1), nrow = 1, sparse = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0), ub = c(Inf, Inf), c = c(0, 0),
    rxn_ids = c("v1", "v2"), met_ids = "A"
  )
  fva <- run_fva(mod, opt_frac = 0.0, n_threads = 1L)
  expect_equal(fva$min_flux, c(0.0, 0.0), tolerance = 1e-7)
  expect_true(all(is.infinite(fva$max_flux) & fva$max_flux > 0))
})

test_that("run_optknock matches oracle reference on E. coli core", {
  fix_dir <- test_path("fixtures", "oracle")
  prefix <- file.path(fix_dir, "textbook")
  if (!file.exists(paste0(prefix, "_oracle.json"))) {
    prefix <- file.path(system.file("extdata", package = "cbmR"), "textbook")
  }
  oracle_path <- paste0(prefix, "_oracle.json")

  mod <- read_cbm_fixture(prefix)
  oracle <- jsonlite::fromJSON(oracle_path, simplifyVector = TRUE)
  ref <- oracle$optknock_ref

  bio_id <- if (!is.null(ref$biomass_rxn)) ref$biomass_rxn else ref$bio_rxn
  cands <- if (!is.null(ref$candidate_rxns)) {
    ref$candidate_rxns
  } else {
    intersect(
      c("ADH1", "LDH_D", "PFL", "ACKr", "PTAr", "FUM", "SUCDi", "CYTBD"),
      mod$rxn_ids
    )
  }
  max_k <- if (!is.null(ref$k_knockouts)) ref$k_knockouts else ref$max_ko
  ko_expected <- if (!is.null(ref$optimal_ko_set)) {
    ref$optimal_ko_set
  } else {
    ref$ko_rxns
  }

  ok_res <- run_optknock(
    model = mod,
    bio_rxn = bio_id,
    target_rxn = ref$target_rxn,
    candidate_rxns = cands,
    max_ko = as.integer(max_k),
    min_bio = 0.1
  )

  expect_equal(ok_res$status, "Optimal")
  expect_equal(ok_res$target_flux, ref$target_flux, tolerance = 1e-3)
  expect_equal(ok_res$biomass_flux, ref$biomass_flux, tolerance = 1e-3)
  expect_setequal(ok_res$ko_rxns, ko_expected)
})

test_that("run_loopless_fba and run_loopless_fva eliminate internal futile cycles", {
  # v1: -> A [0, 10], v2: A -> B [0, 100], v3: B -> A [0, 100], v4: B -> [0, 10]
  s_cyc <- Matrix::Matrix(
    c(1, -1,  1,  0,
      0,  1, -1, -1),
    nrow = 2, byrow = TRUE, sparse = TRUE
  )
  mod_cyc <- MetabolicModel$new(
    S = s_cyc,
    lb = c(0, 0, 0, 0),
    ub = c(10, 100, 100, 10),
    c = c(0, 0.01, 0.01, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B")
  )

  # Standard FBA inflates the futile cycle v2 = 100, v3 = 90
  fba_loopy <- run_fba(mod_cyc)
  expect_gt(fba_loopy$fluxes$flux[2], 50.0)
  expect_gt(fba_loopy$fluxes$flux[3], 50.0)

  # With biomass-only objective, CycleFreeFlux removes any cycle cleanly
  mod_cyc$set_objective("v4", 1.0, clear = TRUE)
  ll_fba <- run_loopless_fba(mod_cyc)
  expect_equal(ll_fba$status, "Optimal")
  expect_equal(ll_fba$obj_val, 10.0, tolerance = 1e-7)
  expect_equal(ll_fba$fluxes$flux[2], 10.0, tolerance = 1e-6)
  expect_equal(ll_fba$fluxes$flux[3], 0.0, tolerance = 1e-6)

  # Standard FVA allows v2 in [10, 100] and v3 in [0, 90]; loopless FVA collapses
  # them to [10, 10] and [0, 0]
  fva_std <- run_fva(mod_cyc, opt_frac = 1.0)
  expect_equal(fva_std$max_flux[2], 100.0, tolerance = 1e-5)
  ll_fva <- run_loopless_fva(mod_cyc, opt_frac = 1.0, n_threads = 2L)
  expect_equal(ll_fva$in_loop, c(FALSE, TRUE, TRUE, FALSE))
  expect_equal(ll_fva$min_flux[2], 10.0, tolerance = 1e-5)
  expect_equal(ll_fva$max_flux[2], 10.0, tolerance = 1e-5)
  expect_equal(ll_fva$max_flux[3], 0.0, tolerance = 1e-5)

  # Real network check on E. coli core
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  if (nzchar(json_path) && file.exists(json_path)) {
    ec <- read_model(json_path)
    fba_ec <- run_fba(ec)
    ll_ec <- run_loopless_fba(ec)
    expect_equal(ll_ec$status, "Optimal")
    expect_equal(ll_ec$obj_val, fba_ec$obj_val, tolerance = 1e-6)
    expect_lte(ll_ec$l1_internal, ll_ec$fba_l1_internal + 1e-6)
  }

  # Infeasible model must error even when opt_frac = 0.0
  mod_inf <- MetabolicModel$new(
    S = matrix(c(1, -1), nrow = 1L, ncol = 2L),
    lb = c(0, 5), ub = c(2, 10), c = c(0, 1),
    rxn_ids = c("r1", "r2"), met_ids = "A"
  )
  expect_error(
    run_loopless_fva(mod_inf, opt_frac = 0.0, n_threads = 1L),
    "infeasible"
  )
})

test_that("MetabolicModel set_medium, knock_out_*, and summary work cleanly", {
  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  skip_if_not(nzchar(json_path) && file.exists(json_path))

  mod <- read_model(json_path)
  expect_output(sm <- mod$summary(), "Objective")
  expect_gt(nrow(sm$uptakes), 0L)
  expect_gt(nrow(sm$secretions), 0L)
  expect_true("EX_glc__D_e" %in% sm$uptakes$rxn_id)

  mod_ana <- mod$clone(deep = TRUE)
  mod_ana$set_medium(c(EX_o2_e = 0.0))
  expect_equal(mod_ana$lb[match("EX_o2_e", mod_ana$rxn_ids)], 0.0)
  expect_lt(run_fba(mod_ana)$obj_val, 0.3)

  mod_min_med <- mod$clone(deep = TRUE)
  mod_min_med$set_medium(
    c(EX_glc__D_e = 10.0, EX_o2_e = 20.0, EX_nh4_e = 100.0, EX_pi_e = 100.0),
    reset_others = TRUE
  )
  expect_gt(run_fba(mod_min_med)$obj_val, 0.8)

  mod_ko <- mod$clone(deep = TRUE)
  mod_ko$knock_out_rxns("PFK")
  expect_equal(mod_ko$lb[match("PFK", mod_ko$rxn_ids)], 0.0)
  expect_equal(mod_ko$ub[match("PFK", mod_ko$rxn_ids)], 0.0)

  mod_gko <- mod$clone(deep = TRUE)
  disabled <- mod_gko$knock_out_genes("b1779")
  expect_true("GAPD" %in% disabled)
  expect_equal(mod_gko$ub[match("GAPD", mod_gko$rxn_ids)], 0.0)

  # Validation on set_medium and clean NA handling for infeasible LP/QP models
  expect_error(mod$set_medium(c(EX_o2_e = Inf)), "finite")
  expect_error(
    mod$set_medium(c(EX_o2_e = 5, EX_o2_e = 10)),
    "duplicate"
  )
  expect_error(mod$set_medium(c(PFK = 5)), "internal")

  mod_inf <- mod$clone(deep = TRUE)
  mod_inf$set_bounds("EX_glc__D_e", lb = 0.0, ub = 0.0)
  mod_inf$set_bounds("ATPM", lb = 100.0, ub = 100.0)
  fba_inf <- run_fba(mod_inf)
  expect_true(fba_inf$status != "Optimal")
  expect_true(is.na(fba_inf$obj_val))
  expect_true(all(is.na(fba_inf$fluxes$flux)))

  pfba_inf <- run_pfba(mod_inf)
  expect_true(is.na(pfba_inf$obj_val))
  expect_true(all(is.na(pfba_inf$fluxes$flux)))

  moma_inf <- run_moma(mod_inf, rep(0.0, ncol(mod_inf$S)))
  expect_true(moma_inf$status != "Optimal")
  expect_true(is.na(moma_inf$obj_val))
  expect_true(is.na(moma_inf$distance))
  expect_true(all(is.na(moma_inf$fluxes$flux)))

  expect_output(sm_inf <- mod_inf$summary(), "NA")
  expect_true(is.na(sm_inf$obj_val))
  expect_equal(nrow(sm_inf$uptakes), 0L)
  expect_equal(nrow(sm_inf$secretions), 0L)

  expect_error(
    run_room(mod, rep(0.0, ncol(mod$S)), n_threads = Inf),
    "n_threads"
  )
})
