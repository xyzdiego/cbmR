# Strain design tests (ROOM, OptKnock, OptForce, and MCS) ----

build_parallel_toy_model <- function() {
  s_mat <- matrix(
    c(
      1, -1, -1,  0,
      0,  1,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )

  MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0), ub = c(10, 10, 10, 10),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B")
  )
}

test_that("run_room redirects flux through v3 with exact change count", {
  mod <- build_parallel_toy_model()
  wt_fluxes <- c(10.0, 10.0, 0.0, 10.0)

  mod$set_bounds("v2", lb = 0.0, ub = 0.0)
  mod$set_bounds("v4", lb = 10.0, ub = 10.0)

  room_res <- run_room(mod, wt_fluxes, delta = 0.03, eps = 1e-3)

  expect_equal(room_res$status, "Optimal")
  expect_equal(room_res$room_changes, 2.0, tolerance = 1e-5)
  expect_setequal(room_res$changed_rxns, c("v2", "v3"))
  expect_equal(room_res$fluxes$flux, c(10.0, 0.0, 10.0, 10.0), tolerance = 1e-5)
})

test_that("find_must_sets and run_optforce identify MUST_U and exact guaranteed flux", {
  mod <- build_parallel_toy_model()

  wt_fva <- data.frame(
    rxn_id = c("v1", "v2", "v3", "v4"),
    min_flux = c(0.0, 0.0, 0.0, 0.0),
    max_flux = c(10.0, 10.0, 2.0, 10.0),
    stringsAsFactors = FALSE
  )
  op_fva <- data.frame(
    rxn_id = c("v1", "v2", "v3", "v4"),
    min_flux = c(8.0, 0.0, 8.0, 8.0),
    max_flux = c(10.0, 2.0, 10.0, 10.0),
    stringsAsFactors = FALSE
  )

  must_sets <- find_must_sets(mod, wt_fva, op_fva, second_order = TRUE)
  expect_true("v3" %in% must_sets$must_u)
  expect_true("v2" %in% must_sets$must_ul$rxn_down)

  # With min_bio = 1.0, down-regulating v2 <= 2 guarantees 0, while
  # up-regulating v3 >= 8 guarantees exactly 8.0
  force_res <- run_optforce(
    model = mod, bio_rxn = "v4", target_rxn = "v3",
    must_sets = must_sets, max_k = 1L, min_bio = 1.0
  )
  expect_equal(force_res$status, "Optimal")
  expect_true("v3" %in% force_res$up_regulated)
  expect_equal(force_res$guaranteed_target_flux, 8.0, tolerance = 1e-4)

  # Exact MUST_L down-regulation duality: with min_bio = 8.0 and only v2 <= 2.0,
  # v3 = v4 - v2 >= 8 - 2 = 6.0 exactly
  must_l_only <- list(
    must_u = character(0),
    must_l = "v2",
    must_l_val = 2.0
  )
  force_dn <- run_optforce(
    model = mod, bio_rxn = "v4", target_rxn = "v3",
    must_sets = must_l_only, max_k = 1L, min_bio = 8.0,
    use_second_order = FALSE
  )
  expect_equal(force_dn$status, "Optimal")
  expect_equal(force_dn$down_regulated, "v2")
  expect_equal(force_dn$guaranteed_target_flux, 6.0, tolerance = 1e-4)
})

test_that("run_optforce enforces mutual exclusion and handles lb < 0 in MUST_U", {
  mod <- build_parallel_toy_model()
  mod$set_bounds("v3", lb = -5.0, ub = 10.0)

  must_overlap <- list(
    must_u = "v3",
    must_u_val = 7.0,
    must_l = "v3",
    must_l_val = 2.0
  )
  res <- run_optforce(
    model = mod, bio_rxn = "v4", target_rxn = "v3",
    must_sets = must_overlap, max_k = 2L, min_bio = 1.0,
    ko_candidates = "v3", use_second_order = FALSE
  )
  expect_equal(res$status, "Optimal")
  n_v3_ops <- sum(c(
    "v3" %in% res$up_regulated,
    "v3" %in% res$down_regulated,
    "v3" %in% res$knockouts
  ))
  expect_lte(n_v3_ops, 1L)
  expect_equal(res$guaranteed_target_flux, 7.0, tolerance = 1e-4)
})

test_that("run_optknock rejects candidate reactions whose bounds exclude zero", {
  mod <- build_parallel_toy_model()
  mod$set_bounds("v2", lb = 1.0, ub = 10.0)
  expect_error(
    run_optknock(
      mod, bio_rxn = "v4", target_rxn = "v3",
      candidate_rxns = c("v2", "v3"), max_ko = 1L
    ),
    "zero flux"
  )
})

test_that("find_mcs discovers single cut {v1} and double cut {v2, v3}", {
  mod <- build_parallel_toy_model()

  mcs_single <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1.0,
    candidate_rxns = c("v1", "v2", "v3"), max_size = 3L
  )
  expect_equal(mcs_single$status, "Optimal")
  expect_equal(mcs_single$cut_size, 1L)
  expect_equal(mcs_single$cut_rxns, "v1")

  mcs_double <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1.0,
    candidate_rxns = c("v2", "v3"), max_size = 3L
  )
  expect_equal(mcs_double$status, "Optimal")
  expect_equal(mcs_double$cut_size, 2L)
  expect_setequal(mcs_double$cut_rxns, c("v2", "v3"))

  # Small min_flux must not trigger false infeasibility via Farkas RHS scaling
  mcs_small <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1e-4,
    candidate_rxns = c("v1", "v2", "v3"), max_size = 3L
  )
  expect_equal(mcs_small$status, "Optimal")
  expect_equal(mcs_small$cut_rxns, "v1")

  # Multi-solution enumeration yields both {v1} and {v2, v3}
  mcs_all <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1.0,
    candidate_rxns = c("v1", "v2", "v3"), max_size = 3L,
    max_solutions = 2L
  )
  expect_equal(mcs_all$status, "Optimal")
  expect_equal(length(mcs_all$all_cuts), 2L)
  expect_equal(mcs_all$all_cuts[[1L]], "v1")
  expect_setequal(mcs_all$all_cuts[[2L]], c("v2", "v3"))

  # Candidates whose bounds exclude zero must be rejected
  mod_nz <- mod$clone(deep = TRUE)
  mod_nz$set_bounds("v1", lb = 1.0, ub = 10.0)
  expect_error(
    find_mcs(mod_nz, target_rxn = "v4", min_flux = 1.0,
             candidate_rxns = c("v1", "v2"), max_size = 2L),
    "zero flux"
  )
})

test_that("MILP solvers propagate time_limit, mip_gap, and infeasible status", {
  mod <- build_parallel_toy_model()

  mcs_ctrl <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1.0,
    candidate_rxns = c("v1", "v2", "v3"), max_size = 3L,
    time_limit = 5.0, mip_gap = 0.0, n_threads = 2L
  )
  expect_equal(mcs_ctrl$status, "Optimal")
  expect_length(mcs_ctrl$mip_gap, 1L)
  expect_true(is.numeric(mcs_ctrl$mip_gap))
  expect_lte(mcs_ctrl$mip_gap, 1e-6)

  mcs_none <- find_mcs(
    model = mod, target_rxn = "v4", min_flux = 1.0,
    candidate_rxns = "v2", max_size = 1L, time_limit = 5.0
  )
  expect_equal(mcs_none$status, "Infeasible")
  expect_equal(mcs_none$cut_size, 0L)
  expect_length(mcs_none$cut_rxns, 0L)

  expect_error(
    run_room(mod, c(10, 10, 0, 10), time_limit = "a"),
    "time_limit"
  )
})

test_that("find_must_sets aligns shuffled FVA tables and rejects non-finite inputs", {
  s_mat <- matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, ncol = 3, byrow = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0, 0), ub = c(10, 10, 10),
    c = c(0, 0, 1), rxn_ids = c("r1", "r2", "r3"), met_ids = c("A", "B")
  )
  wt <- data.frame(
    rxn_id = c("r1", "r2", "r3"),
    min_flux = c(0, 0, 0),
    max_flux = c(2, 2, 2),
    stringsAsFactors = FALSE
  )
  op <- data.frame(
    rxn_id = c("r3", "r2", "r1"),
    min_flux = c(4, 4, 4),
    max_flux = c(6, 6, 6),
    stringsAsFactors = FALSE
  )
  res <- find_must_sets(mod, wt, op, second_order = FALSE)
  expect_setequal(res$must_u, c("r1", "r2", "r3"))

  op$min_flux[1L] <- NA_real_
  expect_error(find_must_sets(mod, wt, op), "non-finite")
})

test_that("cpp_solve_optknock rejects duplicate candidate indices", {
  s_mat <- matrix(c(1, -1, 0, 0, 1, -1), nrow = 2, ncol = 3, byrow = TRUE)
  mod <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0, 0), ub = c(10, 10, 10),
    c = c(0, 0, 1), rxn_ids = c("r1", "r2", "r3"), met_ids = c("A", "B")
  )
  expect_error(
    cbmR:::cpp_solve_optknock(
      S = mod$S, lb = mod$lb, ub = mod$ub,
      bio_idx = 2L, target_idx = 2L, cand_idx = c(1L, 1L),
      max_ko = 1L, min_bio = 0.0
    ),
    "Duplicate"
  )
})
