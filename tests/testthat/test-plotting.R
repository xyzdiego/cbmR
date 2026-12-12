# ggplot2 scientific visualization tests ----

test_that("all five plot_* functions build ggplot objects without warnings", {
  testthat::skip_if_not_installed("ggplot2")

  json_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
  if (!nzchar(json_path) || !file.exists(json_path)) {
    json_path <- testthat::test_path(
      "..", "..", "inst", "extdata", "ecoli_core.json"
    )
  }
  skip_if_not(file.exists(json_path))

  mod <- read_model(json_path)
  fba_wt <- run_fba(mod, sense = "max")

  fva_df <- run_fva(mod, opt_frac = 0.95, n_threads = 2L)
  fva_df$opt_flux <- fba_wt$fluxes$flux
  p_fva <- plot_fva(fva_df, top_n = 15L, exclude_blocked = TRUE)
  expect_s3_class(p_fva, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_fva))

  mod_ana <- mod$clone(deep = TRUE)
  mod_ana$set_bounds("EX_o2_e", lb = 0.0)
  moma_res <- run_moma(mod_ana, fba_wt$fluxes$flux)
  p_cmp <- plot_flux_comparison(
    flux_wt = fba_wt, flux_mut = moma_res, top_n = 12L
  )
  expect_s3_class(p_cmp, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_cmp))

  dfba_res <- run_dfba(
    model = mod, bio_rxn = "Biomass_Ecoli_core", sub_rxns = "EX_glc__D_e",
    init_biomass = 0.1, init_substrates = 10.0,
    vmax = 10.0, km = 0.5, time_grid = seq(0.0, 4.0, by = 0.5), method = "soa"
  )
  p_dfba <- plot_dfba(dfba_res)
  expect_s3_class(p_dfba, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_dfba))

  smp <- run_achrs(
    model = mod, n_samples = 60L, thinning = 10L,
    opt_frac = 0.9, n_threads = 2L, seed = 42L
  )
  p_achrs <- plot_achrs_distributions(smp, rxns = c("PFK", "FBA", "PYK"))
  expect_s3_class(p_achrs, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_achrs))

  testthat::skip_if_not_installed("igraph")
  cur_pat <- "^(h2o|h|atp|adp|amp|pi|nad|nadh|nadp|nadph|coa)_"
  cur_mets <- grep(cur_pat, mod$met_ids, value = TRUE)
  g_obj <- build_metabolic_graph(mod, exclude_mets = cur_mets, n_threads = 2L)

  p_sub_plain <- plot_subnetwork(g_obj, target_rxns = c("PFK", "FBA"))
  expect_s3_class(p_sub_plain, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_sub_plain))

  p_sub_flx <- plot_subnetwork(
    g_obj, target_rxns = "PFK", order = 1L, fluxes = fba_wt
  )
  expect_s3_class(p_sub_flx, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_sub_flx))

  # Metabolite projection with reaction fluxes should warn about unmatched IDs
  g_met <- build_metabolic_graph(
    mod, exclude_mets = cur_mets, projection = "metabolite",
    compute_distances = FALSE
  )
  expect_warning(
    plot_subnetwork(g_met, target_rxns = "g6p_c", order = 1L, fluxes = fba_wt),
    "match"
  )
})

test_that("plot_* functions validate invalid inputs cleanly", {
  testthat::skip_if_not_installed("ggplot2")

  expect_error(plot_fva(data.frame(a = 1)), "rxn_id")
  fva_inf <- data.frame(
    rxn_id = c("r1", "r2"),
    min_flux = c(0, -Inf),
    max_flux = c(5, Inf),
    stringsAsFactors = FALSE
  )
  expect_warning(p_inf <- plot_fva(fva_inf), "unbounded")
  expect_s3_class(p_inf, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_inf))
  expect_error(
    plot_flux_comparison(c(1, 2), c(1, 2, 3)),
    "same length"
  )
  expect_error(
    plot_flux_comparison(c(a = 1, b = 2), c(c = 1, d = 2)),
    "do not match"
  )
  expect_error(plot_dfba(data.frame(x = 1:3)), "time")
  expect_error(plot_achrs_distributions(matrix(1, nrow = 2, ncol = 1), 1L))

  testthat::skip_if_not_installed("igraph")
  expect_error(plot_subnetwork(list(a = 1), "PFK"), "igraph")
})
