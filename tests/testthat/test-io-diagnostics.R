# Multi-format model I/O tests (SBML, BiGG JSON, Matrix Market) ----

test_that("read_model imports SBML Level 3 FBC v2 and reproduces exact FBA", {
  sbml_lines <- c(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>",
    "<sbml xmlns=\"http://www.sbml.org/sbml/level3/version1/core\"",
    "      xmlns:fbc=\"http://www.sbml.org/sbml/level3/version1/fbc/version2\"",
    "      level=\"3\" version=\"1\" fbc:required=\"false\">",
    "  <model id=\"toy_l3\">",
    "    <listOfParameters>",
    "      <parameter id=\"lb0\" value=\"0\" constant=\"true\"/>",
    "      <parameter id=\"ub10\" value=\"10\" constant=\"true\"/>",
    "      <parameter id=\"ub6\" value=\"6\" constant=\"true\"/>",
    "    </listOfParameters>",
    "    <fbc:listOfObjectives fbc:activeObjective=\"obj_bio\">",
    "      <fbc:objective fbc:id=\"obj_bio\" fbc:type=\"maximize\">",
    "        <fbc:listOfFluxObjectives>",
    "          <fbc:fluxObjective fbc:reaction=\"v4\" fbc:coefficient=\"1\"/>",
    "        </fbc:listOfFluxObjectives>",
    "      </fbc:objective>",
    "    </fbc:listOfObjectives>",
    "    <fbc:listOfGeneProducts>",
    "      <fbc:geneProduct fbc:id=\"G_g1\" fbc:label=\"g1\"/>",
    "      <fbc:geneProduct fbc:id=\"G_g2\" fbc:label=\"g2\"/>",
    "      <fbc:geneProduct fbc:id=\"G_g3\" fbc:label=\"g3\"/>",
    "    </fbc:listOfGeneProducts>",
    "    <listOfSpecies>",
    "      <species id=\"A\" compartment=\"c\" boundaryCondition=\"false\"/>",
    "      <species id=\"B\" compartment=\"c\" boundaryCondition=\"false\"/>",
    "      <species id=\"EXT\" compartment=\"e\" boundaryCondition=\"true\"/>",
    "    </listOfSpecies>",
    "    <listOfReactions>",
    "      <reaction id=\"v1\" reversible=\"false\"",
    "                fbc:lowerFluxBound=\"lb0\" fbc:upperFluxBound=\"ub10\">",
    "        <listOfReactants>",
    "          <speciesReference species=\"EXT\" stoichiometry=\"1\"/>",
    "        </listOfReactants>",
    "        <listOfProducts>",
    "          <speciesReference species=\"A\" stoichiometry=\"1\"/>",
    "        </listOfProducts>",
    "      </reaction>",
    "      <reaction id=\"v2\" reversible=\"false\"",
    "                fbc:lowerFluxBound=\"lb0\" fbc:upperFluxBound=\"ub6\">",
    "        <listOfReactants>",
    "          <speciesReference species=\"A\" stoichiometry=\"1\"/>",
    "        </listOfReactants>",
    "        <listOfProducts>",
    "          <speciesReference species=\"B\" stoichiometry=\"1\"/>",
    "        </listOfProducts>",
    "        <fbc:geneProductAssociation>",
    "          <fbc:and>",
    "            <fbc:geneProductRef fbc:geneProduct=\"G_g1\"/>",
    "            <fbc:geneProductRef fbc:geneProduct=\"G_g2\"/>",
    "          </fbc:and>",
    "        </fbc:geneProductAssociation>",
    "      </reaction>",
    "      <reaction id=\"v3\" reversible=\"false\"",
    "                fbc:lowerFluxBound=\"lb0\" fbc:upperFluxBound=\"ub6\">",
    "        <listOfReactants>",
    "          <speciesReference species=\"A\" stoichiometry=\"1\"/>",
    "        </listOfReactants>",
    "        <listOfProducts>",
    "          <speciesReference species=\"B\" stoichiometry=\"1\"/>",
    "        </listOfProducts>",
    "        <fbc:geneProductAssociation>",
    "          <fbc:or>",
    "            <fbc:geneProductRef fbc:geneProduct=\"G_g1\"/>",
    "            <fbc:geneProductRef fbc:geneProduct=\"G_g3\"/>",
    "          </fbc:or>",
    "        </fbc:geneProductAssociation>",
    "      </reaction>",
    "      <reaction id=\"v4\" reversible=\"false\"",
    "                fbc:lowerFluxBound=\"lb0\" fbc:upperFluxBound=\"ub10\">",
    "        <listOfReactants>",
    "          <speciesReference species=\"B\" stoichiometry=\"1\"/>",
    "        </listOfReactants>",
    "      </reaction>",
    "    </listOfReactions>",
    "  </model>",
    "</sbml>"
  )

  tmp_xml <- tempfile(fileext = ".xml")
  on.exit(unlink(tmp_xml), add = TRUE)
  writeLines(sbml_lines, tmp_xml)

  mod <- read_model(tmp_xml)
  expect_true(inherits(mod, "MetabolicModel"))
  # Boundary species EXT is excluded from stoichiometric rows
  expect_equal(dim(mod$S), c(2L, 4L))
  expect_equal(mod$met_ids, c("A", "B"))
  expect_equal(mod$gpr[2:3], c("(g1 and g2)", "(g1 or g3)"))
  expect_setequal(mod$genes, c("g1", "g2", "g3"))

  fba <- run_fba(mod)
  expect_equal(fba$status, "Optimal")
  expect_equal(fba$obj_val, 10.0, tolerance = 1e-8)
})

test_that("read_sbml_model handles fbc:type='minimize' and FBC v1 fluxBounds", {
  sbml_v1 <- c(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>",
    "<sbml xmlns=\"http://www.sbml.org/sbml/level3/version1/core\"",
    "      xmlns:fbc=\"http://www.sbml.org/sbml/level3/version1/fbc/version1\"",
    "      level=\"3\" version=\"1\" fbc:required=\"false\">",
    "  <model id=\"toy_v1\">",
    "    <fbc:listOfObjectives fbc:activeObjective=\"obj_min\">",
    "      <fbc:objective fbc:id=\"obj_min\" fbc:type=\"minimize\">",
    "        <fbc:listOfFluxObjectives>",
    "          <fbc:fluxObjective fbc:reaction=\"v1\" fbc:coefficient=\"1\"/>",
    "        </fbc:listOfFluxObjectives>",
    "      </fbc:objective>",
    "    </fbc:listOfObjectives>",
    "    <fbc:listOfFluxBounds>",
    "      <fbc:fluxBound fbc:reaction=\"v1\" fbc:operation=\"greaterEqual\" fbc:value=\"3\"/>",
    "      <fbc:fluxBound fbc:reaction=\"v1\" fbc:operation=\"lessEqual\" fbc:value=\"9\"/>",
    "    </fbc:listOfFluxBounds>",
    "    <listOfSpecies><species id=\"A\" compartment=\"c\"/></listOfSpecies>",
    "    <listOfReactions>",
    "      <reaction id=\"v1\" reversible=\"false\">",
    "        <listOfProducts><speciesReference species=\"A\" stoichiometry=\"1\"/></listOfProducts>",
    "      </reaction>",
    "      <reaction id=\"v2\" reversible=\"false\">",
    "        <listOfReactants><speciesReference species=\"A\" stoichiometry=\"1\"/></listOfReactants>",
    "      </reaction>",
    "    </listOfReactions>",
    "  </model>",
    "</sbml>"
  )

  tmp_v1 <- tempfile(fileext = ".xml")
  on.exit(unlink(tmp_v1), add = TRUE)
  writeLines(sbml_v1, tmp_v1)

  mod <- read_sbml_model(tmp_v1)
  expect_equal(mod$obj_sense, "min")
  expect_equal(mod$lb[1], 3.0)
  expect_equal(mod$ub[1], 9.0)
  expect_equal(run_fba(mod)$obj_val, 3.0, tolerance = 1e-8)
})

test_that("read_model imports SBML Level 2, BiGG JSON, and Matrix Market", {
  sbml2_lines <- c(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>",
    "<sbml xmlns=\"http://www.sbml.org/sbml/level2/version4\"",
    "      level=\"2\" version=\"4\">",
    "  <model id=\"toy_l2\">",
    "    <listOfSpecies><species id=\"A\"/></listOfSpecies>",
    "    <listOfReactions>",
    "      <reaction id=\"in_A\" reversible=\"false\">",
    "        <notes><p>GENE_ASSOCIATION: g_in</p></notes>",
    "        <listOfProducts>",
    "          <speciesReference species=\"A\" stoichiometry=\"1\"/>",
    "        </listOfProducts>",
    "        <kineticLaw><listOfParameters>",
    "          <parameter id=\"LOWER_BOUND\" value=\"0\"/>",
    "          <parameter id=\"UPPER_BOUND\" value=\"7.5\"/>",
    "          <parameter id=\"OBJECTIVE_COEFFICIENT\" value=\"0\"/>",
    "        </listOfParameters></kineticLaw>",
    "      </reaction>",
    "      <reaction id=\"out_A\" reversible=\"false\">",
    "        <listOfReactants>",
    "          <speciesReference species=\"A\" stoichiometry=\"1\"/>",
    "        </listOfReactants>",
    "        <kineticLaw><listOfParameters>",
    "          <parameter id=\"LOWER_BOUND\" value=\"0\"/>",
    "          <parameter id=\"UPPER_BOUND\" value=\"100\"/>",
    "          <parameter id=\"OBJECTIVE_COEFFICIENT\" value=\"1\"/>",
    "        </listOfParameters></kineticLaw>",
    "      </reaction>",
    "    </listOfReactions>",
    "  </model>",
    "</sbml>"
  )

  tmp_l2 <- tempfile(fileext = ".sbml")
  on.exit(unlink(tmp_l2), add = TRUE)
  writeLines(sbml2_lines, tmp_l2)

  mod_l2 <- read_model(tmp_l2)
  expect_equal(mod_l2$gpr[1], "g_in")
  expect_equal(run_fba(mod_l2)$obj_val, 7.5, tolerance = 1e-8)

  bigg_obj <- list(
    id = "toy_bigg",
    metabolites = list(
      list(id = "A_c", name = "Met A", compartment = "c"),
      list(id = "B_c", name = "Met B", compartment = "c")
    ),
    reactions = list(
      list(
        id = "v1", metabolites = list(A_c = 1.0),
        lower_bound = 0.0, upper_bound = 12.0,
        objective_coefficient = 0.0, gene_reaction_rule = ""
      ),
      list(
        id = "v2", metabolites = list(A_c = -1.0, B_c = 1.0),
        lower_bound = 0.0, upper_bound = 12.0,
        objective_coefficient = 0.0, gene_reaction_rule = "g1"
      ),
      list(
        id = "v3", metabolites = list(B_c = -1.0),
        lower_bound = 0.0, upper_bound = 100.0,
        objective_coefficient = 1.0, gene_reaction_rule = ""
      )
    ),
    genes = list(list(id = "g1", name = "Gene 1"))
  )

  tmp_json <- tempfile(fileext = ".json")
  on.exit(unlink(tmp_json), add = TRUE)
  jsonlite::write_json(bigg_obj, tmp_json, auto_unbox = TRUE, pretty = TRUE)

  mod_json <- read_model(tmp_json)
  expect_true(inherits(mod_json$S, "dgCMatrix"))
  expect_equal(mod_json$genes, "g1")
  expect_equal(run_fba(mod_json)$obj_val, 12.0, tolerance = 1e-8)

  tmp_mtx <- tempfile(fileext = ".mtx")
  tmp_rxn <- tempfile(fileext = ".tsv")
  tmp_met <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_mtx, tmp_rxn, tmp_met)), add = TRUE)

  Matrix::writeMM(mod_json$S, tmp_mtx)
  utils::write.table(
    data.frame(
      rxn_id = mod_json$rxn_ids, lb = mod_json$lb, ub = mod_json$ub,
      c = mod_json$c, gpr = mod_json$gpr, stringsAsFactors = FALSE
    ),
    tmp_rxn, sep = "\t", row.names = FALSE, quote = FALSE
  )
  utils::write.table(
    data.frame(met_id = mod_json$met_ids, stringsAsFactors = FALSE),
    tmp_met, sep = "\t", row.names = FALSE, quote = FALSE
  )

  mod_mtx <- read_model(
    tmp_mtx, rxn_table_path = tmp_rxn, met_table_path = tmp_met
  )
  expect_equal(run_fba(mod_mtx)$obj_val, 12.0, tolerance = 1e-8)
})

test_that("write_sbml_model disambiguates colliding SIds and handles Inf bounds", {
  s_mat <- Matrix::Matrix(
    c(1, -1, 0, 0, 1, -1), nrow = 2, byrow = TRUE, sparse = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(-Inf, 0, 0),
    ub = c(5, Inf, 10),
    c = c(0, 0, 1),
    rxn_ids = c("r-1", "r_1", "out"),
    met_ids = c("glc-D_e", "glc_D_e")
  )

  tmp_xml <- tempfile(fileext = ".xml")
  on.exit(unlink(tmp_xml), add = TRUE)
  write_sbml_model(mod, tmp_xml)

  mod_rt <- read_sbml_model(tmp_xml)
  expect_equal(length(unique(mod_rt$met_ids)), 2L)
  expect_equal(length(unique(mod_rt$rxn_ids)), 3L)
  expect_equal(run_fba(mod_rt)$obj_val, 5.0, tolerance = 1e-7)

  # Infinite bounds must also be safe inside MILP solvers (e.g. ROOM)
  room_res <- run_room(mod, c(5, 5, 5))
  expect_equal(room_res$status, "Optimal")

  # NA entries in gpr must export cleanly without crashing XML or JSON writers
  mod_na <- MetabolicModel$new(
    S = s_mat, lb = c(0, 0, 0), ub = c(5, 5, 10), c = c(0, 0, 1),
    rxn_ids = c("r1", "r2", "out"), met_ids = c("A", "B"),
    gpr = c("g1", NA_character_, ""), genes = "g1"
  )
  tmp_xml_na <- tempfile(fileext = ".xml")
  tmp_json_na <- tempfile(fileext = ".json")
  on.exit(unlink(c(tmp_xml_na, tmp_json_na)), add = TRUE)
  expect_no_error(write_sbml_model(mod_na, tmp_xml_na))
  expect_no_error(write_json_model(mod_na, tmp_json_na))
  expect_equal(read_sbml_model(tmp_xml_na)$gpr[2], "")
  expect_equal(read_json_model(tmp_json_na)$gpr[2], "")

  # Infinite bounds clamp cleanly to valid JSON numbers on write_json_model
  tmp_json_inf <- tempfile(fileext = ".json")
  on.exit(unlink(tmp_json_inf), add = TRUE)
  expect_warning(write_json_model(mod, tmp_json_inf), "Clamping infinite bounds")
  mod_jinf <- read_json_model(tmp_json_inf)
  expect_true(all(is.finite(mod_jinf$lb) & is.finite(mod_jinf$ub)))
  expect_equal(run_fba(mod_jinf)$obj_val, 5.0, tolerance = 1e-7)
})

test_that("read_mat_model imports COBRA .mat structs including osenseStr", {
  skip_if_not_installed("R.matlab")
  tmp_mat <- tempfile(fileext = ".mat")
  on.exit(unlink(tmp_mat), add = TRUE)

  s_mat <- matrix(c(1, -1), nrow = 1)
  R.matlab::writeMat(
    tmp_mat,
    model = list(
      S = s_mat,
      lb = matrix(c(2, 2), ncol = 1),
      ub = matrix(c(8, 8), ncol = 1),
      c = matrix(c(1, 0), ncol = 1),
      rxns = c("v1", "v2"),
      mets = "A",
      genes = "g1",
      grRules = c("g1", ""),
      osenseStr = "min"
    )
  )
  mod_mat <- read_mat_model(tmp_mat)
  expect_equal(mod_mat$obj_sense, "min")
  expect_equal(run_fba(mod_mat)$obj_val, 2.0, tolerance = 1e-8)
  expect_equal(mod_mat$genes, "g1")

  # Round-trip write_mat_model() / write_model(..., ".mat") with GPR & genes
  s_rt <- Matrix::Matrix(
    c(1, -1, -1, 0, 0, 1, 1, -1), nrow = 2, byrow = TRUE, sparse = TRUE
  )
  mod_orig <- MetabolicModel$new(
    S = s_rt,
    lb = c(0, 0, 0, 0),
    ub = c(10, 6, 8, 10),
    c = c(0, 0, 0, 1),
    rxn_ids = c("v_in", "v_a", "v_b", "v_out"),
    met_ids = c("A_c", "B_c"),
    gpr = c("", "g1 and g2", "g3", ""),
    genes = c("g1", "g2", "g3")
  )
  tmp_rt <- tempfile(fileext = ".mat")
  on.exit(unlink(tmp_rt), add = TRUE)
  write_model(mod_orig, tmp_rt)
  mod_rt <- read_model(tmp_rt)
  expect_equal(dim(mod_rt$S), dim(mod_orig$S))
  expect_equal(mod_rt$rxn_ids, mod_orig$rxn_ids)
  expect_equal(mod_rt$met_ids, mod_orig$met_ids)
  expect_equal(mod_rt$gpr, mod_orig$gpr)
  expect_setequal(mod_rt$genes, mod_orig$genes)
  expect_equal(
    run_fba(mod_rt)$obj_val,
    run_fba(mod_orig)$obj_val,
    tolerance = 1e-7
  )
})

# Dead ends, blocked reactions, and synthetic lethality ----

test_that("find_dead_ends and find_blocked_reactions detect terminal branches", {
  s_mat <- matrix(
    c(
       1, -1,  0, -1,  0,
       0,  1, -1,  0,  0,
       0,  0,  0,  1, -1,
       0,  0,  0,  0,  1
    ),
    nrow = 4, ncol = 5, byrow = TRUE
  )
  mod <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 0, 0), ub = c(10, 10, 10, 10, 10),
    c = c(0, 0, 1, 0, 0),
    rxn_ids = c("v1", "v2", "v3", "v4", "v5"),
    met_ids = c("A", "B", "C", "D")
  )

  de <- find_dead_ends(mod)
  expect_setequal(de$dead_end_mets, c("C", "D"))
  expect_setequal(de$dead_end_rxns, c("v4", "v5"))
  expect_equal(de$root_no_consumption, "D")
  expect_length(de$root_no_production, 0L)
  expect_gte(de$iterations, 2L)

  blk <- find_blocked_reactions(mod, tol = 1e-9, n_threads = 1L)
  expect_setequal(blk$blocked_rxns, c("v4", "v5"))
  expect_equal(blk$n_blocked, 2L)
})

test_that("simulate_double_gene_ko detects synthetic lethal pairs and epistasis", {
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
    met_ids = c("A", "B"),
    gpr = c("g_ess", "g1", "g2", ""),
    genes = c("g_ess", "g1", "g2", "g_idle")
  )

  sko <- simulate_gene_ko(mod, n_threads = 1L)
  expect_equal(sko$obj_val[sko$gene_id == "g1"], 10.0, tolerance = 1e-6)
  expect_equal(sko$obj_val[sko$gene_id == "g2"], 10.0, tolerance = 1e-6)
  expect_equal(sko$obj_val[sko$gene_id == "g_ess"], 0.0, tolerance = 1e-6)

  dko <- simulate_double_gene_ko(
    mod, lethal_frac = 0.01, only_lethal = TRUE, n_threads = 2L
  )
  expect_equal(nrow(dko), 1L)
  expect_setequal(c(dko$gene_1[1], dko$gene_2[1]), c("g1", "g2"))
  expect_equal(dko$obj_val[1], 0.0, tolerance = 1e-6)
  expect_true(dko$is_synthetic_lethal[1])
  expect_equal(dko$epistasis[1], -1.0, tolerance = 1e-6)

  # Duplicate gene inputs are deduplicated and sense = 'min' is respected
  sko_dup <- simulate_gene_ko(mod, genes = c("g1", "g1", "g2"), n_threads = 1L)
  expect_equal(nrow(sko_dup), 2L)
  mod_min <- MetabolicModel$new(
    S = Matrix::Matrix(c(1, -1), nrow = 1, sparse = TRUE),
    lb = c(0, 0), ub = c(10, 10), c = c(0, 1),
    rxn_ids = c("v1", "v2"), met_ids = "A",
    gpr = c("g1", ""), genes = "g1", obj_sense = "min"
  )
  expect_equal(simulate_gene_ko(mod_min)$obj_val[1], 0.0, tolerance = 1e-7)
})

# Round-trip export and minimal media MILP ----

test_that("write_model performs exact JSON and SBML L3 FBC v2 round-trips", {
  fix_prefix <- testthat::test_path("fixtures", "oracle", "textbook")
  skip_if_not(file.exists(paste0(fix_prefix, "_S.mtx")))

  mod <- read_cbm_fixture(fix_prefix)
  mod$set_bounds("EX_glc__D_e", lb = -6.0)
  fba_ref <- run_fba(mod, sense = "max")

  tmp_json <- tempfile(fileext = ".json")
  tmp_sbml <- tempfile(fileext = ".xml")
  on.exit(unlink(c(tmp_json, tmp_sbml)), add = TRUE)

  write_model(mod, tmp_json)
  write_model(mod, tmp_sbml)

  mod_json <- read_model(tmp_json)
  mod_sbml <- read_model(tmp_sbml)

  fba_json <- run_fba(mod_json)
  fba_sbml <- run_fba(mod_sbml)

  expect_equal(fba_json$status, "Optimal")
  expect_equal(fba_sbml$status, "Optimal")
  expect_equal(fba_json$obj_val, fba_ref$obj_val, tolerance = 1e-8)
  expect_equal(fba_sbml$obj_val, fba_ref$obj_val, tolerance = 1e-8)
  expect_equal(fba_json$fluxes$flux, fba_ref$fluxes$flux, tolerance = 1e-8)
  expect_equal(fba_sbml$fluxes$flux, fba_ref$fluxes$flux, tolerance = 1e-8)
  expect_equal(mod_json$rxn_ids, mod$rxn_ids)
  expect_equal(mod_sbml$rxn_ids, mod$rxn_ids)
  expect_equal(mod_sbml$met_ids, mod$met_ids)
})

test_that("find_minimal_media identifies essential substrates and skips DM_/SK_", {
  fix_prefix <- testthat::test_path("fixtures", "oracle", "textbook")
  skip_if_not(file.exists(paste0(fix_prefix, "_S.mtx")))

  mod <- read_cbm_fixture(fix_prefix)
  mm <- find_minimal_media(mod, min_bio_frac = 0.9)

  expect_equal(mm$status, "Optimal")
  expect_equal(mm$n_substrates, 4L)
  expect_setequal(
    mm$substrates,
    c("EX_glc__D_e", "EX_nh4_e", "EX_o2_e", "EX_pi_e")
  )
  sv_err <- max(abs(as.numeric(mod$S %*% mm$fluxes$flux)))
  expect_lt(sv_err, 1e-7)
  bio_flux <- mm$fluxes$flux[mm$fluxes$rxn_id == "Biomass_Ecoli_core"]
  expect_gte(bio_flux, mm$min_bio - 1e-6)

  # Ensure DM_ demand reactions are excluded from auto-detected exchanges
  s_dm <- Matrix::Matrix(c(-1, 1, -1), nrow = 1, sparse = TRUE)
  mod_dm <- MetabolicModel$new(
    S = s_dm,
    lb = c(-10, -10, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
    rxn_ids = c("EX_s_e", "DM_s_e", "BIO"),
    met_ids = "s_e"
  )
  mm_dm <- find_minimal_media(mod_dm, min_bio_frac = 0.5)
  expect_equal(mm_dm$status, "Optimal")
  expect_false("DM_s_e" %in% mm_dm$substrates)

  # Positive-stoichiometry uptake exchanges (S = +1, v >= 0) are handled cleanly
  s_pos <- Matrix::Matrix(c(1, 1, -1), nrow = 1, sparse = TRUE)
  mod_pos <- MetabolicModel$new(
    S = s_pos,
    lb = c(0, 0, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
    rxn_ids = c("Uptake_A", "Uptake_B", "BIO"),
    met_ids = "m_c"
  )
  mm_pos <- find_minimal_media(mod_pos, min_bio_frac = 0.5)
  expect_equal(mm_pos$status, "Optimal")
  expect_equal(mm_pos$n_substrates, 1L)
  expect_equal(mm_pos$media$uptake[[1L]], 5.0, tolerance = 1e-5)
})

# RPN bytecode GPR evaluator ----

test_that("cpp_eval_gpr evaluates nested RPN rules, mixed case, and rejects syntax errors", {
  deep_rule <- paste0(
    "((g1 or (g2 and g3)) and (g4 or (g5 and (g6 or g7))))",
    " or (g8 AND g9) | (g10 & g11)"
  )
  rules <- c(
    "",
    NA_character_,
    "g1 or g2 and g3",
    "(g1 or g2) and g3",
    "g1 and g1",
    deep_rule,
    "g1 And g2 Or g3"
  )

  res1 <- cbmR:::cpp_eval_gpr(rules, c("g2", "g3", "g8", "g10"))
  expect_equal(res1, c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))

  res2 <- cbmR:::cpp_eval_gpr(rules, c("g1", "g2", "g8", "g10"))
  expect_equal(res2, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))

  res3 <- cbmR:::cpp_eval_gpr(rules, c("g1", "g2", "g4", "g5", "g8"))
  expect_equal(res3[6], TRUE)

  # Malformed rules must error instead of silently truncating
  expect_error(cbmR:::cpp_eval_gpr("g1 g2", "g1"), "Malformed GPR")
  expect_error(cbmR:::cpp_eval_gpr("(g1 and g2", "g1"), "unmatched")
  expect_error(cbmR:::cpp_eval_gpr("g1 and )", "g1"), "Malformed GPR")
  expect_error(cbmR:::cpp_eval_gpr("g1 and ", "g1"), "Malformed GPR")
})

test_that("minimization KOs return NA on infeasibility and FVA handles opt_frac = 0", {
  # Parallel branches v1, v2 feed v3 -> mandatory demand v4 >= 2 (no GPR)
  s_mat <- matrix(
    c(
      1, 1, -1,  0,
      0, 0,  1, -1
    ),
    nrow = 2, ncol = 4, byrow = TRUE
  )
  mod_min <- MetabolicModel$new(
    S = s_mat,
    lb = c(0, 0, 0, 2),
    ub = c(5, 5, 5, 5),
    c = c(1, 1, 0, 0),
    rxn_ids = c("v1", "v2", "v3", "v4"),
    met_ids = c("A", "B"),
    gpr = c("g1", "g2", "g3", ""),
    genes = c("g1", "g2", "g3"),
    obj_sense = "min"
  )

  ko_min <- simulate_gene_ko(mod_min, n_threads = 1L)
  expect_true(is.na(ko_min$obj_val[ko_min$gene_id == "g3"]))
  expect_equal(ko_min$status[ko_min$gene_id == "g3"], "Infeasible")
  expect_equal(ko_min$obj_val[ko_min$gene_id == "g1"], 2.0, tolerance = 1e-6)

  dko_min <- simulate_double_gene_ko(
    mod_min,
    genes = c("g1", "g2", "g3"),
    n_threads = 1L
  )
  g1_g2 <- dko_min[dko_min$gene_1 == "g1" & dko_min$gene_2 == "g2", ]
  expect_equal(nrow(g1_g2), 1L)
  expect_true(g1_g2$is_synthetic_lethal)
  expect_true(is.na(g1_g2$obj_val))
  expect_true(is.na(g1_g2$epistasis))

  # FVA with opt_frac = 0 succeeds even when objective flux c is unbounded
  s_unb <- matrix(c(1, -1, 0, 0, 0, 0), nrow = 2, ncol = 3, byrow = TRUE)
  mod_unb <- MetabolicModel$new(
    S = s_unb,
    lb = c(0, 0, 0),
    ub = c(5, 5, Inf),
    c = c(0, 0, 1),
    rxn_ids = c("r1", "r2", "r_unb"),
    met_ids = c("A", "B")
  )
  fva0 <- run_fva(mod_unb, opt_frac = 0.0, n_threads = 1L)
  expect_equal(fva0$max_flux[fva0$rxn_id == "r1"], 5.0, tolerance = 1e-6)
})

test_that("MetabolicModel validates dimensions, conc_bounds, and flags", {
  expect_error(
    MetabolicModel$new(
      matrix(numeric(0), 0L, 0L),
      numeric(0), numeric(0), numeric(0), character(0), character(0)
    )
  )
  s_mat <- matrix(c(1, -1), nrow = 1L, ncol = 2L)
  mod <- MetabolicModel$new(s_mat, c(0, 0), c(10, 10), c(0, 1),
                            c("v1", "v2"), "A")
  expect_error(mod$set_thermo(c(0, 0), c(0, 0),
                              conc_bounds = matrix(c(-1, 1), nrow = 1L)))
  expect_error(mod$set_thermo(c(0, 0), c(0, 0),
                              conc_bounds = matrix(c(2, 1), nrow = 1L)))
  expect_error(mod$set_objective("v2", 1, clear = NA))
  expect_error(mod$set_medium(c(v1 = 5), reset_others = NA))
  expect_error(mod$summary(tol = -1))
})

test_that("read_mat_model detects numeric osense = 1 as min", {
  skip_if_not_installed("R.matlab")
  s_mat <- matrix(c(1, -1, 0, 0, 1, -1), nrow = 2L, ncol = 3L, byrow = TRUE)
  tmp_mat <- tempfile(fileext = ".mat")
  on.exit(unlink(tmp_mat), add = TRUE)
  payload <- list(
    S = s_mat,
    lb = matrix(c(0, 0, 0), ncol = 1L),
    ub = matrix(c(10, 10, 10), ncol = 1L),
    c = matrix(c(0, 0, 1), ncol = 1L),
    rxns = c("v1", "v2", "v3"),
    mets = c("A", "B"),
    osense = 1
  )
  R.matlab::writeMat(tmp_mat, model = payload)
  m_min <- read_mat_model(tmp_mat)
  expect_equal(m_min$obj_sense, "min")
})

test_that("read_cbm_fixture resolves bundled extdata names automatically", {
  mod_short <- read_cbm_fixture("textbook")
  full_prefix <- file.path(
    system.file("extdata", package = "cbmR"),
    "textbook"
  )
  mod_full <- read_cbm_fixture(full_prefix)

  expect_equal(mod_short$rxn_ids, mod_full$rxn_ids)
  expect_equal(mod_short$met_ids, mod_full$met_ids)
  expect_equal(
    run_fba(mod_short)$obj_val,
    run_fba(mod_full)$obj_val,
    tolerance = 1e-8
  )

  expect_error(read_cbm_fixture(NA_character_), "non-empty")
  expect_error(read_cbm_fixture(""), "non-empty")
  expect_error(read_cbm_fixture("nonexistent_fixture_xyz"), "not found")
})
