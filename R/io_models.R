# Multi-format model readers and writers ----

#' Load a Metabolic Model from MatrixMarket and JSON Fixture Files
#'
#' Reads a pair of `<prefix>_S.mtx` and `<prefix>_meta.json` files into a
#' `MetabolicModel` object. If `<prefix_path>_S.mtx` does not exist locally,
#' searches the installed package's `extdata/` directory so bundled fixture
#' names such as `"textbook"` can be loaded directly.
#'
#' @param prefix_path Base path or bundled fixture name without the `_S.mtx` /
#'   `_meta.json` suffix.
#' @return A `MetabolicModel` instance.
#'
#' @importFrom Matrix readMM sparseMatrix
#' @importFrom jsonlite fromJSON
#' @export
#' @examples
#' mod <- read_cbm_fixture("textbook")
#' mod
read_cbm_fixture <- function(prefix_path) {
  if (!is.character(prefix_path) || length(prefix_path) != 1L ||
      is.na(prefix_path) || !nzchar(prefix_path)) {
    stop(
      "`prefix_path` must be a non-empty length-1 character string.",
      call. = FALSE
    )
  }

  if (!file.exists(paste0(prefix_path, "_S.mtx"))) {
    ext_dir <- system.file("extdata", package = "cbmR")
    if (nzchar(ext_dir)) {
      pkg_prefix <- file.path(ext_dir, prefix_path)
      if (file.exists(paste0(pkg_prefix, "_S.mtx"))) {
        prefix_path <- pkg_prefix
      }
    }
  }

  mtx_path <- paste0(prefix_path, "_S.mtx")
  json_path <- paste0(prefix_path, "_meta.json")

  if (!file.exists(mtx_path)) {
    stop(paste0("Matrix file not found: ", mtx_path), call. = FALSE)
  }
  if (!file.exists(json_path)) {
    stop(paste0("Metadata file not found: ", json_path), call. = FALSE)
  }

  s_mat <- Matrix::readMM(mtx_path)
  meta <- jsonlite::fromJSON(json_path, simplifyVector = TRUE)

  lb <- as.numeric(meta$lb)
  ub <- as.numeric(meta$ub)
  c_vec <- if (!is.null(meta$c)) as.numeric(meta$c) else as.numeric(meta$obj)
  rxn_ids <- as.character(meta$rxn_ids)
  met_ids <- as.character(meta$met_ids)

  gpr <- if (!is.null(meta$gpr)) {
    as.character(meta$gpr)
  } else if (!is.null(meta$gpr_rules)) {
    as.character(meta$gpr_rules)
  } else {
    NULL
  }
  genes <- if (!is.null(meta$genes)) {
    as.character(meta$genes)
  } else if (!is.null(meta$gene_ids)) {
    as.character(meta$gene_ids)
  } else {
    NULL
  }
  subsystems <- if (!is.null(meta$subsystems)) {
    as.character(meta$subsystems)
  } else {
    NULL
  }

  MetabolicModel$new(
    S = s_mat,
    lb = lb,
    ub = ub,
    c = c_vec,
    rxn_ids = rxn_ids,
    met_ids = met_ids,
    gpr = gpr,
    genes = genes,
    subsystems = subsystems
  )
}

# Internal import helpers

extract_genes_from_gpr <- function(gpr) {
  if (is.null(gpr) || length(gpr) == 0L) {
    return(character(0))
  }
  non_empty <- gpr[!is.na(gpr) & nzchar(trimws(gpr))]
  if (length(non_empty) == 0L) {
    return(character(0))
  }
  toks <- unlist(strsplit(non_empty, "[[:space:]()&|]+"))
  toks <- toks[nzchar(toks)]
  toks <- toks[!(tolower(toks) %in% c("and", "or"))]
  unique(toks)
}

parse_fbc_gpa_node <- function(node, gp_map) {
  nm <- xml2::xml_name(node)
  if (nm == "geneProductAssociation") {
    kids <- xml2::xml_children(node)
    if (length(kids) == 0L) {
      return("")
    }
    return(parse_fbc_gpa_node(kids[[1L]], gp_map))
  }
  if (nm == "geneProductRef") {
    gp_id <- xml2::xml_attr(node, "geneProduct")
    if (is.na(gp_id) || !nzchar(gp_id)) {
      return("")
    }
    if (gp_id %in% names(gp_map)) {
      return(unname(gp_map[[gp_id]]))
    }
    return(gp_id)
  }
  if (nm %in% c("and", "or")) {
    kids <- xml2::xml_children(node)
    parts <- vapply(
      kids,
      function(ch) parse_fbc_gpa_node(ch, gp_map),
      character(1L)
    )
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0L) {
      return("")
    }
    if (length(parts) == 1L) {
      return(parts[[1L]])
    }
    sep <- paste0(" ", nm, " ")
    return(paste0("(", paste(parts, collapse = sep), ")"))
  }
  ""
}

extract_sbml2_gpr <- function(rxn_node) {
  notes_node <- xml2::xml_find_first(rxn_node, "./notes")
  if (inherits(notes_node, "xml_missing")) {
    return("")
  }
  p_nodes <- xml2::xml_find_all(notes_node, ".//p")
  texts <- if (length(p_nodes) > 0L) {
    xml2::xml_text(p_nodes)
  } else {
    strsplit(xml2::xml_text(notes_node), "\n", fixed = TRUE)[[1L]]
  }
  hit <- grep("GENE_ASSOCIATION\\s*:", texts, ignore.case = TRUE, value = TRUE)
  if (length(hit) == 0L) {
    return("")
  }
  trimws(sub(".*GENE_ASSOCIATION\\s*:", "", hit[[1L]], ignore.case = TRUE))
}

flatten_mat_strings <- function(obj, n_expected = NULL) {
  if (is.null(obj)) {
    return(NULL)
  }
  if (is.character(obj)) {
    return(as.character(obj))
  }
  if (is.list(obj)) {
    vals <- vapply(
      obj,
      function(el) {
        u <- unlist(el, use.names = FALSE)
        if (length(u) == 0L || is.na(u[[1L]])) "" else as.character(u[[1L]])
      },
      character(1L)
    )
    if (!is.null(n_expected) && length(vals) != n_expected) {
      u_all <- as.character(unlist(obj, use.names = FALSE))
      if (length(u_all) == n_expected) {
        return(u_all)
      }
    }
    return(vals)
  }
  as.character(obj)
}

read_delim_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    utils::read.csv(
      path,
      stringsAsFactors = FALSE, check.names = FALSE, comment.char = ""
    )
  } else {
    utils::read.delim(
      path,
      stringsAsFactors = FALSE, check.names = FALSE, comment.char = ""
    )
  }
}

pick_col <- function(df, candidates, default = NULL) {
  hit <- intersect(candidates, names(df))
  if (length(hit) > 0L) {
    return(df[[hit[[1L]]]])
  }
  default
}

#' Import a BiGG / COBRApy JSON Metabolic Model
#'
#' @param path Path to a `.json` model file.
#' @return A `MetabolicModel` instance.
#'
#' @importFrom jsonlite fromJSON
#' @importFrom Matrix sparseMatrix
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_json_model(path)
#' mod
read_json_model <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop(paste0("JSON file not found: ", path), call. = FALSE)
  }

  raw <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  if (is.null(raw$metabolites) || is.null(raw$reactions)) {
    stop(
      "JSON model must contain `metabolites` and `reactions`.",
      call. = FALSE
    )
  }

  mets <- raw$metabolites
  rxns <- raw$reactions
  n_met <- length(mets)
  n_rxn <- length(rxns)

  met_ids <- vapply(mets, function(m) as.character(m$id), character(1L))
  rxn_ids <- vapply(rxns, function(r) as.character(r$id), character(1L))

  lb <- vapply(
    rxns,
    function(r) if (is.null(r$lower_bound)) 0.0 else as.numeric(r$lower_bound),
    numeric(1L)
  )
  ub <- vapply(
    rxns,
    function(r) {
      if (is.null(r$upper_bound)) 1000.0 else as.numeric(r$upper_bound)
    },
    numeric(1L)
  )
  c_vec <- vapply(
    rxns,
    function(r) {
      if (is.null(r$objective_coefficient)) {
        0.0
      } else {
        as.numeric(r$objective_coefficient)
      }
    },
    numeric(1L)
  )
  gpr <- vapply(
    rxns,
    function(r) {
      if (is.null(r$gene_reaction_rule)) {
        ""
      } else {
        as.character(r$gene_reaction_rule)
      }
    },
    character(1L)
  )
  sub_raw <- vapply(
    rxns,
    function(r) {
      if (is.null(r$subsystem)) "" else as.character(r$subsystem)
    },
    character(1L)
  )
  subsystems <- if (any(nzchar(sub_raw))) sub_raw else NULL

  i_list <- vector("list", n_rxn)
  j_list <- vector("list", n_rxn)
  x_list <- vector("list", n_rxn)

  for (j in seq_len(n_rxn)) {
    m_dict <- rxns[[j]]$metabolites
    if (length(m_dict) > 0L) {
      m_names <- names(m_dict)
      m_idx <- match(m_names, met_ids)
      if (anyNA(m_idx)) {
        stop(
          paste0("Undeclared metabolite in reaction: ", rxn_ids[[j]]),
          call. = FALSE
        )
      }
      i_list[[j]] <- m_idx
      j_list[[j]] <- rep.int(j, length(m_idx))
      x_list[[j]] <- as.numeric(unlist(m_dict, use.names = FALSE))
    }
  }

  s_mat <- Matrix::sparseMatrix(
    i = as.integer(unlist(i_list, use.names = FALSE)),
    j = as.integer(unlist(j_list, use.names = FALSE)),
    x = as.numeric(unlist(x_list, use.names = FALSE)),
    dims = c(n_met, n_rxn)
  )

  genes <- if (!is.null(raw$genes) && length(raw$genes) > 0L) {
    unique(vapply(raw$genes, function(g) as.character(g$id), character(1L)))
  } else {
    g_toks <- extract_genes_from_gpr(gpr)
    if (length(g_toks) > 0L) g_toks else NULL
  }

  MetabolicModel$new(
    S = s_mat,
    lb = lb,
    ub = ub,
    c = c_vec,
    rxn_ids = rxn_ids,
    met_ids = met_ids,
    gpr = gpr,
    genes = genes,
    subsystems = subsystems
  )
}

#' Import an SBML Level 2 or Level 3 FBC Metabolic Model
#'
#' Parses SBML Level 2 (`kineticLaw` bounds and `GENE_ASSOCIATION` notes) as
#' well as SBML Level 3 FBC v1 (`listOfFluxBounds`) and FBC v2
#' (`lowerFluxBound`/`upperFluxBound` and `geneProductAssociation`) using
#' `xml2`, without requiring `libSBML`. Species marked with
#' `boundaryCondition="true"` are excluded from the mass-balance rows of `S`.
#'
#' @param path Path to an `.xml` or `.sbml` file.
#' @return A `MetabolicModel` instance.
#'
#' @importFrom xml2 read_xml xml_ns_strip xml_attr xml_find_first xml_find_all
#' @importFrom xml2 xml_name xml_children xml_text
#' @importFrom Matrix sparseMatrix
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.xml", package = "cbmR")
#' mod <- read_sbml_model(path)
#' mod
read_sbml_model <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop(paste0("SBML file not found: ", path), call. = FALSE)
  }

  doc <- xml2::read_xml(path)
  sbml_level <- suppressWarnings(as.integer(xml2::xml_attr(doc, "level")))
  xml2::xml_ns_strip(doc)

  model_node <- xml2::xml_find_first(doc, "//model")
  if (inherits(model_node, "xml_missing")) {
    stop("SBML document does not contain a <model> element.", call. = FALSE)
  }

  sp_all <- xml2::xml_find_all(model_node, "./listOfSpecies/species")
  rxn_nodes <- xml2::xml_find_all(model_node, "./listOfReactions/reaction")
  if (length(sp_all) == 0L || length(rxn_nodes) == 0L) {
    stop("SBML model contains no species or no reactions.", call. = FALSE)
  }

  # Exclude boundaryCondition="true" species from mass-balance constraints.
  bc_attr <- tolower(xml2::xml_attr(sp_all, "boundaryCondition"))
  is_boundary <- !is.na(bc_attr) & (bc_attr == "true")
  all_sp_ids <- xml2::xml_attr(sp_all, "id")
  boundary_sp_ids <- all_sp_ids[is_boundary]
  sp_nodes <- sp_all[!is_boundary]

  n_met <- length(sp_nodes)
  n_rxn <- length(rxn_nodes)
  if (n_met == 0L) {
    stop(
      "All species in the SBML model have boundaryCondition='true'.",
      call. = FALSE
    )
  }

  raw_met_ids <- xml2::xml_attr(sp_nodes, "id")
  raw_rxn_ids <- xml2::xml_attr(rxn_nodes, "id")
  met_ids <- if (all(grepl("^M_", raw_met_ids))) {
    sub("^M_", "", raw_met_ids)
  } else {
    raw_met_ids
  }
  rxn_ids <- if (all(grepl("^R_", raw_rxn_ids))) {
    sub("^R_", "", raw_rxn_ids)
  } else {
    raw_rxn_ids
  }

  obj_list_node <- xml2::xml_find_first(
    model_node, "./*[local-name()='listOfObjectives']"
  )
  fb_v1_nodes <- xml2::xml_find_all(
    model_node,
    "./*[local-name()='listOfFluxBounds']/*[local-name()='fluxBound']"
  )
  has_fbc_attr <- any(!is.na(xml2::xml_attr(rxn_nodes, "lowerFluxBound")))
  is_l3 <- (!is.na(sbml_level) && sbml_level >= 3L) ||
    !inherits(obj_list_node, "xml_missing") ||
    has_fbc_attr ||
    length(fb_v1_nodes) > 0L

  param_map <- numeric(0)
  gp_map <- character(0)
  c_vec <- rep(0.0, n_rxn)
  obj_sense <- "max"

  if (is_l3) {
    p_nodes <- xml2::xml_find_all(model_node, "./listOfParameters/parameter")
    if (length(p_nodes) > 0L) {
      p_ids <- xml2::xml_attr(p_nodes, "id")
      p_vals <- suppressWarnings(as.numeric(xml2::xml_attr(p_nodes, "value")))
      names(p_vals) <- p_ids
      param_map <- p_vals
    }

    gp_nodes <- xml2::xml_find_all(
      model_node,
      "./*[local-name()='listOfGeneProducts']/*[local-name()='geneProduct']"
    )
    if (length(gp_nodes) > 0L) {
      gp_ids <- xml2::xml_attr(gp_nodes, "id")
      gp_lbl <- xml2::xml_attr(gp_nodes, "label")
      miss_lbl <- is.na(gp_lbl) | !nzchar(gp_lbl)
      gp_lbl[miss_lbl] <- gp_ids[miss_lbl]
      names(gp_lbl) <- gp_ids
      gp_map <- gp_lbl
    }

    if (!inherits(obj_list_node, "xml_missing")) {
      active_id <- xml2::xml_attr(obj_list_node, "activeObjective")
      obj_nodes <- xml2::xml_find_all(
        obj_list_node, "./*[local-name()='objective']"
      )
      sel_obj <- NULL
      if (length(obj_nodes) > 0L) {
        if (!is.na(active_id) && nzchar(active_id)) {
          obj_ids <- xml2::xml_attr(obj_nodes, "id")
          hit <- match(active_id, obj_ids)
          sel_obj <- if (!is.na(hit)) obj_nodes[[hit]] else obj_nodes[[1L]]
        } else {
          sel_obj <- obj_nodes[[1L]]
        }
      }
      if (!is.null(sel_obj)) {
        otype <- tolower(xml2::xml_attr(sel_obj, "type"))
        if (!is.na(otype) && otype == "minimize") {
          obj_sense <- "min"
        }
        fobj_xpath <- paste0(
          "./*[local-name()='listOfFluxObjectives']",
          "/*[local-name()='fluxObjective']"
        )
        fobj_nodes <- xml2::xml_find_all(sel_obj, fobj_xpath)
        for (fo in fobj_nodes) {
          r_id <- xml2::xml_attr(fo, "reaction")
          coef <- suppressWarnings(
            as.numeric(xml2::xml_attr(fo, "coefficient"))
          )
          r_idx <- match(r_id, raw_rxn_ids)
          if (!is.na(r_idx) && !is.na(coef)) {
            c_vec[[r_idx]] <- coef
          }
        }
      }
    }
  }

  lb <- numeric(n_rxn)
  ub <- numeric(n_rxn)
  gpr <- character(n_rxn)

  i_list <- vector("list", n_rxn)
  j_list <- vector("list", n_rxn)
  x_list <- vector("list", n_rxn)

  for (j in seq_len(n_rxn)) {
    r_node <- rxn_nodes[[j]]
    rev_attr <- xml2::xml_attr(r_node, "reversible")
    def_lb <- if (!is.na(rev_attr) && tolower(rev_attr) == "false") {
      0.0
    } else {
      -1000.0
    }
    def_ub <- 1000.0

    reac_nodes <- xml2::xml_find_all(
      r_node, "./listOfReactants/speciesReference"
    )
    prod_nodes <- xml2::xml_find_all(
      r_node, "./listOfProducts/speciesReference"
    )

    m_idx <- integer(0)
    s_val <- numeric(0)
    if (length(reac_nodes) > 0L) {
      r_sp <- xml2::xml_attr(reac_nodes, "species")
      r_st <- suppressWarnings(
        as.numeric(xml2::xml_attr(reac_nodes, "stoichiometry"))
      )
      r_st[is.na(r_st)] <- 1.0
      keep <- !(r_sp %in% boundary_sp_ids)
      if (any(keep)) {
        m_idx <- c(m_idx, match(r_sp[keep], raw_met_ids))
        s_val <- c(s_val, -r_st[keep])
      }
    }
    if (length(prod_nodes) > 0L) {
      p_sp <- xml2::xml_attr(prod_nodes, "species")
      p_st <- suppressWarnings(
        as.numeric(xml2::xml_attr(prod_nodes, "stoichiometry"))
      )
      p_st[is.na(p_st)] <- 1.0
      keep <- !(p_sp %in% boundary_sp_ids)
      if (any(keep)) {
        m_idx <- c(m_idx, match(p_sp[keep], raw_met_ids))
        s_val <- c(s_val, p_st[keep])
      }
    }
    if (length(m_idx) > 0L) {
      if (anyNA(m_idx)) {
        stop(
          paste0("Undeclared species in SBML reaction: ", rxn_ids[[j]]),
          call. = FALSE
        )
      }
      i_list[[j]] <- m_idx
      j_list[[j]] <- rep.int(j, length(m_idx))
      x_list[[j]] <- s_val
    }

    if (is_l3) {
      lb_id <- xml2::xml_attr(r_node, "lowerFluxBound")
      ub_id <- xml2::xml_attr(r_node, "upperFluxBound")
      lb[[j]] <- if (!is.na(lb_id) && lb_id %in% names(param_map)) {
        unname(param_map[[lb_id]])
      } else {
        def_lb
      }
      ub[[j]] <- if (!is.na(ub_id) && ub_id %in% names(param_map)) {
        unname(param_map[[ub_id]])
      } else {
        def_ub
      }

      gpa_node <- xml2::xml_find_first(
        r_node, "./*[local-name()='geneProductAssociation']"
      )
      if (!inherits(gpa_node, "xml_missing")) {
        gpr[[j]] <- parse_fbc_gpa_node(gpa_node, gp_map)
      } else {
        gpr[[j]] <- extract_sbml2_gpr(r_node)
      }
    } else {
      lb[[j]] <- def_lb
      ub[[j]] <- def_ub
      kl_params <- xml2::xml_find_all(
        r_node, "./kineticLaw/listOfParameters/parameter"
      )
      for (kp in kl_params) {
        kp_id <- xml2::xml_attr(kp, "id")
        if (is.na(kp_id) || !nzchar(kp_id)) kp_id <- xml2::xml_attr(kp, "name")
        kp_val <- suppressWarnings(as.numeric(xml2::xml_attr(kp, "value")))
        if (!is.na(kp_id) && !is.na(kp_val)) {
          key <- toupper(kp_id)
          if (key == "LOWER_BOUND") {
            lb[[j]] <- kp_val
          } else if (key == "UPPER_BOUND") {
            ub[[j]] <- kp_val
          } else if (key == "OBJECTIVE_COEFFICIENT") c_vec[[j]] <- kp_val
        }
      }
      gpr[[j]] <- extract_sbml2_gpr(r_node)
    }
  }

  # Apply FBC v1 listOfFluxBounds if present.
  if (length(fb_v1_nodes) > 0L) {
    for (fb in fb_v1_nodes) {
      r_id <- xml2::xml_attr(fb, "reaction")
      op <- tolower(xml2::xml_attr(fb, "operation"))
      val <- suppressWarnings(as.numeric(xml2::xml_attr(fb, "value")))
      r_idx <- match(r_id, raw_rxn_ids)
      if (!is.na(r_idx) && !is.na(op) && !is.na(val)) {
        if (op == "greaterequal") {
          lb[[r_idx]] <- val
        } else if (op == "lessequal") {
          ub[[r_idx]] <- val
        } else if (op == "equal") {
          lb[[r_idx]] <- val
          ub[[r_idx]] <- val
        }
      }
    }
  }

  s_mat <- Matrix::sparseMatrix(
    i = as.integer(unlist(i_list, use.names = FALSE)),
    j = as.integer(unlist(j_list, use.names = FALSE)),
    x = as.numeric(unlist(x_list, use.names = FALSE)),
    dims = c(n_met, n_rxn)
  )

  genes_vec <- unique(c(unname(gp_map), extract_genes_from_gpr(gpr)))
  genes_vec <- genes_vec[nzchar(genes_vec)]
  genes <- if (length(genes_vec) > 0L) genes_vec else NULL

  MetabolicModel$new(
    S = s_mat,
    lb = lb,
    ub = ub,
    c = c_vec,
    rxn_ids = rxn_ids,
    met_ids = met_ids,
    gpr = gpr,
    genes = genes,
    obj_sense = obj_sense
  )
}

#' Import a MATLAB COBRA Toolbox or Julia COBRA.jl `.mat` Model
#'
#' @param path Path to a `.mat` model file.
#' @return A `MetabolicModel` instance.
#' @export
#' @examples
#' \donttest{
#' if (requireNamespace("R.matlab", quietly = TRUE)) {
#'   # mod <- read_mat_model("ecoli_core.mat")
#' }
#' }
read_mat_model <- function(path) {
  if (!requireNamespace("R.matlab", quietly = TRUE)) {
    stop("Install the 'R.matlab' package to import .mat files.", call. = FALSE)
  }
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop(paste0("MAT file not found: ", path), call. = FALSE)
  }

  raw <- R.matlab::readMat(path)
  if ("S" %in% names(raw)) {
    obj <- raw
  } else {
    elem <- raw[[1L]]
    if (is.array(elem) && !is.null(rownames(elem))) {
      obj <- lapply(seq_len(nrow(elem)), function(k) elem[k, 1L, 1L][[1L]])
      names(obj) <- rownames(elem)
    } else if (is.list(elem)) {
      obj <- elem
    } else {
      stop("Unrecognized COBRA struct layout inside .mat file.", call. = FALSE)
    }
  }

  if (is.null(obj$S)) {
    stop("MAT file does not contain stoichiometric matrix `S`.", call. = FALSE)
  }

  s_mat <- obj$S
  n_met <- nrow(s_mat)
  n_rxn <- ncol(s_mat)

  lb <- as.numeric(obj$lb)
  ub <- as.numeric(obj$ub)
  c_vec <- if (!is.null(obj$c)) as.numeric(obj$c) else rep(0.0, n_rxn)
  rxn_ids <- flatten_mat_strings(obj$rxns, n_expected = n_rxn)
  met_ids <- flatten_mat_strings(obj$mets, n_expected = n_met)

  gpr <- if (!is.null(obj$grRules)) {
    flatten_mat_strings(obj$grRules, n_expected = n_rxn)
  } else {
    NULL
  }
  genes <- if (!is.null(obj$genes)) {
    unique(flatten_mat_strings(obj$genes))
  } else if (!is.null(gpr)) {
    g_toks <- extract_genes_from_gpr(gpr)
    if (length(g_toks) > 0L) g_toks else NULL
  } else {
    NULL
  }

  sub_mat <- if (!is.null(obj$subSystems)) {
    s_chr <- flatten_mat_strings(obj$subSystems, n_expected = n_rxn)
    if (length(s_chr) == n_rxn && any(nzchar(s_chr))) s_chr else NULL
  } else {
    NULL
  }

  osense_raw <- flatten_mat_strings(obj$osenseStr, n_expected = 1L)
  osense_num <- if (!is.null(obj$osense)) {
    suppressWarnings(as.numeric(obj$osense))
  } else {
    numeric(0)
  }
  obj_sense <- if (!is.null(osense_raw) && length(osense_raw) >= 1L &&
    tolower(trimws(osense_raw[[1L]])) %in% c("min", "minimize")) {
    "min"
  } else if (!is.null(osense_raw) && length(osense_raw) >= 1L &&
    tolower(trimws(osense_raw[[1L]])) %in% c("max", "maximize")) {
    "max"
  } else if (length(osense_num) >= 1L && is.finite(osense_num[[1L]]) &&
    osense_num[[1L]] > 0) {
    "min"
  } else {
    "max"
  }

  MetabolicModel$new(
    S = s_mat,
    lb = lb,
    ub = ub,
    c = c_vec,
    rxn_ids = rxn_ids,
    met_ids = met_ids,
    gpr = gpr,
    genes = genes,
    obj_sense = obj_sense,
    subsystems = sub_mat
  )
}

#' Import a Model from MatrixMarket (`.mtx`) and Tabular Metadata Files
#'
#' @param mtx_path Path to the stoichiometric matrix in MatrixMarket format.
#' @param rxn_table_path Path to a TSV or CSV table of reaction metadata.
#' @param met_table_path Path to a TSV or CSV table of metabolite metadata.
#' @return A `MetabolicModel` instance.
#'
#' @importFrom Matrix readMM writeMM
#' @importFrom utils read.csv read.delim
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' f_mtx <- tempfile(fileext = ".mtx")
#' f_rxn <- tempfile(fileext = ".tsv")
#' f_met <- tempfile(fileext = ".tsv")
#' Matrix::writeMM(mod$S, f_mtx)
#' write.table(
#'   data.frame(rxn_id = mod$rxn_ids, lb = mod$lb, ub = mod$ub, c = mod$c),
#'   f_rxn,
#'   sep = "\t", row.names = FALSE, quote = FALSE
#' )
#' write.table(
#'   data.frame(met_id = mod$met_ids),
#'   f_met,
#'   sep = "\t", row.names = FALSE, quote = FALSE
#' )
#' mod2 <- read_mtx_model(f_mtx, f_rxn, f_met)
#' unlink(c(f_mtx, f_rxn, f_met))
read_mtx_model <- function(mtx_path, rxn_table_path, met_table_path) {
  if (!file.exists(mtx_path)) {
    stop(paste0("MatrixMarket file not found: ", mtx_path), call. = FALSE)
  }
  if (!file.exists(rxn_table_path)) {
    stop(paste0("Reaction table not found: ", rxn_table_path), call. = FALSE)
  }
  if (!file.exists(met_table_path)) {
    stop(paste0("Metabolite table not found: ", met_table_path), call. = FALSE)
  }

  s_mat <- Matrix::readMM(mtx_path)
  rxn_df <- read_delim_auto(rxn_table_path)
  met_df <- read_delim_auto(met_table_path)

  n_rxn <- ncol(s_mat)

  rxn_ids <- as.character(
    pick_col(rxn_df, c("rxn_id", "id", "rxns", "reaction"), rxn_df[[1L]])
  )
  met_ids <- as.character(
    pick_col(met_df, c("met_id", "id", "mets", "metabolite"), met_df[[1L]])
  )
  lb <- as.numeric(
    pick_col(rxn_df, c("lb", "lower_bound", "lowerBound"), rep(0.0, n_rxn))
  )
  ub <- as.numeric(
    pick_col(rxn_df, c("ub", "upper_bound", "upperBound"), rep(1000.0, n_rxn))
  )
  c_vec <- as.numeric(
    pick_col(rxn_df, c("c", "objective_coefficient", "obj"), rep(0.0, n_rxn))
  )

  gpr_raw <- pick_col(
    rxn_df, c("gpr", "gpr_rules", "grRules", "gene_reaction_rule"), NULL
  )
  gpr <- if (!is.null(gpr_raw)) {
    g_chr <- as.character(gpr_raw)
    g_chr[is.na(g_chr)] <- ""
    g_chr
  } else {
    NULL
  }

  sub_raw <- pick_col(rxn_df, c("subsystem", "subsystems", "pathway"), NULL)
  subsystems <- if (!is.null(sub_raw)) {
    s_chr <- as.character(sub_raw)
    s_chr[is.na(s_chr)] <- ""
    if (any(nzchar(s_chr))) s_chr else NULL
  } else {
    NULL
  }

  g_toks <- extract_genes_from_gpr(gpr)
  genes <- if (length(g_toks) > 0L) g_toks else NULL

  MetabolicModel$new(
    S = s_mat,
    lb = lb,
    ub = ub,
    c = c_vec,
    rxn_ids = rxn_ids,
    met_ids = met_ids,
    gpr = gpr,
    genes = genes,
    subsystems = subsystems
  )
}

#' Import a Metabolic Model (Automatic Format Dispatch)
#'
#' Dispatches by file extension to `read_json_model()` (`.json`),
#' `read_sbml_model()` (`.xml`, `.sbml`), `read_mat_model()` (`.mat`), or
#' `read_mtx_model()` (`.mtx`).
#'
#' @param path Path to the model file.
#' @param ... Additional arguments forwarded to format-specific readers (e.g.,
#'   `rxn_table_path` and `met_table_path` for `.mtx`).
#' @return A `MetabolicModel` instance.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' mod
read_model <- function(path, ...) {
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a length-1 character string.", call. = FALSE)
  }

  ext <- tolower(tools::file_ext(path))
  switch(ext,
    json = read_json_model(path),
    xml = read_sbml_model(path),
    sbml = read_sbml_model(path),
    mat = read_mat_model(path),
    mtx = read_mtx_model(path, ...),
    stop(paste0("Unsupported model extension: .", ext), call. = FALSE)
  )
}

# Internal export helpers

infer_compartment <- function(met_id) {
  if (grepl("\\[[A-Za-z0-9]+\\]$", met_id)) {
    sub(".*\\[([A-Za-z0-9]+)\\]$", "\\1", met_id)
  } else if (grepl("_[A-Za-z0-9]+$", met_id)) {
    sub(".*_([A-Za-z0-9]+)$", "\\1", met_id)
  } else {
    "c"
  }
}

xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  gsub("'", "&apos;", x, fixed = TRUE)
}

make_unique_sbml_sids <- function(ids, prefix) {
  clean <- gsub("[^A-Za-z0-9_]", "_", ids)
  raw_sids <- ifelse(startsWith(clean, prefix), clean, paste0(prefix, clean))
  if (anyDuplicated(raw_sids)) {
    make.unique(raw_sids, sep = "_")
  } else {
    raw_sids
  }
}

tokenize_gpr <- function(rule) {
  spaced <- gsub("([()])", " \\1 ", rule)
  spaced <- gsub("&&", " and ", spaced, fixed = TRUE)
  spaced <- gsub("||", " or ", spaced, fixed = TRUE)
  spaced <- gsub("&", " and ", spaced, fixed = TRUE)
  spaced <- gsub("|", " or ", spaced, fixed = TRUE)
  toks <- strsplit(trimws(spaced), "[[:space:]]+")[[1L]]
  toks[nzchar(toks)]
}

gpr_to_fbc_xml <- function(rule, gp_id_map) {
  toks <- tokenize_gpr(rule)
  if (length(toks) == 0L) {
    return("")
  }
  pos <- 1L
  n_tok <- length(toks)

  parse_or <- function() {
    items <- list(parse_and())
    while (pos <= n_tok && tolower(toks[[pos]]) == "or") {
      pos <<- pos + 1L
      items[[length(items) + 1L]] <- parse_and()
    }
    items <- items[vapply(items, nzchar, logical(1L))]
    if (length(items) == 0L) {
      return("")
    }
    if (length(items) == 1L) {
      return(items[[1L]])
    }
    paste0("<fbc:or>", paste(items, collapse = ""), "</fbc:or>")
  }

  parse_and <- function() {
    items <- list(parse_atom())
    while (pos <= n_tok && tolower(toks[[pos]]) == "and") {
      pos <<- pos + 1L
      items[[length(items) + 1L]] <- parse_atom()
    }
    items <- items[vapply(items, nzchar, logical(1L))]
    if (length(items) == 0L) {
      return("")
    }
    if (length(items) == 1L) {
      return(items[[1L]])
    }
    paste0("<fbc:and>", paste(items, collapse = ""), "</fbc:and>")
  }

  parse_atom <- function() {
    if (pos > n_tok) {
      return("")
    }
    tk <- toks[[pos]]
    if (tk == "(") {
      pos <<- pos + 1L
      inner <- parse_or()
      if (pos <= n_tok && toks[[pos]] == ")") pos <<- pos + 1L
      return(inner)
    }
    pos <<- pos + 1L
    gp_sid <- if (tk %in% names(gp_id_map)) {
      unname(gp_id_map[[tk]])
    } else {
      make_unique_sbml_sids(tk, "G_")[[1L]]
    }
    paste0("<fbc:geneProductRef fbc:geneProduct=\"", xml_escape(gp_sid), "\"/>")
  }

  body <- parse_or()
  if (!nzchar(body)) {
    return("")
  }
  paste0("<fbc:geneProductAssociation>", body, "</fbc:geneProductAssociation>")
}

#' Export a MetabolicModel to BiGG / COBRApy JSON Format
#'
#' @param model A `MetabolicModel` object.
#' @param path Output `.json` file path.
#' @return Invisibly returns `path`.
#'
#' @importFrom jsonlite write_json
#' @importFrom stats setNames
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' out <- tempfile(fileext = ".json")
#' write_json_model(mod, out)
#' unlink(out)
write_json_model <- function(model, path) {
  check_model(model)
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a length-1 character string.", call. = FALSE)
  }

  n_met <- length(model$met_ids)
  n_rxn <- length(model$rxn_ids)
  s_mat <- model$S
  p_ptr <- s_mat@p
  i_idx <- s_mat@i
  x_val <- s_mat@x

  comps <- vapply(model$met_ids, infer_compartment, character(1L))
  uniq_comps <- unique(comps)
  comp_list <- stats::setNames(as.list(uniq_comps), uniq_comps)

  mets_list <- lapply(seq_len(n_met), function(i) {
    list(
      id = model$met_ids[[i]],
      name = model$met_ids[[i]],
      compartment = comps[[i]]
    )
  })

  lb_json <- as.numeric(model$lb)
  ub_json <- as.numeric(model$ub)
  if (any(is.infinite(lb_json)) || any(is.infinite(ub_json))) {
    warning(
      "Clamping infinite bounds to +/-1e6 for JSON schema compatibility.",
      call. = FALSE
    )
    lb_json[is.infinite(lb_json)] <- sign(lb_json[is.infinite(lb_json)]) * 1e6
    ub_json[is.infinite(ub_json)] <- sign(ub_json[is.infinite(ub_json)]) * 1e6
  }

  gpr_vec <- if (is.null(model$gpr)) {
    rep("", n_rxn)
  } else {
    ifelse(is.na(model$gpr), "", as.character(model$gpr))
  }
  has_sub <- !is.null(model$subsystems) && length(model$subsystems) == n_rxn
  rxns_list <- lapply(seq_len(n_rxn), function(j) {
    st <- p_ptr[[j]] + 1L
    en <- p_ptr[[j + 1L]]
    if (st <= en) {
      rows <- i_idx[st:en] + 1L
      vals <- as.list(as.numeric(x_val[st:en]))
      names(vals) <- model$met_ids[rows]
    } else {
      vals <- stats::setNames(list(), character(0))
    }
    entry <- list(
      id = model$rxn_ids[[j]],
      name = model$rxn_ids[[j]],
      metabolites = vals,
      lower_bound = lb_json[[j]],
      upper_bound = ub_json[[j]],
      gene_reaction_rule = as.character(gpr_vec[[j]]),
      objective_coefficient = as.numeric(model$c[[j]])
    )
    if (has_sub && nzchar(model$subsystems[[j]])) {
      entry$subsystem <- as.character(model$subsystems[[j]])
    }
    entry
  })

  genes_vec <- if (!is.null(model$genes)) {
    model$genes
  } else {
    extract_genes_from_gpr(gpr_vec)
  }
  genes_list <- lapply(genes_vec, function(g) list(id = g, name = g))

  payload <- list(
    id = "cbmR_model",
    compartments = comp_list,
    metabolites = mets_list,
    reactions = rxns_list,
    genes = genes_list,
    version = "1"
  )

  jsonlite::write_json(
    payload,
    path = path, auto_unbox = TRUE, digits = NA, pretty = TRUE
  )
  invisible(path)
}

#' Export a MetabolicModel to SBML Level 3 Version 1 FBC v2 Format
#'
#' @param model A `MetabolicModel` object.
#' @param path Output `.xml` or `.sbml` file path.
#' @return Invisibly returns `path`.
#'
#' @importFrom xml2 read_xml write_xml
#' @importFrom stats setNames
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' out <- tempfile(fileext = ".xml")
#' write_sbml_model(mod, out)
#' unlink(out)
write_sbml_model <- function(model, path) {
  check_model(model)
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a length-1 character string.", call. = FALSE)
  }

  n_rxn <- length(model$rxn_ids)
  s_mat <- model$S
  p_ptr <- s_mat@p
  i_idx <- s_mat@i
  x_val <- s_mat@x

  comps <- vapply(model$met_ids, infer_compartment, character(1L))
  uniq_comps <- unique(comps)
  met_sids <- make_unique_sbml_sids(model$met_ids, "M_")
  rxn_sids <- make_unique_sbml_sids(model$rxn_ids, "R_")

  all_bounds <- sort(unique(c(as.numeric(model$lb), as.numeric(model$ub))))
  bnd_ids <- paste0("cbm_bound_", seq_along(all_bounds))
  bnd_lookup <- function(val) bnd_ids[[match(val, all_bounds)]]

  gpr_vec <- if (is.null(model$gpr)) {
    rep("", n_rxn)
  } else {
    ifelse(is.na(model$gpr), "", as.character(model$gpr))
  }
  genes_vec <- unique(c(
    if (is.null(model$genes)) character(0) else model$genes,
    extract_genes_from_gpr(gpr_vec)
  ))
  genes_vec <- genes_vec[nzchar(genes_vec)]
  gp_sids <- if (length(genes_vec) > 0L) {
    make_unique_sbml_sids(genes_vec, "G_")
  } else {
    character(0)
  }
  gp_id_map <- stats::setNames(gp_sids, genes_vec)

  comp_xml <- paste0(
    "<compartment id=\"", xml_escape(uniq_comps), "\" constant=\"true\"/>",
    collapse = ""
  )
  sp_xml <- paste0(
    "<species id=\"", xml_escape(met_sids),
    "\" name=\"", xml_escape(model$met_ids),
    "\" compartment=\"", xml_escape(comps),
    "\" hasOnlySubstanceUnits=\"false\"",
    " boundaryCondition=\"false\" constant=\"false\"/>",
    collapse = ""
  )

  fmt_bound <- function(v) {
    ifelse(
      is.infinite(v),
      ifelse(v > 0, "INF", "-INF"),
      formatC(v, digits = 15L, format = "g")
    )
  }
  param_xml <- paste0(
    "<parameter id=\"", bnd_ids,
    "\" value=\"", fmt_bound(all_bounds),
    "\" constant=\"true\" sboTerm=\"SBO:0000626\"/>",
    collapse = ""
  )

  obj_idx <- which(abs(model$c) > 0.0)
  obj_type <- if (identical(model$obj_sense, "min")) "minimize" else "maximize"
  obj_xml <- if (length(obj_idx) > 0L) {
    fo_str <- paste0(
      "<fbc:fluxObjective fbc:reaction=\"", xml_escape(rxn_sids[obj_idx]),
      "\" fbc:coefficient=\"",
      formatC(model$c[obj_idx], digits = 15L, format = "g"), "\"/>",
      collapse = ""
    )
    paste0(
      "<fbc:listOfObjectives fbc:activeObjective=\"obj\">",
      "<fbc:objective fbc:id=\"obj\" fbc:type=\"", obj_type, "\">",
      "<fbc:listOfFluxObjectives>", fo_str,
      "</fbc:listOfFluxObjectives></fbc:objective></fbc:listOfObjectives>"
    )
  } else {
    ""
  }

  gp_xml <- if (length(genes_vec) > 0L) {
    paste0(
      "<fbc:listOfGeneProducts>",
      paste0(
        "<fbc:geneProduct fbc:id=\"", xml_escape(gp_sids),
        "\" fbc:label=\"", xml_escape(genes_vec), "\"/>",
        collapse = ""
      ),
      "</fbc:listOfGeneProducts>"
    )
  } else {
    ""
  }

  rxn_chunks <- character(n_rxn)
  for (j in seq_len(n_rxn)) {
    st <- p_ptr[[j]] + 1L
    en <- p_ptr[[j + 1L]]
    reac_xml <- ""
    prod_xml <- ""

    if (st <= en) {
      rows <- i_idx[st:en] + 1L
      vals <- as.numeric(x_val[st:en])
      neg <- vals < 0.0
      pos <- vals > 0.0
      if (any(neg)) {
        reac_xml <- paste0(
          "<listOfReactants>",
          paste0(
            "<speciesReference species=\"", xml_escape(met_sids[rows[neg]]),
            "\" stoichiometry=\"",
            formatC(-vals[neg], digits = 15L, format = "g"),
            "\" constant=\"true\"/>",
            collapse = ""
          ),
          "</listOfReactants>"
        )
      }
      if (any(pos)) {
        prod_xml <- paste0(
          "<listOfProducts>",
          paste0(
            "<speciesReference species=\"", xml_escape(met_sids[rows[pos]]),
            "\" stoichiometry=\"",
            formatC(vals[pos], digits = 15L, format = "g"),
            "\" constant=\"true\"/>",
            collapse = ""
          ),
          "</listOfProducts>"
        )
      }
    }

    gpa_xml <- if (nzchar(trimws(gpr_vec[[j]]))) {
      gpr_to_fbc_xml(gpr_vec[[j]], gp_id_map)
    } else {
      ""
    }
    rev_str <- if (model$lb[[j]] < 0.0) "true" else "false"
    lb_id <- bnd_lookup(as.numeric(model$lb[[j]]))
    ub_id <- bnd_lookup(as.numeric(model$ub[[j]]))

    rxn_chunks[[j]] <- paste0(
      "<reaction id=\"", xml_escape(rxn_sids[[j]]),
      "\" name=\"", xml_escape(model$rxn_ids[[j]]),
      "\" reversible=\"", rev_str,
      "\" fast=\"false\" fbc:lowerFluxBound=\"", lb_id,
      "\" fbc:upperFluxBound=\"", ub_id, "\">",
      reac_xml, prod_xml, gpa_xml, "</reaction>"
    )
  }

  xml_str <- paste0(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>",
    "<sbml xmlns=\"http://www.sbml.org/sbml/level3/version1/core\"",
    " xmlns:fbc=\"http://www.sbml.org/sbml/level3/version1/fbc/version2\"",
    " level=\"3\" version=\"1\" fbc:required=\"false\">",
    "<model id=\"cbmR_model\" fbc:strict=\"true\">",
    "<listOfCompartments>", comp_xml, "</listOfCompartments>",
    "<listOfSpecies>", sp_xml, "</listOfSpecies>",
    "<listOfParameters>", param_xml, "</listOfParameters>",
    obj_xml, gp_xml,
    "<listOfReactions>", paste(rxn_chunks, collapse = ""), "</listOfReactions>",
    "</model></sbml>"
  )

  doc <- xml2::read_xml(xml_str)
  xml2::write_xml(doc, file = path)
  invisible(path)
}

#' Export a MetabolicModel to MATLAB COBRA Toolbox (`.mat`) Format
#'
#' Writes a COBRA-compatible `.mat` structure containing `S`, `lb`, `ub`, `c`,
#' `rxns`, `mets`, `genes`, `grRules`, and `osenseStr` via
#' `R.matlab::writeMat()`.
#'
#' @details Because `R.matlab::writeMat()` serializes `S` as a dense matrix and
#'   character arrays element-by-element in pure R, `.mat` export is best suited
#'   for small- to medium-scale models; use `write_json_model()` or
#'   `write_sbml_model()` for genome-scale networks.
#'
#' @param model A `MetabolicModel` object.
#' @param path Output `.mat` file path.
#' @return Invisibly returns `path`.
#' @export
#' @examples
#' if (requireNamespace("R.matlab", quietly = TRUE)) {
#'   S <- Matrix::Matrix(
#'     c(1, -1, 0, 0, 1, -1),
#'     nrow = 2, byrow = TRUE, sparse = TRUE
#'   )
#'   mod <- MetabolicModel$new(
#'     S = S, lb = c(0, 0, 0), ub = c(10, 10, 10), c = c(0, 0, 1),
#'     rxn_ids = c("v1", "v2", "v3"), met_ids = c("A_c", "B_c"),
#'     gpr = c("", "g1", ""), genes = "g1"
#'   )
#'   out <- tempfile(fileext = ".mat")
#'   write_mat_model(mod, out)
#'   unlink(out)
#' }
write_mat_model <- function(model, path) {
  check_model(model)
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a length-1 character string.", call. = FALSE)
  }
  if (!requireNamespace("R.matlab", quietly = TRUE)) {
    stop(
      "Package 'R.matlab' is required to export .mat models. ",
      "Install it with install.packages('R.matlab').",
      call. = FALSE
    )
  }

  n_rxn <- length(model$rxn_ids)
  gpr_vec <- if (is.null(model$gpr)) {
    rep("", n_rxn)
  } else {
    ifelse(is.na(model$gpr), "", as.character(model$gpr))
  }
  genes_vec <- if (!is.null(model$genes)) {
    as.character(model$genes)
  } else {
    extract_genes_from_gpr(gpr_vec)
  }

  payload <- list(
    S = as.matrix(model$S),
    lb = matrix(as.numeric(model$lb), ncol = 1L),
    ub = matrix(as.numeric(model$ub), ncol = 1L),
    c = matrix(as.numeric(model$c), ncol = 1L),
    rxns = as.character(model$rxn_ids),
    mets = as.character(model$met_ids),
    grRules = as.character(gpr_vec),
    osenseStr = as.character(model$obj_sense)
  )
  if (length(genes_vec) > 0L) {
    payload$genes <- genes_vec
  }
  if (!is.null(model$subsystems) && length(model$subsystems) == n_rxn) {
    payload$subSystems <- as.character(model$subsystems)
  }

  R.matlab::writeMat(path, model = payload)
  invisible(path)
}

#' Export a Metabolic Model (Automatic Format Dispatch)
#'
#' Dispatches by file extension to `write_json_model()` (`.json`),
#' `write_sbml_model()` (`.xml`, `.sbml`), or `write_mat_model()` (`.mat`).
#'
#' @param model A `MetabolicModel` object.
#' @param path Output file path.
#' @param ... Reserved for future format-specific options.
#' @return Invisibly returns `path`.
#' @export
#' @examples
#' path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#' mod <- read_model(path)
#' out <- tempfile(fileext = ".xml")
#' write_model(mod, out)
#' unlink(out)
write_model <- function(model, path, ...) {
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a length-1 character string.", call. = FALSE)
  }

  ext <- tolower(tools::file_ext(path))
  switch(ext,
    json = write_json_model(model, path),
    xml = write_sbml_model(model, path),
    sbml = write_sbml_model(model, path),
    mat = write_mat_model(model, path),
    stop(paste0("Unsupported export extension: .", ext), call. = FALSE)
  )
}
