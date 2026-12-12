# R6 sparse metabolic model container ----

#' Constraint-Based Metabolic Model
#'
#' R6 container holding a sparse stoichiometric matrix (`dgCMatrix`), reaction
#' flux bounds, objective coefficients, gene-protein-reaction (GPR) rules, and
#' optional thermodynamic or omics annotations. Mutator methods update bounds
#' and objectives in place without duplicating the stoichiometric matrix.
#'
#' @field S Sparse stoichiometric matrix (`dgCMatrix`, metabolites x reactions).
#' @field lb Numeric vector of reaction lower bounds.
#' @field ub Numeric vector of reaction upper bounds.
#' @field c Numeric vector of linear objective coefficients.
#' @field rxn_ids Character vector of unique reaction identifiers.
#' @field met_ids Character vector of unique metabolite identifiers.
#' @field gpr Optional character vector of boolean GPR rules (length `ncol(S)`).
#' @field genes Optional character vector of unique gene identifiers.
#' @field subsystems Optional character vector of reaction pathway/subsystem
#'   labels (length `ncol(S)`).
#' @field obj_sense Default optimization sense (`"max"` or `"min"`).
#' @field thermo Optional list of thermodynamic parameters set via
#'   `set_thermo()`.
#' @field omics Optional numeric vector or matrix of expression data set via
#'   `set_omics()`.
#'
#' @importFrom R6 R6Class
#' @importFrom Matrix Matrix nnzero colSums
#' @importFrom methods as
#' @importClassesFrom Matrix dgCMatrix
#' @export
#' @examples
#' S <- Matrix::Matrix(
#'   c(1, -1, 0, 0, 1, -1), nrow = 2, byrow = TRUE, sparse = TRUE
#' )
#' mod <- MetabolicModel$new(
#'   S = S,
#'   lb = c(0, 0, 0),
#'   ub = c(10, 10, 10),
#'   c = c(0, 0, 1),
#'   rxn_ids = c("in_A", "A_to_B", "out_B"),
#'   met_ids = c("A_c", "B_c")
#' )
#' mod$set_bounds("in_A", ub = 5)
#' mod
MetabolicModel <- R6::R6Class(
  "MetabolicModel",
  public = list(
    S = NULL,
    lb = NULL,
    ub = NULL,
    c = NULL,
    rxn_ids = NULL,
    met_ids = NULL,
    gpr = NULL,
    genes = NULL,
    subsystems = NULL,
    obj_sense = "max",
    thermo = NULL,
    omics = NULL,

    #' @description Initialize and validate a `MetabolicModel` object.
    #' @param S Stoichiometric matrix (metabolites x reactions).
    #' @param lb Numeric vector of lower flux bounds.
    #' @param ub Numeric vector of upper flux bounds.
    #' @param c Numeric vector of objective coefficients.
    #' @param rxn_ids Character vector of unique reaction IDs.
    #' @param met_ids Character vector of unique metabolite IDs.
    #' @param gpr Optional character vector of GPR rules.
    #' @param genes Optional character vector of unique gene IDs.
    #' @param subsystems Optional character vector of reaction pathway or
    #'   subsystem annotations (length `ncol(S)`).
    #' @param obj_sense Optimization direction (`"max"` or `"min"`).
    #' @return A new `MetabolicModel` instance.
    initialize = function(S,
                          lb,
                          ub,
                          c,
                          rxn_ids,
                          met_ids,
                          gpr = NULL,
                          genes = NULL,
                          obj_sense = "max",
                          subsystems = NULL) {
      if (!inherits(S, "Matrix")) {
        S <- Matrix::Matrix(S, sparse = TRUE)
      }
      if (!inherits(S, "dgCMatrix")) {
        S <- methods::as(
          methods::as(methods::as(S, "dMatrix"), "generalMatrix"),
          "CsparseMatrix"
        )
      }

      n_met <- nrow(S)
      n_rxn <- ncol(S)

      stopifnot(
        inherits(S, "dgCMatrix"),
        n_met > 0L,
        n_rxn > 0L,
        all(is.finite(S@x)),
        is.numeric(lb),
        is.numeric(ub),
        is.numeric(c),
        is.character(rxn_ids),
        is.character(met_ids),
        length(lb) == n_rxn,
        length(ub) == n_rxn,
        length(c) == n_rxn,
        length(rxn_ids) == n_rxn,
        length(met_ids) == n_met,
        !anyNA(lb),
        !anyNA(ub),
        !anyNA(c),
        all(is.finite(c)),
        !anyNA(rxn_ids),
        !anyNA(met_ids),
        !anyDuplicated(rxn_ids),
        !anyDuplicated(met_ids),
        all(lb <= ub),
        is.character(obj_sense),
        length(obj_sense) == 1L,
        obj_sense %in% c("max", "min")
      )

      if (!is.null(gpr)) {
        stopifnot(is.character(gpr), length(gpr) == n_rxn)
      }
      if (!is.null(genes)) {
        stopifnot(is.character(genes), !anyNA(genes), !anyDuplicated(genes))
      }
      if (!is.null(subsystems)) {
        stopifnot(is.character(subsystems), length(subsystems) == n_rxn)
        subsystems[is.na(subsystems)] <- ""
      }

      self$S <- S
      self$lb <- as.numeric(lb)
      self$ub <- as.numeric(ub)
      self$c <- as.numeric(c)
      self$rxn_ids <- rxn_ids
      self$met_ids <- met_ids
      self$gpr <- gpr
      self$genes <- genes
      self$subsystems <- subsystems
      self$obj_sense <- obj_sense
    },

    #' @description Print a compact summary of the model.
    #' @param ... Unused.
    #' @return Invisibly returns `self`.
    print = function(...) {
      obj_idx <- which(abs(self$c) > 0)
      obj_str <- if (length(obj_idx) == 0L) {
        "none"
      } else if (length(obj_idx) <= 3L) {
        paste(self$rxn_ids[obj_idx], collapse = ", ")
      } else {
        paste0(length(obj_idx), " reactions")
      }
      n_genes <- if (is.null(self$genes)) 0L else length(self$genes)
      cat("<MetabolicModel>\n")
      cat(sprintf(
        "  Dimensions : %d metabolites x %d reactions (%d nonzeros)\n",
        nrow(self$S), ncol(self$S), Matrix::nnzero(self$S)
      ))
      cat(sprintf("  Genes      : %d\n", n_genes))
      cat(sprintf("  Objective  : %s (%s)\n", obj_str, self$obj_sense))
      invisible(self)
    },

    #' @description Update reaction flux bounds in place without copying `S`.
    #' @param rxn_id Character reaction IDs or 1-based integer indices.
    #' @param lb Optional numeric lower bound(s).
    #' @param ub Optional numeric upper bound(s).
    #' @return Invisibly returns `self`.
    set_bounds = function(rxn_id, lb = NULL, ub = NULL) {
      rxn_idx <- resolve_rxn_idx(self, rxn_id)
      n_sel <- length(rxn_idx)
      new_lb <- self$lb[rxn_idx]
      new_ub <- self$ub[rxn_idx]

      if (!is.null(lb)) {
        stopifnot(
          is.numeric(lb),
          !anyNA(lb),
          length(lb) == 1L || length(lb) == n_sel
        )
        new_lb <- as.numeric(lb)
      }
      if (!is.null(ub)) {
        stopifnot(
          is.numeric(ub),
          !anyNA(ub),
          length(ub) == 1L || length(ub) == n_sel
        )
        new_ub <- as.numeric(ub)
      }
      if (!all(new_lb <= new_ub)) {
        stop("Lower bounds cannot exceed upper bounds.", call. = FALSE)
      }

      self$lb[rxn_idx] <- new_lb
      self$ub[rxn_idx] <- new_ub
      invisible(self)
    },

    #' @description Update objective coefficients in place.
    #' @param rxn_ids Character reaction IDs or 1-based integer indices.
    #' @param coeffs Numeric coefficient(s) to assign.
    #' @param clear Logical; if `TRUE`, zero out existing coefficients first.
    #' @return Invisibly returns `self`.
    set_objective = function(rxn_ids, coeffs, clear = TRUE) {
      rxn_idx <- resolve_rxn_idx(self, rxn_ids)
      n_sel <- length(rxn_idx)
      stopifnot(
        is.numeric(coeffs),
        all(is.finite(coeffs)),
        length(coeffs) == 1L || length(coeffs) == n_sel,
        is.logical(clear),
        length(clear) == 1L,
        !is.na(clear)
      )

      if (isTRUE(clear)) {
        self$c[] <- 0
      }
      self$c[rxn_idx] <- as.numeric(coeffs)
      invisible(self)
    },

    #' @description Attach thermodynamic data for `run_tmfa()`.
    #' @param dg_min Numeric vector of minimum standard Gibbs free energy
    #'   (length `ncol(S)`, `NA` for unconstrained reactions).
    #' @param dg_max Numeric vector of maximum standard Gibbs free energy
    #'   (length `ncol(S)`).
    #' @param conc_bounds Optional metabolite concentration bounds (`n_met x 2`
    #'   matrix/data.frame or length-2 list of numeric vectors).
    #' @return Invisibly returns `self`.
    set_thermo = function(dg_min, dg_max, conc_bounds = NULL) {
      n_rxn <- ncol(self$S)
      n_met <- nrow(self$S)

      stopifnot(
        is.numeric(dg_min),
        is.numeric(dg_max),
        length(dg_min) == n_rxn,
        length(dg_max) == n_rxn,
        all(dg_min <= dg_max, na.rm = TRUE)
      )

      if (!is.null(conc_bounds)) {
        if (is.matrix(conc_bounds) || is.data.frame(conc_bounds)) {
          stopifnot(nrow(conc_bounds) == n_met, ncol(conc_bounds) == 2L)
          c_min <- as.numeric(conc_bounds[, 1L])
          c_max <- as.numeric(conc_bounds[, 2L])
        } else if (is.list(conc_bounds)) {
          stopifnot(
            length(conc_bounds) == 2L,
            length(conc_bounds[[1L]]) == n_met,
            length(conc_bounds[[2L]]) == n_met
          )
          c_min <- as.numeric(conc_bounds[[1L]])
          c_max <- as.numeric(conc_bounds[[2L]])
        } else {
          stop(
            "`conc_bounds` must be an (n_met x 2) matrix or a length-2 list.",
            call. = FALSE
          )
        }
        stopifnot(
          is.numeric(c_min),
          is.numeric(c_max),
          all(is.finite(c_min) & c_min > 0.0),
          all(is.finite(c_max) & c_min <= c_max)
        )
      }

      self$thermo <- list(
        dg_min = as.numeric(dg_min),
        dg_max = as.numeric(dg_max),
        conc_bounds = conc_bounds
      )
      invisible(self)
    },

    #' @description Attach gene- or reaction-level omics data to the model.
    #' @param omics_data Named numeric vector or matrix indexed by gene or
    #'   reaction IDs.
    #' @return Invisibly returns `self`.
    set_omics = function(omics_data) {
      if (!is.numeric(omics_data)) {
        stop("`omics_data` must be a numeric vector or matrix.", call. = FALSE)
      }

      n_rxn <- ncol(self$S)
      n_gen <- if (is.null(self$genes)) 0L else length(self$genes)
      n_elem <- if (is.matrix(omics_data)) {
        nrow(omics_data)
      } else {
        length(omics_data)
      }
      data_ids <- if (is.matrix(omics_data)) {
        rownames(omics_data)
      } else {
        names(omics_data)
      }

      valid_dim <- (n_elem == n_rxn) || (n_gen > 0L && n_elem == n_gen)
      valid_ids <- !is.null(data_ids) && (
        all(data_ids %in% self$rxn_ids) ||
          (n_gen > 0L && all(data_ids %in% self$genes))
      )
      if (!valid_dim && !valid_ids) {
        stop(
          "Dimensions or names of `omics_data` do not match the model.",
          call. = FALSE
        )
      }

      self$omics <- omics_data
      invisible(self)
    },

    #' @description Set maximum nutrient uptake rates for exchange reactions.
    #' @param medium Named numeric vector of non-negative maximum uptake rates
    #'   keyed by exchange reaction IDs (e.g.,
    #'   `c(EX_glc__D_e = 10, EX_o2_e = 20)`).
    #' @param reset_others Logical; if `TRUE`, closes uptake on all other
    #'   detected exchange reactions before applying `medium`.
    #' @return Invisibly returns `self`.
    set_medium = function(medium, reset_others = FALSE) {
      if (!is.numeric(medium) || is.null(names(medium)) ||
          length(medium) == 0L || any(!is.finite(medium)) ||
          any(medium < 0.0)) {
        stop(
          "`medium` must be a non-empty named numeric vector of finite ",
          "non-negative uptake rates.",
          call. = FALSE
        )
      }
      if (anyDuplicated(names(medium)) > 0L) {
        stop("`medium` cannot contain duplicate reaction names.", call. = FALSE)
      }
      stopifnot(
        is.logical(reset_others),
        length(reset_others) == 1L,
        !is.na(reset_others)
      )

      idx <- resolve_rxn_idx(self, names(medium))
      s_sel <- self$S[, idx, drop = FALSE]
      col_sums <- as.numeric(Matrix::colSums(s_sel))
      has_neg <- Matrix::colSums(s_sel < 0) > 0
      has_pos <- Matrix::colSums(s_sel > 0) > 0
      is_internal_sel <- !grepl("^(R_)?(EX|DM|SK)_", self$rxn_ids[idx]) &
        has_neg & has_pos
      if (any(is_internal_sel)) {
        bad_ids <- self$rxn_ids[idx[is_internal_sel]]
        stop(
          "Cannot apply `set_medium()` to internal reaction(s): ",
          paste(bad_ids, collapse = ", "),
          call. = FALSE
        )
      }

      if (isTRUE(reset_others)) {
        ex_named <- grepl("^(R_)?EX_", self$rxn_ids)
        nnz_col <- Matrix::colSums(self$S != 0)
        not_dm_sk <- !grepl("^(R_)?(DM|SK)_", self$rxn_ids)
        ex_idx <- which(ex_named | ((nnz_col == 1L) & not_dm_sk))
        if (length(ex_idx) > 0L) {
          ex_sums <- as.numeric(Matrix::colSums(self$S[, ex_idx, drop = FALSE]))
          for (k in seq_along(ex_idx)) {
            j <- ex_idx[[k]]
            if (ex_sums[[k]] > 0.0) {
              if (self$ub[[j]] > 0.0) {
                self$ub[[j]] <- 0.0
                if (self$lb[[j]] > 0.0) self$lb[[j]] <- 0.0
              }
            } else {
              if (self$lb[[j]] < 0.0) {
                self$lb[[j]] <- 0.0
                if (self$ub[[j]] < 0.0) self$ub[[j]] <- 0.0
              }
            }
          }
        }
      }

      rates <- as.numeric(medium)
      for (k in seq_along(idx)) {
        j <- idx[[k]]
        if (col_sums[[k]] > 0.0) {
          self$ub[[j]] <- rates[[k]]
          if (self$lb[[j]] > self$ub[[j]]) self$lb[[j]] <- 0.0
        } else {
          self$lb[[j]] <- -rates[[k]]
          if (self$ub[[j]] < self$lb[[j]]) self$ub[[j]] <- 0.0
        }
      }
      invisible(self)
    },

    #' @description Disable one or more reactions in place (`lb = 0`, `ub = 0`).
    #' @param rxn_ids Character reaction IDs or 1-based integer indices.
    #' @return Invisibly returns `self`.
    knock_out_rxns = function(rxn_ids) {
      self$set_bounds(rxn_ids, lb = 0.0, ub = 0.0)
      invisible(self)
    },

    #' @description Knock out genes in place by evaluating GPR rules.
    #' @param gene_ids Character vector of gene identifiers to delete.
    #' @return Invisibly returns a character vector of disabled reaction IDs.
    knock_out_genes = function(gene_ids) {
      if (is.null(self$gpr)) {
        stop("Model does not contain GPR rules.", call. = FALSE)
      }
      if (!is.character(gene_ids) || length(gene_ids) == 0L ||
          anyNA(gene_ids)) {
        stop("`gene_ids` must be a non-empty character vector.", call. = FALSE)
      }
      active <- cpp_eval_gpr(self$gpr, unique(gene_ids))
      ko_idx <- which(!active)
      if (length(ko_idx) > 0L) {
        self$lb[ko_idx] <- 0.0
        self$ub[ko_idx] <- 0.0
      }
      invisible(self$rxn_ids[ko_idx])
    },

    #' @description Print and return a summary of optimal growth and active
    #'   exchanges.
    #' @param sol Optional solution list from `run_fba()` or `run_pfba()`.
    #'   Computed automatically via `run_fba(self)` when `NULL`.
    #' @param tol Minimum absolute flux threshold for reporting active
    #'   exchanges.
    #' @return Invisibly returns a list with `status`, `obj_val`, `uptakes`, and
    #'   `secretions`.
    summary = function(sol = NULL, tol = 1e-6) {
      stopifnot(
        is.numeric(tol),
        length(tol) == 1L,
        is.finite(tol),
        tol >= 0.0
      )
      if (is.null(sol)) {
        sol <- run_fba(self)
      } else if (!is.list(sol) || is.null(sol$status) ||
                 !is.data.frame(sol$fluxes) ||
                 !("flux" %in% names(sol$fluxes)) ||
                 nrow(sol$fluxes) != ncol(self$S)) {
        stop(
          "`sol` must be a solver result list matching this model.",
          call. = FALSE
        )
      }

      empty_tbl <- data.frame(
        rxn_id = character(0), flux = numeric(0), rate = numeric(0),
        stringsAsFactors = FALSE
      )
      status_str <- as.character(sol$status)
      if (!identical(status_str, "Optimal")) {
        cat(sprintf("Objective (%s) : NA [%s]\n", self$obj_sense, status_str))
        cat("Active uptakes (0):\n")
        cat("Active secretions (0):\n")
        return(invisible(list(
          status = status_str,
          obj_val = NA_real_,
          uptakes = empty_tbl,
          secretions = empty_tbl
        )))
      }

      flux_vec <- as.numeric(sol$fluxes$flux)
      ex_named <- grepl("^(R_)?EX_", self$rxn_ids)
      nnz_col <- Matrix::colSums(self$S != 0)
      not_dm_sk <- !grepl("^(R_)?(DM|SK)_", self$rxn_ids)
      ex_idx <- which(ex_named | ((nnz_col == 1L) & not_dm_sk))

      ex_sums <- if (length(ex_idx) > 0L) {
        as.numeric(Matrix::colSums(self$S[, ex_idx, drop = FALSE]))
      } else {
        numeric(0)
      }
      ex_flx <- flux_vec[ex_idx]
      signed_in <- ifelse(ex_sums > 0.0, ex_flx, -ex_flx)

      up_sel <- which(is.finite(signed_in) & signed_in > tol)
      sec_sel <- which(is.finite(signed_in) & signed_in < -tol)

      uptakes <- if (length(up_sel) > 0L) {
        df <- data.frame(
          rxn_id = self$rxn_ids[ex_idx[up_sel]],
          flux = ex_flx[up_sel],
          rate = signed_in[up_sel],
          stringsAsFactors = FALSE
        )
        df[order(df$rate, decreasing = TRUE), , drop = FALSE]
      } else {
        data.frame(rxn_id = character(0), flux = numeric(0), rate = numeric(0),
                   stringsAsFactors = FALSE)
      }
      rownames(uptakes) <- NULL

      secretions <- if (length(sec_sel) > 0L) {
        df <- data.frame(
          rxn_id = self$rxn_ids[ex_idx[sec_sel]],
          flux = ex_flx[sec_sel],
          rate = -signed_in[sec_sel],
          stringsAsFactors = FALSE
        )
        df[order(df$rate, decreasing = TRUE), , drop = FALSE]
      } else {
        data.frame(rxn_id = character(0), flux = numeric(0), rate = numeric(0),
                   stringsAsFactors = FALSE)
      }
      rownames(secretions) <- NULL

      cat(sprintf(
        "Objective (%s) : %.6f [%s]\n",
        self$obj_sense, as.numeric(sol$obj_val), as.character(sol$status)
      ))
      cat(sprintf("Active uptakes (%d):\n", nrow(uptakes)))
      if (nrow(uptakes) > 0L) {
        for (i in seq_len(min(10L, nrow(uptakes)))) {
          cat(sprintf(
            "  %-20s %.4f\n", uptakes$rxn_id[[i]], uptakes$rate[[i]]
          ))
        }
      }
      cat(sprintf("Active secretions (%d):\n", nrow(secretions)))
      if (nrow(secretions) > 0L) {
        for (i in seq_len(min(10L, nrow(secretions)))) {
          cat(sprintf(
            "  %-20s %.4f\n", secretions$rxn_id[[i]], secretions$rate[[i]]
          ))
        }
      }

      invisible(list(
        status = as.character(sol$status),
        obj_val = as.numeric(sol$obj_val),
        uptakes = uptakes,
        secretions = secretions
      ))
    }
  )
)
