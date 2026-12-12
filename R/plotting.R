# Plotting helpers and shared ggplot2 theme ----

.check_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' (>= 3.4.0) is required for plotting. ",
      "Install it with install.packages('ggplot2').",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.theme_cbmr_plot <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = base_size + 1
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5, size = base_size - 1.5, colour = "grey35"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        colour = "grey90", linewidth = 0.35
      ),
      strip.background = ggplot2::element_rect(
        fill = "grey95", colour = "grey70", linewidth = 0.4
      ),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = base_size - 1)
    )
}

.extract_flux_input <- function(obj, rxn_ids = NULL) {
  if (is.list(obj) && !is.data.frame(obj) &&
      !is.null(obj$fluxes) && is.data.frame(obj$fluxes)) {
    obj <- obj$fluxes
  }
  if (is.data.frame(obj)) {
    if (!all(c("rxn_id", "flux") %in% names(obj))) {
      stop("Flux data.frame must contain 'rxn_id' and 'flux' columns.",
           call. = FALSE)
    }
    return(list(
      rxn_id = as.character(obj$rxn_id),
      flux = as.numeric(obj$flux),
      explicit_ids = TRUE
    ))
  }
  if (is.numeric(obj)) {
    explicit <- !is.null(rxn_ids) || !is.null(names(obj))
    ids <- if (!is.null(rxn_ids)) {
      as.character(rxn_ids)
    } else if (!is.null(names(obj))) {
      as.character(names(obj))
    } else {
      paste0("R", seq_along(obj))
    }
    if (length(ids) != length(obj)) {
      stop("Length of `rxn_ids` does not match flux vector length.",
           call. = FALSE)
    }
    return(list(
      rxn_id = ids,
      flux = as.numeric(obj),
      explicit_ids = explicit
    ))
  }
  stop(
    "Invalid flux input: provide a numeric vector, data.frame, ",
    "or solver result.",
    call. = FALSE
  )
}

# Flux variability and comparison plots ----

#' Plot Flux Variability Analysis (FVA) intervals
#'
#' Displays feasible flux ranges (`min_flux` to `max_flux`) ordered by range
#' span for the top reactions, optionally overlaying an optimal FBA point.
#'
#' @param fva_df A `data.frame` returned by `run_fva()` containing `rxn_id`,
#'   `min_flux`, `max_flux`, and optionally `opt_flux`.
#' @param top_n Maximum number of reactions to display, ranked by span width.
#' @param exclude_blocked Logical; if `TRUE`, omits reactions with zero min and
#'   max flux.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   fva <- run_fva(mod, opt_frac = 0.95)
#'   p <- plot_fva(fva, top_n = 15L)
#' }
plot_fva <- function(fva_df, top_n = 25L, exclude_blocked = TRUE) {
  .check_ggplot2()
  if (!is.data.frame(fva_df) ||
      !all(c("rxn_id", "min_flux", "max_flux") %in% names(fva_df))) {
    stop(
      "`fva_df` must be a data.frame with 'rxn_id', 'min_flux', ",
      "and 'max_flux'.",
      call. = FALSE
    )
  }
  stopifnot(
    is.numeric(top_n),
    length(top_n) == 1L,
    top_n >= 1L,
    is.logical(exclude_blocked),
    length(exclude_blocked) == 1L
  )

  df <- fva_df
  df$min_flux <- as.numeric(df$min_flux)
  df$max_flux <- as.numeric(df$max_flux)

  is_fin <- is.finite(df$min_flux) & is.finite(df$max_flux)
  n_inf <- sum((is.infinite(df$min_flux) | is.infinite(df$max_flux)) &
                 !is.na(df$min_flux) & !is.na(df$max_flux))
  if (n_inf > 0L) {
    warning(
      sprintf(
        "Omitting %d unbounded reaction(s) with non-finite FVA bounds.",
        n_inf
      ),
      call. = FALSE
    )
  }
  df <- df[is_fin, , drop = FALSE]
  df$span <- df$max_flux - df$min_flux

  if (isTRUE(exclude_blocked)) {
    keep <- (abs(df$min_flux) > 1e-9) | (abs(df$max_flux) > 1e-9)
    df <- df[keep, , drop = FALSE]
  }
  if (nrow(df) == 0L) {
    stop("No reactions remain to plot in `fva_df`.", call. = FALSE)
  }

  ord <- order(df$span, abs(df$max_flux), decreasing = TRUE)
  n_show <- min(as.integer(top_n), nrow(df))
  df <- df[ord[seq_len(n_show)], , drop = FALSE]
  df$rxn_id <- factor(df$rxn_id, levels = rev(unique(df$rxn_id)))

  .data <- ggplot2::.data
  has_opt <- "opt_flux" %in% names(df)

  pts_df <- rbind(
    data.frame(
      rxn_id = df$rxn_id,
      val = df$min_flux,
      bound = "Min",
      stringsAsFactors = FALSE
    ),
    data.frame(
      rxn_id = df$rxn_id,
      val = df$max_flux,
      bound = "Max",
      stringsAsFactors = FALSE
    )
  )
  col_vals <- c("Min" = "#2471a3", "Max" = "#cb4335")

  if (has_opt) {
    pts_df <- rbind(
      pts_df,
      data.frame(
        rxn_id = df$rxn_id,
        val = as.numeric(df$opt_flux),
        bound = "Optimal",
        stringsAsFactors = FALSE
      )
    )
    col_vals <- c(col_vals, "Optimal" = "#1e8449")
  }
  pts_df$bound <- factor(pts_df$bound, levels = names(col_vals))

  ggplot2::ggplot(df, ggplot2::aes(y = .data$rxn_id)) +
    ggplot2::geom_vline(
      xintercept = 0.0, linetype = "dashed",
      colour = "grey65", linewidth = 0.45
    ) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$min_flux, xmax = .data$max_flux),
      colour = "#5d6d7e", linewidth = 1.0
    ) +
    ggplot2::geom_point(
      data = pts_df,
      ggplot2::aes(x = .data$val, y = .data$rxn_id, colour = .data$bound),
      size = 2.3
    ) +
    ggplot2::scale_colour_manual(values = col_vals, name = NULL) +
    ggplot2::labs(
      title = "Flux Variability Analysis (FVA)",
      subtitle = sprintf("Top %d reactions by feasible flux span", n_show),
      x = "Flux (mmol/gDW/h)",
      y = NULL
    ) +
    .theme_cbmr_plot()
}

#' Compare flux distributions between reference and perturbed conditions
#'
#' Plots paired horizontal bars for the reactions showing the largest absolute
#' flux shift (`|v_mut - v_wt|`).
#'
#' @param flux_wt Numeric vector, `data.frame`, or solver output (`run_fba()`,
#'   `run_pfba()`) for the reference state.
#' @param flux_mut Numeric vector, `data.frame`, or solver output (`run_moma()`,
#'   `run_room()`, `run_gimme()`, `run_fba()`) for the perturbed state.
#' @param rxn_ids Optional character vector of reaction IDs when passing
#'   unnamed numeric vectors.
#' @param top_n Maximum number of reactions to display.
#' @param labels Length-2 character vector of condition labels.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   wt <- run_pfba(mod)
#'   ana <- mod$clone(deep = TRUE)
#'   ana$set_bounds("EX_o2_e", lb = 0)
#'   mut <- run_moma(ana, wt)
#'   p <- plot_flux_comparison(wt, mut, top_n = 12L)
#' }
plot_flux_comparison <- function(flux_wt,
                                 flux_mut,
                                 rxn_ids = NULL,
                                 top_n = 20L,
                                 labels = c("Wild-type", "Perturbed")) {
  .check_ggplot2()
  stopifnot(
    is.numeric(top_n),
    length(top_n) == 1L,
    top_n >= 1L,
    is.character(labels),
    length(labels) == 2L
  )

  wt_obj <- .extract_flux_input(flux_wt, rxn_ids = rxn_ids)
  mut_obj <- .extract_flux_input(flux_mut, rxn_ids = rxn_ids)

  if (length(wt_obj$flux) != length(mut_obj$flux)) {
    stop("`flux_wt` and `flux_mut` must have the same length.", call. = FALSE)
  }

  if (wt_obj$explicit_ids && mut_obj$explicit_ids) {
    idx_match <- match(wt_obj$rxn_id, mut_obj$rxn_id)
    if (anyNA(idx_match)) {
      stop(
        "Reaction IDs in `flux_wt` and `flux_mut` do not match.",
        call. = FALSE
      )
    }
    rxn_names <- wt_obj$rxn_id
    mut_flux <- mut_obj$flux[idx_match]
  } else {
    rxn_names <- if (wt_obj$explicit_ids) wt_obj$rxn_id else mut_obj$rxn_id
    mut_flux <- mut_obj$flux
  }

  diff_abs <- abs(mut_flux - wt_obj$flux)
  ord <- order(diff_abs, decreasing = TRUE, na.last = TRUE)
  n_show <- min(as.integer(top_n), length(rxn_names))
  sel <- ord[seq_len(n_show)]

  rxn_levels <- rev(rxn_names[sel])
  df_long <- rbind(
    data.frame(
      rxn_id = factor(rxn_names[sel], levels = rxn_levels),
      flux = wt_obj$flux[sel],
      condition = labels[[1L]],
      stringsAsFactors = FALSE
    ),
    data.frame(
      rxn_id = factor(rxn_names[sel], levels = rxn_levels),
      flux = mut_flux[sel],
      condition = labels[[2L]],
      stringsAsFactors = FALSE
    )
  )
  df_long$condition <- factor(df_long$condition, levels = labels)

  fill_map <- stats::setNames(c("#1f618d", "#c0392b"), labels)
  .data <- ggplot2::.data

  ggplot2::ggplot(
    df_long,
    ggplot2::aes(x = .data$flux, y = .data$rxn_id, fill = .data$condition)
  ) +
    ggplot2::geom_vline(
      xintercept = 0.0, linetype = "dashed",
      colour = "grey60", linewidth = 0.45
    ) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.72),
      width = 0.65, colour = "grey25", linewidth = 0.25
    ) +
    ggplot2::scale_fill_manual(values = fill_map, name = NULL) +
    ggplot2::labs(
      title = "Metabolic Flux Comparison",
      subtitle = sprintf("Top %d reactions by |Delta flux|", n_show),
      x = "Flux (mmol/gDW/h)",
      y = NULL
    ) +
    .theme_cbmr_plot()
}

# Dynamic FBA and ACHRS sampling plots ----

#' Plot Dynamic FBA (dFBA) concentration trajectories
#'
#' Facets biomass and extracellular substrate concentrations over time.
#'
#' @param dfba_res A `data.frame` returned by `run_dfba()`.
#' @param metabolites Optional character vector of substrate column names to
#'   plot alongside `biomass`. Defaults to all substrate columns.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   sim <- run_dfba(
#'     mod, "Biomass_Ecoli_core", "EX_glc__D_e",
#'     init_biomass = 0.1, init_substrates = 10, vmax = 10, km = 0.5,
#'     time_grid = seq(0, 4, by = 0.5)
#'   )
#'   p <- plot_dfba(sim)
#' }
plot_dfba <- function(dfba_res, metabolites = NULL) {
  .check_ggplot2()
  if (!is.data.frame(dfba_res) ||
      !all(c("time", "biomass") %in% names(dfba_res))) {
    stop("`dfba_res` must be a data.frame containing 'time' and 'biomass'.",
         call. = FALSE)
  }

  all_cols <- names(dfba_res)
  sub_cols <- if (is.null(metabolites)) {
    exclude_cols <- c("time", "biomass", "mu")
    cand <- setdiff(all_cols, exclude_cols)
    cand[!grepl("^flux_", cand)]
  } else {
    if (!is.character(metabolites) || !all(metabolites %in% all_cols)) {
      stop("One or more columns in `metabolites` do not exist in `dfba_res`.",
           call. = FALSE)
    }
    metabolites
  }

  plot_cols <- unique(c("biomass", sub_cols))
  long_chunks <- lapply(plot_cols, function(col_nm) {
    data.frame(
      time = as.numeric(dfba_res$time),
      variable = col_nm,
      value = as.numeric(dfba_res[[col_nm]]),
      stringsAsFactors = FALSE
    )
  })
  df_long <- do.call(rbind, long_chunks)
  df_long$variable <- factor(df_long$variable, levels = plot_cols)

  .data <- ggplot2::.data

  ggplot2::ggplot(
    df_long,
    ggplot2::aes(x = .data$time, y = .data$value)
  ) +
    ggplot2::geom_line(colour = "#1b4f72", linewidth = 0.9) +
    ggplot2::geom_point(colour = "#1b4f72", size = 1.6) +
    ggplot2::facet_wrap(~ variable, scales = "free_y") +
    ggplot2::labs(
      title = "Batch Bioreactor Dynamics (dFBA)",
      x = "Time (h)",
      y = "Concentration (gDW/L or mM)"
    ) +
    .theme_cbmr_plot()
}

#' Plot marginal flux distributions from ACHRS sampling
#'
#' Draws violin and overlaid boxplots of sampled steady-state fluxes for the
#' requested reactions.
#'
#' @param samples_mat Numeric matrix (`n_rxns x n_samples`) from `run_achrs()`.
#' @param rxns Character reaction IDs or 1-based row indices to plot.
#' @param rxn_ids Optional character vector of reaction IDs if `samples_mat`
#'   lacks `rownames`.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   smp <- run_achrs(mod, n_samples = 40L, thinning = 10L, opt_frac = 0.9)
#'   p <- plot_achrs_distributions(smp, rxns = c("PFK", "FBA", "PYK"))
#' }
plot_achrs_distributions <- function(samples_mat, rxns, rxn_ids = NULL) {
  .check_ggplot2()
  if (!is.matrix(samples_mat) || !is.numeric(samples_mat) ||
      ncol(samples_mat) < 2L) {
    stop("`samples_mat` must be a numeric matrix with at least 2 samples.",
         call. = FALSE)
  }

  row_names <- if (!is.null(rxn_ids)) {
    as.character(rxn_ids)
  } else if (!is.null(rownames(samples_mat))) {
    rownames(samples_mat)
  } else {
    paste0("R", seq_len(nrow(samples_mat)))
  }
  if (length(row_names) != nrow(samples_mat)) {
    stop("Length of `rxn_ids` does not match `nrow(samples_mat)`.",
         call. = FALSE)
  }

  sel_idx <- if (is.character(rxns)) {
    idx <- match(rxns, row_names)
    if (anyNA(idx)) {
      stop("One or more reactions in `rxns` were not found in `samples_mat`.",
           call. = FALSE)
    }
    idx
  } else {
    idx <- as.integer(rxns)
    if (length(idx) == 0L || anyNA(idx) ||
        any(idx < 1L | idx > nrow(samples_mat))) {
      stop("Indices in `rxns` are out of range.", call. = FALSE)
    }
    idx
  }

  sel_names <- row_names[sel_idx]
  n_smp <- ncol(samples_mat)
  df_long <- data.frame(
    rxn_id = factor(rep(sel_names, each = n_smp), levels = sel_names),
    flux = as.numeric(t(samples_mat[sel_idx, , drop = FALSE])),
    stringsAsFactors = FALSE
  )

  .data <- ggplot2::.data

  ggplot2::ggplot(
    df_long,
    ggplot2::aes(x = .data$rxn_id, y = .data$flux)
  ) +
    ggplot2::geom_violin(
      fill = "#5499c7", colour = "#1b4f72",
      alpha = 0.65, trim = FALSE, linewidth = 0.45
    ) +
    ggplot2::geom_boxplot(
      width = 0.14, fill = "white", colour = "#154360",
      outlier.size = 0.9, linewidth = 0.45
    ) +
    ggplot2::labs(
      title = "Marginal Flux Distributions (ACHRS)",
      subtitle = sprintf("Uniform sampling (%d steady-state samples)", n_smp),
      x = "Reaction",
      y = "Flux (mmol/gDW/h)"
    ) +
    .theme_cbmr_plot() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )
}

# Metabolic subnetwork visualization ----

#' Plot an induced neighborhood subnetwork around target nodes
#'
#' Extracts the `order`-hop ego network around `target_rxns` using `igraph` and
#' renders it with a Kamada-Kawai layout in `ggplot2`, optionally encoding edge
#' width and color by flux magnitude and sign.
#'
#' @param graph An `igraph` object or list returned by
#'   `build_metabolic_graph()`.
#' @param target_rxns Character vector of central target node IDs.
#' @param order Neighborhood radius (`1L` for immediate neighbors).
#' @param fluxes Optional named numeric vector, `data.frame`, or `run_fba()`
#'   output to map edge linewidth and color.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("igraph", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   cur <- grep("^(h2o|h|atp|adp|nad|nadh)_", mod$met_ids, value = TRUE)
#'   g <- build_metabolic_graph(mod, exclude_mets = cur)
#'   p <- plot_subnetwork(g, target_rxns = "PFK", order = 1L)
#' }
plot_subnetwork <- function(graph, target_rxns, order = 1L, fluxes = NULL) {
  .check_ggplot2()
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop(
      "Package 'igraph' is required for `plot_subnetwork()`. ",
      "Install it with install.packages('igraph').",
      call. = FALSE
    )
  }
  stopifnot(
    is.character(target_rxns),
    length(target_rxns) >= 1L,
    is.numeric(order),
    length(order) == 1L,
    order >= 0L
  )

  ig <- if (inherits(graph, "igraph")) {
    graph
  } else if (is.list(graph) && !is.null(graph$edges) &&
             !is.null(graph$node_ids)) {
    node_kind <- if (!is.null(graph$projection) &&
                     graph$projection == "metabolite") {
      "Metabolite"
    } else {
      "Reaction"
    }
    v_df <- data.frame(
      name = as.character(graph$node_ids),
      node_type = rep(node_kind, length(graph$node_ids)),
      stringsAsFactors = FALSE
    )
    e_df <- graph$edges
    if (nrow(e_df) == 0L) {
      e_df <- data.frame(
        from = character(0), to = character(0), stringsAsFactors = FALSE
      )
    }
    igraph::graph_from_data_frame(
      d = e_df,
      directed = isTRUE(graph$directed),
      vertices = v_df
    )
  } else {
    stop(
      "`graph` must be an 'igraph' object or output from ",
      "`build_metabolic_graph()`.",
      call. = FALSE
    )
  }

  v_names <- igraph::V(ig)$name
  if (is.null(v_names)) {
    stop("Graph vertices must have names in `V(graph)$name`.", call. = FALSE)
  }

  valid_targets <- intersect(target_rxns, v_names)
  if (length(valid_targets) == 0L) {
    stop("None of `target_rxns` were found in `graph`.", call. = FALSE)
  }

  ego_list <- igraph::make_ego_graph(
    ig,
    order = as.integer(order),
    nodes = valid_targets,
    mode = "all"
  )
  keep_nodes <- unique(unlist(lapply(ego_list, function(g) igraph::V(g)$name)))
  subg <- igraph::induced_subgraph(ig, vids = keep_nodes)
  is_dir <- igraph::is_directed(subg)

  n_v <- igraph::vcount(subg)
  coords <- if (n_v == 1L) {
    matrix(c(0.0, 0.0), nrow = 1L, ncol = 2L)
  } else {
    igraph::layout_with_kk(subg)
  }

  sub_names <- igraph::V(subg)$name
  raw_type <- igraph::vertex_attr(subg, "node_type")
  if (is.null(raw_type)) {
    raw_type <- igraph::vertex_attr(subg, "type")
  }

  node_class <- if (is.logical(raw_type)) {
    ifelse(raw_type, "Reaction", "Metabolite")
  } else if (is.character(raw_type) && length(unique(raw_type)) > 1L) {
    ifelse(
      grepl("^met", raw_type, ignore.case = TRUE),
      "Metabolite",
      "Reaction"
    )
  } else if (is.character(raw_type) && length(raw_type) > 0L &&
             grepl("^met", raw_type[1L], ignore.case = TRUE)) {
    ifelse(sub_names %in% valid_targets, "Target", "Metabolite")
  } else {
    ifelse(sub_names %in% valid_targets, "Target", "Reaction")
  }

  nodes_df <- data.frame(
    name = sub_names,
    x = as.numeric(coords[, 1L]),
    y = as.numeric(coords[, 2L]),
    node_class = factor(
      node_class,
      levels = unique(c("Target", "Reaction", "Metabolite"))
    ),
    stringsAsFactors = FALSE
  )

  e_df <- igraph::as_data_frame(subg, what = "edges")
  has_edges <- nrow(e_df) > 0L

  if (has_edges) {
    m_from <- match(e_df$from, nodes_df$name)
    m_to <- match(e_df$to, nodes_df$name)
    edges_df <- data.frame(
      x = nodes_df$x[m_from],
      y = nodes_df$y[m_from],
      xend = nodes_df$x[m_to],
      yend = nodes_df$y[m_to],
      from = e_df$from,
      to = e_df$to,
      stringsAsFactors = FALSE
    )

    if (!is.null(fluxes)) {
      flx_obj <- .extract_flux_input(fluxes)
      flx_map <- stats::setNames(flx_obj$flux, flx_obj$rxn_id)
      if (!any(sub_names %in% names(flx_map))) {
        warning(
          "No subnetwork vertex names match reaction IDs in `fluxes`.",
          call. = FALSE
        )
      }
      f_from <- flx_map[edges_df$from]
      f_to <- flx_map[edges_df$to]
      f_from[is.na(f_from)] <- 0.0
      f_to[is.na(f_to)] <- 0.0
      edges_df$edge_flux <- ifelse(
        abs(f_from) >= abs(f_to), f_from, f_to
      )
      edges_df$abs_flux <- abs(edges_df$edge_flux)
    }
  }

  .data <- ggplot2::.data
  p <- ggplot2::ggplot()

  if (has_edges) {
    arr_spec <- if (is_dir) {
      ggplot2::arrow(length = ggplot2::unit(0.16, "cm"), type = "closed")
    } else {
      NULL
    }
    if (!is.null(fluxes)) {
      p <- p +
        ggplot2::geom_segment(
          data = edges_df,
          ggplot2::aes(
            x = .data$x, y = .data$y,
            xend = .data$xend, yend = .data$yend,
            linewidth = .data$abs_flux,
            colour = .data$edge_flux
          ),
          alpha = 0.78,
          arrow = arr_spec
        ) +
        ggplot2::scale_linewidth_continuous(
          range = c(0.35, 1.8), name = "|Flux|"
        ) +
        ggplot2::scale_colour_gradient2(
          low = "#2471a3", mid = "grey65", high = "#cb4335",
          midpoint = 0.0, name = "Flux"
        )
    } else {
      p <- p +
        ggplot2::geom_segment(
          data = edges_df,
          ggplot2::aes(
            x = .data$x, y = .data$y,
            xend = .data$xend, yend = .data$yend
          ),
          colour = "grey60", linewidth = 0.45, alpha = 0.75,
          arrow = arr_spec
        )
    }
  }

  fill_vals <- c(
    "Target" = "#d35400",
    "Reaction" = "#2980b9",
    "Metabolite" = "#27ae60"
  )
  shape_vals <- c(
    "Target" = 22,
    "Reaction" = 22,
    "Metabolite" = 21
  )

  p +
    ggplot2::geom_point(
      data = nodes_df,
      ggplot2::aes(
        x = .data$x, y = .data$y,
        fill = .data$node_class, shape = .data$node_class
      ),
      size = 4.2, colour = "grey15", stroke = 0.45
    ) +
    ggplot2::geom_text(
      data = nodes_df,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$name),
      vjust = -1.05, size = 2.9, colour = "grey15"
    ) +
    ggplot2::scale_fill_manual(
      values = fill_vals, name = "Node", drop = TRUE
    ) +
    ggplot2::scale_shape_manual(
      values = shape_vals, name = "Node", drop = TRUE
    ) +
    ggplot2::labs(
      title = "Metabolic Neighborhood Subnetwork",
      subtitle = sprintf(
        "Order-%d neighborhood around %s (%d nodes)",
        as.integer(order), paste(valid_targets, collapse = ", "), n_v
      ),
      x = NULL,
      y = NULL
    ) +
    .theme_cbmr_plot() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}

# Phenotypic envelope and phase-plane plots ----

.parse_overlay_point <- function(pt, arg_name) {
  if (is.data.frame(pt) || is.list(pt)) {
    pt <- unlist(pt, use.names = FALSE)
  }
  if (!is.numeric(pt) || length(pt) != 2L || any(!is.finite(pt))) {
    stop(
      sprintf("`%s` must be a length-2 finite numeric vector c(x, y).",
              arg_name),
      call. = FALSE
    )
  }
  as.numeric(pt)
}

#' Plot a 1D Phenotypic Production Envelope
#'
#' Visualizes the feasible production envelope returned by
#' `production_envelope()` as a shaded ribbon between `min_flux` and `max_flux`
#' with highlighted upper and lower boundaries and optional wild-type / mutant
#' phenotype markers.
#'
#' @param env_df A `data.frame` returned by `production_envelope()` containing
#'   `primary_flux`, `min_flux`, and `max_flux`.
#' @param wt_point Optional length-2 numeric vector `c(primary, target)`
#'   marking a wild-type reference phenotype.
#' @param mut_point Optional length-2 numeric vector
#'   `c(primary_flux, target_flux)` marking a mutant or engineered phenotype.
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   env <- production_envelope(
#'     mod, target_rxn = "EX_ac_e", n_points = 10L, n_threads = 1L
#'   )
#'   p <- plot_production_envelope(env)
#' }
plot_production_envelope <- function(env_df,
                                     wt_point = NULL,
                                     mut_point = NULL) {
  .check_ggplot2()
  req_cols <- c("primary_flux", "min_flux", "max_flux")
  if (!is.data.frame(env_df) || !all(req_cols %in% names(env_df))) {
    stop(
      "`env_df` must be a data.frame with 'primary_flux', 'min_flux', ",
      "and 'max_flux'.",
      call. = FALSE
    )
  }

  df <- data.frame(
    primary_flux = as.numeric(env_df$primary_flux),
    min_flux = as.numeric(env_df$min_flux),
    max_flux = as.numeric(env_df$max_flux),
    stringsAsFactors = FALSE
  )
  keep <- is.finite(df$primary_flux) &
    is.finite(df$min_flux) & is.finite(df$max_flux)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No finite feasible points remain in `env_df`.", call. = FALSE)
  }
  df <- df[order(df$primary_flux), , drop = FALSE]

  prim_lbl <- attr(env_df, "primary_rxn")
  if (is.null(prim_lbl) || !nzchar(prim_lbl)) {
    prim_lbl <- "Primary flux"
  }
  targ_lbl <- attr(env_df, "target_rxn")
  if (is.null(targ_lbl) || !nzchar(targ_lbl)) {
    targ_lbl <- "Target flux"
  }
  coup_lbl <- attr(env_df, "coupling")
  if (is.null(coup_lbl) && "coupling" %in% names(env_df) &&
      nrow(env_df) > 0L) {
    coup_lbl <- as.character(env_df$coupling[[1L]])
  }
  sub_txt <- if (!is.null(coup_lbl) && nzchar(coup_lbl)) {
    sprintf("Feasible target envelope (%s)", gsub("_", " ", coup_lbl))
  } else {
    "Feasible min/max flux envelope"
  }

  is_bio_prim <- isTRUE(attr(env_df, "primary_is_biomass")) ||
    grepl("biomass", prim_lbl, ignore.case = TRUE)
  prim_unit <- if (is_bio_prim) "1/h" else "mmol/gDW/h"

  .data <- ggplot2::.data
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$primary_flux)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$min_flux, ymax = .data$max_flux),
      fill = "#2e86c1", alpha = 0.28
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = .data$max_flux),
      colour = "#1b4f72", linewidth = 0.9
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = .data$min_flux),
      colour = "#1b4f72", linewidth = 0.75, linetype = "dashed"
    ) +
    ggplot2::labs(
      title = sprintf("Production Envelope: %s", targ_lbl),
      subtitle = sub_txt,
      x = sprintf("%s (%s)", prim_lbl, prim_unit),
      y = sprintf("%s (mmol/gDW/h)", targ_lbl)
    ) +
    .theme_cbmr_plot()

  pts_list <- list()
  if (!is.null(wt_point)) {
    wt_xy <- .parse_overlay_point(wt_point, "wt_point")
    pts_list[[length(pts_list) + 1L]] <- data.frame(
      x = wt_xy[[1L]], y = wt_xy[[2L]], phenotype = "Wild-type",
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(mut_point)) {
    mut_xy <- .parse_overlay_point(mut_point, "mut_point")
    pts_list[[length(pts_list) + 1L]] <- data.frame(
      x = mut_xy[[1L]], y = mut_xy[[2L]], phenotype = "Mutant",
      stringsAsFactors = FALSE
    )
  }

  if (length(pts_list) > 0L) {
    pts_df <- do.call(rbind, pts_list)
    pts_df$phenotype <- factor(
      pts_df$phenotype,
      levels = c("Wild-type", "Mutant")
    )
    p <- p +
      ggplot2::geom_point(
        data = pts_df,
        ggplot2::aes(
          x = .data$x, y = .data$y,
          fill = .data$phenotype, shape = .data$phenotype
        ),
        size = 3.6, colour = "grey15", stroke = 0.6,
        inherit.aes = FALSE
      ) +
      ggplot2::scale_fill_manual(
        values = c("Wild-type" = "#27ae60", "Mutant" = "#cb4335"),
        name = "Phenotype", drop = TRUE
      ) +
      ggplot2::scale_shape_manual(
        values = c("Wild-type" = 21, "Mutant" = 24),
        name = "Phenotype", drop = TRUE
      )
  }

  p
}

#' Plot a 2D Phenotypic Phase Plane (PhPP)
#'
#' Renders the 2D objective surface returned by `phenotypic_phase_plane()` as a
#' heatmap over `(rxn1_flux, rxn2_flux)` with optional contour isolines and
#' cross markers over infeasible cells.
#'
#' @param phpp_df A `data.frame` returned by `phenotypic_phase_plane()`
#'   containing `rxn1_flux`, `rxn2_flux`, `obj_val`, and `status`.
#' @param show_contours Logical; overlay contour isolines of `obj_val` when
#'   `TRUE` (default).
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   mod <- read_model(path)
#'   phpp <- phenotypic_phase_plane(
#'     mod,
#'     rxn1 = "EX_glc__D_e",
#'     rxn2 = "EX_o2_e",
#'     rxn1_range = c(-10, 0),
#'     rxn2_range = c(-20, 0),
#'     n_grid = 8L,
#'     n_threads = 1L
#'   )
#'   p <- plot_phase_plane(phpp)
#' }
plot_phase_plane <- function(phpp_df, show_contours = TRUE) {
  .check_ggplot2()
  req_cols <- c("rxn1_flux", "rxn2_flux", "obj_val", "status")
  if (!is.data.frame(phpp_df) || !all(req_cols %in% names(phpp_df))) {
    stop(
      "`phpp_df` must be a data.frame with 'rxn1_flux', 'rxn2_flux', ",
      "'obj_val', and 'status'.",
      call. = FALSE
    )
  }
  if (!is.logical(show_contours) || length(show_contours) != 1L ||
      is.na(show_contours)) {
    stop("`show_contours` must be a single logical value.", call. = FALSE)
  }
  if (nrow(phpp_df) == 0L) {
    stop("`phpp_df` contains no grid cells to plot.", call. = FALSE)
  }

  df <- data.frame(
    rxn1_flux = as.numeric(phpp_df$rxn1_flux),
    rxn2_flux = as.numeric(phpp_df$rxn2_flux),
    obj_val = as.numeric(phpp_df$obj_val),
    status = as.character(phpp_df$status),
    stringsAsFactors = FALSE
  )
  is_feas <- (df$status == "Optimal") & is.finite(df$obj_val)
  df$obj_plot <- ifelse(is_feas, df$obj_val, NA_real_)
  infeas_df <- df[!is_feas, , drop = FALSE]

  rxn1_lbl <- attr(phpp_df, "rxn1")
  if (is.null(rxn1_lbl) || !nzchar(rxn1_lbl)) {
    rxn1_lbl <- "Reaction 1 flux"
  }
  rxn2_lbl <- attr(phpp_df, "rxn2")
  if (is.null(rxn2_lbl) || !nzchar(rxn2_lbl)) {
    rxn2_lbl <- "Reaction 2 flux"
  }

  n_reg <- if ("regime_id" %in% names(phpp_df)) {
    length(unique(phpp_df$regime_id[phpp_df$regime_id > 0L]))
  } else {
    NA_integer_
  }
  sub_txt <- if (is.na(n_reg)) {
    sprintf("Feasible cells: %d / %d", sum(is_feas), nrow(df))
  } else {
    sprintf(
      "Feasible cells: %d / %d | Distinct metabolic regimes: %d",
      sum(is_feas), nrow(df), n_reg
    )
  }

  .data <- ggplot2::.data
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$rxn1_flux, y = .data$rxn2_flux)
  ) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$obj_plot)) +
    ggplot2::scale_fill_viridis_c(
      option = "D",
      na.value = "grey88",
      name = "Objective"
    ) +
    ggplot2::labs(
      title = "Phenotypic Phase Plane (PhPP)",
      subtitle = sub_txt,
      x = sprintf("%s (mmol/gDW/h)", rxn1_lbl),
      y = sprintf("%s (mmol/gDW/h)", rxn2_lbl)
    ) +
    .theme_cbmr_plot()

  feas_vals <- df$obj_plot[is_feas]
  can_contour <- isTRUE(show_contours) &&
    length(feas_vals) >= 4L &&
    length(unique(df$rxn1_flux)) >= 2L &&
    length(unique(df$rxn2_flux)) >= 2L &&
    diff(range(feas_vals)) > 1e-9

  if (can_contour) {
    p <- p +
      ggplot2::geom_contour(
        ggplot2::aes(z = .data$obj_plot),
        colour = "white",
        alpha = 0.75,
        linewidth = 0.45,
        na.rm = TRUE
      )
  }

  if (nrow(infeas_df) > 0L) {
    infeas_df$marker <- "Infeasible"
    p <- p +
      ggplot2::geom_point(
        data = infeas_df,
        ggplot2::aes(
          x = .data$rxn1_flux,
          y = .data$rxn2_flux,
          shape = .data$marker
        ),
        colour = "#7b241c",
        size = 1.6,
        stroke = 0.65,
        inherit.aes = FALSE
      ) +
      ggplot2::scale_shape_manual(
        values = c("Infeasible" = 4),
        name = NULL
      )
  }

  p
}

# Proteome allocation plot (sMOMENT) ----

#' Plot Proteome Allocation from sMOMENT
#'
#' Draws ordered horizontal bars of the percentage of the metabolic proteome
#' budget consumed by the top `top_n` reactions or metabolic subsystems,
#' annotating total pool utilization (`proteome_used / proteome_pool`) in the
#' subtitle.
#'
#' @param smoment_res Result list returned by `run_smoment()`.
#' @param top_n Maximum number of reactions or subsystems to display
#'   (default `15L`).
#' @param by_subsystem Logical; if `TRUE`, aggregates enzyme mass by metabolic
#'   pathway/subsystem instead of individual reactions (default `FALSE`).
#' @return A `ggplot` object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   mod_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
#'   kin_path <- system.file("extdata", "ecoli_kinetics.csv", package = "cbmR")
#'   mod <- read_model(mod_path)
#'   kin <- utils::read.csv(kin_path, stringsAsFactors = FALSE)
#'   res <- run_smoment(mod, kin, p_tot = 0.25, sigma = 0.5)
#'   p <- plot_proteome_allocation(res, top_n = 10L)
#' }
plot_proteome_allocation <- function(smoment_res,
                                     top_n = 15L,
                                     by_subsystem = FALSE) {
  .check_ggplot2()
  if (!is.logical(by_subsystem) || length(by_subsystem) != 1L ||
      is.na(by_subsystem)) {
    stop("`by_subsystem` must be a single logical value.", call. = FALSE)
  }

  diag <- analyze_proteome_allocation(smoment_res, top_n = top_n)
  p_used <- diag$summary$proteome_used
  p_pool <- diag$summary$proteome_pool
  util_pct <- diag$summary$utilization_pct

  if (isTRUE(by_subsystem)) {
    tbl <- diag$subsystems
    if (nrow(tbl) == 0L) {
      stop("No active proteome allocation found to plot.", call. = FALSE)
    }
    n_show <- min(as.integer(top_n), nrow(tbl))
    tbl <- tbl[seq_len(n_show), , drop = FALSE]
    plot_df <- data.frame(
      label = factor(tbl$subsystem, levels = rev(tbl$subsystem)),
      pct = as.numeric(tbl$proteome_pct),
      stringsAsFactors = FALSE
    )
    title_txt <- "Proteome Allocation by Pathway"
  } else {
    tbl <- diag$top_reactions
    if (nrow(tbl) == 0L) {
      stop("No active proteome allocation found to plot.", call. = FALSE)
    }
    plot_df <- data.frame(
      label = factor(tbl$rxn_id, levels = rev(tbl$rxn_id)),
      pct = as.numeric(tbl$proteome_pct),
      stringsAsFactors = FALSE
    )
    title_txt <- "Top Enzyme-Consuming Reactions (sMOMENT)"
  }

  sub_txt <- sprintf(
    "Total enzyme pool used: %.1f%% (%.3f / %.3f g/gDW)",
    util_pct, p_used, p_pool
  )

  max_pct <- max(plot_df$pct, na.rm = TRUE)
  y_lim <- if (is.finite(max_pct) && max_pct > 0.0) max_pct * 1.18 else 1.0

  .data <- ggplot2::.data
  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$label, y = .data$pct)
  ) +
    ggplot2::geom_col(
      fill = "#1f618d",
      colour = "grey20",
      linewidth = 0.25,
      width = 0.72
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f%%", .data$pct)),
      hjust = -0.15,
      size = 3.0,
      colour = "grey15"
    ) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(limits = c(0.0, y_lim)) +
    ggplot2::labs(
      title = title_txt,
      subtitle = sub_txt,
      x = NULL,
      y = "Proteome budget share (%)"
    ) +
    .theme_cbmr_plot()
}
