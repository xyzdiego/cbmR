# Generate multi-panel benchmark summary figures (PNG and PDF)

suppressPackageStartupMessages({
  library(ggplot2)
  library(utils)
})

if (!requireNamespace("cowplot", quietly = TRUE)) {
  stop("Install the 'cowplot' package to assemble multi-panel figures.")
}

bench_dir <- file.path("inst", "extdata", "benchmarks")
bench_csv <- file.path(bench_dir, "abstract_benchmarks.csv")
eco_csv <- file.path(bench_dir, "ecosystem_benchmarks.csv")
stress_csv <- file.path(bench_dir, "stress_iJO1366.csv")

if (!file.exists(bench_csv) || !file.exists(stress_csv)) {
  stop("Benchmark CSV files not found in ", bench_dir)
}

df_bench <- utils::read.csv(bench_csv, stringsAsFactors = FALSE)
df_stress <- utils::read.csv(stress_csv, stringsAsFactors = FALSE)
has_eco <- file.exists(eco_csv)
df_eco <- if (has_eco) {
  utils::read.csv(eco_csv, stringsAsFactors = FALSE)
} else {
  NULL
}

theme_cbmr <- function() {
  ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = 11.5
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5, size = 9.0, colour = "grey30"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        colour = "grey90", linewidth = 0.35
      ),
      strip.background = ggplot2::element_rect(
        fill = "grey95", colour = "grey70"
      ),
      strip.text = ggplot2::element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8.8)
    )
}

# Panel A: OpenMP scaling of FVA on iJO1366

fva_ijo <- df_bench[
  df_bench$model == "iJO1366" & grepl("^FVA_t", df_bench$task),
]
fva_ijo <- fva_ijo[order(fva_ijo$threads), ]
t1_base <- fva_ijo$cbmr_sec[fva_ijo$threads == 1L][1]
fva_ijo$rel_speedup <- t1_base / fva_ijo$cbmr_sec
fva_ijo$lbl <- sprintf(
  "%.2f s\n(%.1fx vs GLPK)",
  fva_ijo$cbmr_sec, fva_ijo$speedup_vs_py
)
fva_ijo$hjust_val <- ifelse(fva_ijo$threads == 1L, 0.15, 0.5)
fva_ijo$vjust_val <- ifelse(fva_ijo$threads == 2L, -0.65, -0.45)

p_panel_a <- ggplot2::ggplot(
  fva_ijo,
  ggplot2::aes(x = threads, y = rel_speedup)
) +
  ggplot2::geom_abline(
    slope = 1, intercept = 0, linetype = "dashed",
    colour = "grey55", linewidth = 0.6
  ) +
  ggplot2::geom_line(colour = "#1b4f72", linewidth = 1.0) +
  ggplot2::geom_point(colour = "#1b4f72", size = 3.0) +
  ggplot2::geom_text(
    ggplot2::aes(label = lbl, hjust = hjust_val, vjust = vjust_val),
    size = 2.85, colour = "grey15"
  ) +
  ggplot2::scale_x_continuous(
    breaks = fva_ijo$threads, limits = c(0.6, 9.0)
  ) +
  ggplot2::scale_y_continuous(
    breaks = c(1, 2, 4, 6, 8), limits = c(0.6, 8.8)
  ) +
  ggplot2::labs(
    title = "A. OpenMP Parallel Scaling (iJO1366 FVA)",
    subtitle = "Dashed line: ideal linear speedup; labels show wall time",
    x = "OpenMP threads",
    y = "Relative speedup (T1 / Tn)"
  ) +
  theme_cbmr()

# Panel B: 3-ecosystem comparison (cbmR vs COBREXA.jl vs cobrapy GLPK & HiGHS)

core_tasks <- c("FBA", "pFBA", "FVA_t8", "GeneKO_t4", "Loopless_FBA")
engine_labels <- c(
  cbmr_highs = "cbmR (HiGHS)",
  cobrexa_highs = "COBREXA.jl (HiGHS.jl)",
  cobrapy_glpk = "cobrapy (GLPK)",
  cobrapy_highs = "cobrapy (HiGHS)"
)
engine_colors <- c(
  "cbmR (HiGHS)" = "#1f618d",
  "COBREXA.jl (HiGHS.jl)" = "#7d3c98",
  "cobrapy (GLPK)" = "#b03a2e",
  "cobrapy (HiGHS)" = "#d68910"
)

if (has_eco && nrow(df_eco) > 0L) {
  keep_eco <- df_eco$task %in% core_tasks & is.finite(df_eco$median_sec)
  sub_eco <- df_eco[keep_eco, ]
  sub_eco$engine_lbl <- factor(
    unname(engine_labels[sub_eco$engine]),
    levels = unname(engine_labels)
  )
  sub_eco$task_f <- factor(sub_eco$task, levels = core_tasks)
  sub_eco$model_f <- factor(sub_eco$model, levels = c("textbook", "iJO1366"))
  sub_eco$time_ms <- sub_eco$median_sec * 1000.0
  # Anchor log-scale stems below facet minimums so sub-1ms bars rise cleanly
  sub_eco$ymin_base <- ifelse(sub_eco$model == "textbook", 0.3, 3.0)

  p_panel_b <- ggplot2::ggplot(
    sub_eco,
    ggplot2::aes(x = task_f, y = time_ms, colour = engine_lbl)
  ) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = ymin_base, ymax = time_ms),
      position = ggplot2::position_dodge(width = 0.72),
      linewidth = 4.6, alpha = 0.88
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = engine_lbl),
      position = ggplot2::position_dodge(width = 0.72),
      shape = 21, size = 2.4, colour = "grey15", stroke = 0.45
    ) +
    ggplot2::facet_wrap(~ model_f, scales = "free_y") +
    ggplot2::scale_y_log10(
      labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE),
      expand = ggplot2::expansion(mult = c(0.02, 0.08))
    ) +
    ggplot2::scale_colour_manual(values = engine_colors, drop = TRUE) +
    ggplot2::scale_fill_manual(values = engine_colors, drop = TRUE) +
    ggplot2::labs(
      title = "B. Cross-Ecosystem Runtime: cbmR vs. COBREXA.jl vs. cobrapy",
      subtitle = "Post-warmup median runtime in ms (log10; lower is faster)",
      x = NULL,
      y = "Median runtime (ms, log10)"
    ) +
    theme_cbmr() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 22, hjust = 1, size = 8.5)
    )
} else {
  sub_comp <- df_bench[df_bench$task %in% core_tasks[1:4], ]
  df_long <- rbind(
    data.frame(
      model = sub_comp$model,
      task = factor(sub_comp$task, levels = core_tasks[1:4]),
      engine = "cbmR (HiGHS)",
      time_ms = sub_comp$cbmr_sec * 1000.0
    ),
    data.frame(
      model = sub_comp$model,
      task = factor(sub_comp$task, levels = core_tasks[1:4]),
      engine = "cobrapy (GLPK)",
      time_ms = sub_comp$cobrapy_sec * 1000.0
    )
  )
  p_panel_b <- ggplot2::ggplot(
    df_long,
    ggplot2::aes(x = task, y = time_ms, fill = engine)
  ) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.72),
      width = 0.65, colour = "grey20", linewidth = 0.25
    ) +
    ggplot2::facet_wrap(~ model, scales = "free_y") +
    ggplot2::scale_y_log10(
      labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)
    ) +
    ggplot2::scale_fill_manual(values = engine_colors[c(1, 3)]) +
    ggplot2::labs(
      title = "B. Runtime Comparison: cbmR vs. cobrapy",
      subtitle = "Log-scale median runtime in milliseconds (lower is faster)",
      x = "Algorithm",
      y = "Median runtime (ms, log10)"
    ) +
    theme_cbmr()
}

# Panel C: Genome-scale stress profile on iJO1366

df_stress$category <- ifelse(
  grepl("MILP|Farkas|OptForce", df_stress$module),
  "MILP (HiGHS)",
  ifelse(
    grepl("QP", df_stress$module),
    "QP (HiGHS)",
    ifelse(
      grepl("MCMC|Proximity", df_stress$module),
      "MCMC / C++ Graph",
      "LP / OpenMP (HiGHS)"
    )
  )
)

df_stress$module <- factor(
  df_stress$module,
  levels = df_stress$module[order(df_stress$time_sec)]
)

max_sv <- max(df_stress$max_sv_err, na.rm = TRUE)
stress_sub <- sprintf(
  "All %d modules feasible with max |Sv| <= %.1e (60 s MILP cap)",
  nrow(df_stress), max_sv
)

p_panel_c <- ggplot2::ggplot(
  df_stress,
  ggplot2::aes(x = module, y = time_sec, fill = category)
) +
  ggplot2::geom_col(width = 0.68, colour = "grey20", linewidth = 0.25) +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.2f s", time_sec)),
    hjust = -0.15, size = 3.0, colour = "grey15"
  ) +
  ggplot2::coord_flip() +
  ggplot2::scale_y_continuous(
    limits = c(0, max(df_stress$time_sec) * 1.18)
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "LP / OpenMP (HiGHS)" = "#117864",
      "QP (HiGHS)" = "#2874a6",
      "MILP (HiGHS)" = "#7d3c98",
      "MCMC / C++ Graph" = "#ca6f1e"
    )
  ) +
  ggplot2::labs(
    title = "C. Genome-Scale Solver Profile (iJO1366, 2583 Reactions)",
    subtitle = stress_sub,
    x = NULL,
    y = "Wall-clock time (seconds)"
  ) +
  theme_cbmr()

# Combine panels and save

top_row <- cowplot::plot_grid(
  p_panel_a, p_panel_b,
  ncol = 2L, rel_widths = c(0.95, 1.45), align = "h", axis = "tb"
)

full_fig <- cowplot::plot_grid(
  top_row, p_panel_c,
  nrow = 2L, rel_heights = c(1.05, 1.05)
)

out_png <- file.path(bench_dir, "benchmark_summary.png")
out_pdf <- file.path(bench_dir, "benchmark_summary.pdf")

ggplot2::ggsave(
  out_png,
  plot = full_fig,
  device = grDevices::png,
  width = 13.5,
  height = 9.5,
  dpi = 300,
  bg = "white"
)
ggplot2::ggsave(
  out_pdf,
  plot = full_fig,
  device = grDevices::pdf,
  width = 13.5,
  height = 9.5
)

cat("Saved benchmark figures:\n  -", out_png, "\n  -", out_pdf, "\n")
