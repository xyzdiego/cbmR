# Core and cross-ecosystem benchmarks:
# cbmR (HiGHS) vs cobrapy (GLPK & HiGHS) vs COBREXA.jl (HiGHS.jl)

suppressPackageStartupMessages({
  library(cbmR)
  library(Matrix)
  library(jsonlite)
})

if (!requireNamespace("bench", quietly = TRUE)) {
  stop("Install the 'bench' package to run the benchmark suite.")
}

fix_dir <- file.path("tests", "testthat", "fixtures", "oracle")
out_dir <- file.path("inst", "extdata", "benchmarks")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

measure_task <- function(expr_fn, n_iter = 5L) {
  # Warmup call before timing
  res_last <- expr_fn()
  gc(verbose = FALSE)
  bm <- bench::mark(
    { res_last <- expr_fn() },
    iterations = n_iter,
    check = FALSE,
    filter_gc = FALSE
  )
  list(
    median_sec = as.numeric(bm$median),
    min_sec = as.numeric(bm$min),
    mem_mb = as.numeric(bm$mem_alloc) / (1024^2),
    result = res_last
  )
}

run_model_suite <- function(model_key, threads_vec = c(1L, 2L, 4L, 8L)) {
  prefix <- file.path(fix_dir, model_key)
  ora_file <- paste0(prefix, "_oracle.json")
  if (!file.exists(ora_file)) {
    warning("Oracle fixture not found for: ", model_key)
    return(NULL)
  }

  mod <- read_cbm_fixture(prefix)
  ora <- jsonlite::fromJSON(ora_file)
  py_t <- ora$timings_sec

  res_list <- list()
  eco_list <- list()

  add_eco <- function(task, threads, m, obj_val = NA_real_) {
    eco_list[[length(eco_list) + 1L]] <<- data.frame(
      engine = "cbmr_highs",
      solver = "HiGHS",
      model = model_key,
      task = task,
      threads = as.integer(threads),
      median_sec = m$median_sec,
      min_sec = m$min_sec,
      obj_val = as.numeric(obj_val),
      stringsAsFactors = FALSE
    )
  }

  # 1. Standard FBA
  n_fba <- if (model_key == "textbook") 20L else 10L
  m_fba <- measure_task(function() run_fba(mod, sense = "max"), n_iter = n_fba)
  fba_obj <- m_fba$result$obj_val
  res_list[[length(res_list) + 1L]] <- data.frame(
    model = model_key,
    task = "FBA",
    threads = 1L,
    cbmr_sec = m_fba$median_sec,
    cobrapy_sec = py_t$fba,
    speedup_vs_py = py_t$fba / m_fba$median_sec,
    r_mem_mb = m_fba$mem_mb,
    stringsAsFactors = FALSE
  )
  add_eco("FBA", 1L, m_fba, fba_obj)

  # 2. Parsimonious FBA (L1 norm)
  n_pfba <- if (model_key == "textbook") 10L else 5L
  m_pfba <- measure_task(function() run_pfba(mod), n_iter = n_pfba)
  pfba_obj <- m_pfba$result$obj_val
  res_list[[length(res_list) + 1L]] <- data.frame(
    model = model_key,
    task = "pFBA",
    threads = 1L,
    cbmr_sec = m_pfba$median_sec,
    cobrapy_sec = py_t$pfba,
    speedup_vs_py = py_t$pfba / m_pfba$median_sec,
    r_mem_mb = m_pfba$mem_mb,
    stringsAsFactors = FALSE
  )
  add_eco("pFBA", 1L, m_pfba, pfba_obj)

  # 3. OpenMP scaling for FVA (100% optimality)
  for (nt in threads_vec) {
    m_fva <- measure_task(
      function() run_fva(mod, opt_frac = 1.0, n_threads = nt),
      n_iter = 3L
    )
    task_name <- paste0("FVA_t", nt)
    res_list[[length(res_list) + 1L]] <- data.frame(
      model = model_key,
      task = task_name,
      threads = nt,
      cbmr_sec = m_fva$median_sec,
      cobrapy_sec = py_t$fva_100,
      speedup_vs_py = py_t$fva_100 / m_fva$median_sec,
      r_mem_mb = m_fva$mem_mb,
      stringsAsFactors = FALSE
    )
    add_eco(task_name, nt, m_fva, fba_obj)
  }

  # 4. Single-gene knockout scans (1 and 4 OpenMP threads)
  for (nt in c(1L, 4L)) {
    m_ko <- measure_task(
      function() simulate_gene_ko(mod, n_threads = nt),
      n_iter = 3L
    )
    task_name <- paste0("GeneKO_t", nt)
    if (nt == 4L) {
      res_list[[length(res_list) + 1L]] <- data.frame(
        model = model_key,
        task = task_name,
        threads = nt,
        cbmr_sec = m_ko$median_sec,
        cobrapy_sec = py_t$single_gene_ko,
        speedup_vs_py = py_t$single_gene_ko / m_ko$median_sec,
        r_mem_mb = m_ko$mem_mb,
        stringsAsFactors = FALSE
      )
    }
    add_eco(task_name, nt, m_ko, fba_obj)
  }

  # 5. CycleFreeFlux Loopless FBA
  n_ll <- if (model_key == "textbook") 5L else 3L
  m_ll <- measure_task(function() run_loopless_fba(mod), n_iter = n_ll)
  ll_obj <- m_ll$result$obj_val
  res_list[[length(res_list) + 1L]] <- data.frame(
    model = model_key,
    task = "Loopless_FBA",
    threads = 1L,
    cbmr_sec = m_ll$median_sec,
    cobrapy_sec = NA_real_,
    speedup_vs_py = NA_real_,
    r_mem_mb = m_ll$mem_mb,
    stringsAsFactors = FALSE
  )
  add_eco("Loopless_FBA", 1L, m_ll, ll_obj)

  # 6. Perturbed MOMA (QP, PFK knockout) and OptKnock (MILP)
  wt_sol <- run_pfba(mod, sense = "max")$fluxes$flux
  mod_ko <- mod$clone(deep = TRUE)
  ko_rxn <- if ("PFK" %in% mod$rxn_ids) {
    "PFK"
  } else {
    mod$rxn_ids[which.max(abs(wt_sol))]
  }
  mod_ko$set_bounds(ko_rxn, lb = 0.0, ub = 0.0)
  m_moma <- measure_task(function() run_moma(mod_ko, wt_sol), n_iter = 5L)
  res_list[[length(res_list) + 1L]] <- data.frame(
    model = model_key,
    task = "MOMA_QP",
    threads = 1L,
    cbmr_sec = m_moma$median_sec,
    cobrapy_sec = NA_real_,
    speedup_vs_py = NA_real_,
    r_mem_mb = m_moma$mem_mb,
    stringsAsFactors = FALSE
  )

  if (model_key == "textbook" && !is.null(ora$optknock_ref$target_rxn)) {
    cands <- c(
      "ALCD2x", "LDH_D", "PFL", "ACKr", "PTAr", "FUM", "SUCDi", "CYTBD"
    )
    cands <- intersect(cands, mod$rxn_ids)
    m_ok <- measure_task(
      function() {
        run_optknock(
          model = mod,
          bio_rxn = ora$optknock_ref$biomass_rxn,
          target_rxn = ora$optknock_ref$target_rxn,
          candidate_rxns = cands,
          max_ko = 2L,
          min_bio = 0.1
        )
      },
      n_iter = 3L
    )
    res_list[[length(res_list) + 1L]] <- data.frame(
      model = model_key,
      task = "OptKnock_MILP",
      threads = 1L,
      cbmr_sec = m_ok$median_sec,
      cobrapy_sec = NA_real_,
      speedup_vs_py = NA_real_,
      r_mem_mb = m_ok$mem_mb,
      stringsAsFactors = FALSE
    )
  }

  list(
    abstract = do.call(rbind, res_list),
    ecosystem = do.call(rbind, eco_list)
  )
}

models_to_run <- c("textbook", "iJO1366")
suite_out <- lapply(models_to_run, run_model_suite)
df_bench <- do.call(rbind, lapply(suite_out, `[[`, "abstract"))
df_cbmr_eco <- do.call(rbind, lapply(suite_out, `[[`, "ecosystem"))

# Merge external cobrapy (GLPK + HiGHS) and COBREXA.jl (HiGHS.jl) runs
eco_parts <- list(df_cbmr_eco)
py_csv <- file.path(out_dir, "benchmark_cobrapy.csv")
jl_csv <- file.path(out_dir, "benchmark_cobrexa.csv")
cols_keep <- c(
  "engine", "solver", "model", "task", "threads",
  "median_sec", "min_sec", "obj_val"
)

if (file.exists(py_csv)) {
  df_py <- utils::read.csv(py_csv, stringsAsFactors = FALSE)
  eco_parts[[length(eco_parts) + 1L]] <- df_py[, cols_keep]

  # Refresh cobrapy_sec in abstract_benchmarks.csv from live GLPK timings
  py_glpk <- df_py[df_py$engine == "cobrapy_glpk", ]
  for (i in seq_len(nrow(df_bench))) {
    mk <- df_bench$model[i]
    tk <- df_bench$task[i]
    # For FVA_t*, compare against single-process cobrapy FVA_t1 unless matching
    lookup_tk <- if (grepl("^FVA_t", tk)) "FVA_t1" else tk
    hit <- py_glpk[py_glpk$model == mk & py_glpk$task == lookup_tk, ]
    if (nrow(hit) == 1L) {
      df_bench$cobrapy_sec[i] <- hit$median_sec
      df_bench$speedup_vs_py[i] <- hit$median_sec / df_bench$cbmr_sec[i]
    }
  }
}

if (file.exists(jl_csv)) {
  df_jl <- utils::read.csv(jl_csv, stringsAsFactors = FALSE)
  eco_parts[[length(eco_parts) + 1L]] <- df_jl[, cols_keep]
}

df_eco <- do.call(rbind, eco_parts)

# Compute speedup of cbmR over each engine on matching (model, task)
cbmr_ref <- df_eco[df_eco$engine == "cbmr_highs", ]
df_eco$speedup_cbmr_over_engine <- NA_real_
for (i in seq_len(nrow(df_eco))) {
  ref_row <- cbmr_ref[
    cbmr_ref$model == df_eco$model[i] & cbmr_ref$task == df_eco$task[i],
  ]
  if (nrow(ref_row) == 1L) {
    df_eco$speedup_cbmr_over_engine[i] <-
      df_eco$median_sec[i] / ref_row$median_sec
  }
}

csv_path <- file.path(out_dir, "abstract_benchmarks.csv")
eco_path <- file.path(out_dir, "ecosystem_benchmarks.csv")
utils::write.csv(df_bench, csv_path, row.names = FALSE)
utils::write.csv(df_eco, eco_path, row.names = FALSE)

cat("\n=== Abstract Benchmarks ===\n")
print(df_bench, digits = 4)
cat("\n=== Cross-Ecosystem Benchmarks (cbmR vs cobrapy vs COBREXA.jl) ===\n")
print(df_eco, digits = 4)
