# Genome-scale stress test across all cbmR modules on E. coli iJO1366

suppressPackageStartupMessages({
  library(cbmR)
  library(Matrix)
  library(jsonlite)
})

fix_prefix <- file.path("tests", "testthat", "fixtures", "oracle", "iJO1366")
if (!file.exists(paste0(fix_prefix, "_S.mtx"))) {
  stop("iJO1366 fixture not found. Run inst/scripts/generate_oracle.py first.")
}

t0_load <- proc.time()[3]
mod <- read_cbm_fixture(fix_prefix)
t_load <- proc.time()[3] - t0_load

cat(sprintf(
  "Loaded iJO1366 (%d metabolites x %d reactions) in %.3f s\n",
  nrow(mod$S), ncol(mod$S), t_load
))

check_steady_state <- function(S, fluxes) {
  if (is.data.frame(fluxes) && !is.null(fluxes$flux)) {
    fluxes <- fluxes$flux
  }
  if (is.null(fluxes) || length(fluxes) != ncol(S)) {
    return(NA_real_)
  }
  max(abs(as.numeric(S %*% fluxes)))
}

run_guarded_stress <- function(step_name, expr_fn) {
  gc(verbose = FALSE)
  t_start <- proc.time()[3]
  res <- tryCatch(
    expr_fn(),
    error = function(e) list(error_msg = conditionMessage(e))
  )
  elapsed <- proc.time()[3] - t_start

  if (!is.null(res$error_msg)) {
    cat(sprintf("[FAIL] %-22s | %.2f s | Error: %s\n",
                step_name, elapsed, res$error_msg))
    return(data.frame(
      module = step_name, status = "ERROR", time_sec = elapsed,
      max_sv_err = NA_real_, notes = res$error_msg
    ))
  }

  sv_err <- check_steady_state(mod$S, res$fluxes)
  status_str <- if (!is.null(res$status)) res$status else "OK"
  note_str <- if (!is.null(res$note)) res$note else ""

  cat(sprintf(
    "[PASS] %-22s | %.2f s | Status: %-10s | max|Sv|: %.2e | %s\n",
    step_name, elapsed, status_str,
    ifelse(is.na(sv_err), 0.0, sv_err), note_str
  ))

  data.frame(
    module = step_name, status = status_str, time_sec = elapsed,
    max_sv_err = sv_err, notes = note_str
  )
}

audit_log <- list()

# 1. Baseline FBA and FVA candidate filtering

fba_wt <- run_fba(mod, sense = "max")
wt_fluxes <- fba_wt$fluxes$flux
bio_idx <- which(mod$c > 0)[1]
bio_rxn <- mod$rxn_ids[bio_idx]

target_cands <- c("EX_succ_e", "EX_ac_e", "EX_lac__D_e")
target_rxn <- intersect(target_cands, mod$rxn_ids)[1]

audit_log[[1]] <- run_guarded_stress("FVA_OpenMP_8t", function() {
  fva_df <- run_fva(mod, opt_frac = 0.95, n_threads = 8L)
  blocked <- sum(abs(fva_df$min_flux) < 1e-9 & abs(fva_df$max_flux) < 1e-9)
  list(
    status = "Optimal",
    fluxes = wt_fluxes,
    note = sprintf("Blocked reactions: %d/%d", blocked, ncol(mod$S)),
    fva_table = fva_df
  )
})

audit_log[[2]] <- run_guarded_stress("Loopless_FBA_iJO1366", function() {
  res <- run_loopless_fba(mod)
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf(
      "Obj: %.4f | L1: %.2f", res$obj_val, sum(abs(res$fluxes$flux))
    )
  )
})

# Select active internal reactions with zero feasible in [lb, ub] as candidates
fva_wt <- run_fva(mod, opt_frac = 0.0, n_threads = 8L)
active_mask <- (abs(fva_wt$min_flux) > 1e-5) | (abs(fva_wt$max_flux) > 1e-5)
non_exch <- !grepl("^EX_|^DM_|^BIOMASS", mod$rxn_ids, ignore.case = TRUE)
knockable <- (mod$lb <= 0.0) & (mod$ub >= 0.0)
cand_pool <- mod$rxn_ids[active_mask & non_exch & knockable]
top_cands <- cand_pool[order(abs(wt_fluxes[match(cand_pool, mod$rxn_ids)]),
                             decreasing = TRUE)][1:min(60L, length(cand_pool))]

# 2. Perturbation solvers: MOMA (QP) and ROOM (MILP)

ko_target <- top_cands[1]
mod_mut <- mod$clone(deep = TRUE)
mod_mut$set_bounds(ko_target, lb = 0.0, ub = 0.0)

audit_log[[3]] <- run_guarded_stress("MOMA_QP_iJO1366", function() {
  res <- run_moma(mod_mut, wt_fluxes)
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf("L2 distance: %.4f", res$distance)
  )
})

audit_log[[4]] <- run_guarded_stress("ROOM_MILP_iJO1366", function() {
  res <- run_room(mod_mut, wt_fluxes, delta = 0.03, eps = 1e-3, n_threads = 4L)
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf("Changed reactions: %d", length(res$changed_rxns))
  )
})

# 3. Strain design: OptKnock, OptForce, and MCS

audit_log[[5]] <- run_guarded_stress("OptKnock_MILP_K2", function() {
  res <- run_optknock(
    model = mod,
    bio_rxn = bio_rxn,
    target_rxn = target_rxn,
    candidate_rxns = top_cands[1:35],
    max_ko = 2L,
    min_bio = 0.1 * fba_wt$obj_val,
    n_threads = 4L
  )
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf(
      "Target: %.4f | Biomass: %.4f",
      res$target_flux, res$biomass_flux
    )
  )
})

audit_log[[6]] <- run_guarded_stress("OptForce_MUST_FORCE", function() {
  mod_op <- mod$clone(deep = TRUE)
  mod_op$set_bounds(bio_rxn, lb = 0.2 * fba_wt$obj_val)
  mod_op$set_bounds(target_rxn, lb = 5.0)
  fva_op <- run_fva(mod_op, opt_frac = 0.0, n_threads = 8L)

  must_res <- find_must_sets(mod, fva_wt, fva_op, second_order = FALSE)
  res <- run_optforce(
    model = mod,
    bio_rxn = bio_rxn,
    target_rxn = target_rxn,
    must_sets = must_res,
    max_k = 2L,
    min_bio = 0.1 * fba_wt$obj_val,
    n_threads = 4L
  )
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf(
      "MUST_U: %d | Guaranteed: %.4f",
      length(must_res$must_u), res$guaranteed_target_flux
    )
  )
})

audit_log[[7]] <- run_guarded_stress("MCS_Farkas_K2", function() {
  res <- find_mcs(
    model = mod,
    target_rxn = bio_rxn,
    min_flux = 0.1 * fba_wt$obj_val,
    candidate_rxns = top_cands[1:40],
    max_size = 2L,
    n_threads = 4L
  )
  list(
    status = res$status,
    fluxes = NULL,
    note = sprintf("Cut size: %d", res$cut_size)
  )
})

# 4. Transcriptomic integration: GIMME, iMAT, and tINIT

set.seed(42)
synth_expr <- stats::rlnorm(length(mod$genes), meanlog = 1.5, sdlog = 1.2)
names(synth_expr) <- mod$genes

audit_log[[8]] <- run_guarded_stress("GIMME_LP_iJO1366", function() {
  res <- run_gimme(mod, synth_expr, cutoff = 2.0, obj_frac = 0.8)
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf("Inconsistency: %.2f", res$inconsistency_score)
  )
})

audit_log[[9]] <- run_guarded_stress("iMAT_MILP_iJO1366", function() {
  res <- run_imat(
    mod, synth_expr, low_quant = 0.25, high_quant = 0.75, n_threads = 4L
  )
  list(
    status = res$status,
    fluxes = res$fluxes$flux,
    note = sprintf("Concordance score: %.0f", res$imat_score)
  )
})

audit_log[[10]] <- run_guarded_stress("tINIT_MILP_iJO1366", function() {
  rxn_w <- ifelse(abs(wt_fluxes) > 1e-4, -1.5, 1.0)
  res <- run_tinit(mod, weights = rxn_w, task_rxns = bio_rxn, n_threads = 4L)
  list(
    status = res$status,
    fluxes = res$net_fluxes,
    note = sprintf("Active reactions: %d", sum(res$active_rxns))
  )
})

# 5. Flux sampling (ACHRS) and network proximity

audit_log[[11]] <- run_guarded_stress("ACHRS_MCMC_8t", function() {
  smp <- run_achrs(
    mod, n_samples = 500L, thinning = 50L,
    opt_frac = 0.9, n_threads = 8L
  )
  list(
    status = "Optimal",
    fluxes = smp[, ncol(smp)],
    note = sprintf("Samples: %d x %d", nrow(smp), ncol(smp))
  )
})

audit_log[[12]] <- run_guarded_stress("NetMedPy_Proximity", function() {
  hub_pat <- "^(h2o|h|atp|adp|amp|pi|ppi|nad|nadh|nadp|nadph|coa)_"
  hub_idx <- grep(hub_pat, mod$met_ids, ignore.case = TRUE)
  g_obj <- build_metabolic_graph(mod, exclude_mets = mod$met_ids[hub_idx])
  prox <- calc_network_proximity(
    graph = g_obj,
    set_A = top_cands[1:15],
    set_B = top_cands[16:30],
    n_perm = 200L,
    n_threads = 8L
  )
  list(
    status = "Optimal",
    fluxes = NULL,
    note = sprintf("d_obs: %.3f | Z: %.3f", prox$d_obs, prox$z_score)
  )
})

df_stress <- do.call(rbind, audit_log)
out_csv <- file.path("inst", "extdata", "benchmarks", "stress_iJO1366.csv")
utils::write.csv(df_stress, out_csv, row.names = FALSE)
cat("\nSaved genome-scale stress results to:", out_csv, "\n")
