#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline void atomic_update_min_ll(std::atomic<double>& target, double val) {
  double cur = target.load(std::memory_order_relaxed);
  while (val < cur &&
         !target.compare_exchange_weak(cur, val, std::memory_order_relaxed)) {
  }
}

inline void atomic_update_max_ll(std::atomic<double>& target, double val) {
  double cur = target.load(std::memory_order_relaxed);
  while (val > cur &&
         !target.compare_exchange_weak(cur, val, std::memory_order_relaxed)) {
  }
}

// Run CycleFreeFlux (Desouki et al. 2015) projection on a feasible flux v_ref:
// keeps non-internal exchanges fixed, preserves objective row if requested,
// clamps internal fluxes toward zero, and minimizes sum_{j in I} |v_j|.
bool run_cycle_free_projection(const Eigen::MappedSparseMatrix<double>& S,
                               const std::vector<double>& lb,
                               const std::vector<double>& ub,
                               const std::vector<double>& c,
                               const std::vector<bool>& is_internal,
                               const std::vector<double>& v_ref,
                               bool enforce_obj,
                               bool maximize,
                               double req_obj,
                               double obj_tol,
                               std::vector<double>& v_out,
                               std::vector<double>& row_duals_out,
                               std::vector<double>& col_duals_out) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  HighsInt n_obj_nz = 0;
  if (enforce_obj) {
    for (HighsInt j = 0; j < n_col; ++j) {
      if (std::abs(c[j]) > 0.0) {
        ++n_obj_nz;
      }
    }
  }
  const bool add_obj = enforce_obj && (n_obj_nz > 0);
  const HighsInt total_rows = n_row + (add_obj ? 1 : 0);

  HighsModel model;
  model.lp_.num_col_ = n_col;
  model.lp_.num_row_ = total_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_.assign(n_col, 0.0);
  model.lp_.col_lower_.resize(n_col);
  model.lp_.col_upper_.resize(n_col);
  model.lp_.row_lower_.assign(total_rows, 0.0);
  model.lp_.row_upper_.assign(total_rows, 0.0);

  if (add_obj) {
    if (maximize) {
      model.lp_.row_lower_[n_row] = req_obj - obj_tol;
      model.lp_.row_upper_[n_row] = kHighsInf;
    } else {
      model.lp_.row_lower_[n_row] = -kHighsInf;
      model.lp_.row_upper_[n_row] = req_obj + obj_tol;
    }
  }

  const double zero_tol = 1e-11;
  for (HighsInt j = 0; j < n_col; ++j) {
    const double vj = std::min(ub[j], std::max(lb[j], v_ref[j]));
    if (!is_internal[j]) {
      model.lp_.col_lower_[j] = vj;
      model.lp_.col_upper_[j] = vj;
      model.lp_.col_cost_[j] = 0.0;
    } else if (vj > zero_tol) {
      const double lo = std::max(0.0, lb[j]);
      model.lp_.col_lower_[j] = lo;
      model.lp_.col_upper_[j] = std::max(lo, vj);
      model.lp_.col_cost_[j] = 1.0;
    } else if (vj < -zero_tol) {
      const double hi = std::min(0.0, ub[j]);
      model.lp_.col_lower_[j] = std::min(hi, vj);
      model.lp_.col_upper_[j] = hi;
      model.lp_.col_cost_[j] = -1.0;
    } else {
      model.lp_.col_lower_[j] = 0.0;
      model.lp_.col_upper_[j] = 0.0;
      model.lp_.col_cost_[j] = 0.0;
    }
  }

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_col;
  model.lp_.a_matrix_.num_row_ = total_rows;

  if (!add_obj) {
    model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);
  } else {
    std::vector<HighsInt>& a_start = model.lp_.a_matrix_.start_;
    std::vector<HighsInt>& a_index = model.lp_.a_matrix_.index_;
    std::vector<double>& a_value = model.lp_.a_matrix_.value_;
    a_start.resize(n_col + 1);
    a_index.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);
    a_value.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);
    for (HighsInt j = 0; j < n_col; ++j) {
      a_start[j] = static_cast<HighsInt>(a_index.size());
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        a_index.push_back(static_cast<HighsInt>(inner_ptr[p]));
        a_value.push_back(val_ptr[p]);
      }
      if (std::abs(c[j]) > 0.0) {
        a_index.push_back(n_row);
        a_value.push_back(c[j]);
      }
    }
    a_start[n_col] = static_cast<HighsInt>(a_index.size());
  }

  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);
  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    return false;
  }
  if (highs.run() == HighsStatus::kError) {
    return false;
  }
  if (highs.getModelStatus() != HighsModelStatus::kOptimal) {
    return false;
  }
  const HighsSolution& info = highs.getSolution();
  if (static_cast<HighsInt>(info.col_value.size()) != n_col) {
    return false;
  }
  v_out = info.col_value;
  if (static_cast<HighsInt>(info.row_dual.size()) >= n_row) {
    row_duals_out.assign(info.row_dual.begin(), info.row_dual.begin() + n_row);
  }
  if (static_cast<HighsInt>(info.col_dual.size()) == n_col) {
    col_duals_out = info.col_dual;
  }
  return true;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List cpp_solve_loopless_fba(const Eigen::MappedSparseMatrix<double>& S,
                                  const std::vector<double>& lb,
                                  const std::vector<double>& ub,
                                  const std::vector<double>& c,
                                  Rcpp::IntegerVector internal_idx,
                                  bool maximize = true,
                                  double tol = 1e-9) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or c do not match S.");
  }

  std::vector<bool> is_internal(n_col, false);
  for (R_xlen_t i = 0; i < internal_idx.size(); ++i) {
    const HighsInt j = static_cast<HighsInt>(internal_idx[i]);
    if (j >= 0 && j < n_col) {
      is_internal[j] = true;
    }
  }

  HighsModel fba_model;
  fba_model.lp_.num_col_ = n_col;
  fba_model.lp_.num_row_ = n_row;
  fba_model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  fba_model.lp_.offset_ = 0.0;
  fba_model.lp_.col_cost_ = c;
  fba_model.lp_.col_lower_ = lb;
  fba_model.lp_.col_upper_ = ub;
  fba_model.lp_.row_lower_.assign(n_row, 0.0);
  fba_model.lp_.row_upper_.assign(n_row, 0.0);
  fba_model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  fba_model.lp_.a_matrix_.num_col_ = n_col;
  fba_model.lp_.a_matrix_.num_row_ = n_row;
  fba_model.lp_.a_matrix_.start_.assign(S.outerIndexPtr(),
                                        S.outerIndexPtr() + n_col + 1);
  fba_model.lp_.a_matrix_.index_.assign(S.innerIndexPtr(),
                                        S.innerIndexPtr() + n_nz);
  fba_model.lp_.a_matrix_.value_.assign(S.valuePtr(), S.valuePtr() + n_nz);

  reset_highs_scheduler();
  Highs h_fba;
  h_fba.setOptionValue("output_flag", false);
  h_fba.setOptionValue("parallel", "off");
  h_fba.setOptionValue("threads", 1);
  if (h_fba.passModel(std::move(fba_model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass FBA model to HiGHS in loopless FBA.");
  }
  if (h_fba.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving base FBA in loopless FBA.");
  }

  CbmSolution sol;
  sol.status = h_fba.modelStatusToString(h_fba.getModelStatus());
  sol.obj_val = NA_REAL;

  if (h_fba.getModelStatus() != HighsModelStatus::kOptimal) {
    Rcpp::List out = solution_to_list(sol);
    out["l1_internal"] = NA_REAL;
    out["fba_l1_internal"] = NA_REAL;
    return out;
  }

  const HighsSolution& fba_info = h_fba.getSolution();
  const double z_opt = h_fba.getObjectiveValue();
  double fba_l1 = 0.0;
  for (HighsInt j = 0; j < n_col; ++j) {
    if (is_internal[j]) {
      fba_l1 += std::abs(fba_info.col_value[j]);
    }
  }

  const double obj_tol = std::max(tol, tol * std::abs(z_opt));
  std::vector<double> cf_flux;
  std::vector<double> cf_rdual;
  std::vector<double> cf_cdual;
  const bool ok = run_cycle_free_projection(
      S, lb, ub, c, is_internal, fba_info.col_value, true, maximize, z_opt,
      obj_tol, cf_flux, cf_rdual, cf_cdual);

  if (!ok) {
    sol.status = "SolveError";
    Rcpp::List out = solution_to_list(sol);
    out["l1_internal"] = NA_REAL;
    out["fba_l1_internal"] = fba_l1;
    return out;
  }

  double cf_obj = 0.0;
  double cf_l1 = 0.0;
  for (HighsInt j = 0; j < n_col; ++j) {
    cf_obj += c[j] * cf_flux[j];
    if (is_internal[j]) {
      cf_l1 += std::abs(cf_flux[j]);
    }
  }

  sol.status = "Optimal";
  sol.obj_val = cf_obj;
  sol.primal = std::move(cf_flux);
  sol.row_duals = std::move(cf_rdual);
  sol.col_duals = std::move(cf_cdual);

  Rcpp::List out = solution_to_list(sol);
  out["l1_internal"] = cf_l1;
  out["fba_l1_internal"] = fba_l1;
  return out;
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_loopless_fva(const Eigen::MappedSparseMatrix<double>& S,
                                  const std::vector<double>& lb,
                                  const std::vector<double>& ub,
                                  const std::vector<double>& c,
                                  Rcpp::IntegerVector internal_idx,
                                  double opt_frac = 1.0,
                                  int n_threads = 1,
                                  bool maximize = true,
                                  double time_limit = 60.0,
                                  double mip_gap = 1e-4) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or c do not match S.");
  }

  std::vector<bool> is_internal(n_col, false);
  std::vector<HighsInt> int_vec;
  int_vec.reserve(internal_idx.size());
  for (R_xlen_t i = 0; i < internal_idx.size(); ++i) {
    const HighsInt j = static_cast<HighsInt>(internal_idx[i]);
    if (j >= 0 && j < n_col && !is_internal[j]) {
      is_internal[j] = true;
      int_vec.push_back(j);
    }
  }

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  HighsInt n_obj_nz = 0;
  for (HighsInt j = 0; j < n_col; ++j) {
    if (std::abs(c[j]) > 0.0) {
      ++n_obj_nz;
    }
  }
  const bool has_obj = (opt_frac > 0.0) && (n_obj_nz > 0);
  double req_obj = 0.0;
  double obj_tol = 1e-9;

  if (has_obj) {
    HighsModel fba_m;
    fba_m.lp_.num_col_ = n_col;
    fba_m.lp_.num_row_ = n_row;
    fba_m.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
    fba_m.lp_.offset_ = 0.0;
    fba_m.lp_.col_cost_ = c;
    fba_m.lp_.col_lower_ = lb;
    fba_m.lp_.col_upper_ = ub;
    fba_m.lp_.row_lower_.assign(n_row, 0.0);
    fba_m.lp_.row_upper_.assign(n_row, 0.0);
    fba_m.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
    fba_m.lp_.a_matrix_.num_col_ = n_col;
    fba_m.lp_.a_matrix_.num_row_ = n_row;
    fba_m.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    fba_m.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    fba_m.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

    Highs h0;
    h0.setOptionValue("output_flag", false);
    h0.setOptionValue("parallel", "off");
    h0.setOptionValue("threads", 1);
    h0.passModel(std::move(fba_m));
    h0.run();
    if (h0.getModelStatus() != HighsModelStatus::kOptimal) {
      Rcpp::stop("Base FBA did not reach optimality for loopless FVA.");
    }
    const double z_opt = h0.getObjectiveValue();
    obj_tol = std::max(1e-9, 1e-9 * std::abs(z_opt));
    req_obj = maximize
        ? (z_opt - (1.0 - opt_frac) * std::abs(z_opt) - obj_tol)
        : (z_opt + (1.0 - opt_frac) * std::abs(z_opt) + obj_tol);
  } else {
    HighsModel feas_m;
    feas_m.lp_.num_col_ = n_col;
    feas_m.lp_.num_row_ = n_row;
    feas_m.lp_.sense_ = ObjSense::kMinimize;
    feas_m.lp_.offset_ = 0.0;
    feas_m.lp_.col_cost_.assign(n_col, 0.0);
    feas_m.lp_.col_lower_ = lb;
    feas_m.lp_.col_upper_ = ub;
    feas_m.lp_.row_lower_.assign(n_row, 0.0);
    feas_m.lp_.row_upper_.assign(n_row, 0.0);
    feas_m.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
    feas_m.lp_.a_matrix_.num_col_ = n_col;
    feas_m.lp_.a_matrix_.num_row_ = n_row;
    feas_m.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    feas_m.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    feas_m.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

    Highs h0;
    h0.setOptionValue("output_flag", false);
    h0.setOptionValue("parallel", "off");
    h0.setOptionValue("threads", 1);
    h0.passModel(std::move(feas_m));
    h0.run();
    if (h0.getModelStatus() != HighsModelStatus::kOptimal) {
      Rcpp::stop("Base stoichiometric model is infeasible for loopless FVA.");
    }
  }

  // Phase 1: identify internal reactions participating in any internal cycle
  // (nonzero flux when all non-internal exchanges are closed).
  HighsModel closed_lp;
  closed_lp.lp_.num_col_ = n_col;
  closed_lp.lp_.num_row_ = n_row;
  closed_lp.lp_.sense_ = ObjSense::kMinimize;
  closed_lp.lp_.offset_ = 0.0;
  closed_lp.lp_.col_cost_.assign(n_col, 0.0);
  closed_lp.lp_.col_lower_.assign(n_col, 0.0);
  closed_lp.lp_.col_upper_.assign(n_col, 0.0);
  for (HighsInt j : int_vec) {
    closed_lp.lp_.col_lower_[j] = (lb[j] < 0.0) ? -1000.0 : 0.0;
    closed_lp.lp_.col_upper_[j] = (ub[j] > 0.0) ? 1000.0 : 0.0;
  }
  closed_lp.lp_.row_lower_.assign(n_row, 0.0);
  closed_lp.lp_.row_upper_.assign(n_row, 0.0);
  closed_lp.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  closed_lp.lp_.a_matrix_.num_col_ = n_col;
  closed_lp.lp_.a_matrix_.num_row_ = n_row;
  closed_lp.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
  closed_lp.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
  closed_lp.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

  std::vector<std::atomic<uint8_t>> in_loop(n_col);
  for (HighsInt j = 0; j < n_col; ++j) {
    in_loop[j].store(0u, std::memory_order_relaxed);
  }
  const int threads = (n_threads > 0) ? n_threads : 1;
  reset_highs_scheduler(true);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs h_cl;
    h_cl.setOptionValue("output_flag", false);
    h_cl.setOptionValue("parallel", "off");
    h_cl.setOptionValue("threads", 1);
    h_cl.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    h_cl.setOptionValue("presolve", "off");
    h_cl.passModel(closed_lp);
    const HighsInt n_int = static_cast<HighsInt>(int_vec.size());
    auto run_cl_safe = [&](ObjSense sense) -> HighsModelStatus {
      h_cl.changeObjectiveSense(sense);
      h_cl.run();
      HighsModelStatus st = h_cl.getModelStatus();
      if (st != HighsModelStatus::kOptimal) {
        h_cl.setOptionValue("simplex_strategy", kSimplexStrategyDual);
        h_cl.setOptionValue("presolve", "on");
        h_cl.run();
        st = h_cl.getModelStatus();
        h_cl.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
        h_cl.setOptionValue("presolve", "off");
      }
      return st;
    };

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (HighsInt idx = 0; idx < n_int; ++idx) {
      const HighsInt j = int_vec[idx];
      if (in_loop[j].load(std::memory_order_relaxed)) {
        continue;
      }
      h_cl.changeColCost(j, 1.0);
      if (closed_lp.lp_.col_upper_[j] > 0.0) {
        if (run_cl_safe(ObjSense::kMaximize) == HighsModelStatus::kOptimal &&
            h_cl.getObjectiveValue() > 1e-7) {
          in_loop[j].store(1u, std::memory_order_relaxed);
          const HighsSolution& s = h_cl.getSolution();
          if (static_cast<HighsInt>(s.col_value.size()) == n_col) {
            for (HighsInt k : int_vec) {
              if (std::abs(s.col_value[k]) > 1e-7) {
                in_loop[k].store(1u, std::memory_order_relaxed);
              }
            }
          }
        }
      }
      if (!in_loop[j].load(std::memory_order_relaxed) &&
          closed_lp.lp_.col_lower_[j] < 0.0) {
        if (run_cl_safe(ObjSense::kMinimize) == HighsModelStatus::kOptimal &&
            h_cl.getObjectiveValue() < -1e-7) {
          in_loop[j].store(1u, std::memory_order_relaxed);
          const HighsSolution& s = h_cl.getSolution();
          if (static_cast<HighsInt>(s.col_value.size()) == n_col) {
            for (HighsInt k : int_vec) {
              if (std::abs(s.col_value[k]) > 1e-7) {
                in_loop[k].store(1u, std::memory_order_relaxed);
              }
            }
          }
        }
      }
      h_cl.changeColCost(j, 0.0);
    }
  }

  std::vector<uint8_t> in_loop_flag(n_col, 0u);
  std::vector<HighsInt> loop_rxns;
  for (HighsInt j = 0; j < n_col; ++j) {
    if (in_loop[j].load(std::memory_order_relaxed)) {
      in_loop_flag[j] = 1u;
      loop_rxns.push_back(j);
    }
  }

  // Phase 2: Standard parallel FVA on base_lp + CycleFreeFlux certification
  // for loop-capable reactions.
  const HighsInt total_rows = n_row + (has_obj ? 1 : 0);
  HighsModel base_lp;
  base_lp.lp_.num_col_ = n_col;
  base_lp.lp_.num_row_ = total_rows;
  base_lp.lp_.sense_ = ObjSense::kMinimize;
  base_lp.lp_.offset_ = 0.0;
  base_lp.lp_.col_cost_.assign(n_col, 0.0);
  base_lp.lp_.col_lower_ = lb;
  base_lp.lp_.col_upper_ = ub;
  base_lp.lp_.row_lower_.assign(total_rows, 0.0);
  base_lp.lp_.row_upper_.assign(total_rows, 0.0);
  if (has_obj) {
    if (maximize) {
      base_lp.lp_.row_lower_[n_row] = req_obj;
      base_lp.lp_.row_upper_[n_row] = kHighsInf;
    } else {
      base_lp.lp_.row_lower_[n_row] = -kHighsInf;
      base_lp.lp_.row_upper_[n_row] = req_obj;
    }
  }
  base_lp.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  base_lp.lp_.a_matrix_.num_col_ = n_col;
  base_lp.lp_.a_matrix_.num_row_ = total_rows;
  if (!has_obj) {
    base_lp.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    base_lp.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    base_lp.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);
  } else {
    std::vector<HighsInt>& a_start = base_lp.lp_.a_matrix_.start_;
    std::vector<HighsInt>& a_index = base_lp.lp_.a_matrix_.index_;
    std::vector<double>& a_value = base_lp.lp_.a_matrix_.value_;
    a_start.resize(n_col + 1);
    a_index.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);
    a_value.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);
    for (HighsInt j = 0; j < n_col; ++j) {
      a_start[j] = static_cast<HighsInt>(a_index.size());
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        a_index.push_back(static_cast<HighsInt>(inner_ptr[p]));
        a_value.push_back(val_ptr[p]);
      }
      if (std::abs(c[j]) > 0.0) {
        a_index.push_back(n_row);
        a_value.push_back(c[j]);
      }
    }
    a_start[n_col] = static_cast<HighsInt>(a_index.size());
  }

  Rcpp::NumericVector min_flux(n_col, NA_REAL);
  Rcpp::NumericVector max_flux(n_col, NA_REAL);
  std::vector<uint8_t> need_milp_min(n_col, 0u);
  std::vector<uint8_t> need_milp_max(n_col, 0u);

  std::vector<std::atomic<double>> known_min(n_col);
  std::vector<std::atomic<double>> known_max(n_col);
  for (HighsInt j = 0; j < n_col; ++j) {
    known_min[j].store(std::numeric_limits<double>::infinity(),
                       std::memory_order_relaxed);
    known_max[j].store(-std::numeric_limits<double>::infinity(),
                       std::memory_order_relaxed);
  }

  reset_highs_scheduler(true);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs h_fva;
    h_fva.setOptionValue("output_flag", false);
    h_fva.setOptionValue("parallel", "off");
    h_fva.setOptionValue("threads", 1);
    h_fva.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    h_fva.passModel(base_lp);
    bool first_solve = true;
    const double prune_tol = 1e-7;
    std::vector<double> cf_v, cf_rd, cf_cd;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (HighsInt j = 0; j < n_col; ++j) {
      h_fva.changeColCost(j, 1.0);
      const bool loop_j = (in_loop_flag[j] != 0u);

      // Minimize v_j
      if (!loop_j && std::isfinite(lb[j]) &&
          known_min[j].load(std::memory_order_relaxed) <= lb[j] + prune_tol) {
        min_flux[j] = lb[j];
      } else {
        h_fva.changeObjectiveSense(ObjSense::kMinimize);
        h_fva.run();
        if (first_solve) {
          h_fva.setOptionValue("presolve", "off");
          first_solve = false;
        }
        HighsModelStatus st = h_fva.getModelStatus();
        if (st != HighsModelStatus::kOptimal) {
          h_fva.setOptionValue("simplex_strategy", kSimplexStrategyDual);
          h_fva.setOptionValue("presolve", "on");
          h_fva.run();
          st = h_fva.getModelStatus();
          h_fva.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
          h_fva.setOptionValue("presolve", "off");
        }
        const HighsSolution& info = h_fva.getSolution();
        if (st == HighsModelStatus::kOptimal &&
            static_cast<HighsInt>(info.col_value.size()) == n_col) {
          min_flux[j] = info.col_value[j];
          for (HighsInt k = 0; k < n_col; ++k) {
            if (!in_loop_flag[k]) {
              const double vk = info.col_value[k];
              if (vk < known_min[k].load(std::memory_order_relaxed)) {
                atomic_update_min_ll(known_min[k], vk);
              }
              if (vk > known_max[k].load(std::memory_order_relaxed)) {
                atomic_update_max_ll(known_max[k], vk);
              }
            }
          }
          if (loop_j && std::abs(info.col_value[j]) > 1e-7) {
            bool cert = run_cycle_free_projection(
                S, lb, ub, c, is_internal, info.col_value, has_obj, maximize,
                req_obj, 0.0, cf_v, cf_rd, cf_cd);
            if (!cert || cf_v[j] > info.col_value[j] + 1e-6) {
              need_milp_min[j] = 1u;
            }
          }
        } else if (st == HighsModelStatus::kUnbounded ||
                   st == HighsModelStatus::kUnboundedOrInfeasible) {
          min_flux[j] = -std::numeric_limits<double>::infinity();
          if (loop_j) {
            need_milp_min[j] = 1u;
          }
        }
      }

      // Maximize v_j
      if (!loop_j && std::isfinite(ub[j]) &&
          known_max[j].load(std::memory_order_relaxed) >= ub[j] - prune_tol) {
        max_flux[j] = ub[j];
      } else {
        h_fva.changeObjectiveSense(ObjSense::kMaximize);
        h_fva.run();
        if (first_solve) {
          h_fva.setOptionValue("presolve", "off");
          first_solve = false;
        }
        HighsModelStatus st = h_fva.getModelStatus();
        if (st != HighsModelStatus::kOptimal) {
          h_fva.setOptionValue("simplex_strategy", kSimplexStrategyDual);
          h_fva.setOptionValue("presolve", "on");
          h_fva.run();
          st = h_fva.getModelStatus();
          h_fva.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
          h_fva.setOptionValue("presolve", "off");
        }
        const HighsSolution& info = h_fva.getSolution();
        if (st == HighsModelStatus::kOptimal &&
            static_cast<HighsInt>(info.col_value.size()) == n_col) {
          max_flux[j] = info.col_value[j];
          for (HighsInt k = 0; k < n_col; ++k) {
            if (!in_loop_flag[k]) {
              const double vk = info.col_value[k];
              if (vk < known_min[k].load(std::memory_order_relaxed)) {
                atomic_update_min_ll(known_min[k], vk);
              }
              if (vk > known_max[k].load(std::memory_order_relaxed)) {
                atomic_update_max_ll(known_max[k], vk);
              }
            }
          }
          if (loop_j && std::abs(info.col_value[j]) > 1e-7) {
            bool cert = run_cycle_free_projection(
                S, lb, ub, c, is_internal, info.col_value, has_obj, maximize,
                req_obj, 0.0, cf_v, cf_rd, cf_cd);
            if (!cert || cf_v[j] < info.col_value[j] - 1e-6) {
              need_milp_max[j] = 1u;
            }
          }
        } else if (st == HighsModelStatus::kUnbounded ||
                   st == HighsModelStatus::kUnboundedOrInfeasible) {
          max_flux[j] = std::numeric_limits<double>::infinity();
          if (loop_j) {
            need_milp_max[j] = 1u;
          }
        }
      }

      h_fva.changeColCost(j, 0.0);
    }
  }

  // Phase 3: Compact loopless MILP (chemical potentials on loop-touched mets,
  // two directional binaries ONLY on reactions in loop_rxns) for uncertified
  // bounds.
  std::vector<std::pair<HighsInt, bool>> milp_jobs;
  for (HighsInt j : loop_rxns) {
    if (need_milp_min[j]) {
      milp_jobs.push_back({j, false});
    }
    if (need_milp_max[j]) {
      milp_jobs.push_back({j, true});
    }
  }

  if (!milp_jobs.empty()) {
    const HighsInt k_l = static_cast<HighsInt>(loop_rxns.size());
    std::vector<HighsInt> rxn_to_l(n_col, -1);
    std::vector<HighsInt> met_to_lm(n_row, -1);
    std::vector<HighsInt> loop_mets;
    double max_col_l1 = 1.0;

    for (HighsInt idx = 0; idx < k_l; ++idx) {
      const HighsInt j = loop_rxns[idx];
      rxn_to_l[j] = idx;
      double col_l1 = 0.0;
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
        if (met_to_lm[i] < 0) {
          met_to_lm[i] = static_cast<HighsInt>(loop_mets.size());
          loop_mets.push_back(i);
        }
        col_l1 += std::abs(val_ptr[p]);
      }
      max_col_l1 = std::max(max_col_l1, col_l1);
    }

    const HighsInt m_l = static_cast<HighsInt>(loop_mets.size());
    const double g_bnd = std::max(200.0, 2.0 * static_cast<double>(k_l));
    const double big_k = g_bnd * max_col_l1 + 10.0;
    const double bnd_cap = 1e4;

    std::vector<double> lb_c(n_col);
    std::vector<double> ub_c(n_col);
    for (HighsInt j = 0; j < n_col; ++j) {
      lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
      ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
    }

    // Columns: [v (n_col) | G (m_l) | z_pos (k_l) | z_neg (k_l)]
    const HighsInt off_v = 0;
    const HighsInt off_g = n_col;
    const HighsInt off_zp = n_col + m_l;
    const HighsInt off_zn = n_col + m_l + k_l;
    const HighsInt m_cols = n_col + m_l + 2 * k_l;

    // Rows: [bal (n_row) | obj | fdir (2*k_l) | gdir (2*k_l) | excl (k_l)]
    const HighsInt r_bal = 0;
    const HighsInt r_obj = n_row;
    const HighsInt r_fdir = total_rows;
    const HighsInt r_gdir = total_rows + 2 * k_l;
    const HighsInt r_excl = total_rows + 4 * k_l;
    const HighsInt m_rows = total_rows + 5 * k_l;

    HighsModel ll_milp;
    ll_milp.lp_.num_col_ = m_cols;
    ll_milp.lp_.num_row_ = m_rows;
    ll_milp.lp_.sense_ = ObjSense::kMinimize;
    ll_milp.lp_.offset_ = 0.0;
    ll_milp.lp_.col_cost_.assign(m_cols, 0.0);
    ll_milp.lp_.col_lower_.resize(m_cols);
    ll_milp.lp_.col_upper_.resize(m_cols);
    ll_milp.lp_.integrality_.assign(m_cols, HighsVarType::kContinuous);

    for (HighsInt j = 0; j < n_col; ++j) {
      ll_milp.lp_.col_lower_[off_v + j] = lb_c[j];
      ll_milp.lp_.col_upper_[off_v + j] = ub_c[j];
    }
    for (HighsInt i = 0; i < m_l; ++i) {
      ll_milp.lp_.col_lower_[off_g + i] = -g_bnd;
      ll_milp.lp_.col_upper_[off_g + i] = g_bnd;
    }
    for (HighsInt idx = 0; idx < k_l; ++idx) {
      const HighsInt j = loop_rxns[idx];
      ll_milp.lp_.col_lower_[off_zp + idx] = 0.0;
      ll_milp.lp_.col_upper_[off_zp + idx] = (ub_c[j] > 0.0) ? 1.0 : 0.0;
      ll_milp.lp_.integrality_[off_zp + idx] = HighsVarType::kInteger;

      ll_milp.lp_.col_lower_[off_zn + idx] = 0.0;
      ll_milp.lp_.col_upper_[off_zn + idx] = (lb_c[j] < 0.0) ? 1.0 : 0.0;
      ll_milp.lp_.integrality_[off_zn + idx] = HighsVarType::kInteger;
    }

    ll_milp.lp_.row_lower_.assign(m_rows, 0.0);
    ll_milp.lp_.row_upper_.assign(m_rows, 0.0);
    if (has_obj) {
      if (maximize) {
        ll_milp.lp_.row_lower_[r_obj] = req_obj;
        ll_milp.lp_.row_upper_[r_obj] = kHighsInf;
      } else {
        ll_milp.lp_.row_lower_[r_obj] = -kHighsInf;
        ll_milp.lp_.row_upper_[r_obj] = req_obj;
      }
    }
    for (HighsInt idx = 0; idx < k_l; ++idx) {
      // v_j - ub_pos * z_pos <= 0; v_j + lb_neg * z_neg >= 0
      ll_milp.lp_.row_lower_[r_fdir + 2 * idx] = -kHighsInf;
      ll_milp.lp_.row_upper_[r_fdir + 2 * idx] = 0.0;
      ll_milp.lp_.row_lower_[r_fdir + 2 * idx + 1] = 0.0;
      ll_milp.lp_.row_upper_[r_fdir + 2 * idx + 1] = kHighsInf;

      // S_j^T G + (K + 1) z_pos <= K; S_j^T G - (K + 1) z_neg >= -K
      ll_milp.lp_.row_lower_[r_gdir + 2 * idx] = -kHighsInf;
      ll_milp.lp_.row_upper_[r_gdir + 2 * idx] = big_k;
      ll_milp.lp_.row_lower_[r_gdir + 2 * idx + 1] = -big_k;
      ll_milp.lp_.row_upper_[r_gdir + 2 * idx + 1] = kHighsInf;

      // z_pos + z_neg <= 1
      ll_milp.lp_.row_lower_[r_excl + idx] = 0.0;
      ll_milp.lp_.row_upper_[r_excl + idx] = 1.0;
    }

    std::vector<std::vector<HighsInt>> g_rows(m_l);
    std::vector<std::vector<double>> g_vals(m_l);
    for (HighsInt idx = 0; idx < k_l; ++idx) {
      const HighsInt j = loop_rxns[idx];
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        const HighsInt lm = met_to_lm[static_cast<HighsInt>(inner_ptr[p])];
        g_rows[lm].push_back(r_gdir + 2 * idx);
        g_vals[lm].push_back(val_ptr[p]);
        g_rows[lm].push_back(r_gdir + 2 * idx + 1);
        g_vals[lm].push_back(val_ptr[p]);
      }
    }

    std::vector<HighsInt>& a_start = ll_milp.lp_.a_matrix_.start_;
    std::vector<HighsInt>& a_index = ll_milp.lp_.a_matrix_.index_;
    std::vector<double>& a_value = ll_milp.lp_.a_matrix_.value_;
    a_start.resize(m_cols + 1);

    for (HighsInt j = 0; j < n_col; ++j) {
      a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
        a_value.push_back(val_ptr[p]);
      }
      if (has_obj && std::abs(c[j]) > 0.0) {
        a_index.push_back(r_obj);
        a_value.push_back(c[j]);
      }
      if (rxn_to_l[j] >= 0) {
        const HighsInt idx = rxn_to_l[j];
        a_index.push_back(r_fdir + 2 * idx);
        a_value.push_back(1.0);
        a_index.push_back(r_fdir + 2 * idx + 1);
        a_value.push_back(1.0);
      }
    }
    for (HighsInt i = 0; i < m_l; ++i) {
      a_start[off_g + i] = static_cast<HighsInt>(a_index.size());
      for (std::size_t p = 0; p < g_rows[i].size(); ++p) {
        a_index.push_back(g_rows[i][p]);
        a_value.push_back(g_vals[i][p]);
      }
    }
    for (HighsInt idx = 0; idx < k_l; ++idx) {
      const HighsInt j = loop_rxns[idx];
      const double ub_pos = std::max(0.0, ub_c[j]);
      a_start[off_zp + idx] = static_cast<HighsInt>(a_index.size());
      if (ub_pos > 0.0) {
        a_index.push_back(r_fdir + 2 * idx);
        a_value.push_back(-ub_pos);
      }
      a_index.push_back(r_gdir + 2 * idx);
      a_value.push_back(big_k + 1.0);
      a_index.push_back(r_excl + idx);
      a_value.push_back(1.0);
    }
    for (HighsInt idx = 0; idx < k_l; ++idx) {
      const HighsInt j = loop_rxns[idx];
      const double lb_neg = std::max(0.0, -lb_c[j]);
      a_start[off_zn + idx] = static_cast<HighsInt>(a_index.size());
      if (lb_neg > 0.0) {
        a_index.push_back(r_fdir + 2 * idx + 1);
        a_value.push_back(lb_neg);
      }
      a_index.push_back(r_gdir + 2 * idx + 1);
      a_value.push_back(-(big_k + 1.0));
      a_index.push_back(r_excl + idx);
      a_value.push_back(1.0);
    }
    a_start[m_cols] = static_cast<HighsInt>(a_index.size());

    ll_milp.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
    ll_milp.lp_.a_matrix_.num_col_ = m_cols;
    ll_milp.lp_.a_matrix_.num_row_ = m_rows;

    reset_highs_scheduler(true);
    const std::size_t n_jobs = milp_jobs.size();
    std::atomic<int> n_milp_failed(0);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      Highs h_mip;
      h_mip.setOptionValue("output_flag", false);
      h_mip.setOptionValue("parallel", "off");
      h_mip.setOptionValue("threads", 1);
      h_mip.setOptionValue("primal_feasibility_tolerance", 1e-8);
      h_mip.setOptionValue("mip_feasibility_tolerance", 1e-7);
      if (time_limit > 0.0) {
        h_mip.setOptionValue("time_limit", time_limit);
      }
      if (mip_gap >= 0.0) {
        h_mip.setOptionValue("mip_rel_gap", mip_gap);
      }
      h_mip.passModel(ll_milp);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (std::size_t q = 0; q < n_jobs; ++q) {
        const HighsInt j = milp_jobs[q].first;
        const bool is_max = milp_jobs[q].second;
        h_mip.changeColCost(j, 1.0);
        h_mip.changeObjectiveSense(is_max ? ObjSense::kMaximize
                                          : ObjSense::kMinimize);
        h_mip.run();
        const HighsModelStatus st = h_mip.getModelStatus();
        const HighsInfo& info = h_mip.getInfo();
        const HighsSolution& sol = h_mip.getSolution();
        if (has_valid_milp_solution(st, info) &&
            static_cast<HighsInt>(sol.col_value.size()) == m_cols) {
          if (is_max) {
            max_flux[j] = sol.col_value[j];
          } else {
            min_flux[j] = sol.col_value[j];
          }
        } else {
          if (is_max) {
            max_flux[j] = NA_REAL;
          } else {
            min_flux[j] = NA_REAL;
          }
          n_milp_failed.fetch_add(1, std::memory_order_relaxed);
        }
        h_mip.changeColCost(j, 0.0);
      }
    }
    return Rcpp::List::create(
        Rcpp::Named("min_flux") = min_flux,
        Rcpp::Named("max_flux") = max_flux,
        Rcpp::Named("in_loop") =
            Rcpp::LogicalVector(in_loop_flag.begin(), in_loop_flag.end()),
        Rcpp::Named("n_milp_solves") = static_cast<int>(milp_jobs.size()),
        Rcpp::Named("n_milp_failed") =
            n_milp_failed.load(std::memory_order_relaxed));
  }

  Rcpp::LogicalVector in_loop_r(n_col, FALSE);
  for (HighsInt j = 0; j < n_col; ++j) {
    in_loop_r[j] = (in_loop_flag[j] != 0u);
  }

  return Rcpp::List::create(
      Rcpp::Named("min_flux") = min_flux,
      Rcpp::Named("max_flux") = max_flux,
      Rcpp::Named("in_loop") = in_loop_r,
      Rcpp::Named("n_milp_solves") = static_cast<int>(milp_jobs.size()),
      Rcpp::Named("n_milp_failed") = 0);
}
