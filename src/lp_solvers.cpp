#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline void atomic_update_min(std::atomic<double>& target, double val) {
  double cur = target.load(std::memory_order_relaxed);
  while (val < cur &&
         !target.compare_exchange_weak(cur, val, std::memory_order_relaxed)) {
  }
}

inline void atomic_update_max(std::atomic<double>& target, double val) {
  double cur = target.load(std::memory_order_relaxed);
  while (val > cur &&
         !target.compare_exchange_weak(cur, val, std::memory_order_relaxed)) {
  }
}

}  // namespace

CbmSolution solve_highs_lp(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    const std::vector<double>& lb,
                           const std::vector<double>& ub,
                           const std::vector<double>& c,
                           bool maximize) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or c do not match S.");
  }

  HighsModel model;
  model.lp_.num_col_ = n_col;
  model.lp_.num_row_ = n_row;
  model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_ = c;
  model.lp_.col_lower_ = lb;
  model.lp_.col_upper_ = ub;
  model.lp_.row_lower_.assign(n_row, 0.0);
  model.lp_.row_upper_.assign(n_row, 0.0);

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_col;
  model.lp_.a_matrix_.num_row_ = n_row;
  model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
  model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
  model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass LP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving LP.");
  }

  const HighsModelStatus st = highs.getModelStatus();
  CbmSolution sol;
  sol.status = highs.modelStatusToString(st);
  sol.obj_val = NA_REAL;

  if (st == HighsModelStatus::kOptimal) {
    const HighsSolution& info = highs.getSolution();
    sol.obj_val = highs.getObjectiveValue();
    sol.primal = info.col_value;
    sol.row_duals = info.row_dual;
    sol.col_duals = info.col_dual;
  }

  return sol;
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_fba(const Eigen::Map<Eigen::SparseMatrix<double>>& S,
                         const std::vector<double>& lb,
                         const std::vector<double>& ub,
                         const std::vector<double>& c,
                         bool maximize = true) {
  CbmSolution sol = solve_highs_lp(S, lb, ub, c, maximize);
  return solution_to_list(sol);
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_pfba(const Eigen::Map<Eigen::SparseMatrix<double>>& S,
                          const std::vector<double>& lb,
                          const std::vector<double>& ub,
                          const std::vector<double>& c,
                          bool maximize = true,
                          double tol = 1e-9,
                          int l1_n_cols = -1) {
  CbmSolution fba_sol = solve_highs_lp(S, lb, ub, c, maximize);
  if (fba_sol.status != "Optimal") {
    return solution_to_list(fba_sol);
  }

  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt l1_lim =
      (l1_n_cols > 0 && l1_n_cols < n_col) ? l1_n_cols : n_col;
  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  // Split reversible reactions (lb < 0) into non-negative v_fwd and v_rev.
  std::vector<HighsInt> rev_rxns;
  rev_rxns.reserve(n_col);
  for (HighsInt j = 0; j < n_col; ++j) {
    if (lb[j] < 0.0) {
      rev_rxns.push_back(j);
    }
  }

  const HighsInt n_rev = static_cast<HighsInt>(rev_rxns.size());
  const HighsInt total_cols = n_col + n_rev;
  const HighsInt total_rows = n_row + 1;

  HighsModel model;
  model.lp_.num_col_ = total_cols;
  model.lp_.num_row_ = total_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_.assign(total_cols, 0.0);
  for (HighsInt j = 0; j < l1_lim; ++j) {
    model.lp_.col_cost_[j] = 1.0;
  }
  for (HighsInt r = 0; r < n_rev; ++r) {
    if (rev_rxns[r] < l1_lim) {
      model.lp_.col_cost_[n_col + r] = 1.0;
    }
  }
  model.lp_.col_lower_.resize(total_cols);
  model.lp_.col_upper_.resize(total_cols);

  model.lp_.row_lower_.assign(total_rows, 0.0);
  model.lp_.row_upper_.assign(total_rows, 0.0);
  if (maximize) {
    model.lp_.row_lower_[n_row] = fba_sol.obj_val - tol;
    model.lp_.row_upper_[n_row] = kHighsInf;
  } else {
    model.lp_.row_lower_[n_row] = -kHighsInf;
    model.lp_.row_upper_[n_row] = fba_sol.obj_val + tol;
  }

  std::vector<HighsInt>& a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt>& a_index = model.lp_.a_matrix_.index_;
  std::vector<double>& a_value = model.lp_.a_matrix_.value_;

  a_start.resize(total_cols + 1);
  a_index.reserve(static_cast<std::size_t>(S.nonZeros()) * 2 + total_cols);
  a_value.reserve(static_cast<std::size_t>(S.nonZeros()) * 2 + total_cols);

  for (HighsInt j = 0; j < n_col; ++j) {
    a_start[j] = static_cast<HighsInt>(a_index.size());
    if (lb[j] < 0.0) {
      model.lp_.col_lower_[j] = 0.0;
      model.lp_.col_upper_[j] = std::max(0.0, ub[j]);
    } else {
      model.lp_.col_lower_[j] = lb[j];
      model.lp_.col_upper_[j] = ub[j];
    }
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(val_ptr[k]);
    }
    if (std::abs(c[j]) > 0.0) {
      a_index.push_back(n_row);
      a_value.push_back(c[j]);
    }
  }

  for (HighsInt r = 0; r < n_rev; ++r) {
    const HighsInt j = rev_rxns[r];
    const HighsInt col_idx = n_col + r;
    a_start[col_idx] = static_cast<HighsInt>(a_index.size());
    model.lp_.col_lower_[col_idx] = std::max(0.0, -ub[j]);
    model.lp_.col_upper_[col_idx] = std::max(0.0, -lb[j]);
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(-val_ptr[k]);
    }
    if (std::abs(c[j]) > 0.0) {
      a_index.push_back(n_row);
      a_value.push_back(-c[j]);
    }
  }
  a_start[total_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = total_cols;
  model.lp_.a_matrix_.num_row_ = total_rows;

  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);
  highs.setOptionValue("primal_feasibility_tolerance", 1e-9);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass pFBA model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving pFBA.");
  }

  const HighsModelStatus st = highs.getModelStatus();
  CbmSolution sol;
  sol.status = highs.modelStatusToString(st);
  sol.obj_val = NA_REAL;

  if (st == HighsModelStatus::kOptimal) {
    const HighsSolution& info = highs.getSolution();
    sol.obj_val = fba_sol.obj_val;
    if (static_cast<HighsInt>(info.col_value.size()) == total_cols) {
      sol.primal.assign(
          info.col_value.begin(), info.col_value.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.primal[rev_rxns[r]] -= info.col_value[n_col + r];
      }
    }
    if (static_cast<HighsInt>(info.row_dual.size()) >= n_row) {
      sol.row_duals.assign(
          info.row_dual.begin(), info.row_dual.begin() + n_row);
    }
    if (static_cast<HighsInt>(info.col_dual.size()) == total_cols) {
      sol.col_duals.assign(
          info.col_dual.begin(), info.col_dual.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.col_duals[rev_rxns[r]] -= info.col_dual[n_col + r];
      }
    }
  }

  Rcpp::List out = solution_to_list(sol);
  if (st == HighsModelStatus::kOptimal) {
    out["phase1_row_duals"] = fba_sol.row_duals;
    out["phase1_col_duals"] = fba_sol.col_duals;
  } else {
    out["phase1_row_duals"] = std::vector<double>();
    out["phase1_col_duals"] = std::vector<double>();
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::DataFrame cpp_solve_fva(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    const std::vector<double>& lb,
                              const std::vector<double>& ub,
                              const std::vector<double>& c,
                              double opt_frac = 1.0,
                              int n_threads = 1,
                              bool maximize = true) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());
  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  HighsInt n_obj_nz = 0;
  HighsInt single_obj_col = -1;
  for (HighsInt j = 0; j < n_col; ++j) {
    if (std::abs(c[j]) > 0.0) {
      ++n_obj_nz;
      single_obj_col = j;
    }
  }

  const bool apply_opt_constr = (opt_frac > 0.0) && (n_obj_nz > 0);
  double z_opt = 0.0;
  CbmSolution fba_sol;
  if (apply_opt_constr) {
    fba_sol = solve_highs_lp(S, lb, ub, c, maximize);
    if (fba_sol.status != "Optimal") {
      Rcpp::stop(
        "Base FBA model did not reach an optimal solution for FVA."
      );
    }
    z_opt = fba_sol.obj_val;
  } else {
    const std::vector<double> zero_c(n_col, 0.0);
    fba_sol = solve_highs_lp(S, lb, ub, zero_c, true);
    if (fba_sol.status != "Optimal") {
      Rcpp::stop("Base stoichiometric model is infeasible for FVA.");
    }
  }

  HighsModel base_model;
  base_model.lp_.num_col_ = n_col;
  base_model.lp_.sense_ = ObjSense::kMinimize;
  base_model.lp_.offset_ = 0.0;
  base_model.lp_.col_cost_.assign(n_col, 0.0);
  base_model.lp_.col_lower_ = lb;
  base_model.lp_.col_upper_ = ub;
  base_model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  base_model.lp_.a_matrix_.num_col_ = n_col;

  const double tol = std::max(1e-9, 1e-9 * std::abs(z_opt));
  // Handle negative optimal objective values cleanly without inverting bounds.
  const double req_obj = maximize
      ? (z_opt - (1.0 - opt_frac) * std::abs(z_opt))
      : (z_opt + (1.0 - opt_frac) * std::abs(z_opt));

  if (!apply_opt_constr) {
    base_model.lp_.num_row_ = n_row;
    base_model.lp_.row_lower_.assign(n_row, 0.0);
    base_model.lp_.row_upper_.assign(n_row, 0.0);
    base_model.lp_.a_matrix_.num_row_ = n_row;
    base_model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    base_model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    base_model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);
  } else if (n_obj_nz == 1 && c[single_obj_col] > 0.0) {
    if (maximize) {
      const double req_lb = req_obj / c[single_obj_col] - tol;
      base_model.lp_.col_lower_[single_obj_col] =
          std::max(lb[single_obj_col], req_lb);
    } else {
      const double req_ub = req_obj / c[single_obj_col] + tol;
      base_model.lp_.col_upper_[single_obj_col] =
          std::min(ub[single_obj_col], req_ub);
    }
    base_model.lp_.num_row_ = n_row;
    base_model.lp_.row_lower_.assign(n_row, 0.0);
    base_model.lp_.row_upper_.assign(n_row, 0.0);
    base_model.lp_.a_matrix_.num_row_ = n_row;
    base_model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
    base_model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    base_model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);
  } else {
    const HighsInt total_rows = n_row + 1;
    base_model.lp_.num_row_ = total_rows;
    base_model.lp_.row_lower_.assign(total_rows, 0.0);
    base_model.lp_.row_upper_.assign(total_rows, 0.0);
    if (maximize) {
      base_model.lp_.row_lower_[n_row] = req_obj - tol;
      base_model.lp_.row_upper_[n_row] = kHighsInf;
    } else {
      base_model.lp_.row_lower_[n_row] = -kHighsInf;
      base_model.lp_.row_upper_[n_row] = req_obj + tol;
    }
    base_model.lp_.a_matrix_.num_row_ = total_rows;

    std::vector<HighsInt>& a_start = base_model.lp_.a_matrix_.start_;
    std::vector<HighsInt>& a_index = base_model.lp_.a_matrix_.index_;
    std::vector<double>& a_value = base_model.lp_.a_matrix_.value_;
    a_start.resize(n_col + 1);
    a_index.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);
    a_value.reserve(static_cast<std::size_t>(n_nz) + n_obj_nz);

    for (HighsInt j = 0; j < n_col; ++j) {
      a_start[j] = static_cast<HighsInt>(a_index.size());
      for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
        a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
        a_value.push_back(val_ptr[k]);
      }
      if (std::abs(c[j]) > 0.0) {
        a_index.push_back(n_row);
        a_value.push_back(c[j]);
      }
    }
    a_start[n_col] = static_cast<HighsInt>(a_index.size());
  }

  std::vector<double> min_flux(n_col, NA_REAL);
  std::vector<double> max_flux(n_col, NA_REAL);
  const std::vector<double>& eff_lb = base_model.lp_.col_lower_;
  const std::vector<double>& eff_ub = base_model.lp_.col_upper_;
  const double prune_tol = 1e-9;

  std::vector<std::atomic<double>> known_min(n_col);
  std::vector<std::atomic<double>> known_max(n_col);
  const bool has_v_base =
      (static_cast<HighsInt>(fba_sol.primal.size()) == n_col);

  for (HighsInt j = 0; j < n_col; ++j) {
    if (has_v_base) {
      const double v0 = fba_sol.primal[j];
      known_min[j].store(v0, std::memory_order_relaxed);
      known_max[j].store(v0, std::memory_order_relaxed);
    } else {
      known_min[j].store(kHighsInf, std::memory_order_relaxed);
      known_max[j].store(-kHighsInf, std::memory_order_relaxed);
    }
  }

  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;
  reset_highs_scheduler();

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("parallel", "off");
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    highs.setOptionValue("presolve", "on");
    highs.passModel(base_model);

    bool first_solve = true;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (HighsInt j = 0; j < n_col; ++j) {
      const double cur_min = known_min[j].load(std::memory_order_relaxed);
      const double cur_max = known_max[j].load(std::memory_order_relaxed);
      const bool skip_min =
          std::isfinite(eff_lb[j]) && (cur_min <= eff_lb[j] + prune_tol);
      const bool skip_max =
          std::isfinite(eff_ub[j]) && (cur_max >= eff_ub[j] - prune_tol);

      if (skip_min) {
        min_flux[j] = (eff_lb[j] > lb[j])
                          ? std::max(eff_lb[j], std::min(cur_min, eff_ub[j]))
                          : eff_lb[j];
      }
      if (skip_max) {
        max_flux[j] = (eff_ub[j] < ub[j])
                          ? std::min(eff_ub[j], std::max(cur_max, eff_lb[j]))
                          : eff_ub[j];
      }
      if (skip_min && skip_max) {
        continue;
      }

      highs.changeColCost(j, 1.0);

      if (!skip_min) {
        highs.changeObjectiveSense(ObjSense::kMinimize);
        highs.run();
        if (first_solve) {
          highs.setOptionValue("presolve", "off");
          first_solve = false;
        }
        HighsModelStatus st = highs.getModelStatus();
        if (st != HighsModelStatus::kOptimal) {
          highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
          highs.setOptionValue("presolve", "on");
          highs.run();
          st = highs.getModelStatus();
          highs.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
          highs.setOptionValue("presolve", "off");
        }
        const HighsSolution& info = highs.getSolution();
        if (st == HighsModelStatus::kOptimal &&
            static_cast<HighsInt>(info.col_value.size()) == n_col) {
          min_flux[j] = info.col_value[j];
          for (HighsInt k = 0; k < n_col; ++k) {
            const double vk = info.col_value[k];
            if (vk < known_min[k].load(std::memory_order_relaxed)) {
              atomic_update_min(known_min[k], vk);
            }
            if (vk > known_max[k].load(std::memory_order_relaxed)) {
              atomic_update_max(known_max[k], vk);
            }
          }
        } else if (st == HighsModelStatus::kUnbounded ||
                   st == HighsModelStatus::kUnboundedOrInfeasible) {
          min_flux[j] = -std::numeric_limits<double>::infinity();
        } else {
          min_flux[j] = NA_REAL;
        }
      }

      if (!skip_max) {
        const double upd_max = known_max[j].load(std::memory_order_relaxed);
        if (std::isfinite(eff_ub[j]) && upd_max >= eff_ub[j] - prune_tol) {
          max_flux[j] = (eff_ub[j] < ub[j])
                            ? std::min(eff_ub[j], std::max(upd_max, eff_lb[j]))
                            : eff_ub[j];
        } else {
          highs.changeObjectiveSense(ObjSense::kMaximize);
          highs.run();
          if (first_solve) {
            highs.setOptionValue("presolve", "off");
            first_solve = false;
          }
          HighsModelStatus st = highs.getModelStatus();
          if (st != HighsModelStatus::kOptimal) {
            highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
            highs.setOptionValue("presolve", "on");
            highs.run();
            st = highs.getModelStatus();
            highs.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
            highs.setOptionValue("presolve", "off");
          }
          const HighsSolution& info = highs.getSolution();
          if (st == HighsModelStatus::kOptimal &&
              static_cast<HighsInt>(info.col_value.size()) == n_col) {
            max_flux[j] = info.col_value[j];
            for (HighsInt k = 0; k < n_col; ++k) {
              const double vk = info.col_value[k];
              if (vk < known_min[k].load(std::memory_order_relaxed)) {
                atomic_update_min(known_min[k], vk);
              }
              if (vk > known_max[k].load(std::memory_order_relaxed)) {
                atomic_update_max(known_max[k], vk);
              }
            }
          } else if (st == HighsModelStatus::kUnbounded ||
                     st == HighsModelStatus::kUnboundedOrInfeasible) {
            max_flux[j] = std::numeric_limits<double>::infinity();
          } else {
            max_flux[j] = NA_REAL;
          }
        }
      }

      highs.changeColCost(j, 0.0);
    }
  }

  return Rcpp::DataFrame::create(
    Rcpp::Named("min_flux") = min_flux,
    Rcpp::Named("max_flux") = max_flux
  );
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_gimme(const Eigen::Map<Eigen::SparseMatrix<double>>& S,
                           const std::vector<double>& lb,
                           const std::vector<double>& ub,
                           const std::vector<double>& c,
                           Rcpp::NumericVector rxn_expr,
                           double expr_cutoff,
                           double obj_frac = 0.8,
                           bool maximize = true) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());

  if (static_cast<HighsInt>(rxn_expr.size()) != n_col) {
    Rcpp::stop("Length of rxn_expr does not match ncol(S).");
  }

  CbmSolution fba_sol = solve_highs_lp(S, lb, ub, c, maximize);
  if (fba_sol.status != "Optimal") {
    Rcpp::List out = solution_to_list(fba_sol);
    out["inconsistency_score"] = NA_REAL;
    return out;
  }

  const double z_opt = fba_sol.obj_val;
  const double req_obj =
      (obj_frac <= 0.0)
          ? (maximize ? -kHighsInf : kHighsInf)
          : (maximize ? (z_opt - (1.0 - obj_frac) * std::abs(z_opt))
                      : (z_opt + (1.0 - obj_frac) * std::abs(z_opt)));
  const double obj_tol = std::max(1e-9, 1e-7 * std::abs(req_obj));

  std::vector<double> pen(n_col, 0.0);
  std::vector<HighsInt> rev_rxns;
  rev_rxns.reserve(n_col);

  for (HighsInt j = 0; j < n_col; ++j) {
    const double val = rxn_expr[j];
    if (!Rcpp::NumericVector::is_na(val) && std::isfinite(val) &&
        val < expr_cutoff) {
      pen[j] = expr_cutoff - val;
    }
    if (lb[j] < 0.0 && pen[j] > 0.0) {
      rev_rxns.push_back(j);
    }
  }

  const HighsInt n_rev = static_cast<HighsInt>(rev_rxns.size());
  const HighsInt total_cols = n_col + n_rev;
  const bool add_obj_row = (obj_frac > 0.0);
  const HighsInt total_rows = n_row + (add_obj_row ? 1 : 0);

  HighsModel model;
  model.lp_.num_col_ = total_cols;
  model.lp_.num_row_ = total_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_.assign(total_cols, 0.0);
  model.lp_.col_lower_.resize(total_cols);
  model.lp_.col_upper_.resize(total_cols);

  model.lp_.row_lower_.assign(total_rows, 0.0);
  model.lp_.row_upper_.assign(total_rows, 0.0);
  if (add_obj_row) {
    if (maximize) {
      model.lp_.row_lower_[n_row] = req_obj - obj_tol;
      model.lp_.row_upper_[n_row] = kHighsInf;
    } else {
      model.lp_.row_lower_[n_row] = -kHighsInf;
      model.lp_.row_upper_[n_row] = req_obj + obj_tol;
    }
  }

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  std::vector<HighsInt>& a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt>& a_index = model.lp_.a_matrix_.index_;
  std::vector<double>& a_value = model.lp_.a_matrix_.value_;

  a_start.resize(total_cols + 1);
  a_index.reserve(static_cast<std::size_t>(S.nonZeros()) * 2 + total_cols);
  a_value.reserve(static_cast<std::size_t>(S.nonZeros()) * 2 + total_cols);

  for (HighsInt j = 0; j < n_col; ++j) {
    a_start[j] = static_cast<HighsInt>(a_index.size());
    model.lp_.col_cost_[j] = pen[j];
    if (lb[j] < 0.0 && pen[j] > 0.0) {
      model.lp_.col_lower_[j] = 0.0;
      model.lp_.col_upper_[j] = std::max(0.0, ub[j]);
    } else {
      model.lp_.col_lower_[j] = lb[j];
      model.lp_.col_upper_[j] = ub[j];
    }
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(val_ptr[k]);
    }
    if (add_obj_row && std::abs(c[j]) > 0.0) {
      a_index.push_back(n_row);
      a_value.push_back(c[j]);
    }
  }

  for (HighsInt r = 0; r < n_rev; ++r) {
    const HighsInt j = rev_rxns[r];
    const HighsInt col_idx = n_col + r;
    a_start[col_idx] = static_cast<HighsInt>(a_index.size());
    model.lp_.col_cost_[col_idx] = pen[j];
    model.lp_.col_lower_[col_idx] = std::max(0.0, -ub[j]);
    model.lp_.col_upper_[col_idx] = std::max(0.0, -lb[j]);
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(-val_ptr[k]);
    }
    if (add_obj_row && std::abs(c[j]) > 0.0) {
      a_index.push_back(n_row);
      a_value.push_back(-c[j]);
    }
  }
  a_start[total_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = total_cols;
  model.lp_.a_matrix_.num_row_ = total_rows;

  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass GIMME model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving GIMME.");
  }

  const HighsModelStatus st = highs.getModelStatus();
  double inc_score = NA_REAL;

  CbmSolution sol;
  sol.obj_val = NA_REAL;
  sol.status = highs.modelStatusToString(st);

  if (st == HighsModelStatus::kOptimal) {
    const HighsSolution& info = highs.getSolution();
    inc_score = highs.getObjectiveValue();
    sol.obj_val = add_obj_row ? req_obj : 0.0;
    if (static_cast<HighsInt>(info.col_value.size()) == total_cols) {
      sol.primal.assign(
          info.col_value.begin(), info.col_value.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.primal[rev_rxns[r]] -= info.col_value[n_col + r];
      }
      double achieved_obj = 0.0;
      for (HighsInt j = 0; j < n_col; ++j) {
        achieved_obj += c[j] * sol.primal[j];
      }
      sol.obj_val = achieved_obj;
    }
    if (static_cast<HighsInt>(info.row_dual.size()) >= n_row) {
      sol.row_duals.assign(
          info.row_dual.begin(), info.row_dual.begin() + n_row);
    }
    if (static_cast<HighsInt>(info.col_dual.size()) == total_cols) {
      sol.col_duals.assign(
          info.col_dual.begin(), info.col_dual.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.col_duals[rev_rxns[r]] -= info.col_dual[n_col + r];
      }
    }
  }

  Rcpp::List out = solution_to_list(sol);
  out["inconsistency_score"] = inc_score;
  return out;
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_eflux(const Eigen::Map<Eigen::SparseMatrix<double>>& S,
                           const std::vector<double>& lb,
                           const std::vector<double>& ub,
                           const std::vector<double>& c,
                           Rcpp::NumericVector rxn_expr,
                           double max_bound = 1000.0,
                           bool maximize = true) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col ||
      static_cast<HighsInt>(rxn_expr.size()) != n_col) {
    Rcpp::stop("Incompatible input dimensions in E-Flux.");
  }

  double max_expr = 0.0;
  for (HighsInt j = 0; j < n_col; ++j) {
    const double val = rxn_expr[j];
    if (!Rcpp::NumericVector::is_na(val) && std::isfinite(val) &&
        val > max_expr) {
      max_expr = val;
    }
  }
  if (max_expr <= 0.0) {
    max_expr = 1.0;
  }

  std::vector<double> lb_new = lb;
  std::vector<double> ub_new = ub;
  std::vector<double> tie_pen(n_col, 0.0);
  std::vector<HighsInt> rev_rxns;
  rev_rxns.reserve(n_col);

  for (HighsInt j = 0; j < n_col; ++j) {
    const double val = rxn_expr[j];
    if (!Rcpp::NumericVector::is_na(val) && std::isfinite(val)) {
      const double norm_e = std::max(0.0, val / max_expr);
      const double cap = norm_e * max_bound;
      // Tighten bounds without relaxing original physiological limits.
      if (ub[j] > 0.0) {
        ub_new[j] = std::min(ub[j], cap);
      }
      if (lb[j] < 0.0) {
        lb_new[j] = std::max(lb[j], -cap);
      }
      // Keep mandatory physiological floors (e.g., ATPM lb > 0) feasible.
      if (lb_new[j] > ub_new[j]) {
        if (lb[j] > 0.0) {
          ub_new[j] = lb_new[j];
        } else {
          lb_new[j] = ub_new[j];
        }
      }
      if (std::abs(c[j]) == 0.0) {
        tie_pen[j] = 1e-7 * (1.0 - norm_e);
      }
    }
    if (lb_new[j] < 0.0 && tie_pen[j] > 0.0) {
      rev_rxns.push_back(j);
    }
  }

  // Split reversible penalized columns so |v_j| is penalized symmetrically.
  const HighsInt n_rev = static_cast<HighsInt>(rev_rxns.size());
  const HighsInt total_cols = n_col + n_rev;
  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  HighsModel model;
  model.lp_.num_col_ = total_cols;
  model.lp_.num_row_ = n_row;
  model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_.assign(total_cols, 0.0);
  model.lp_.col_lower_.resize(total_cols);
  model.lp_.col_upper_.resize(total_cols);
  model.lp_.row_lower_.assign(n_row, 0.0);
  model.lp_.row_upper_.assign(n_row, 0.0);

  std::vector<HighsInt>& a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt>& a_index = model.lp_.a_matrix_.index_;
  std::vector<double>& a_value = model.lp_.a_matrix_.value_;
  a_start.resize(total_cols + 1);
  a_index.reserve(static_cast<std::size_t>(S.nonZeros()) * 2);
  a_value.reserve(static_cast<std::size_t>(S.nonZeros()) * 2);

  const double pen_sign = maximize ? -1.0 : 1.0;
  for (HighsInt j = 0; j < n_col; ++j) {
    a_start[j] = static_cast<HighsInt>(a_index.size());
    model.lp_.col_cost_[j] = c[j] + pen_sign * tie_pen[j];
    if (lb_new[j] < 0.0 && tie_pen[j] > 0.0) {
      model.lp_.col_lower_[j] = 0.0;
      model.lp_.col_upper_[j] = std::max(0.0, ub_new[j]);
    } else {
      model.lp_.col_lower_[j] = lb_new[j];
      model.lp_.col_upper_[j] = ub_new[j];
    }
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(val_ptr[k]);
    }
  }

  for (HighsInt r = 0; r < n_rev; ++r) {
    const HighsInt j = rev_rxns[r];
    const HighsInt col_idx = n_col + r;
    a_start[col_idx] = static_cast<HighsInt>(a_index.size());
    model.lp_.col_cost_[col_idx] = -c[j] + pen_sign * tie_pen[j];
    model.lp_.col_lower_[col_idx] = std::max(0.0, -ub_new[j]);
    model.lp_.col_upper_[col_idx] = std::max(0.0, -lb_new[j]);
    for (int k = outer_ptr[j]; k < outer_ptr[j + 1]; ++k) {
      a_index.push_back(static_cast<HighsInt>(inner_ptr[k]));
      a_value.push_back(-val_ptr[k]);
    }
  }
  a_start[total_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = total_cols;
  model.lp_.a_matrix_.num_row_ = n_row;

  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass E-Flux model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving E-Flux.");
  }

  const HighsModelStatus st = highs.getModelStatus();
  CbmSolution sol;
  sol.status = highs.modelStatusToString(st);
  sol.obj_val = NA_REAL;

  if (st == HighsModelStatus::kOptimal) {
    const HighsSolution& info = highs.getSolution();
    if (static_cast<HighsInt>(info.col_value.size()) == total_cols) {
      sol.primal.assign(
          info.col_value.begin(), info.col_value.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.primal[rev_rxns[r]] -= info.col_value[n_col + r];
      }
      double true_obj = 0.0;
      for (HighsInt j = 0; j < n_col; ++j) {
        true_obj += c[j] * sol.primal[j];
      }
      sol.obj_val = true_obj;
    }
    if (static_cast<HighsInt>(info.row_dual.size()) >= n_row) {
      sol.row_duals.assign(
          info.row_dual.begin(), info.row_dual.begin() + n_row);
    }
    if (static_cast<HighsInt>(info.col_dual.size()) == total_cols) {
      sol.col_duals.assign(
          info.col_dual.begin(), info.col_dual.begin() + n_col);
      for (HighsInt r = 0; r < n_rev; ++r) {
        sol.col_duals[rev_rxns[r]] -= info.col_dual[n_col + r];
      }
    }
  }

  return solution_to_list(sol);
}
