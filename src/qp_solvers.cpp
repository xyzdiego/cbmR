#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <cmath>

// [[Rcpp::export]]
Rcpp::List cpp_solve_moma(const Eigen::Map<Eigen::SparseMatrix<double>>& S,
                          const std::vector<double>& lb,
                          const std::vector<double>& ub,
                          const std::vector<double>& wt_flux) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(wt_flux.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or wt_flux do not match S.");
  }

  // Exact KKT check: if wt_flux already satisfies lb <= w <= ub and S w = 0,
  // then v* = wt_flux is the unique global minimum (||v - w||^2 = 0, grad = 0).
  const double feas_tol = 1e-8;
  bool wt_in_box = true;
  for (HighsInt j = 0; j < n_col; ++j) {
    if (!std::isfinite(wt_flux[j]) ||
        wt_flux[j] < lb[j] - feas_tol ||
        wt_flux[j] > ub[j] + feas_tol) {
      wt_in_box = false;
      break;
    }
  }
  if (wt_in_box) {
    Eigen::Map<const Eigen::VectorXd> w_vec(wt_flux.data(), n_col);
    const double sv_err = (S * w_vec).lpNorm<Eigen::Infinity>();
    if (sv_err <= feas_tol) {
      CbmSolution sol;
      sol.primal = wt_flux;
      for (HighsInt j = 0; j < n_col; ++j) {
        sol.primal[j] = std::min(ub[j], std::max(lb[j], sol.primal[j]));
      }
      sol.row_duals.assign(n_row, 0.0);
      sol.col_duals.assign(n_col, 0.0);
      sol.status = "Optimal";
      sol.obj_val = 0.0;
      Rcpp::List out = solution_to_list(sol);
      out["distance"] = 0.0;
      return out;
    }
  }

  std::vector<double> col_cost(n_col);
  for (HighsInt j = 0; j < n_col; ++j) {
    col_cost[j] = -2.0 * wt_flux[j];
  }

  HighsModel model;
  model.lp_.num_col_ = n_col;
  model.lp_.num_row_ = n_row;
  model.lp_.sense_ = ObjSense::kMinimize;
  // Keep offset_ = 0 to avoid catastrophic cancellation in HiGHS QP;
  // exact squared L2 distance ||v - wt||^2 is returned below in sol.obj_val.
  model.lp_.offset_ = 0.0;
  model.lp_.col_cost_ = std::move(col_cost);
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

  model.hessian_.dim_ = n_col;
  model.hessian_.format_ = HessianFormat::kTriangular;
  model.hessian_.start_.resize(n_col + 1);
  model.hessian_.index_.resize(n_col);
  model.hessian_.value_.assign(n_col, 2.0);
  for (HighsInt j = 0; j < n_col; ++j) {
    model.hessian_.start_[j] = j;
    model.hessian_.index_[j] = j;
  }
  model.hessian_.start_[n_col] = n_col;

  reset_highs_scheduler();
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass MOMA QP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving MOMA QP.");
  }

  const HighsModelStatus st = highs.getModelStatus();
  CbmSolution sol;
  sol.status = highs.modelStatusToString(st);
  sol.obj_val = NA_REAL;

  double sq_dist = NA_REAL;
  double l2_dist = NA_REAL;
  if (st == HighsModelStatus::kOptimal) {
    const HighsSolution& info = highs.getSolution();
    sol.primal = info.col_value;
    sol.row_duals = info.row_dual;
    sol.col_duals = info.col_dual;
    if (static_cast<HighsInt>(sol.primal.size()) == n_col) {
      sq_dist = 0.0;
      for (HighsInt j = 0; j < n_col; ++j) {
        const double diff = sol.primal[j] - wt_flux[j];
        sq_dist += diff * diff;
      }
      l2_dist = std::sqrt(sq_dist);
    }
    sol.obj_val = sq_dist;
  }

  Rcpp::List out = solution_to_list(sol);
  out["distance"] = l2_dist;
  return out;
}
