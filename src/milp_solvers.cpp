#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export]]
Rcpp::List cpp_solve_room(const Eigen::Map<Eigen::SparseMatrix<double>> &S,
                          const std::vector<double> &lb,
                          const std::vector<double> &ub,
                          const std::vector<double> &wt_flux,
                          double delta = 0.03, double eps = 1e-3,
                          double time_limit = 60.0, double mip_gap = 1e-4,
                          int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n ||
      static_cast<HighsInt>(wt_flux.size()) != n) {
    Rcpp::stop("Dimensions of lb, ub, or wt_flux do not match S.");
  }

  const HighsInt off_v = 0;
  const HighsInt off_y = n;
  const HighsInt n_cols = 2 * n;

  const HighsInt r_bal = 0;
  const HighsInt r_up = m;
  const HighsInt r_lo = m + n;
  const HighsInt n_rows = m + 2 * n;

  const double bnd_cap = 1e4;
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  std::vector<double> w_u(n);
  std::vector<double> w_l(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
    const double tol_j = delta * std::abs(wt_flux[j]) + eps;
    w_u[j] = wt_flux[j] + tol_j;
    w_l[j] = wt_flux[j] - tol_j;
  }

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.resize(n_cols);
  model.lp_.col_upper_.resize(n_cols);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];

    model.lp_.col_cost_[off_y + j] = 1.0;
    model.lp_.col_lower_[off_y + j] = 0.0;
    model.lp_.col_upper_[off_y + j] = 1.0;
    model.lp_.integrality_[off_y + j] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.row_lower_[r_up + j] = -kHighsInf;
    model.lp_.row_upper_[r_up + j] = w_u[j];

    model.lp_.row_lower_[r_lo + j] = w_l[j];
    model.lp_.row_upper_[r_lo + j] = kHighsInf;
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    a_index.push_back(r_up + j);
    a_value.push_back(1.0);
    a_index.push_back(r_lo + j);
    a_value.push_back(1.0);
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_y + j] = static_cast<HighsInt>(a_index.size());
    const double d_up = -(ub_c[j] - w_u[j]);
    if (std::abs(d_up) > 0.0) {
      a_index.push_back(r_up + j);
      a_value.push_back(d_up);
    }
    const double d_lo = -(lb_c[j] - w_l[j]);
    if (std::abs(d_lo) > 0.0) {
      a_index.push_back(r_lo + j);
      a_value.push_back(d_lo);
    }
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass ROOM MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving ROOM MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  double room_changes = NA_REAL;
  std::vector<double> fluxes;
  std::vector<int> changed_rxns;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    room_changes = info.objective_function_value;
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    for (HighsInt j = 0; j < n; ++j) {
      if (sol.col_value[off_y + j] > 0.5) {
        changed_rxns.push_back(static_cast<int>(j));
      }
    }
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(Rcpp::Named("status") = status,
                            Rcpp::Named("room_changes") = room_changes,
                            Rcpp::Named("fluxes") = fluxes,
                            Rcpp::Named("changed_rxns") = changed_rxns,
                            Rcpp::Named("mip_gap") = info.mip_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_imat(const Eigen::Map<Eigen::SparseMatrix<double>> &S,
                          const std::vector<double> &lb,
                          const std::vector<double> &ub,
                          Rcpp::IntegerVector rh_idx,
                          Rcpp::IntegerVector rl_idx, double eps = 1.0,
                          double time_limit = 60.0, double mip_gap = 1e-4,
                          int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt n_rh = static_cast<HighsInt>(rh_idx.size());
  const HighsInt n_rl = static_cast<HighsInt>(rl_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }

  const double bnd_cap = 1e4;
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  std::vector<HighsInt> rxn_to_rh(n, -1);
  for (HighsInt i = 0; i < n_rh; ++i) {
    const HighsInt j = static_cast<HighsInt>(rh_idx[i]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in rh_idx is out of range.");
    }
    rxn_to_rh[j] = i;
  }

  std::vector<HighsInt> rxn_to_rl(n, -1);
  for (HighsInt k = 0; k < n_rl; ++k) {
    const HighsInt j = static_cast<HighsInt>(rl_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in rl_idx is out of range.");
    }
    rxn_to_rl[j] = k;
  }

  const HighsInt off_v = 0;
  const HighsInt off_ypos = n;
  const HighsInt off_yneg = n + n_rh;
  const HighsInt off_ylow = n + 2 * n_rh;
  const HighsInt n_cols = n + 2 * n_rh + n_rl;

  const HighsInt r_bal = 0;
  const HighsInt r_rh = m;
  const HighsInt r_rl = m + 3 * n_rh;
  const HighsInt n_rows = m + 3 * n_rh + 2 * n_rl;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMaximize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.resize(n_cols);
  model.lp_.col_upper_.resize(n_cols);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];
  }
  for (HighsInt i = 0; i < n_rh; ++i) {
    const HighsInt j = static_cast<HighsInt>(rh_idx[i]);
    model.lp_.col_cost_[off_ypos + i] = 1.0;
    model.lp_.col_lower_[off_ypos + i] = 0.0;
    model.lp_.col_upper_[off_ypos + i] = (ub_c[j] >= eps) ? 1.0 : 0.0;
    model.lp_.integrality_[off_ypos + i] = HighsVarType::kInteger;

    model.lp_.col_cost_[off_yneg + i] = 1.0;
    model.lp_.col_lower_[off_yneg + i] = 0.0;
    model.lp_.col_upper_[off_yneg + i] = (lb_c[j] <= -eps) ? 1.0 : 0.0;
    model.lp_.integrality_[off_yneg + i] = HighsVarType::kInteger;
  }
  for (HighsInt k = 0; k < n_rl; ++k) {
    model.lp_.col_cost_[off_ylow + k] = 1.0;
    model.lp_.col_lower_[off_ylow + k] = 0.0;
    model.lp_.col_upper_[off_ylow + k] = 1.0;
    model.lp_.integrality_[off_ylow + k] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  for (HighsInt i = 0; i < n_rh; ++i) {
    const HighsInt j = static_cast<HighsInt>(rh_idx[i]);
    model.lp_.row_lower_[r_rh + 3 * i] = lb_c[j];
    model.lp_.row_upper_[r_rh + 3 * i] = kHighsInf;

    model.lp_.row_lower_[r_rh + 3 * i + 1] = -kHighsInf;
    model.lp_.row_upper_[r_rh + 3 * i + 1] = ub_c[j];

    model.lp_.row_lower_[r_rh + 3 * i + 2] = -kHighsInf;
    model.lp_.row_upper_[r_rh + 3 * i + 2] = 1.0;
  }

  for (HighsInt k = 0; k < n_rl; ++k) {
    const HighsInt j = static_cast<HighsInt>(rl_idx[k]);
    model.lp_.row_lower_[r_rl + 2 * k] = lb_c[j];
    model.lp_.row_upper_[r_rl + 2 * k] = kHighsInf;

    model.lp_.row_lower_[r_rl + 2 * k + 1] = -kHighsInf;
    model.lp_.row_upper_[r_rl + 2 * k + 1] = ub_c[j];
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    const HighsInt i_rh = rxn_to_rh[j];
    if (i_rh >= 0) {
      a_index.push_back(r_rh + 3 * i_rh);
      a_value.push_back(1.0);
      a_index.push_back(r_rh + 3 * i_rh + 1);
      a_value.push_back(1.0);
    }
    const HighsInt k_rl = rxn_to_rl[j];
    if (k_rl >= 0) {
      a_index.push_back(r_rl + 2 * k_rl);
      a_value.push_back(1.0);
      a_index.push_back(r_rl + 2 * k_rl + 1);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt i = 0; i < n_rh; ++i) {
    const HighsInt j = static_cast<HighsInt>(rh_idx[i]);
    a_start[off_ypos + i] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_rh + 3 * i);
    a_value.push_back(-(eps - lb_c[j]));
    a_index.push_back(r_rh + 3 * i + 2);
    a_value.push_back(1.0);
  }

  for (HighsInt i = 0; i < n_rh; ++i) {
    const HighsInt j = static_cast<HighsInt>(rh_idx[i]);
    a_start[off_yneg + i] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_rh + 3 * i + 1);
    a_value.push_back(ub_c[j] + eps);
    a_index.push_back(r_rh + 3 * i + 2);
    a_value.push_back(1.0);
  }

  for (HighsInt k = 0; k < n_rl; ++k) {
    const HighsInt j = static_cast<HighsInt>(rl_idx[k]);
    a_start[off_ylow + k] = static_cast<HighsInt>(a_index.size());
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_rl + 2 * k);
      a_value.push_back(lb_c[j]);
    }
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_rl + 2 * k + 1);
      a_value.push_back(ub_c[j]);
    }
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass iMAT MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving iMAT MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  double imat_score = NA_REAL;
  std::vector<double> fluxes;
  std::vector<int> states;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    imat_score = info.objective_function_value;
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    states.resize(n);
    for (HighsInt j = 0; j < n; ++j) {
      const HighsInt i_rh = rxn_to_rh[j];
      const HighsInt k_rl = rxn_to_rl[j];
      if (i_rh >= 0) {
        const bool active_rh =
            (sol.col_value[off_ypos + i_rh] > 0.5) ||
            (sol.col_value[off_yneg + i_rh] > 0.5);
        states[j] = active_rh ? 1 : 0;
      } else if (k_rl >= 0) {
        const bool inactive_rl = (sol.col_value[off_ylow + k_rl] > 0.5);
        states[j] = inactive_rl ? 0 : ((std::abs(fluxes[j]) > 1e-7) ? 1 : 0);
      } else {
        states[j] = (std::abs(fluxes[j]) > 1e-7) ? 1 : 0;
      }
    }
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(
      Rcpp::Named("status") = status, Rcpp::Named("imat_score") = imat_score,
      Rcpp::Named("fluxes") = fluxes, Rcpp::Named("states") = states,
      Rcpp::Named("mip_gap") = info.mip_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_tinit(const Eigen::Map<Eigen::SparseMatrix<double>> &S,
                           const std::vector<double> &lb,
                           const std::vector<double> &ub,
                           Rcpp::NumericVector weights,
                           Rcpp::IntegerVector task_rxn_idx, double eps = 1e-3,
                           double big_m = 1000.0, double time_limit = 60.0,
                           double mip_gap = 1e-4, int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n ||
      static_cast<HighsInt>(weights.size()) != n) {
    Rcpp::stop("Dimensions of lb, ub, or weights do not match S.");
  }

  std::vector<bool> is_task(n, false);
  const HighsInt n_tasks = static_cast<HighsInt>(task_rxn_idx.size());
  for (HighsInt t = 0; t < n_tasks; ++t) {
    const HighsInt j = static_cast<HighsInt>(task_rxn_idx[t]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in task_rxn_idx is out of range.");
    }
    is_task[j] = true;
  }

  std::vector<double> ub_f_vec(n, 0.0);
  std::vector<double> ub_r_vec(n, 0.0);
  std::vector<double> lb_f_vec(n, 0.0);
  std::vector<double> lb_r_vec(n, 0.0);

  for (HighsInt j = 0; j < n; ++j) {
    const double lbc = finite_milp_lb(lb[j], big_m);
    const double ubc = finite_milp_ub(ub[j], big_m);
    lb_f_vec[j] = std::max(0.0, lbc);
    lb_r_vec[j] = std::max(0.0, -ubc);
    ub_f_vec[j] = std::max(lb_f_vec[j], std::min(big_m, std::max(0.0, ubc)));
    ub_r_vec[j] = std::max(lb_r_vec[j], std::min(big_m, std::max(0.0, -lbc)));
  }

  // Partition into rewarded/task reactions (lower activation threshold) vs
  // penalized reactions (upper activation bound) to keep essential trace-flux
  // reactions (< eps) feasible while preventing reversible futile splitting.
  std::vector<HighsInt> rxn_to_act(n, -1);
  std::vector<HighsInt> rxn_to_pen(n, -1);
  std::vector<HighsInt> rxn_to_rev_act(n, -1);
  std::vector<HighsInt> act_rxns;
  std::vector<HighsInt> pen_rxns;
  std::vector<HighsInt> rev_act_rxns;
  act_rxns.reserve(n);
  pen_rxns.reserve(n);
  for (HighsInt j = 0; j < n; ++j) {
    if (weights[j] < 0.0 || is_task[j]) {
      rxn_to_act[j] = static_cast<HighsInt>(act_rxns.size());
      act_rxns.push_back(j);
      if (ub_f_vec[j] > 0.0 && ub_r_vec[j] > 0.0) {
        rxn_to_rev_act[j] = static_cast<HighsInt>(rev_act_rxns.size());
        rev_act_rxns.push_back(j);
      }
    } else {
      rxn_to_pen[j] = static_cast<HighsInt>(pen_rxns.size());
      pen_rxns.push_back(j);
    }
  }
  const HighsInt n_act = static_cast<HighsInt>(act_rxns.size());
  const HighsInt n_pen = static_cast<HighsInt>(pen_rxns.size());
  const HighsInt n_rev_act = static_cast<HighsInt>(rev_act_rxns.size());

  const HighsInt off_vf = 0;
  const HighsInt off_vr = n;
  const HighsInt off_yf = 2 * n;
  const HighsInt off_yr = 3 * n;
  const HighsInt off_d = 4 * n;
  const HighsInt n_cols = 4 * n + n_rev_act;

  const HighsInt r_bal = 0;
  const HighsInt r_dir = m;
  const HighsInt r_pen = m + n;
  const HighsInt r_lo = m + n + 2 * n_pen;
  const HighsInt r_rev = m + n + 2 * n_pen + 2 * n_act;
  const HighsInt n_rows = m + n + 2 * n_pen + 2 * n_act + 2 * n_rev_act;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.assign(n_cols, 0.0);
  model.lp_.col_upper_.assign(n_cols, 0.0);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_vf + j] = lb_f_vec[j];
    model.lp_.col_upper_[off_vf + j] = ub_f_vec[j];
    model.lp_.col_lower_[off_vr + j] = lb_r_vec[j];
    model.lp_.col_upper_[off_vr + j] = ub_r_vec[j];

    const bool act_j = (rxn_to_act[j] >= 0);
    model.lp_.col_cost_[off_yf + j] = weights[j];
    model.lp_.col_upper_[off_yf + j] =
        (act_j ? (ub_f_vec[j] >= eps) : (ub_f_vec[j] > 0.0)) ? 1.0 : 0.0;
    model.lp_.integrality_[off_yf + j] = HighsVarType::kInteger;

    model.lp_.col_cost_[off_yr + j] = weights[j];
    model.lp_.col_upper_[off_yr + j] =
        (act_j ? (ub_r_vec[j] >= eps) : (ub_r_vec[j] > 0.0)) ? 1.0 : 0.0;
    model.lp_.integrality_[off_yr + j] = HighsVarType::kInteger;
  }
  for (HighsInt r = 0; r < n_rev_act; ++r) {
    model.lp_.col_lower_[off_d + r] = 0.0;
    model.lp_.col_upper_[off_d + r] = 1.0;
    model.lp_.integrality_[off_d + r] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.row_lower_[r_dir + j] = is_task[j] ? 1.0 : 0.0;
    model.lp_.row_upper_[r_dir + j] = 1.0;
  }
  for (HighsInt p = 0; p < n_pen; ++p) {
    model.lp_.row_lower_[r_pen + 2 * p] = -kHighsInf;
    model.lp_.row_upper_[r_pen + 2 * p] = 0.0;
    model.lp_.row_lower_[r_pen + 2 * p + 1] = -kHighsInf;
    model.lp_.row_upper_[r_pen + 2 * p + 1] = 0.0;
  }
  for (HighsInt a = 0; a < n_act; ++a) {
    model.lp_.row_lower_[r_lo + 2 * a] = 0.0;
    model.lp_.row_upper_[r_lo + 2 * a] = kHighsInf;
    model.lp_.row_lower_[r_lo + 2 * a + 1] = 0.0;
    model.lp_.row_upper_[r_lo + 2 * a + 1] = kHighsInf;
  }
  for (HighsInt r = 0; r < n_rev_act; ++r) {
    const HighsInt j = rev_act_rxns[r];
    model.lp_.row_lower_[r_rev + 2 * r] = -kHighsInf;
    model.lp_.row_upper_[r_rev + 2 * r] = 0.0;
    model.lp_.row_lower_[r_rev + 2 * r + 1] = -kHighsInf;
    model.lp_.row_upper_[r_rev + 2 * r + 1] = ub_r_vec[j];
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_vf + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    if (rxn_to_pen[j] >= 0) {
      a_index.push_back(r_pen + 2 * rxn_to_pen[j]);
      a_value.push_back(1.0);
    }
    if (rxn_to_act[j] >= 0) {
      a_index.push_back(r_lo + 2 * rxn_to_act[j]);
      a_value.push_back(1.0);
    }
    if (rxn_to_rev_act[j] >= 0) {
      a_index.push_back(r_rev + 2 * rxn_to_rev_act[j]);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_vr + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(-val_ptr[p]);
    }
    if (rxn_to_pen[j] >= 0) {
      a_index.push_back(r_pen + 2 * rxn_to_pen[j] + 1);
      a_value.push_back(1.0);
    }
    if (rxn_to_act[j] >= 0) {
      a_index.push_back(r_lo + 2 * rxn_to_act[j] + 1);
      a_value.push_back(1.0);
    }
    if (rxn_to_rev_act[j] >= 0) {
      a_index.push_back(r_rev + 2 * rxn_to_rev_act[j] + 1);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_yf + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dir + j);
    a_value.push_back(1.0);
    if (rxn_to_pen[j] >= 0 && ub_f_vec[j] > 0.0) {
      a_index.push_back(r_pen + 2 * rxn_to_pen[j]);
      a_value.push_back(-ub_f_vec[j]);
    }
    if (rxn_to_act[j] >= 0) {
      a_index.push_back(r_lo + 2 * rxn_to_act[j]);
      a_value.push_back(-eps);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_yr + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dir + j);
    a_value.push_back(1.0);
    if (rxn_to_pen[j] >= 0 && ub_r_vec[j] > 0.0) {
      a_index.push_back(r_pen + 2 * rxn_to_pen[j] + 1);
      a_value.push_back(-ub_r_vec[j]);
    }
    if (rxn_to_act[j] >= 0) {
      a_index.push_back(r_lo + 2 * rxn_to_act[j] + 1);
      a_value.push_back(-eps);
    }
  }

  for (HighsInt r = 0; r < n_rev_act; ++r) {
    const HighsInt j = rev_act_rxns[r];
    a_start[off_d + r] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_rev + 2 * r);
    a_value.push_back(-ub_f_vec[j]);
    a_index.push_back(r_rev + 2 * r + 1);
    a_value.push_back(ub_r_vec[j]);
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass tINIT MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving tINIT MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  double tinit_obj = NA_REAL;
  std::vector<double> net_fluxes;
  Rcpp::LogicalVector active_rxns;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    tinit_obj = info.objective_function_value;
    net_fluxes.resize(n, 0.0);
    active_rxns = Rcpp::LogicalVector(n, FALSE);
    for (HighsInt j = 0; j < n; ++j) {
      net_fluxes[j] = sol.col_value[off_vf + j] - sol.col_value[off_vr + j];
      const double y_sum =
          sol.col_value[off_yf + j] + sol.col_value[off_yr + j];
      active_rxns[j] = (y_sum > 0.5) || (std::abs(net_fluxes[j]) > 1e-7);
    }
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(Rcpp::Named("status") = status,
                            Rcpp::Named("tinit_obj") = tinit_obj,
                            Rcpp::Named("net_fluxes") = net_fluxes,
                            Rcpp::Named("active_rxns") = active_rxns,
                            Rcpp::Named("mip_gap") = info.mip_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_optknock(
    const Eigen::Map<Eigen::SparseMatrix<double>> &S,
    const std::vector<double> &lb,
                              const std::vector<double> &ub, int bio_idx,
                              int target_idx, Rcpp::IntegerVector cand_idx,
                              int max_ko, double min_bio, double big_m = 1000.0,
                              double time_limit = 60.0, double mip_gap = 1e-4,
                              int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt k_c = static_cast<HighsInt>(cand_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }
  if (bio_idx < 0 || bio_idx >= n || target_idx < 0 || target_idx >= n) {
    Rcpp::stop("bio_idx or target_idx is out of range.");
  }

  const double bnd_cap = std::max(1e4, big_m);
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  std::vector<HighsInt> rxn_to_cand(n, -1);
  for (HighsInt k = 0; k < k_c; ++k) {
    const HighsInt j = static_cast<HighsInt>(cand_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in cand_idx is out of range.");
    }
    if (lb_c[j] > 0.0 || ub_c[j] < 0.0) {
      Rcpp::stop("OptKnock candidate reactions must allow zero flux.");
    }
    if (rxn_to_cand[j] != -1) {
      Rcpp::stop("Duplicate reaction index in cand_idx.");
    }
    rxn_to_cand[j] = k;
  }

  const HighsInt off_v = 0;
  const HighsInt off_lam = n;
  const HighsInt off_mu_ub = n + m;
  const HighsInt off_mu_lb = 2 * n + m;
  const HighsInt off_w = 3 * n + m;
  const HighsInt off_y = 3 * n + m + k_c;
  const HighsInt n_cols = 3 * n + m + 2 * k_c;

  const HighsInt r_bal = 0;
  const HighsInt r_bio = m;
  const HighsInt r_pko = m + 1;
  const HighsInt r_dual = m + 1 + 2 * k_c;
  const HighsInt r_bigm = m + 1 + 2 * k_c + n;
  const HighsInt r_sd = m + 1 + 4 * k_c + n;
  const HighsInt r_bgt = m + 2 + 4 * k_c + n;
  const HighsInt n_rows = m + n + 4 * k_c + 3;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMaximize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_cost_[off_v + target_idx] = 1.0;

  model.lp_.col_lower_.resize(n_cols);
  model.lp_.col_upper_.resize(n_cols);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];
    model.lp_.col_lower_[off_mu_ub + j] = 0.0;
    model.lp_.col_upper_[off_mu_ub + j] = kHighsInf;
    model.lp_.col_lower_[off_mu_lb + j] = 0.0;
    model.lp_.col_upper_[off_mu_lb + j] = kHighsInf;
  }
  for (HighsInt i = 0; i < m; ++i) {
    model.lp_.col_lower_[off_lam + i] = -kHighsInf;
    model.lp_.col_upper_[off_lam + i] = kHighsInf;
  }
  for (HighsInt k = 0; k < k_c; ++k) {
    model.lp_.col_lower_[off_w + k] = -big_m;
    model.lp_.col_upper_[off_w + k] = big_m;
    model.lp_.col_lower_[off_y + k] = 0.0;
    model.lp_.col_upper_[off_y + k] = 1.0;
    model.lp_.integrality_[off_y + k] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  model.lp_.row_lower_[r_bio] = min_bio;
  model.lp_.row_upper_[r_bio] = kHighsInf;

  for (HighsInt k = 0; k < k_c; ++k) {
    model.lp_.row_lower_[r_pko + 2 * k] = -kHighsInf;
    model.lp_.row_upper_[r_pko + 2 * k] = 0.0;
    model.lp_.row_lower_[r_pko + 2 * k + 1] = 0.0;
    model.lp_.row_upper_[r_pko + 2 * k + 1] = kHighsInf;
  }

  for (HighsInt j = 0; j < n; ++j) {
    const double c_bio = (j == bio_idx) ? 1.0 : 0.0;
    model.lp_.row_lower_[r_dual + j] = c_bio;
    model.lp_.row_upper_[r_dual + j] = c_bio;
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    model.lp_.row_lower_[r_bigm + 2 * k] = -kHighsInf;
    model.lp_.row_upper_[r_bigm + 2 * k] = big_m;
    model.lp_.row_lower_[r_bigm + 2 * k + 1] = -big_m;
    model.lp_.row_upper_[r_bigm + 2 * k + 1] = kHighsInf;
  }

  model.lp_.row_lower_[r_sd] = -kHighsInf;
  model.lp_.row_upper_[r_sd] = 1e-6;

  model.lp_.row_lower_[r_bgt] =
      static_cast<double>(std::max<HighsInt>(0, k_c - max_ko));
  model.lp_.row_upper_[r_bgt] = static_cast<double>(k_c);

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<std::vector<HighsInt>> row_cols(m);
  std::vector<std::vector<double>> row_vals(m);
  for (HighsInt j = 0; j < n; ++j) {
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
      row_cols[i].push_back(j);
      row_vals[i].push_back(val_ptr[p]);
    }
  }

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    if (j == bio_idx) {
      a_index.push_back(r_bio);
      a_value.push_back(1.0);
    }
    const HighsInt k = rxn_to_cand[j];
    if (k >= 0) {
      a_index.push_back(r_pko + 2 * k);
      a_value.push_back(1.0);
      a_index.push_back(r_pko + 2 * k + 1);
      a_value.push_back(1.0);
    }
    if (j == bio_idx) {
      a_index.push_back(r_sd);
      a_value.push_back(-1.0);
    }
  }

  for (HighsInt i = 0; i < m; ++i) {
    a_start[off_lam + i] = static_cast<HighsInt>(a_index.size());
    const std::size_t nz_i = row_cols[i].size();
    for (std::size_t p = 0; p < nz_i; ++p) {
      a_index.push_back(r_dual + row_cols[i][p]);
      a_value.push_back(row_vals[i][p]);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_mu_ub + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(ub_c[j]);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_mu_lb + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(-1.0);
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(-lb_c[j]);
    }
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    const HighsInt j = static_cast<HighsInt>(cand_idx[k]);
    a_start[off_w + k] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    a_index.push_back(r_bigm + 2 * k);
    a_value.push_back(1.0);
    a_index.push_back(r_bigm + 2 * k + 1);
    a_value.push_back(1.0);
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    const HighsInt j = static_cast<HighsInt>(cand_idx[k]);
    a_start[off_y + k] = static_cast<HighsInt>(a_index.size());
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_pko + 2 * k);
      a_value.push_back(-ub_c[j]);
    }
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_pko + 2 * k + 1);
      a_value.push_back(-lb_c[j]);
    }
    a_index.push_back(r_bigm + 2 * k);
    a_value.push_back(big_m);
    a_index.push_back(r_bigm + 2 * k + 1);
    a_value.push_back(-big_m);
    a_index.push_back(r_bgt);
    a_value.push_back(1.0);
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass OptKnock MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving OptKnock MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  std::vector<double> fluxes;
  std::vector<int> ko_indices;
  double target_flux = NA_REAL;
  double biomass_flux = NA_REAL;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    target_flux = info.objective_function_value;
    biomass_flux = fluxes[bio_idx];
    for (HighsInt k = 0; k < k_c; ++k) {
      if (sol.col_value[off_y + k] < 0.5) {
        ko_indices.push_back(cand_idx[k]);
      }
    }
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(
      Rcpp::Named("status") = status, Rcpp::Named("target_flux") = target_flux,
      Rcpp::Named("biomass_flux") = biomass_flux,
      Rcpp::Named("ko_indices") = ko_indices, Rcpp::Named("fluxes") = fluxes,
      Rcpp::Named("mip_gap") = info.mip_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_find_must_sets(
    const Eigen::Map<Eigen::SparseMatrix<double>> &S,
    const std::vector<double> &lb,
    const std::vector<double> &ub, const std::vector<double> &wt_min,
    const std::vector<double> &wt_max, const std::vector<double> &op_min,
    const std::vector<double> &op_max, double tol = 1e-6,
    bool second_order = true, int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n ||
      static_cast<HighsInt>(wt_min.size()) != n ||
      static_cast<HighsInt>(wt_max.size()) != n ||
      static_cast<HighsInt>(op_min.size()) != n ||
      static_cast<HighsInt>(op_max.size()) != n) {
    Rcpp::stop("FVA range vector dimensions do not match S.");
  }

  std::vector<double> eff_wt_min(n);
  std::vector<double> eff_wt_max(n);
  std::vector<double> eff_op_min(n);
  std::vector<double> eff_op_max(n);
  for (HighsInt j = 0; j < n; ++j) {
    eff_wt_min[j] = std::max(lb[j], wt_min[j]);
    eff_wt_max[j] = std::max(eff_wt_min[j], std::min(ub[j], wt_max[j]));
    eff_op_min[j] = std::max(lb[j], op_min[j]);
    eff_op_max[j] = std::max(eff_op_min[j], std::min(ub[j], op_max[j]));
  }

  std::vector<int> must_u;
  std::vector<int> must_l;
  std::vector<HighsInt> rem_rxns;

  for (HighsInt j = 0; j < n; ++j) {
    if (eff_op_min[j] > eff_wt_max[j] + tol) {
      must_u.push_back(static_cast<int>(j));
    } else if (eff_op_max[j] < eff_wt_min[j] - tol) {
      must_l.push_back(static_cast<int>(j));
    } else {
      rem_rxns.push_back(j);
    }
  }

  std::vector<int> uu_i;
  std::vector<int> uu_j;
  std::vector<int> ll_i;
  std::vector<int> ll_j;
  std::vector<int> ul_i;
  std::vector<int> ul_j;

  if (second_order && rem_rxns.size() >= 2) {
    const int *outer_ptr = S.outerIndexPtr();
    const int *inner_ptr = S.innerIndexPtr();
    const double *val_ptr = S.valuePtr();

    HighsModel wt_model;
    wt_model.lp_.num_col_ = n;
    wt_model.lp_.num_row_ = m;
    wt_model.lp_.sense_ = ObjSense::kMinimize;
    wt_model.lp_.offset_ = 0.0;
    wt_model.lp_.col_cost_.assign(n, 0.0);
    wt_model.lp_.col_lower_ = eff_wt_min;
    wt_model.lp_.col_upper_ = eff_wt_max;
    wt_model.lp_.row_lower_.assign(m, 0.0);
    wt_model.lp_.row_upper_.assign(m, 0.0);
    wt_model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
    wt_model.lp_.a_matrix_.num_col_ = n;
    wt_model.lp_.a_matrix_.num_row_ = m;
    wt_model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n + 1);
    wt_model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
    wt_model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

    HighsModel op_model = wt_model;
    op_model.lp_.col_lower_ = eff_op_min;
    op_model.lp_.col_upper_ = eff_op_max;

    std::vector<std::pair<HighsInt, HighsInt>> pairs;
    const std::size_t n_rem = rem_rxns.size();
    pairs.reserve((n_rem * (n_rem - 1)) / 2);
    for (std::size_t a = 0; a < n_rem; ++a) {
      for (std::size_t b = a + 1; b < n_rem; ++b) {
        pairs.push_back({rem_rxns[a], rem_rxns[b]});
      }
    }

    const int n_pairs = static_cast<int>(pairs.size());
    std::vector<int> pair_uu(n_pairs, 0);
    std::vector<int> pair_ll(n_pairs, 0);
    std::vector<int> pair_ul_ab(n_pairs, 0);
    std::vector<int> pair_ul_ba(n_pairs, 0);

    [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;
    reset_highs_scheduler();

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      Highs h_wt;
      h_wt.setOptionValue("output_flag", false);
      h_wt.setOptionValue("parallel", "off");
      h_wt.setOptionValue("threads", 1);
      h_wt.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
      h_wt.setOptionValue("presolve", "on");
      h_wt.passModel(wt_model);

      Highs h_op;
      h_op.setOptionValue("output_flag", false);
      h_op.setOptionValue("parallel", "off");
      h_op.setOptionValue("threads", 1);
      h_op.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
      h_op.setOptionValue("presolve", "on");
      h_op.passModel(op_model);

      bool wt_first = true;
      bool op_first = true;

      auto solve_opt = [](Highs &h, bool &is_first, double &val_out) {
        h.run();
        if (is_first) {
          h.setOptionValue("presolve", "off");
          is_first = false;
        }
        if (h.getModelStatus() != HighsModelStatus::kOptimal) {
          h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
          h.setOptionValue("presolve", "on");
          h.run();
          h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
          h.setOptionValue("presolve", "off");
        }
        if (h.getModelStatus() == HighsModelStatus::kOptimal) {
          val_out = h.getObjectiveValue();
          return true;
        }
        return false;
      };

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
      for (int p = 0; p < n_pairs; ++p) {
        const HighsInt i = pairs[p].first;
        const HighsInt j = pairs[p].second;

        double wt_smin = 0.0, wt_smax = 0.0, op_smin = 0.0, op_smax = 0.0;
        h_wt.changeColCost(i, 1.0);
        h_wt.changeColCost(j, 1.0);
        h_wt.changeObjectiveSense(ObjSense::kMinimize);
        const bool ok1 = solve_opt(h_wt, wt_first, wt_smin);
        h_wt.changeObjectiveSense(ObjSense::kMaximize);
        const bool ok2 = solve_opt(h_wt, wt_first, wt_smax);

        h_op.changeColCost(i, 1.0);
        h_op.changeColCost(j, 1.0);
        h_op.changeObjectiveSense(ObjSense::kMinimize);
        const bool ok3 = solve_opt(h_op, op_first, op_smin);
        h_op.changeObjectiveSense(ObjSense::kMaximize);
        const bool ok4 = solve_opt(h_op, op_first, op_smax);

        if (ok1 && ok2 && ok3 && ok4) {
          if (op_smin > wt_smax + tol) {
            pair_uu[p] = 1;
          } else if (op_smax < wt_smin - tol) {
            pair_ll[p] = 1;
          }
        }

        double wt_dmin = 0.0, wt_dmax = 0.0, op_dmin = 0.0, op_dmax = 0.0;
        h_wt.changeColCost(j, -1.0);
        h_wt.changeObjectiveSense(ObjSense::kMinimize);
        const bool ok5 = solve_opt(h_wt, wt_first, wt_dmin);
        h_wt.changeObjectiveSense(ObjSense::kMaximize);
        const bool ok6 = solve_opt(h_wt, wt_first, wt_dmax);

        h_op.changeColCost(j, -1.0);
        h_op.changeObjectiveSense(ObjSense::kMinimize);
        const bool ok7 = solve_opt(h_op, op_first, op_dmin);
        h_op.changeObjectiveSense(ObjSense::kMaximize);
        const bool ok8 = solve_opt(h_op, op_first, op_dmax);

        if (ok5 && ok6 && ok7 && ok8) {
          if (op_dmin > wt_dmax + tol) {
            pair_ul_ab[p] = 1;
          } else if (op_dmax < wt_dmin - tol) {
            pair_ul_ba[p] = 1;
          }
        }

        h_wt.changeColCost(i, 0.0);
        h_wt.changeColCost(j, 0.0);
        h_op.changeColCost(i, 0.0);
        h_op.changeColCost(j, 0.0);
      }
    }

    for (int p = 0; p < n_pairs; ++p) {
      const int i = static_cast<int>(pairs[p].first);
      const int j = static_cast<int>(pairs[p].second);
      if (pair_uu[p]) {
        uu_i.push_back(i);
        uu_j.push_back(j);
      }
      if (pair_ll[p]) {
        ll_i.push_back(i);
        ll_j.push_back(j);
      }
      if (pair_ul_ab[p]) {
        ul_i.push_back(i);
        ul_j.push_back(j);
      }
      if (pair_ul_ba[p]) {
        ul_i.push_back(j);
        ul_j.push_back(i);
      }
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("must_u") = must_u, Rcpp::Named("must_l") = must_l,
      Rcpp::Named("must_uu") = Rcpp::DataFrame::create(
          Rcpp::Named("rxn1") = uu_i, Rcpp::Named("rxn2") = uu_j),
      Rcpp::Named("must_ll") = Rcpp::DataFrame::create(
          Rcpp::Named("rxn1") = ll_i, Rcpp::Named("rxn2") = ll_j),
      Rcpp::Named("must_ul") = Rcpp::DataFrame::create(
          Rcpp::Named("rxn_up") = ul_i, Rcpp::Named("rxn_down") = ul_j));
}

// [[Rcpp::export]]
Rcpp::List cpp_solve_optforce(
    const Eigen::Map<Eigen::SparseMatrix<double>> &S,
    const std::vector<double> &lb,
    const std::vector<double> &ub, int bio_idx, int target_idx, double min_bio,
    Rcpp::IntegerVector must_u_idx, Rcpp::NumericVector must_u_val,
    Rcpp::IntegerVector must_l_idx, Rcpp::NumericVector must_l_val,
    Rcpp::IntegerVector ko_cand_idx, int max_interventions,
    double big_m = 1000.0, double time_limit = 60.0, double mip_gap = 1e-4,
    int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt k_u = static_cast<HighsInt>(must_u_idx.size());
  const HighsInt k_l = static_cast<HighsInt>(must_l_idx.size());
  const HighsInt k_ko = static_cast<HighsInt>(ko_cand_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n ||
      static_cast<HighsInt>(must_u_val.size()) != k_u ||
      static_cast<HighsInt>(must_l_val.size()) != k_l) {
    Rcpp::stop("Incompatible input dimensions in cpp_solve_optforce.");
  }
  if (bio_idx < 0 || bio_idx >= n || target_idx < 0 || target_idx >= n) {
    Rcpp::stop("bio_idx or target_idx is out of range.");
  }

  const double bnd_cap = std::max(1e4, big_m);
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  std::vector<HighsInt> rxn_to_u(n, -1);
  for (HighsInt u = 0; u < k_u; ++u) {
    const HighsInt j = static_cast<HighsInt>(must_u_idx[u]);
    if (j < 0 || j >= n)
      Rcpp::stop("Index in must_u_idx is out of range.");
    rxn_to_u[j] = u;
  }

  std::vector<HighsInt> rxn_to_l(n, -1);
  for (HighsInt l = 0; l < k_l; ++l) {
    const HighsInt j = static_cast<HighsInt>(must_l_idx[l]);
    if (j < 0 || j >= n)
      Rcpp::stop("Index in must_l_idx is out of range.");
    rxn_to_l[j] = l;
  }

  std::vector<HighsInt> rxn_to_ko(n, -1);
  for (HighsInt r = 0; r < k_ko; ++r) {
    const HighsInt j = static_cast<HighsInt>(ko_cand_idx[r]);
    if (j < 0 || j >= n)
      Rcpp::stop("Index in ko_cand_idx is out of range.");
    rxn_to_ko[j] = r;
  }

  // Mutual exclusion rows for reactions present in > 1 intervention list.
  std::vector<HighsInt> mutex_rxns;
  std::vector<HighsInt> rxn_to_mutex(n, -1);
  for (HighsInt j = 0; j < n; ++j) {
    int cnt = (rxn_to_u[j] >= 0 ? 1 : 0) + (rxn_to_l[j] >= 0 ? 1 : 0) +
              (rxn_to_ko[j] >= 0 ? 1 : 0);
    if (cnt >= 2) {
      rxn_to_mutex[j] = static_cast<HighsInt>(mutex_rxns.size());
      mutex_rxns.push_back(j);
    }
  }
  const HighsInt n_mutex = static_cast<HighsInt>(mutex_rxns.size());

  const HighsInt off_v = 0;
  const HighsInt off_lam = n;
  const HighsInt off_th = n + m;
  const HighsInt off_mu_ub = n + m + 1;
  const HighsInt off_mu_lb = 2 * n + m + 1;
  const HighsInt off_wu = 3 * n + m + 1;
  const HighsInt off_wl = off_wu + k_u;
  const HighsInt off_wko = off_wl + k_l;
  const HighsInt off_zu = off_wko + k_ko;
  const HighsInt off_zl = off_zu + k_u;
  const HighsInt off_zko = off_zl + k_l;
  const HighsInt n_cols = off_zko + k_ko;

  const HighsInt r_bal = 0;
  const HighsInt r_bio = m;
  const HighsInt r_pup = m + 1;
  const HighsInt r_plp = r_pup + k_u;
  const HighsInt r_pko = r_plp + k_l;
  const HighsInt r_dual = r_pko + 2 * k_ko;
  const HighsInt r_wubm = r_dual + n;
  const HighsInt r_wlbm = r_wubm + k_u;
  const HighsInt r_wkobm = r_wlbm + k_l;
  const HighsInt r_sd = r_wkobm + 2 * k_ko;
  const HighsInt r_bgt = r_sd + 1;
  const HighsInt r_mutex = r_bgt + 1;
  const HighsInt n_rows = r_mutex + n_mutex;

  std::vector<double> vu_c(k_u);
  for (HighsInt u = 0; u < k_u; ++u) {
    const HighsInt j = static_cast<HighsInt>(must_u_idx[u]);
    vu_c[u] = std::max(lb_c[j],
                       std::min(ub_c[j], static_cast<double>(must_u_val[u])));
  }
  std::vector<double> vl_c(k_l);
  for (HighsInt l = 0; l < k_l; ++l) {
    const HighsInt j = static_cast<HighsInt>(must_l_idx[l]);
    vl_c[l] = std::max(lb_c[j],
                       std::min(ub_c[j], static_cast<double>(must_l_val[l])));
  }

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMaximize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_cost_[off_v + target_idx] = 1.0;

  model.lp_.col_lower_.assign(n_cols, 0.0);
  model.lp_.col_upper_.assign(n_cols, kHighsInf);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];
  }
  for (HighsInt i = 0; i < m; ++i) {
    model.lp_.col_lower_[off_lam + i] = -kHighsInf;
    model.lp_.col_upper_[off_lam + i] = kHighsInf;
  }
  for (HighsInt u = 0; u < k_u; ++u) {
    model.lp_.col_upper_[off_wu + u] = big_m;
    model.lp_.col_upper_[off_zu + u] = 1.0;
    model.lp_.integrality_[off_zu + u] = HighsVarType::kInteger;
  }
  for (HighsInt l = 0; l < k_l; ++l) {
    model.lp_.col_upper_[off_wl + l] = big_m;
    model.lp_.col_upper_[off_zl + l] = 1.0;
    model.lp_.integrality_[off_zl + l] = HighsVarType::kInteger;
  }
  for (HighsInt r = 0; r < k_ko; ++r) {
    model.lp_.col_lower_[off_wko + r] = -big_m;
    model.lp_.col_upper_[off_wko + r] = big_m;
    model.lp_.col_upper_[off_zko + r] = 1.0;
    model.lp_.integrality_[off_zko + r] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  model.lp_.row_lower_[r_bio] = min_bio;
  model.lp_.row_upper_[r_bio] = kHighsInf;

  for (HighsInt u = 0; u < k_u; ++u) {
    const HighsInt j = static_cast<HighsInt>(must_u_idx[u]);
    model.lp_.row_lower_[r_pup + u] = lb_c[j];
    model.lp_.row_upper_[r_pup + u] = kHighsInf;
  }
  for (HighsInt l = 0; l < k_l; ++l) {
    const HighsInt j = static_cast<HighsInt>(must_l_idx[l]);
    model.lp_.row_lower_[r_plp + l] = -kHighsInf;
    model.lp_.row_upper_[r_plp + l] = ub_c[j];
  }
  for (HighsInt r = 0; r < k_ko; ++r) {
    const HighsInt j = static_cast<HighsInt>(ko_cand_idx[r]);
    model.lp_.row_lower_[r_pko + 2 * r] = -kHighsInf;
    model.lp_.row_upper_[r_pko + 2 * r] = ub_c[j];
    model.lp_.row_lower_[r_pko + 2 * r + 1] = lb_c[j];
    model.lp_.row_upper_[r_pko + 2 * r + 1] = kHighsInf;
  }

  for (HighsInt j = 0; j < n; ++j) {
    const double c_targ = (j == target_idx) ? 1.0 : 0.0;
    model.lp_.row_lower_[r_dual + j] = c_targ;
    model.lp_.row_upper_[r_dual + j] = c_targ;
  }

  for (HighsInt u = 0; u < k_u; ++u) {
    model.lp_.row_lower_[r_wubm + u] = -kHighsInf;
    model.lp_.row_upper_[r_wubm + u] = 0.0;
  }

  for (HighsInt l = 0; l < k_l; ++l) {
    model.lp_.row_lower_[r_wlbm + l] = -kHighsInf;
    model.lp_.row_upper_[r_wlbm + l] = 0.0;
  }

  for (HighsInt r = 0; r < k_ko; ++r) {
    model.lp_.row_lower_[r_wkobm + 2 * r] = -kHighsInf;
    model.lp_.row_upper_[r_wkobm + 2 * r] = 0.0;
    model.lp_.row_lower_[r_wkobm + 2 * r + 1] = 0.0;
    model.lp_.row_upper_[r_wkobm + 2 * r + 1] = kHighsInf;
  }

  model.lp_.row_lower_[r_sd] = -kHighsInf;
  model.lp_.row_upper_[r_sd] = 1e-6;

  model.lp_.row_lower_[r_bgt] = -kHighsInf;
  model.lp_.row_upper_[r_bgt] = static_cast<double>(max_interventions);

  for (HighsInt mx = 0; mx < n_mutex; ++mx) {
    model.lp_.row_lower_[r_mutex + mx] = -kHighsInf;
    model.lp_.row_upper_[r_mutex + mx] = 1.0;
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<std::vector<HighsInt>> row_cols(m);
  std::vector<std::vector<double>> row_vals(m);
  for (HighsInt j = 0; j < n; ++j) {
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
      row_cols[i].push_back(j);
      row_vals[i].push_back(val_ptr[p]);
    }
  }

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    if (j == bio_idx) {
      a_index.push_back(r_bio);
      a_value.push_back(1.0);
    }
    if (rxn_to_u[j] >= 0) {
      a_index.push_back(r_pup + rxn_to_u[j]);
      a_value.push_back(1.0);
    }
    if (rxn_to_l[j] >= 0) {
      a_index.push_back(r_plp + rxn_to_l[j]);
      a_value.push_back(1.0);
    }
    if (rxn_to_ko[j] >= 0) {
      const HighsInt r = rxn_to_ko[j];
      a_index.push_back(r_pko + 2 * r);
      a_value.push_back(1.0);
      a_index.push_back(r_pko + 2 * r + 1);
      a_value.push_back(1.0);
    }
    if (j == target_idx) {
      a_index.push_back(r_sd);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt i = 0; i < m; ++i) {
    a_start[off_lam + i] = static_cast<HighsInt>(a_index.size());
    const std::size_t nz_i = row_cols[i].size();
    for (std::size_t p = 0; p < nz_i; ++p) {
      a_index.push_back(r_dual + row_cols[i][p]);
      a_value.push_back(row_vals[i][p]);
    }
  }

  a_start[off_th] = static_cast<HighsInt>(a_index.size());
  a_index.push_back(r_dual + bio_idx);
  a_value.push_back(1.0);
  if (std::abs(min_bio) > 0.0) {
    a_index.push_back(r_sd);
    a_value.push_back(-min_bio);
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_mu_ub + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(-1.0);
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(ub_c[j]);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_mu_lb + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(-lb_c[j]);
    }
  }

  // Because 0 <= w_u <= M * z_u, w_u * (lb_j + (vu - lb_j) * z_u) == vu * w_u.
  for (HighsInt u = 0; u < k_u; ++u) {
    const HighsInt j = static_cast<HighsInt>(must_u_idx[u]);
    a_start[off_wu + u] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    a_index.push_back(r_wubm + u);
    a_value.push_back(1.0);
    if (std::abs(vu_c[u]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(-vu_c[u]);
    }
  }

  // Because 0 <= w_l <= M * z_l, w_l * (-ub_j + (ub_j - vl) * z_l) == -vl *
  // w_l.
  for (HighsInt l = 0; l < k_l; ++l) {
    const HighsInt j = static_cast<HighsInt>(must_l_idx[l]);
    a_start[off_wl + l] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(-1.0);
    a_index.push_back(r_wlbm + l);
    a_value.push_back(1.0);
    if (std::abs(vl_c[l]) > 0.0) {
      a_index.push_back(r_sd);
      a_value.push_back(vl_c[l]);
    }
  }

  for (HighsInt r = 0; r < k_ko; ++r) {
    const HighsInt j = static_cast<HighsInt>(ko_cand_idx[r]);
    a_start[off_wko + r] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    a_index.push_back(r_wkobm + 2 * r);
    a_value.push_back(1.0);
    a_index.push_back(r_wkobm + 2 * r + 1);
    a_value.push_back(1.0);
  }

  for (HighsInt u = 0; u < k_u; ++u) {
    const HighsInt j = static_cast<HighsInt>(must_u_idx[u]);
    const double delta_u = vu_c[u] - lb_c[j];
    a_start[off_zu + u] = static_cast<HighsInt>(a_index.size());
    if (std::abs(delta_u) > 0.0) {
      a_index.push_back(r_pup + u);
      a_value.push_back(-delta_u);
    }
    a_index.push_back(r_wubm + u);
    a_value.push_back(-big_m);
    a_index.push_back(r_bgt);
    a_value.push_back(1.0);
    if (rxn_to_mutex[j] >= 0) {
      a_index.push_back(r_mutex + rxn_to_mutex[j]);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt l = 0; l < k_l; ++l) {
    const HighsInt j = static_cast<HighsInt>(must_l_idx[l]);
    const double delta_l = ub_c[j] - vl_c[l];
    a_start[off_zl + l] = static_cast<HighsInt>(a_index.size());
    if (std::abs(delta_l) > 0.0) {
      a_index.push_back(r_plp + l);
      a_value.push_back(delta_l);
    }
    a_index.push_back(r_wlbm + l);
    a_value.push_back(-big_m);
    a_index.push_back(r_bgt);
    a_value.push_back(1.0);
    if (rxn_to_mutex[j] >= 0) {
      a_index.push_back(r_mutex + rxn_to_mutex[j]);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt r = 0; r < k_ko; ++r) {
    const HighsInt j = static_cast<HighsInt>(ko_cand_idx[r]);
    a_start[off_zko + r] = static_cast<HighsInt>(a_index.size());
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_pko + 2 * r);
      a_value.push_back(ub_c[j]);
    }
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_pko + 2 * r + 1);
      a_value.push_back(lb_c[j]);
    }
    a_index.push_back(r_wkobm + 2 * r);
    a_value.push_back(-big_m);
    a_index.push_back(r_wkobm + 2 * r + 1);
    a_value.push_back(big_m);
    a_index.push_back(r_bgt);
    a_value.push_back(1.0);
    if (rxn_to_mutex[j] >= 0) {
      a_index.push_back(r_mutex + rxn_to_mutex[j]);
      a_value.push_back(1.0);
    }
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass OptForce MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving OptForce MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  std::vector<double> fluxes;
  std::vector<int> up_regulated;
  std::vector<int> down_regulated;
  std::vector<int> knockouts;
  double guaranteed_flux = NA_REAL;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    guaranteed_flux = info.objective_function_value;
    for (HighsInt u = 0; u < k_u; ++u) {
      if (sol.col_value[off_zu + u] > 0.5) {
        up_regulated.push_back(must_u_idx[u]);
      }
    }
    for (HighsInt l = 0; l < k_l; ++l) {
      if (sol.col_value[off_zl + l] > 0.5) {
        down_regulated.push_back(must_l_idx[l]);
      }
    }
    for (HighsInt r = 0; r < k_ko; ++r) {
      if (sol.col_value[off_zko + r] > 0.5) {
        knockouts.push_back(ko_cand_idx[r]);
      }
    }
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(
      Rcpp::Named("status") = status,
      Rcpp::Named("guaranteed_target_flux") = guaranteed_flux,
      Rcpp::Named("up_regulated") = up_regulated,
      Rcpp::Named("down_regulated") = down_regulated,
      Rcpp::Named("knockouts") = knockouts, Rcpp::Named("fluxes") = fluxes,
      Rcpp::Named("mip_gap") = info.mip_gap);
}

// Two-binary TMFA formulation (Henry et al. 2007) allowing v_j = 0 at dG = 0
// and excluding fixed-activity species (H2O, H+) from RT * S^T * ln(c).
// [[Rcpp::export]]
Rcpp::List
cpp_solve_tmfa(const Eigen::Map<Eigen::SparseMatrix<double>> &S,
               const std::vector<double> &lb, const std::vector<double> &ub,
               const std::vector<double> &c, Rcpp::IntegerVector th_rxn_idx,
               Rcpp::NumericVector dg0_min, Rcpp::NumericVector dg0_max,
               Rcpp::NumericVector ln_c_min, Rcpp::NumericVector ln_c_max,
               Rcpp::IntegerVector exclude_met_idx, double rt = 2.479,
               double big_k = 1000.0, double eps_dg = 1e-3,
               double time_limit = 60.0, double mip_gap = 1e-4,
               bool maximize = true, int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt k_t = static_cast<HighsInt>(th_rxn_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n ||
      static_cast<HighsInt>(c.size()) != n ||
      static_cast<HighsInt>(dg0_min.size()) != k_t ||
      static_cast<HighsInt>(dg0_max.size()) != k_t ||
      static_cast<HighsInt>(ln_c_min.size()) != m ||
      static_cast<HighsInt>(ln_c_max.size()) != m) {
    Rcpp::stop("Incompatible input dimensions in cpp_solve_tmfa.");
  }

  const double bnd_cap = std::max(1e4, big_k);
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  std::vector<bool> excl_met(m, false);
  for (R_xlen_t e = 0; e < exclude_met_idx.size(); ++e) {
    const HighsInt idx = static_cast<HighsInt>(exclude_met_idx[e]);
    if (idx >= 0 && idx < m) {
      excl_met[idx] = true;
    }
  }

  std::vector<HighsInt> rxn_to_th(n, -1);
  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in th_rxn_idx is out of range.");
    }
    if (rxn_to_th[j] != -1) {
      Rcpp::stop("Duplicate reaction index in th_rxn_idx.");
    }
    rxn_to_th[j] = k;
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  // Ensure big_k safely dominates the largest reachable |dG| across reactions.
  double eff_big_k = big_k;
  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    double max_dg_k = std::max(std::abs(dg0_min[k]), std::abs(dg0_max[k]));
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
      if (excl_met[i]) {
        continue;
      }
      const double max_ln =
          std::max(std::abs(ln_c_min[i]), std::abs(ln_c_max[i]));
      max_dg_k += rt * std::abs(val_ptr[p]) * max_ln;
    }
    eff_big_k = std::max(eff_big_k, max_dg_k + 10.0);
  }

  // Columns: [v (n) | lnx (m) | dg (k_t) | z_pos (k_t) | z_neg (k_t)]
  const HighsInt off_v = 0;
  const HighsInt off_lnx = n;
  const HighsInt off_dg = n + m;
  const HighsInt off_zp = n + m + k_t;
  const HighsInt off_zn = n + m + 2 * k_t;
  const HighsInt n_cols = n + m + 3 * k_t;

  // Rows: [bal (m) | th_eq (k_t) | fdir (2*k_t) | edir (2*k_t) | excl (k_t)]
  const HighsInt r_bal = 0;
  const HighsInt r_th = m;
  const HighsInt r_fdir = m + k_t;
  const HighsInt r_edir = m + 3 * k_t;
  const HighsInt r_excl = m + 5 * k_t;
  const HighsInt n_rows = m + 6 * k_t;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.resize(n_cols);
  model.lp_.col_upper_.resize(n_cols);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_cost_[off_v + j] = c[j];
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];
  }
  for (HighsInt i = 0; i < m; ++i) {
    model.lp_.col_lower_[off_lnx + i] = ln_c_min[i];
    model.lp_.col_upper_[off_lnx + i] = ln_c_max[i];
  }
  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    model.lp_.col_lower_[off_dg + k] = -eff_big_k;
    model.lp_.col_upper_[off_dg + k] = eff_big_k;

    model.lp_.col_lower_[off_zp + k] = 0.0;
    model.lp_.col_upper_[off_zp + k] = (ub_c[j] > 0.0) ? 1.0 : 0.0;
    model.lp_.integrality_[off_zp + k] = HighsVarType::kInteger;

    model.lp_.col_lower_[off_zn + k] = 0.0;
    model.lp_.col_upper_[off_zn + k] = (lb_c[j] < 0.0) ? 1.0 : 0.0;
    model.lp_.integrality_[off_zn + k] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  for (HighsInt k = 0; k < k_t; ++k) {
    // dg0_min_k <= dg_k - RT * sum(S_ij * ln c_i) <= dg0_max_k
    model.lp_.row_lower_[r_th + k] = dg0_min[k];
    model.lp_.row_upper_[r_th + k] = dg0_max[k];

    // v_j - ub_pos * z_pos <= 0; v_j + lb_neg * z_neg >= 0
    model.lp_.row_lower_[r_fdir + 2 * k] = -kHighsInf;
    model.lp_.row_upper_[r_fdir + 2 * k] = 0.0;
    model.lp_.row_lower_[r_fdir + 2 * k + 1] = 0.0;
    model.lp_.row_upper_[r_fdir + 2 * k + 1] = kHighsInf;

    // dg_k + (K + eps) * z_pos <= K; dg_k - (K + eps) * z_neg >= -K
    model.lp_.row_lower_[r_edir + 2 * k] = -kHighsInf;
    model.lp_.row_upper_[r_edir + 2 * k] = eff_big_k;
    model.lp_.row_lower_[r_edir + 2 * k + 1] = -eff_big_k;
    model.lp_.row_upper_[r_edir + 2 * k + 1] = kHighsInf;

    // z_pos + z_neg <= 1
    model.lp_.row_lower_[r_excl + k] = 0.0;
    model.lp_.row_upper_[r_excl + k] = 1.0;
  }

  std::vector<std::vector<HighsInt>> lnx_rows(m);
  std::vector<std::vector<double>> lnx_vals(m);
  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
      if (excl_met[i]) {
        continue;
      }
      lnx_rows[i].push_back(r_th + k);
      lnx_vals[i].push_back(-rt * val_ptr[p]);
    }
  }

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    const HighsInt k = rxn_to_th[j];
    if (k >= 0) {
      a_index.push_back(r_fdir + 2 * k);
      a_value.push_back(1.0);
      a_index.push_back(r_fdir + 2 * k + 1);
      a_value.push_back(1.0);
    }
  }

  for (HighsInt i = 0; i < m; ++i) {
    a_start[off_lnx + i] = static_cast<HighsInt>(a_index.size());
    const std::size_t nz_i = lnx_rows[i].size();
    for (std::size_t p = 0; p < nz_i; ++p) {
      a_index.push_back(lnx_rows[i][p]);
      a_value.push_back(lnx_vals[i][p]);
    }
  }

  for (HighsInt k = 0; k < k_t; ++k) {
    a_start[off_dg + k] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_th + k);
    a_value.push_back(1.0);
    a_index.push_back(r_edir + 2 * k);
    a_value.push_back(1.0);
    a_index.push_back(r_edir + 2 * k + 1);
    a_value.push_back(1.0);
  }

  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    const double ub_pos = std::max(0.0, ub_c[j]);
    a_start[off_zp + k] = static_cast<HighsInt>(a_index.size());
    if (ub_pos > 0.0) {
      a_index.push_back(r_fdir + 2 * k);
      a_value.push_back(-ub_pos);
    }
    a_index.push_back(r_edir + 2 * k);
    a_value.push_back(eff_big_k + eps_dg);
    a_index.push_back(r_excl + k);
    a_value.push_back(1.0);
  }

  for (HighsInt k = 0; k < k_t; ++k) {
    const HighsInt j = static_cast<HighsInt>(th_rxn_idx[k]);
    const double lb_neg = std::max(0.0, -lb_c[j]);
    a_start[off_zn + k] = static_cast<HighsInt>(a_index.size());
    if (lb_neg > 0.0) {
      a_index.push_back(r_fdir + 2 * k + 1);
      a_value.push_back(lb_neg);
    }
    a_index.push_back(r_edir + 2 * k + 1);
    a_value.push_back(-(eff_big_k + eps_dg));
    a_index.push_back(r_excl + k);
    a_value.push_back(1.0);
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass TMFA MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving TMFA MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  double obj_val = NA_REAL;
  std::vector<double> fluxes;
  std::vector<double> delta_g;
  std::vector<double> ln_conc;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    obj_val = info.objective_function_value;
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    ln_conc.assign(sol.col_value.begin() + off_lnx,
                   sol.col_value.begin() + off_lnx + m);
    delta_g.assign(sol.col_value.begin() + off_dg,
                   sol.col_value.begin() + off_dg + k_t);
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(
      Rcpp::Named("status") = status, Rcpp::Named("obj_val") = obj_val,
      Rcpp::Named("fluxes") = fluxes, Rcpp::Named("delta_g") = delta_g,
      Rcpp::Named("ln_conc") = ln_conc, Rcpp::Named("mip_gap") = info.mip_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_find_mcs(const Eigen::Map<Eigen::SparseMatrix<double>> &S,
                        const std::vector<double> &lb,
                        const std::vector<double> &ub, int target_idx,
                        double min_target_flux, Rcpp::IntegerVector cand_idx,
                        int max_cut_size, double big_m = 1000.0,
                        double time_limit = 60.0, double mip_gap = 1e-4,
                        int max_solutions = 1, int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt k_c = static_cast<HighsInt>(cand_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }
  if (target_idx < 0 || target_idx >= n) {
    Rcpp::stop("target_idx is out of range.");
  }
  if (min_target_flux <= 0.0) {
    Rcpp::stop("min_target_flux must be strictly positive.");
  }

  const double bnd_cap = std::max(1e4, big_m);
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    const HighsInt j = static_cast<HighsInt>(cand_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in cand_idx is out of range in cpp_find_mcs.");
    }
    if (lb_c[j] > 0.0 || ub_c[j] < 0.0) {
      Rcpp::stop(
          "MCS candidate reactions must allow zero flux (lb <= 0 <= ub).");
    }
  }

  // Scale Farkas infeasibility RHS so small min_target_flux stays feasible.
  const double inf_rhs = std::max(1e-5, std::min(1.0, min_target_flux));
  const double alpha_scale = std::max(1.0, inf_rhs / min_target_flux);
  const double eff_big_m = big_m * alpha_scale;

  const HighsInt off_u = 0;
  const HighsInt off_vpub = m;
  const HighsInt off_vplb = m + n;
  const HighsInt off_w = m + 2 * n;
  const HighsInt off_alpha = m + 2 * n + k_c;
  const HighsInt off_y = m + 2 * n + k_c + 1;
  const HighsInt n_cols = m + 2 * n + 2 * k_c + 1;

  const HighsInt r_dual = 0;
  const HighsInt r_bigm = n;
  const HighsInt r_inf = n + 2 * k_c;
  const HighsInt r_bgt = n + 2 * k_c + 1;
  const HighsInt n_rows = n + 2 * k_c + 2;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.assign(n_cols, 0.0);
  model.lp_.col_upper_.assign(n_cols, eff_big_m);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt i = 0; i < m; ++i) {
    model.lp_.col_lower_[off_u + i] = -eff_big_m;
    model.lp_.col_upper_[off_u + i] = eff_big_m;
  }
  for (HighsInt k = 0; k < k_c; ++k) {
    model.lp_.col_lower_[off_w + k] = -eff_big_m;
    model.lp_.col_upper_[off_w + k] = eff_big_m;

    model.lp_.col_cost_[off_y + k] = 1.0;
    model.lp_.col_lower_[off_y + k] = 0.0;
    model.lp_.col_upper_[off_y + k] = 1.0;
    model.lp_.integrality_[off_y + k] = HighsVarType::kInteger;
  }
  model.lp_.col_lower_[off_alpha] = alpha_scale;
  model.lp_.col_upper_[off_alpha] = eff_big_m;

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  for (HighsInt k = 0; k < k_c; ++k) {
    model.lp_.row_lower_[r_bigm + 2 * k] = -kHighsInf;
    model.lp_.row_upper_[r_bigm + 2 * k] = 0.0;
    model.lp_.row_lower_[r_bigm + 2 * k + 1] = 0.0;
    model.lp_.row_upper_[r_bigm + 2 * k + 1] = kHighsInf;
  }

  model.lp_.row_lower_[r_inf] = -kHighsInf;
  model.lp_.row_upper_[r_inf] = -inf_rhs;

  model.lp_.row_lower_[r_bgt] = 0.0;
  model.lp_.row_upper_[r_bgt] = static_cast<double>(max_cut_size);

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  std::vector<std::vector<HighsInt>> row_cols(m);
  std::vector<std::vector<double>> row_vals(m);
  for (HighsInt j = 0; j < n; ++j) {
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const HighsInt i = static_cast<HighsInt>(inner_ptr[p]);
      row_cols[i].push_back(j);
      row_vals[i].push_back(val_ptr[p]);
    }
  }

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt i = 0; i < m; ++i) {
    a_start[off_u + i] = static_cast<HighsInt>(a_index.size());
    const std::size_t nz_i = row_cols[i].size();
    for (std::size_t p = 0; p < nz_i; ++p) {
      a_index.push_back(r_dual + row_cols[i][p]);
      a_value.push_back(row_vals[i][p]);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_vpub + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    if (std::abs(ub_c[j]) > 0.0) {
      a_index.push_back(r_inf);
      a_value.push_back(ub_c[j]);
    }
  }

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_vplb + j] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(-1.0);
    if (std::abs(lb_c[j]) > 0.0) {
      a_index.push_back(r_inf);
      a_value.push_back(-lb_c[j]);
    }
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    const HighsInt j = static_cast<HighsInt>(cand_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in cand_idx is out of range in cpp_find_mcs.");
    }
    a_start[off_w + k] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_dual + j);
    a_value.push_back(1.0);
    a_index.push_back(r_bigm + 2 * k);
    a_value.push_back(1.0);
    a_index.push_back(r_bigm + 2 * k + 1);
    a_value.push_back(1.0);
  }

  a_start[off_alpha] = static_cast<HighsInt>(a_index.size());
  a_index.push_back(r_dual + target_idx);
  a_value.push_back(-1.0);
  if (std::abs(min_target_flux) > 0.0) {
    a_index.push_back(r_inf);
    a_value.push_back(-min_target_flux);
  }

  for (HighsInt k = 0; k < k_c; ++k) {
    a_start[off_y + k] = static_cast<HighsInt>(a_index.size());
    a_index.push_back(r_bigm + 2 * k);
    a_value.push_back(-eff_big_m);
    a_index.push_back(r_bigm + 2 * k + 1);
    a_value.push_back(eff_big_m);
    a_index.push_back(r_bgt);
    a_value.push_back(1.0);
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass MCS MILP model to HiGHS.");
  }

  const int n_sol_req = std::max(1, max_solutions);
  std::string status = "Infeasible";
  double first_gap = NA_REAL;
  std::vector<int> first_cut_indices;
  int first_cut_size = 0;
  std::vector<std::vector<int>> all_cuts;

  for (int iter = 0; iter < n_sol_req; ++iter) {
    if (highs.run() == HighsStatus::kError) {
      Rcpp::stop("HiGHS failed while solving MCS MILP.");
    }
    const HighsModelStatus model_status = highs.getModelStatus();
    const HighsInfo &info = highs.getInfo();
    const HighsSolution &sol = highs.getSolution();
    const bool valid_sol = has_valid_milp_solution(model_status, info);

    if (iter == 0) {
      first_gap = info.mip_gap;
    }

    if (!valid_sol || static_cast<HighsInt>(sol.col_value.size()) != n_cols) {
      if (iter == 0) {
        status = (model_status == HighsModelStatus::kTimeLimit)
                     ? "TimeLimit_NoSol"
                     : "Infeasible";
      }
      break;
    }

    std::vector<int> cur_cut;
    std::vector<HighsInt> cut_cols;
    for (HighsInt k = 0; k < k_c; ++k) {
      if (sol.col_value[off_y + k] > 0.5) {
        cur_cut.push_back(cand_idx[k]);
        cut_cols.push_back(off_y + k);
      }
    }

    if (iter == 0) {
      status = highs.modelStatusToString(model_status);
      first_cut_indices = cur_cut;
      first_cut_size = static_cast<int>(cur_cut.size());
    }
    all_cuts.push_back(cur_cut);

    if (cut_cols.empty() || iter + 1 >= n_sol_req) {
      break;
    }

    // No-good cut: sum_{k in C} y_k <= |C| - 1 excludes C and all supersets.
    std::vector<double> ones(cut_cols.size(), 1.0);
    highs.addRow(-kHighsInf, static_cast<double>(cut_cols.size() - 1),
                 static_cast<HighsInt>(cut_cols.size()), cut_cols.data(),
                 ones.data());
  }

  Rcpp::List all_cuts_r(all_cuts.size());
  for (std::size_t idx = 0; idx < all_cuts.size(); ++idx) {
    all_cuts_r[idx] = all_cuts[idx];
  }

  return Rcpp::List::create(Rcpp::Named("status") = status,
                            Rcpp::Named("cut_size") = first_cut_size,
                            Rcpp::Named("cut_rxn_indices") = first_cut_indices,
                            Rcpp::Named("all_cuts") = all_cuts_r,
                            Rcpp::Named("mip_gap") = first_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_find_minimal_media(
    const Eigen::Map<Eigen::SparseMatrix<double>> &S,
    const std::vector<double> &lb,
                                  const std::vector<double> &ub, int bio_idx,
                                  double min_bio, Rcpp::IntegerVector exch_idx,
                                  double time_limit = 60.0,
                                  double mip_gap = 1e-4, int n_threads = 1) {
  const HighsInt m = static_cast<HighsInt>(S.rows());
  const HighsInt n = static_cast<HighsInt>(S.cols());
  const HighsInt k_e = static_cast<HighsInt>(exch_idx.size());

  if (static_cast<HighsInt>(lb.size()) != n ||
      static_cast<HighsInt>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }
  if (bio_idx < 0 || bio_idx >= n) {
    Rcpp::stop("bio_idx is out of range in cpp_find_minimal_media.");
  }

  const double bnd_cap = 1e4;
  std::vector<double> lb_c(n);
  std::vector<double> ub_c(n);
  for (HighsInt j = 0; j < n; ++j) {
    lb_c[j] = finite_milp_lb(lb[j], bnd_cap);
    ub_c[j] = finite_milp_ub(ub[j], bnd_cap);
  }

  std::vector<std::vector<HighsInt>> rxn_to_exch(n);
  for (HighsInt k = 0; k < k_e; ++k) {
    const HighsInt j = static_cast<HighsInt>(exch_idx[k]);
    if (j < 0 || j >= n) {
      Rcpp::stop("Index in exch_idx is out of range.");
    }
    rxn_to_exch[j].push_back(k);
  }

  const int *outer_ptr = S.outerIndexPtr();
  const int *inner_ptr = S.innerIndexPtr();
  const double *val_ptr = S.valuePtr();

  // Detect uptake orientation per exchange (BiGG: S<0 & v<0; pos: S>0 & v>0).
  std::vector<bool> pos_uptake(k_e, false);
  std::vector<bool> can_uptake(k_e, false);
  for (HighsInt k = 0; k < k_e; ++k) {
    const HighsInt j = static_cast<HighsInt>(exch_idx[k]);
    double s_sum = 0.0;
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      s_sum += val_ptr[p];
    }
    if (s_sum > 0.0) {
      pos_uptake[k] = true;
      can_uptake[k] = (ub_c[j] > 0.0);
    } else {
      pos_uptake[k] = false;
      can_uptake[k] = (lb_c[j] < 0.0);
    }
  }

  const HighsInt off_v = 0;
  const HighsInt off_y = n;
  const HighsInt n_cols = n + k_e;

  const HighsInt r_bal = 0;
  const HighsInt r_bio = m;
  const HighsInt r_upt = m + 1;
  const HighsInt n_rows = m + 1 + k_e;

  HighsModel model;
  model.lp_.num_col_ = n_cols;
  model.lp_.num_row_ = n_rows;
  model.lp_.sense_ = ObjSense::kMinimize;
  model.lp_.offset_ = 0.0;

  model.lp_.col_cost_.assign(n_cols, 0.0);
  model.lp_.col_lower_.resize(n_cols);
  model.lp_.col_upper_.resize(n_cols);
  model.lp_.integrality_.assign(n_cols, HighsVarType::kContinuous);

  for (HighsInt j = 0; j < n; ++j) {
    model.lp_.col_lower_[off_v + j] = lb_c[j];
    model.lp_.col_upper_[off_v + j] = ub_c[j];
  }
  for (HighsInt k = 0; k < k_e; ++k) {
    model.lp_.col_cost_[off_y + k] = 1.0;
    model.lp_.col_lower_[off_y + k] = 0.0;
    model.lp_.col_upper_[off_y + k] = can_uptake[k] ? 1.0 : 0.0;
    model.lp_.integrality_[off_y + k] = HighsVarType::kInteger;
  }

  model.lp_.row_lower_.assign(n_rows, 0.0);
  model.lp_.row_upper_.assign(n_rows, 0.0);

  model.lp_.row_lower_[r_bio] = min_bio;
  model.lp_.row_upper_[r_bio] = kHighsInf;

  for (HighsInt k = 0; k < k_e; ++k) {
    if (!can_uptake[k]) {
      model.lp_.row_lower_[r_upt + k] = -kHighsInf;
      model.lp_.row_upper_[r_upt + k] = kHighsInf;
    } else if (pos_uptake[k]) {
      // v_j - ub_c[j] * y_k <= 0
      model.lp_.row_lower_[r_upt + k] = -kHighsInf;
      model.lp_.row_upper_[r_upt + k] = 0.0;
    } else {
      // v_j - lb_c[j] * y_k >= 0
      model.lp_.row_lower_[r_upt + k] = 0.0;
      model.lp_.row_upper_[r_upt + k] = kHighsInf;
    }
  }

  std::vector<HighsInt> &a_start = model.lp_.a_matrix_.start_;
  std::vector<HighsInt> &a_index = model.lp_.a_matrix_.index_;
  std::vector<double> &a_value = model.lp_.a_matrix_.value_;
  a_start.resize(n_cols + 1);

  for (HighsInt j = 0; j < n; ++j) {
    a_start[off_v + j] = static_cast<HighsInt>(a_index.size());
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      a_index.push_back(r_bal + static_cast<HighsInt>(inner_ptr[p]));
      a_value.push_back(val_ptr[p]);
    }
    if (j == bio_idx) {
      a_index.push_back(r_bio);
      a_value.push_back(1.0);
    }
    for (HighsInt k : rxn_to_exch[j]) {
      if (can_uptake[k]) {
        a_index.push_back(r_upt + k);
        a_value.push_back(1.0);
      }
    }
  }

  for (HighsInt k = 0; k < k_e; ++k) {
    const HighsInt j = static_cast<HighsInt>(exch_idx[k]);
    a_start[off_y + k] = static_cast<HighsInt>(a_index.size());
    if (can_uptake[k]) {
      a_index.push_back(r_upt + k);
      a_value.push_back(pos_uptake[k] ? -ub_c[j] : -lb_c[j]);
    }
  }
  a_start[n_cols] = static_cast<HighsInt>(a_index.size());

  model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  model.lp_.a_matrix_.num_col_ = n_cols;
  model.lp_.a_matrix_.num_row_ = n_rows;

  HighsSchedulerGuard highs_guard(n_threads);
  Highs highs;
  configure_highs_milp(highs, time_limit, mip_gap, n_threads);

  if (highs.passModel(std::move(model)) == HighsStatus::kError) {
    Rcpp::stop("Failed to pass minimal media MILP model to HiGHS.");
  }
  if (highs.run() == HighsStatus::kError) {
    Rcpp::stop("HiGHS failed while solving minimal media MILP.");
  }

  const HighsModelStatus model_status = highs.getModelStatus();
  const HighsInfo &info = highs.getInfo();
  const HighsSolution &sol = highs.getSolution();
  const bool valid_sol = has_valid_milp_solution(model_status, info);

  std::string status;
  int n_substrates = 0;
  std::vector<int> active_exch_indices;
  std::vector<double> fluxes;

  if (valid_sol && static_cast<HighsInt>(sol.col_value.size()) == n_cols) {
    status = highs.modelStatusToString(model_status);
    fluxes.assign(sol.col_value.begin(), sol.col_value.begin() + n);
    for (HighsInt k = 0; k < k_e; ++k) {
      if (sol.col_value[off_y + k] > 0.5) {
        active_exch_indices.push_back(exch_idx[k]);
      }
    }
    n_substrates = static_cast<int>(active_exch_indices.size());
  } else {
    status = (model_status == HighsModelStatus::kTimeLimit) ? "TimeLimit_NoSol"
                                                            : "Infeasible";
  }

  return Rcpp::List::create(
      Rcpp::Named("status") = status,
      Rcpp::Named("n_substrates") = n_substrates,
      Rcpp::Named("active_exch_indices") = active_exch_indices,
      Rcpp::Named("fluxes") = fluxes, Rcpp::Named("mip_gap") = info.mip_gap);
}
