#include "cbm_types.h"
#include <Eigen/SparseCholesky>
#include <Highs.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export]]
Rcpp::List cpp_generate_warmup_pts(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    const std::vector<double>& c,
    double opt_frac = 0.0,
    int n_warm = 0,
    int n_threads = 1,
    unsigned int seed = 42,
    bool maximize = true) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or c do not match S.");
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
  fba_model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
  fba_model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
  fba_model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

  const bool has_obj_constr = (opt_frac > 0.0) && (n_obj_nz > 0);
  double req_obj = NA_REAL;

  if (has_obj_constr) {
    Highs h_base;
    h_base.setOptionValue("output_flag", false);
    h_base.setOptionValue("parallel", "off");
    h_base.setOptionValue("threads", 1);
    h_base.passModel(fba_model);
    h_base.run();
    if (h_base.getModelStatus() != HighsModelStatus::kOptimal) {
      Rcpp::stop("Base FBA did not reach optimality for ACHRS warmup.");
    }
    const double z_opt = h_base.getObjectiveValue();
    const double tol = std::max(1e-7, 1e-7 * std::abs(z_opt));
    req_obj = maximize
        ? (z_opt - (1.0 - opt_frac) * std::abs(z_opt) - tol)
        : (z_opt + (1.0 - opt_frac) * std::abs(z_opt) + tol);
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

  if (!has_obj_constr) {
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
      base_model.lp_.row_lower_[n_row] = req_obj;
      base_model.lp_.row_upper_[n_row] = kHighsInf;
    } else {
      base_model.lp_.row_lower_[n_row] = -kHighsInf;
      base_model.lp_.row_upper_[n_row] = req_obj;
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

  // Cover all reactions for networks up to 3000 rxns (or evenly shuffled).
  const int default_warm =
      std::max(200, std::min(static_cast<int>(2 * n_col), 6000));
  const int total_warm = (n_warm >= 2) ? n_warm : default_warm;
  const int n_pairs = (total_warm + 1) / 2;

  std::vector<HighsInt> rxn_order(n_col);
  std::iota(rxn_order.begin(), rxn_order.end(), 0);
  std::mt19937_64 perm_rng(static_cast<std::uint64_t>(seed) + 7919ULL);
  std::shuffle(rxn_order.begin(), rxn_order.end(), perm_rng);

  Rcpp::NumericMatrix warm_pts(n_col, 2 * n_pairs);
  Eigen::Map<Eigen::MatrixXd> warm_map(warm_pts.begin(), n_col, 2 * n_pairs);
  std::vector<uint8_t> col_valid(2 * n_pairs, 0u);

  Highs h_init;
  h_init.setOptionValue("output_flag", false);
  h_init.setOptionValue("parallel", "off");
  h_init.setOptionValue("threads", 1);
  h_init.passModel(base_model);
  h_init.run();
  if (h_init.getModelStatus() != HighsModelStatus::kOptimal) {
    Rcpp::stop("Feasible polytope is empty for ACHRS warmup.");
  }
  const HighsBasis init_basis = h_init.getBasis();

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
    highs.setOptionValue("presolve", "off");
    highs.passModel(base_model);
    if (init_basis.valid) {
      highs.setBasis(init_basis);
    }

    auto solve_with_fallback = [&](ObjSense sense) -> HighsModelStatus {
      highs.changeObjectiveSense(sense);
      highs.run();
      HighsModelStatus st = highs.getModelStatus();
      if (st != HighsModelStatus::kOptimal) {
        highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
        highs.setOptionValue("presolve", "on");
        highs.run();
        st = highs.getModelStatus();
        highs.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
        highs.setOptionValue("presolve", "off");
      }
      return st;
    };

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int p = 0; p < n_pairs; ++p) {
      const HighsInt j = rxn_order[static_cast<std::size_t>(p) % n_col];
      highs.changeColCost(j, 1.0);

      if (solve_with_fallback(ObjSense::kMinimize) ==
          HighsModelStatus::kOptimal) {
        const HighsSolution& min_sol = highs.getSolution();
        if (static_cast<HighsInt>(min_sol.col_value.size()) == n_col) {
          for (HighsInt i = 0; i < n_col; ++i) {
            warm_map(i, 2 * p) = min_sol.col_value[i];
          }
          col_valid[2 * p] = 1u;
        }
      }

      if (solve_with_fallback(ObjSense::kMaximize) ==
          HighsModelStatus::kOptimal) {
        const HighsSolution& max_sol = highs.getSolution();
        if (static_cast<HighsInt>(max_sol.col_value.size()) == n_col) {
          for (HighsInt i = 0; i < n_col; ++i) {
            warm_map(i, 2 * p + 1) = max_sol.col_value[i];
          }
          col_valid[2 * p + 1] = 1u;
        }
      }

      highs.changeColCost(j, 0.0);
    }
  }

  int n_ok = 0;
  for (int k = 0; k < 2 * n_pairs; ++k) {
    if (col_valid[k]) {
      ++n_ok;
    }
  }
  if (n_ok < 2) {
    Rcpp::stop("Could not generate at least 2 valid warmup points for ACHRS.");
  }

  Rcpp::NumericMatrix clean_warm(n_col, n_ok);
  Eigen::Map<Eigen::MatrixXd> clean_map(clean_warm.begin(), n_col, n_ok);
  int dst = 0;
  for (int k = 0; k < 2 * n_pairs; ++k) {
    if (col_valid[k]) {
      clean_map.col(dst++) = warm_map.col(k);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("warmup_pts") = clean_warm,
    Rcpp::Named("req_obj") = has_obj_constr ? req_obj : NA_REAL
  );
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_sample_achrs(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    Rcpp::NumericMatrix warmup_pts,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    const std::vector<double>& c_obj,
    double req_obj,
    int n_samples,
    int thinning = 100,
    int n_threads = 1,
    unsigned int seed = 42,
    int burn_in = 100,
    bool maximize = true) {
  const int m = static_cast<int>(S.rows());
  const int n = warmup_pts.nrow();
  const int n_warm = warmup_pts.ncol();

  if (static_cast<int>(S.cols()) != n || static_cast<int>(lb.size()) != n ||
      static_cast<int>(ub.size()) != n) {
    Rcpp::stop("Dimensions of S, lb, or ub do not match warmup_pts.");
  }
  if (n_warm < 2) {
    Rcpp::stop("warmup_pts must contain at least 2 columns.");
  }
  if (n_samples < 1 || thinning < 1 || burn_in < 0) {
    Rcpp::stop("n_samples and thinning must be >= 1; burn_in must be >= 0.");
  }

  const bool has_obj_constr =
      (!Rcpp::NumericVector::is_na(req_obj) && std::isfinite(req_obj) &&
       static_cast<int>(c_obj.size()) == n);
  Eigen::VectorXd c_vec(n);
  if (has_obj_constr) {
    for (int j = 0; j < n; ++j) {
      c_vec[j] = c_obj[j];
    }
  }

  // Pre-factor regularized S * S^T once for occasional drift re-projection.
  Eigen::SparseMatrix<double> St = S.transpose();
  Eigen::SparseMatrix<double> SSt = S * St;
  Eigen::SparseMatrix<double> reg_id(m, m);
  reg_id.setIdentity();
  SSt += 1e-13 * reg_id;
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt;
  ldlt.compute(SSt);
  const bool can_reproject = (ldlt.info() == Eigen::Success);

  Eigen::Map<const Eigen::MatrixXd> warm_mat(warmup_pts.begin(), n, n_warm);
  const Eigen::VectorXd init_center = warm_mat.rowwise().mean();

  Rcpp::NumericMatrix samples(n, n_samples);
  Eigen::Map<Eigen::MatrixXd> out_mat(samples.begin(), n, n_samples);

  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    int tid = 0;
    int num_t = 1;
#ifdef _OPENMP
    tid = omp_get_thread_num();
    num_t = omp_get_num_threads();
#endif

    const int chunk = n_samples / num_t;
    const int rem = n_samples % num_t;
    const int s_start = tid * chunk + std::min(tid, rem);
    const int s_end = s_start + chunk + ((tid < rem) ? 1 : 0);

    std::mt19937_64 rng(static_cast<std::uint64_t>(seed) +
                        static_cast<std::uint64_t>(tid) * 10007ULL);
    std::uniform_int_distribution<int> col_dist(0, n_warm - 1);
    std::uniform_real_distribution<double> unif_01(0.0, 1.0);

    Eigen::VectorXd center = init_center;
    Eigen::VectorXd v_curr =
        0.5 * init_center + 0.5 * warm_mat.col(tid % n_warm);
    Eigen::VectorXd d(n);
    Eigen::VectorXd resid(m);
    Eigen::VectorXd v_cand(n);
    double n_pts = static_cast<double>(n_warm);
    const double inf = std::numeric_limits<double>::infinity();
    int steps_since_check = 0;

    auto maybe_reproject = [&]() {
      if (!can_reproject) {
        return;
      }
      resid.noalias() = S * v_curr;
      const double err = resid.lpNorm<Eigen::Infinity>();
      if (err > 1e-9) {
        Eigen::VectorXd y = ldlt.solve(resid);
        v_cand.noalias() = v_curr - St * y;
        bool in_box = true;
        for (int j = 0; j < n; ++j) {
          if (v_cand[j] < lb[j] - 1e-8 || v_cand[j] > ub[j] + 1e-8) {
            in_box = false;
            break;
          }
          if (v_cand[j] < lb[j]) v_cand[j] = lb[j];
          if (v_cand[j] > ub[j]) v_cand[j] = ub[j];
        }
        if (in_box && has_obj_constr) {
          const double cand_obj = c_vec.dot(v_cand);
          if (maximize ? (cand_obj < req_obj - 1e-7)
                       : (cand_obj > req_obj + 1e-7)) {
            in_box = false;
          }
        }
        if (in_box) {
          v_curr = v_cand;
        }
      }
    };

    auto advance_step = [&]() {
      const int w_idx = col_dist(rng);
      d = warm_mat.col(w_idx) - center;
      const double d_norm = d.norm();
      if (d_norm <= 1e-14) {
        return;
      }
      d /= d_norm;

      double step_min = -inf;
      double step_max = inf;

      for (int j = 0; j < n; ++j) {
        const double dj = d[j];
        if (std::abs(dj) > 1e-12) {
          const double dist_lb = std::min(0.0, lb[j] - v_curr[j]);
          const double dist_ub = std::max(0.0, ub[j] - v_curr[j]);
          const double t_lo = dist_lb / dj;
          const double t_hi = dist_ub / dj;
          if (dj > 0.0) {
            step_min = std::max(step_min, t_lo);
            step_max = std::min(step_max, t_hi);
          } else {
            step_min = std::max(step_min, t_hi);
            step_max = std::min(step_max, t_lo);
          }
        }
      }

      if (has_obj_constr) {
        const double cd = c_vec.dot(d);
        if (std::abs(cd) > 1e-12) {
          const double slack = req_obj - c_vec.dot(v_curr);
          const double t_obj = slack / cd;
          if (maximize) {
            if (cd > 0.0) {
              step_min = std::max(step_min, t_obj);
            } else {
              step_max = std::min(step_max, t_obj);
            }
          } else {
            if (cd > 0.0) {
              step_max = std::min(step_max, t_obj);
            } else {
              step_min = std::max(step_min, t_obj);
            }
          }
        }
      }

      if (std::isfinite(step_min) && std::isfinite(step_max) &&
          step_max > step_min) {
        const double mid = 0.5 * (step_min + step_max);
        const double half = 0.5 * (step_max - step_min) * (1.0 - 1e-12);
        const double alpha = (mid - half) + unif_01(rng) * (2.0 * half);
        v_curr.noalias() += alpha * d;
        center = (n_pts * center + v_curr) / (n_pts + 1.0);
        n_pts += 1.0;
        if (++steps_since_check >= 500) {
          maybe_reproject();
          steps_since_check = 0;
        }
      }
    };

    for (int b = 0; b < burn_in; ++b) {
      advance_step();
    }
    maybe_reproject();
    for (int s = s_start; s < s_end; ++s) {
      for (int step = 0; step < thinning; ++step) {
        advance_step();
      }
      maybe_reproject();
      out_mat.col(s) = v_curr;
    }
  }

  return samples;
}
