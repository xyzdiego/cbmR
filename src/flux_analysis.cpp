// Batch LP grid solver for envelopes, phase planes, and robustness analysis.

#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// Solve with dual warm-start and automatic presolve fallback on solver error.
HighsModelStatus solve_grid_lp(Highs& highs,
                               const HighsBasis& warm_basis,
                               ObjSense sense,
                               bool reload_basis,
                               bool& basis_dirty) {
  highs.changeObjectiveSense(sense);
  if ((reload_basis || basis_dirty) && warm_basis.valid) {
    highs.setBasis(warm_basis);
    basis_dirty = false;
  }

  HighsStatus rs = highs.run();
  HighsModelStatus st = highs.getModelStatus();

  const bool clean_terminal =
      (st == HighsModelStatus::kOptimal ||
       st == HighsModelStatus::kInfeasible ||
       st == HighsModelStatus::kUnbounded);

  if (rs == HighsStatus::kError || !clean_terminal) {
    highs.clearSolver();
    highs.setOptionValue("presolve", "on");
    highs.run();
    st = highs.getModelStatus();
    highs.setOptionValue("presolve", "off");
    basis_dirty = true;
  } else if (st != HighsModelStatus::kOptimal) {
    basis_dirty = true;
  }

  return st;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List cpp_batch_lp_grid(const Rcpp::IntegerVector& s_p,
                             const Rcpp::IntegerVector& s_i,
                             const Rcpp::NumericVector& s_x,
                             int n_row,
                             int n_col,
                             const std::vector<double>& lb,
                             const std::vector<double>& ub,
                             const std::vector<double>& c,
                             bool maximize,
                             const Rcpp::IntegerMatrix& pert_cols,
                             const Rcpp::NumericMatrix& grid_lb,
                             const Rcpp::NumericMatrix& grid_ub,
                             int target_idx = -1,
                             bool eval_range = false,
                             int n_threads = 1) {
  if (n_row <= 0 || n_col <= 0) {
    Rcpp::stop("Stoichiometric matrix dimensions must be positive.");
  }
  if (static_cast<int>(s_p.size()) != n_col + 1) {
    Rcpp::stop("CSC column pointer length must equal n_col + 1.");
  }
  const int n_nz = static_cast<int>(s_i.size());
  if (static_cast<int>(s_x.size()) != n_nz) {
    Rcpp::stop("CSC index and value vectors must have the same length.");
  }
  if (s_p[0] != 0 || s_p[n_col] != n_nz) {
    Rcpp::stop("Invalid CSC column pointer endpoints.");
  }
  if (static_cast<int>(lb.size()) != n_col ||
      static_cast<int>(ub.size()) != n_col ||
      static_cast<int>(c.size()) != n_col) {
    Rcpp::stop("Dimensions of lb, ub, or c do not match n_col.");
  }
  if (target_idx < -1 || target_idx >= n_col) {
    Rcpp::stop("target_idx is out of range.");
  }

  const int n_grid = pert_cols.nrow();
  const int k_pert = pert_cols.ncol();
  if (grid_lb.nrow() != n_grid || grid_lb.ncol() != k_pert ||
      grid_ub.nrow() != n_grid || grid_ub.ncol() != k_pert) {
    Rcpp::stop("grid_lb and grid_ub dimensions must match pert_cols.");
  }

  if (n_grid == 0) {
    return Rcpp::List::create(
      Rcpp::Named("obj_val") = Rcpp::NumericVector(0),
      Rcpp::Named("min_flux") = Rcpp::NumericVector(0),
      Rcpp::Named("max_flux") = Rcpp::NumericVector(0),
      Rcpp::Named("status") = Rcpp::CharacterVector(0),
      Rcpp::Named("shadow_prices") = Rcpp::NumericMatrix(0, k_pert)
    );
  }

  // Validate CSC structure and copy into HiGHS buffers before OpenMP.
  std::vector<HighsInt> a_start(static_cast<std::size_t>(n_col) + 1u);
  for (int j = 0; j <= n_col; ++j) {
    if (s_p[j] == NA_INTEGER || s_p[j] < 0 || s_p[j] > n_nz) {
      Rcpp::stop("Invalid CSC column pointer value.");
    }
    if (j > 0 && s_p[j] < s_p[j - 1]) {
      Rcpp::stop("CSC column pointers must be non-decreasing.");
    }
    a_start[static_cast<std::size_t>(j)] = static_cast<HighsInt>(s_p[j]);
  }

  std::vector<HighsInt> a_index(static_cast<std::size_t>(n_nz));
  std::vector<double> a_value(static_cast<std::size_t>(n_nz));
  for (int k = 0; k < n_nz; ++k) {
    if (s_i[k] == NA_INTEGER || s_i[k] < 0 || s_i[k] >= n_row) {
      Rcpp::stop("CSC row index out of range.");
    }
    a_index[static_cast<std::size_t>(k)] = static_cast<HighsInt>(s_i[k]);
    a_value[static_cast<std::size_t>(k)] = s_x[k];
  }

  // Flatten grid perturbation inputs to plain C++ arrays (zero R API in OMP).
  const std::size_t grid_cells =
      static_cast<std::size_t>(n_grid) * static_cast<std::size_t>(k_pert);
  std::vector<HighsInt> pert_flat(grid_cells);
  std::vector<double> glb_flat(grid_cells);
  std::vector<double> gub_flat(grid_cells);

  for (int g = 0; g < n_grid; ++g) {
    for (int p = 0; p < k_pert; ++p) {
      const int col = pert_cols(g, p);
      if (col == NA_INTEGER || col < 0 || col >= n_col) {
        Rcpp::stop("Perturbed column index out of range.");
      }
      const std::size_t pos =
          static_cast<std::size_t>(g) * static_cast<std::size_t>(k_pert) +
          static_cast<std::size_t>(p);
      pert_flat[pos] = static_cast<HighsInt>(col);
      glb_flat[pos] = grid_lb(g, p);
      gub_flat[pos] = grid_ub(g, p);
    }
  }

  // Assemble base LP model.
  HighsModel base_model;
  base_model.lp_.num_col_ = static_cast<HighsInt>(n_col);
  base_model.lp_.num_row_ = static_cast<HighsInt>(n_row);
  base_model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  base_model.lp_.offset_ = 0.0;
  if (target_idx >= 0) {
    base_model.lp_.col_cost_.assign(static_cast<std::size_t>(n_col), 0.0);
    base_model.lp_.col_cost_[static_cast<std::size_t>(target_idx)] = 1.0;
  } else {
    base_model.lp_.col_cost_ = c;
  }
  base_model.lp_.col_lower_ = lb;
  base_model.lp_.col_upper_ = ub;
  base_model.lp_.row_lower_.assign(static_cast<std::size_t>(n_row), 0.0);
  base_model.lp_.row_upper_.assign(static_cast<std::size_t>(n_row), 0.0);
  base_model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  base_model.lp_.a_matrix_.num_col_ = static_cast<HighsInt>(n_col);
  base_model.lp_.a_matrix_.num_row_ = static_cast<HighsInt>(n_row);
  base_model.lp_.a_matrix_.start_ = std::move(a_start);
  base_model.lp_.a_matrix_.index_ = std::move(a_index);
  base_model.lp_.a_matrix_.value_ = std::move(a_value);

  // Solve wild-type base LP(s) once to capture dual warm-start basis.
  reset_highs_scheduler(true);
  HighsBasis wt_basis;
  HighsBasis wt_basis_min;
  HighsBasis wt_basis_max;

  {
    Highs wt_highs;
    wt_highs.setOptionValue("output_flag", false);
    wt_highs.setOptionValue("parallel", "off");
    wt_highs.setOptionValue("threads", 1);
    if (wt_highs.passModel(base_model) == HighsStatus::kError) {
      Rcpp::stop("Failed to pass base LP model to HiGHS.");
    }
    if (!eval_range) {
      if (wt_highs.run() != HighsStatus::kError &&
          wt_highs.getModelStatus() == HighsModelStatus::kOptimal) {
        wt_basis = wt_highs.getBasis();
      }
    } else {
      wt_highs.changeObjectiveSense(ObjSense::kMinimize);
      if (wt_highs.run() != HighsStatus::kError &&
          wt_highs.getModelStatus() == HighsModelStatus::kOptimal) {
        wt_basis_min = wt_highs.getBasis();
      }
      wt_highs.changeObjectiveSense(ObjSense::kMaximize);
      if (wt_highs.run() != HighsStatus::kError &&
          wt_highs.getModelStatus() == HighsModelStatus::kOptimal) {
        wt_basis_max = wt_highs.getBasis();
      }
    }
  }

  std::vector<double> out_obj(static_cast<std::size_t>(n_grid), NA_REAL);
  std::vector<double> out_min(static_cast<std::size_t>(n_grid), NA_REAL);
  std::vector<double> out_max(static_cast<std::size_t>(n_grid), NA_REAL);
  std::vector<std::string> out_status(static_cast<std::size_t>(n_grid),
                                      "Notset");
  std::vector<double> out_sp(grid_cells, NA_REAL);

  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;
  const ObjSense base_sense =
      maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  reset_highs_scheduler(true);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("parallel", "off");
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    highs.setOptionValue("presolve", "off");
    highs.passModel(base_model);

    if (!eval_range && wt_basis.valid) {
      highs.setBasis(wt_basis);
    }
    bool basis_dirty = false;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int g = 0; g < n_grid; ++g) {
      const std::size_t row_off =
          static_cast<std::size_t>(g) * static_cast<std::size_t>(k_pert);

      bool valid_bounds = true;
      for (int p = 0; p < k_pert; ++p) {
        const double lo = glb_flat[row_off + static_cast<std::size_t>(p)];
        const double hi = gub_flat[row_off + static_cast<std::size_t>(p)];
        if (std::isnan(lo) || std::isnan(hi) || lo > hi) {
          valid_bounds = false;
          break;
        }
      }
      if (!valid_bounds) {
        out_status[static_cast<std::size_t>(g)] = "InvalidBounds";
        continue;
      }

      for (int p = 0; p < k_pert; ++p) {
        const std::size_t pos = row_off + static_cast<std::size_t>(p);
        highs.changeColBounds(pert_flat[pos], glb_flat[pos], gub_flat[pos]);
      }

      if (!eval_range) {
        const HighsModelStatus st = solve_grid_lp(
            highs, wt_basis, base_sense, false, basis_dirty);
        out_status[static_cast<std::size_t>(g)] = highs.modelStatusToString(st);
        if (st == HighsModelStatus::kOptimal) {
          out_obj[static_cast<std::size_t>(g)] = highs.getObjectiveValue();
          const HighsSolution& sol = highs.getSolution();
          if (static_cast<int>(sol.col_dual.size()) == n_col) {
            for (int p = 0; p < k_pert; ++p) {
              const std::size_t pos = row_off + static_cast<std::size_t>(p);
              const std::size_t col_u =
                  static_cast<std::size_t>(pert_flat[pos]);
              out_sp[pos] = sol.col_dual[col_u];
            }
          }
        }
      } else {
        const HighsModelStatus st_min = solve_grid_lp(
            highs, wt_basis_min, ObjSense::kMinimize, true, basis_dirty);
        if (st_min == HighsModelStatus::kOptimal) {
          const double v_min = highs.getObjectiveValue();
          out_min[static_cast<std::size_t>(g)] = v_min;
          if (!maximize) {
            out_obj[static_cast<std::size_t>(g)] = v_min;
            const HighsSolution& sol = highs.getSolution();
            if (static_cast<int>(sol.col_dual.size()) == n_col) {
              for (int p = 0; p < k_pert; ++p) {
                const std::size_t pos = row_off + static_cast<std::size_t>(p);
                const std::size_t col_u =
                    static_cast<std::size_t>(pert_flat[pos]);
                out_sp[pos] = sol.col_dual[col_u];
              }
            }
          }
        }

        const HighsModelStatus st_max = solve_grid_lp(
            highs, wt_basis_max, ObjSense::kMaximize, true, basis_dirty);
        if (st_max == HighsModelStatus::kOptimal) {
          const double v_max = highs.getObjectiveValue();
          out_max[static_cast<std::size_t>(g)] = v_max;
          if (maximize) {
            out_obj[static_cast<std::size_t>(g)] = v_max;
            const HighsSolution& sol = highs.getSolution();
            if (static_cast<int>(sol.col_dual.size()) == n_col) {
              for (int p = 0; p < k_pert; ++p) {
                const std::size_t pos = row_off + static_cast<std::size_t>(p);
                const std::size_t col_u =
                    static_cast<std::size_t>(pert_flat[pos]);
                out_sp[pos] = sol.col_dual[col_u];
              }
            }
          }
        }

        if (st_min == HighsModelStatus::kOptimal &&
            st_max == HighsModelStatus::kOptimal) {
          out_status[static_cast<std::size_t>(g)] = "Optimal";
        } else if (st_max != HighsModelStatus::kOptimal) {
          out_status[static_cast<std::size_t>(g)] =
              highs.modelStatusToString(st_max);
        } else {
          out_status[static_cast<std::size_t>(g)] =
              highs.modelStatusToString(st_min);
        }
      }

      // Restore base column bounds for next grid point.
      for (int p = k_pert - 1; p >= 0; --p) {
        const HighsInt col = pert_flat[row_off + static_cast<std::size_t>(p)];
        const std::size_t col_u = static_cast<std::size_t>(col);
        highs.changeColBounds(col, lb[col_u], ub[col_u]);
      }
    }
  }

  Rcpp::NumericVector r_obj(out_obj.begin(), out_obj.end());
  Rcpp::NumericVector r_min(out_min.begin(), out_min.end());
  Rcpp::NumericVector r_max(out_max.begin(), out_max.end());
  Rcpp::CharacterVector r_status(n_grid);
  for (int g = 0; g < n_grid; ++g) {
    r_status[g] = out_status[static_cast<std::size_t>(g)];
  }
  Rcpp::NumericMatrix r_sp(n_grid, k_pert);
  for (int g = 0; g < n_grid; ++g) {
    const std::size_t row_off =
        static_cast<std::size_t>(g) * static_cast<std::size_t>(k_pert);
    for (int p = 0; p < k_pert; ++p) {
      r_sp(g, p) = out_sp[row_off + static_cast<std::size_t>(p)];
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("obj_val") = r_obj,
    Rcpp::Named("min_flux") = r_min,
    Rcpp::Named("max_flux") = r_max,
    Rcpp::Named("status") = r_status,
    Rcpp::Named("shadow_prices") = r_sp
  );
}
