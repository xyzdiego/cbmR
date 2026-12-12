#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export]]
Rcpp::List cpp_find_dead_ends(const Eigen::MappedSparseMatrix<double>& S,
                              const std::vector<double>& lb,
                              const std::vector<double>& ub) {
  const int m = static_cast<int>(S.rows());
  const int n = static_cast<int>(S.cols());
  const double tol = 1e-12;

  if (static_cast<int>(lb.size()) != n || static_cast<int>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  std::vector<std::vector<int>> met_to_rxns(m);
  for (int j = 0; j < n; ++j) {
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      if (std::abs(val_ptr[p]) > tol) {
        met_to_rxns[inner_ptr[p]].push_back(j);
      }
    }
  }

  std::vector<bool> rxn_active(n, false);
  std::vector<bool> rxn_dead(n, false);
  for (int j = 0; j < n; ++j) {
    if (ub[j] > tol || lb[j] < -tol) {
      rxn_active[j] = true;
    }
  }

  std::vector<bool> met_dead(m, false);
  std::vector<int> root_no_prod;
  std::vector<int> root_no_cons;
  std::vector<int> prod_cnt(m, 0);
  std::vector<int> cons_cnt(m, 0);
  std::vector<int> deg_cnt(m, 0);

  int iterations = 0;
  bool changed = true;

  while (changed) {
    changed = false;
    ++iterations;

    std::fill(prod_cnt.begin(), prod_cnt.end(), 0);
    std::fill(cons_cnt.begin(), cons_cnt.end(), 0);
    std::fill(deg_cnt.begin(), deg_cnt.end(), 0);

    for (int j = 0; j < n; ++j) {
      if (!rxn_active[j]) {
        continue;
      }
      const bool can_fwd = (ub[j] > tol);
      const bool can_rev = (lb[j] < -tol);

      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        const double s_ij = val_ptr[p];
        if (std::abs(s_ij) <= tol) {
          continue;
        }
        const int i = inner_ptr[p];
        ++deg_cnt[i];
        if (s_ij > 0.0) {
          if (can_fwd) ++prod_cnt[i];
          if (can_rev) ++cons_cnt[i];
        } else {
          if (can_fwd) ++cons_cnt[i];
          if (can_rev) ++prod_cnt[i];
        }
      }
    }

    for (int i = 0; i < m; ++i) {
      if (met_dead[i]) {
        continue;
      }
      if (deg_cnt[i] <= 1 || prod_cnt[i] == 0 || cons_cnt[i] == 0) {
        if (iterations == 1) {
          if (prod_cnt[i] == 0) root_no_prod.push_back(i);
          if (cons_cnt[i] == 0) root_no_cons.push_back(i);
        }
        met_dead[i] = true;
        changed = true;
        for (int j : met_to_rxns[i]) {
          if (rxn_active[j]) {
            rxn_active[j] = false;
            rxn_dead[j] = true;
          }
        }
      }
    }
  }

  std::vector<int> dead_mets;
  for (int i = 0; i < m; ++i) {
    if (met_dead[i]) {
      dead_mets.push_back(i);
    }
  }

  std::vector<int> dead_rxns;
  for (int j = 0; j < n; ++j) {
    if (rxn_dead[j]) {
      dead_rxns.push_back(j);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("dead_end_mets") = dead_mets,
    Rcpp::Named("dead_end_rxns") = dead_rxns,
    Rcpp::Named("root_no_production") = root_no_prod,
    Rcpp::Named("root_no_consumption") = root_no_cons,
    Rcpp::Named("iterations") = iterations
  );
}

// [[Rcpp::export]]
Rcpp::DataFrame cpp_double_gene_ko(
    const Eigen::MappedSparseMatrix<double>& S,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    const std::vector<double>& c,
    Rcpp::CharacterVector gpr_rules,
    Rcpp::CharacterVector genes,
    double lethal_frac = 0.01,
    int n_threads = 1,
    bool only_lethal = false,
    bool maximize = true) {
  const HighsInt n_row = static_cast<HighsInt>(S.rows());
  const HighsInt n_col = static_cast<HighsInt>(S.cols());
  const HighsInt n_nz = static_cast<HighsInt>(S.nonZeros());

  if (static_cast<HighsInt>(lb.size()) != n_col ||
      static_cast<HighsInt>(ub.size()) != n_col ||
      static_cast<HighsInt>(c.size()) != n_col ||
      static_cast<HighsInt>(gpr_rules.size()) != n_col) {
    Rcpp::stop("Input vector dimensions do not match S.");
  }

  const int n_genes = static_cast<int>(genes.size());
  std::vector<std::string> genes_vec(n_genes);
  for (int g = 0; g < n_genes; ++g) {
    if (!Rcpp::CharacterVector::is_na(genes[g])) {
      genes_vec[g] = Rcpp::as<std::string>(genes[g]);
    }
  }

  CompiledGprSet gpr_set = compile_gpr_rules(gpr_rules, genes);

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  HighsModel base_model;
  base_model.lp_.num_col_ = n_col;
  base_model.lp_.num_row_ = n_row;
  base_model.lp_.sense_ = maximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  base_model.lp_.offset_ = 0.0;
  base_model.lp_.col_cost_ = c;
  base_model.lp_.col_lower_ = lb;
  base_model.lp_.col_upper_ = ub;
  base_model.lp_.row_lower_.assign(n_row, 0.0);
  base_model.lp_.row_upper_.assign(n_row, 0.0);

  base_model.lp_.a_matrix_.format_ = MatrixFormat::kColwise;
  base_model.lp_.a_matrix_.num_col_ = n_col;
  base_model.lp_.a_matrix_.num_row_ = n_row;
  base_model.lp_.a_matrix_.start_.assign(outer_ptr, outer_ptr + n_col + 1);
  base_model.lp_.a_matrix_.index_.assign(inner_ptr, inner_ptr + n_nz);
  base_model.lp_.a_matrix_.value_.assign(val_ptr, val_ptr + n_nz);

  Highs wt_highs;
  wt_highs.setOptionValue("output_flag", false);
  wt_highs.setOptionValue("parallel", "off");
  wt_highs.setOptionValue("threads", 1);
  wt_highs.passModel(base_model);
  wt_highs.run();

  auto empty_df = []() {
    return Rcpp::DataFrame::create(
      Rcpp::Named("gene_1") = Rcpp::CharacterVector(0),
      Rcpp::Named("gene_2") = Rcpp::CharacterVector(0),
      Rcpp::Named("obj_val") = Rcpp::NumericVector(0),
      Rcpp::Named("epistasis") = Rcpp::NumericVector(0),
      Rcpp::Named("is_synthetic_lethal") = Rcpp::LogicalVector(0)
    );
  };

  if (wt_highs.getModelStatus() != HighsModelStatus::kOptimal) {
    return empty_df();
  }
  const double z_wt = wt_highs.getObjectiveValue();
  if (maximize && z_wt <= 1e-12) {
    return empty_df();
  }
  const double z_denom = (std::abs(z_wt) > 1e-12) ? z_wt : 1.0;
  const double lethal_thresh = lethal_frac * z_wt;
  const std::vector<double> v_wt = wt_highs.getSolution().col_value;
  const HighsBasis wt_basis = wt_highs.getBasis();
  const bool has_v_wt = (static_cast<HighsInt>(v_wt.size()) == n_col);
  const double zero_tol = 1e-9;

  std::vector<int> gpr_genes;
  gpr_genes.reserve(n_genes);
  for (int g = 0; g < n_genes; ++g) {
    if (!gpr_set.gene_to_rxns[g].empty()) {
      gpr_genes.push_back(g);
    }
  }

  const double nonopt_ko_val = maximize ? 0.0 : NA_REAL;

  // Screen single knockouts to exclude individually essential genes.
  const int n_gpr_g = static_cast<int>(gpr_genes.size());
  std::vector<double> single_obj(n_gpr_g, z_wt);
  std::vector<double> gene_fitness(n_genes, 1.0);
  const int threads = (n_threads > 0) ? n_threads : 1;
  reset_highs_scheduler();

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs highs;
    bool basis_dirty = false;
    init_ko_worker_highs(highs, base_model, wt_basis, basis_dirty);
    std::vector<uint8_t> gene_active(n_genes, 1u);
    std::vector<uint8_t> stack_buf(gpr_set.max_stack_depth + 4, 0u);
    std::vector<HighsInt> blocked_rxns;
    blocked_rxns.reserve(64);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (int idx = 0; idx < n_gpr_g; ++idx) {
      const int g = gpr_genes[idx];
      gene_active[g] = 0u;
      blocked_rxns.clear();

      for (int r : gpr_set.gene_to_rxns[g]) {
        if (!eval_rpn_rule(
                gpr_set.rxn_rpn[r], gene_active, stack_buf.data())) {
          blocked_rxns.push_back(static_cast<HighsInt>(r));
        }
      }
      gene_active[g] = 1u;

      if (blocked_rxns.empty()) {
        continue;
      }
      if (has_v_wt) {
        bool all_zero_wt = true;
        for (HighsInt j : blocked_rxns) {
          if (std::abs(v_wt[j]) >= zero_tol) {
            all_zero_wt = false;
            break;
          }
        }
        if (all_zero_wt) {
          continue;
        }
      }

      for (HighsInt j : blocked_rxns) {
        highs.changeColBounds(j, 0.0, 0.0);
      }
      const HighsModelStatus st =
          run_warm_ko_lp(highs, wt_basis, basis_dirty);
      if (st == HighsModelStatus::kOptimal) {
        single_obj[idx] = highs.getObjectiveValue();
      } else {
        single_obj[idx] = nonopt_ko_val;
      }
      for (HighsInt j : blocked_rxns) {
        highs.changeColBounds(j, lb[j], ub[j]);
      }
      if (wt_basis.valid) {
        basis_dirty = true;
      }
    }
  }

  std::vector<int> cand_genes;
  cand_genes.reserve(n_gpr_g);
  for (int idx = 0; idx < n_gpr_g; ++idx) {
    const bool s_fin = std::isfinite(single_obj[idx]);
    gene_fitness[gpr_genes[idx]] = s_fin ? (single_obj[idx] / z_denom)
                                         : NA_REAL;
    const bool viable = maximize
        ? (s_fin && (single_obj[idx] > lethal_thresh))
        : s_fin;
    if (viable) {
      cand_genes.push_back(gpr_genes[idx]);
    }
  }

  const std::size_t k_cand = cand_genes.size();
  std::vector<std::pair<int, int>> pairs;
  if (k_cand >= 2) {
    pairs.reserve((k_cand * (k_cand - 1)) / 2);
    for (std::size_t a = 0; a < k_cand; ++a) {
      for (std::size_t b = a + 1; b < k_cand; ++b) {
        pairs.push_back({cand_genes[a], cand_genes[b]});
      }
    }
  }

  const std::size_t n_pairs = pairs.size();
  if (n_pairs == 0) {
    return empty_df();
  }

  std::vector<double> pair_obj(n_pairs, z_wt);
  std::vector<double> pair_epi(n_pairs, 0.0);
  std::vector<int> pair_lethal(n_pairs, 0);
  reset_highs_scheduler();

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    Highs highs;
    bool basis_dirty = false;
    init_ko_worker_highs(highs, base_model, wt_basis, basis_dirty);
    std::vector<uint8_t> gene_active(n_genes, 1u);
    std::vector<uint8_t> stack_buf(gpr_set.max_stack_depth + 4, 0u);
    std::vector<int> cand_rxns;
    std::vector<HighsInt> blocked_rxns;
    cand_rxns.reserve(128);
    blocked_rxns.reserve(128);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (std::size_t p = 0; p < n_pairs; ++p) {
      const int g1 = pairs[p].first;
      const int g2 = pairs[p].second;

      cand_rxns.clear();
      const std::vector<int>& r1 = gpr_set.gene_to_rxns[g1];
      const std::vector<int>& r2 = gpr_set.gene_to_rxns[g2];
      std::set_union(
        r1.begin(), r1.end(),
        r2.begin(), r2.end(),
        std::back_inserter(cand_rxns)
      );

      gene_active[g1] = 0u;
      gene_active[g2] = 0u;
      blocked_rxns.clear();
      for (int r : cand_rxns) {
        if (!eval_rpn_rule(
                gpr_set.rxn_rpn[r], gene_active, stack_buf.data())) {
          blocked_rxns.push_back(static_cast<HighsInt>(r));
        }
      }
      gene_active[g1] = 1u;
      gene_active[g2] = 1u;

      double obj_val = z_wt;
      if (!blocked_rxns.empty()) {
        bool all_zero_wt = has_v_wt;
        if (all_zero_wt) {
          for (HighsInt j : blocked_rxns) {
            if (std::abs(v_wt[j]) >= zero_tol) {
              all_zero_wt = false;
              break;
            }
          }
        }
        if (!all_zero_wt) {
          for (HighsInt j : blocked_rxns) {
            highs.changeColBounds(j, 0.0, 0.0);
          }
          const HighsModelStatus st =
              run_warm_ko_lp(highs, wt_basis, basis_dirty);
          if (st == HighsModelStatus::kOptimal) {
            obj_val = highs.getObjectiveValue();
          } else {
            obj_val = nonopt_ko_val;
          }
          for (HighsInt j : blocked_rxns) {
            highs.changeColBounds(j, lb[j], ub[j]);
          }
          if (wt_basis.valid) {
            basis_dirty = true;
          }
        }
      }

      const bool p_fin = std::isfinite(obj_val);
      pair_obj[p] = obj_val;
      if (p_fin && std::isfinite(gene_fitness[g1]) &&
          std::isfinite(gene_fitness[g2])) {
        pair_epi[p] =
            (obj_val / z_denom) - (gene_fitness[g1] * gene_fitness[g2]);
      } else {
        pair_epi[p] = NA_REAL;
      }
      pair_lethal[p] = maximize
          ? ((!p_fin || obj_val <= lethal_thresh) ? 1 : 0)
          : (p_fin ? 0 : 1);
    }
  }

  std::size_t n_out = n_pairs;
  if (only_lethal) {
    n_out = 0;
    for (std::size_t p = 0; p < n_pairs; ++p) {
      if (pair_lethal[p] != 0) {
        ++n_out;
      }
    }
  }

  Rcpp::CharacterVector out_g1(n_out);
  Rcpp::CharacterVector out_g2(n_out);
  Rcpp::NumericVector out_obj(n_out);
  Rcpp::NumericVector out_epi(n_out);
  Rcpp::LogicalVector out_sl(n_out);

  std::size_t dst = 0;
  for (std::size_t p = 0; p < n_pairs; ++p) {
    if (only_lethal && pair_lethal[p] == 0) {
      continue;
    }
    out_g1[dst] = genes_vec[pairs[p].first];
    out_g2[dst] = genes_vec[pairs[p].second];
    out_obj[dst] = pair_obj[p];
    out_epi[dst] = pair_epi[p];
    out_sl[dst] = (pair_lethal[p] != 0);
    ++dst;
  }

  return Rcpp::DataFrame::create(
    Rcpp::Named("gene_1") = out_g1,
    Rcpp::Named("gene_2") = out_g2,
    Rcpp::Named("obj_val") = out_obj,
    Rcpp::Named("epistasis") = out_epi,
    Rcpp::Named("is_synthetic_lethal") = out_sl
  );
}
