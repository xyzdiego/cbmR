#include "cbm_types.h"
#include <Highs.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

class GprRpnCompiler {
 public:
  GprRpnCompiler(const std::string& expr,
                 const std::unordered_map<std::string, int>& gene_map,
                 int rxn_idx,
                 std::vector<GprInstruction>& out_rpn,
                 std::vector<std::vector<int>>& gene_to_rxns,
                 int& unknown_refs)
      : expr_(expr),
        gene_map_(gene_map),
        rxn_idx_(rxn_idx),
        out_rpn_(out_rpn),
        gene_to_rxns_(gene_to_rxns),
        unknown_refs_(unknown_refs),
        pos_(0) {}

  void compile() {
    skip_ws();
    if (pos_ >= expr_.size()) {
      return;
    }
    parse_expr();
    skip_ws();
    if (pos_ < expr_.size()) {
      Rcpp::stop("Malformed GPR rule (unexpected token near position " +
                 std::to_string(pos_ + 1) + "): " + expr_);
    }
  }

 private:
  const std::string& expr_;
  const std::unordered_map<std::string, int>& gene_map_;
  int rxn_idx_;
  std::vector<GprInstruction>& out_rpn_;
  std::vector<std::vector<int>>& gene_to_rxns_;
  int& unknown_refs_;
  std::size_t pos_;

  void skip_ws() {
    while (pos_ < expr_.size() &&
           std::isspace(static_cast<unsigned char>(expr_[pos_]))) {
      ++pos_;
    }
  }

  bool is_delim(char ch) const {
    return std::isspace(static_cast<unsigned char>(ch)) || ch == '(' ||
           ch == ')' || ch == '&' || ch == '|';
  }

  bool match_or() {
    skip_ws();
    if (pos_ + 2 <= expr_.size()) {
      const char c0 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_])));
      const char c1 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 1])));
      if (c0 == 'o' && c1 == 'r' &&
          (pos_ + 2 == expr_.size() || is_delim(expr_[pos_ + 2]))) {
        pos_ += 2;
        return true;
      }
      if (expr_[pos_] == '|' && expr_[pos_ + 1] == '|') {
        pos_ += 2;
        return true;
      }
    }
    if (pos_ < expr_.size() && expr_[pos_] == '|') {
      ++pos_;
      return true;
    }
    return false;
  }

  bool match_and() {
    skip_ws();
    if (pos_ + 3 <= expr_.size()) {
      const char c0 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_])));
      const char c1 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 1])));
      const char c2 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 2])));
      if (c0 == 'a' && c1 == 'n' && c2 == 'd' &&
          (pos_ + 3 == expr_.size() || is_delim(expr_[pos_ + 3]))) {
        pos_ += 3;
        return true;
      }
    }
    if (pos_ + 2 <= expr_.size() && expr_[pos_] == '&' &&
        expr_[pos_ + 1] == '&') {
      pos_ += 2;
      return true;
    }
    if (pos_ < expr_.size() && expr_[pos_] == '&') {
      ++pos_;
      return true;
    }
    return false;
  }

  void parse_expr() {
    parse_term();
    while (match_or()) {
      parse_term();
      out_rpn_.push_back({2u, 0});
    }
  }

  void parse_term() {
    parse_factor();
    while (match_and()) {
      parse_factor();
      out_rpn_.push_back({1u, 0});
    }
  }

  void parse_factor() {
    skip_ws();
    if (pos_ >= expr_.size()) {
      Rcpp::stop("Malformed GPR rule (missing operand at end): " + expr_);
    }
    if (expr_[pos_] == '(') {
      ++pos_;
      parse_expr();
      skip_ws();
      if (pos_ >= expr_.size() || expr_[pos_] != ')') {
        Rcpp::stop("Malformed GPR rule (unmatched '('): " + expr_);
      }
      ++pos_;
      return;
    }

    const std::size_t start = pos_;
    while (pos_ < expr_.size() && !is_delim(expr_[pos_])) {
      ++pos_;
    }
    if (pos_ == start) {
      Rcpp::stop("Malformed GPR rule (expected gene identifier near position " +
                 std::to_string(pos_ + 1) + "): " + expr_);
    }

    const std::string gene = expr_.substr(start, pos_ - start);
    const auto it = gene_map_.find(gene);
    if (it != gene_map_.end()) {
      const int g_idx = it->second;
      out_rpn_.push_back({0u, static_cast<int32_t>(g_idx)});
      std::vector<int>& rxn_list = gene_to_rxns_[g_idx];
      if (rxn_list.empty() || rxn_list.back() != rxn_idx_) {
        rxn_list.push_back(rxn_idx_);
      }
    } else {
      ++unknown_refs_;
      out_rpn_.push_back({0u, -1});
    }
  }
};

class GprQuantParser {
 public:
  GprQuantParser(const std::string& expr,
                 const std::unordered_map<std::string, double>& expr_map,
                 bool sum_or,
                 bool na_rm)
      : expr_(expr),
        expr_map_(expr_map),
        sum_or_(sum_or),
        na_rm_(na_rm),
        pos_(0) {}

  double parse() {
    skip_ws();
    if (pos_ >= expr_.size()) {
      return NA_REAL;
    }
    const double val = parse_expr();
    skip_ws();
    if (pos_ < expr_.size()) {
      Rcpp::stop("Malformed GPR rule (unexpected token near position " +
                 std::to_string(pos_ + 1) + "): " + expr_);
    }
    return val;
  }

 private:
  const std::string& expr_;
  const std::unordered_map<std::string, double>& expr_map_;
  bool sum_or_;
  bool na_rm_;
  std::size_t pos_;

  void skip_ws() {
    while (pos_ < expr_.size() &&
           std::isspace(static_cast<unsigned char>(expr_[pos_]))) {
      ++pos_;
    }
  }

  bool is_delim(char ch) const {
    return std::isspace(static_cast<unsigned char>(ch)) || ch == '(' ||
           ch == ')' || ch == '&' || ch == '|';
  }

  bool match_or() {
    skip_ws();
    if (pos_ + 2 <= expr_.size()) {
      const char c0 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_])));
      const char c1 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 1])));
      if (c0 == 'o' && c1 == 'r' &&
          (pos_ + 2 == expr_.size() || is_delim(expr_[pos_ + 2]))) {
        pos_ += 2;
        return true;
      }
      if (expr_[pos_] == '|' && expr_[pos_ + 1] == '|') {
        pos_ += 2;
        return true;
      }
    }
    if (pos_ < expr_.size() && expr_[pos_] == '|') {
      ++pos_;
      return true;
    }
    return false;
  }

  bool match_and() {
    skip_ws();
    if (pos_ + 3 <= expr_.size()) {
      const char c0 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_])));
      const char c1 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 1])));
      const char c2 = static_cast<char>(
          std::tolower(static_cast<unsigned char>(expr_[pos_ + 2])));
      if (c0 == 'a' && c1 == 'n' && c2 == 'd' &&
          (pos_ + 3 == expr_.size() || is_delim(expr_[pos_ + 3]))) {
        pos_ += 3;
        return true;
      }
    }
    if (pos_ + 2 <= expr_.size() && expr_[pos_] == '&' &&
        expr_[pos_ + 1] == '&') {
      pos_ += 2;
      return true;
    }
    if (pos_ < expr_.size() && expr_[pos_] == '&') {
      ++pos_;
      return true;
    }
    return false;
  }

  double combine_or(double lhs, double rhs) const {
    if (std::isnan(lhs) && std::isnan(rhs)) {
      return NA_REAL;
    }
    if (std::isnan(lhs)) {
      return rhs;
    }
    if (std::isnan(rhs)) {
      return lhs;
    }
    return sum_or_ ? (lhs + rhs) : std::max(lhs, rhs);
  }

  double combine_and(double lhs, double rhs) const {
    if (std::isnan(lhs) && std::isnan(rhs)) {
      return NA_REAL;
    }
    if (std::isnan(lhs)) {
      return na_rm_ ? rhs : NA_REAL;
    }
    if (std::isnan(rhs)) {
      return na_rm_ ? lhs : NA_REAL;
    }
    return std::min(lhs, rhs);
  }

  double parse_expr() {
    double lhs = parse_term();
    while (match_or()) {
      const double rhs = parse_term();
      lhs = combine_or(lhs, rhs);
    }
    return lhs;
  }

  double parse_term() {
    double lhs = parse_factor();
    while (match_and()) {
      const double rhs = parse_factor();
      lhs = combine_and(lhs, rhs);
    }
    return lhs;
  }

  double parse_factor() {
    skip_ws();
    if (pos_ >= expr_.size()) {
      Rcpp::stop("Malformed GPR rule (missing operand at end): " + expr_);
    }
    if (expr_[pos_] == '(') {
      ++pos_;
      const double val = parse_expr();
      skip_ws();
      if (pos_ >= expr_.size() || expr_[pos_] != ')') {
        Rcpp::stop("Malformed GPR rule (unmatched '('): " + expr_);
      }
      ++pos_;
      return val;
    }

    const std::size_t start = pos_;
    while (pos_ < expr_.size() && !is_delim(expr_[pos_])) {
      ++pos_;
    }
    if (pos_ == start) {
      Rcpp::stop("Malformed GPR rule (expected gene identifier near position " +
                 std::to_string(pos_ + 1) + "): " + expr_);
    }

    const std::string gene = expr_.substr(start, pos_ - start);
    const auto it = expr_map_.find(gene);
    if (it == expr_map_.end()) {
      return NA_REAL;
    }
    return it->second;
  }
};

double eval_gpr_quant(
    const std::string& rule,
    const std::unordered_map<std::string, double>& expr_map,
    bool sum_or,
    bool na_rm) {
  GprQuantParser parser(rule, expr_map, sum_or, na_rm);
  return parser.parse();
}

}  // namespace

CompiledGprSet compile_gpr_rules(const Rcpp::CharacterVector& rules,
                                 const Rcpp::CharacterVector& genes) {
  const int n_rxns = static_cast<int>(rules.size());
  const int n_genes = static_cast<int>(genes.size());

  std::unordered_map<std::string, int> gene_map;
  gene_map.reserve(static_cast<std::size_t>(n_genes));
  for (int g = 0; g < n_genes; ++g) {
    if (!Rcpp::CharacterVector::is_na(genes[g])) {
      const std::string g_str = Rcpp::as<std::string>(genes[g]);
      if (!g_str.empty()) {
        gene_map[g_str] = g;
      }
    }
  }

  CompiledGprSet out;
  out.rxn_rpn.resize(n_rxns);
  out.gene_to_rxns.resize(n_genes);
  out.max_stack_depth = 1;
  out.unknown_gene_refs = 0;

  for (int r = 0; r < n_rxns; ++r) {
    if (Rcpp::CharacterVector::is_na(rules[r])) {
      continue;
    }
    const std::string rule_str = Rcpp::as<std::string>(rules[r]);
    if (rule_str.empty()) {
      continue;
    }

    GprRpnCompiler comp(
      rule_str, gene_map, r, out.rxn_rpn[r], out.gene_to_rxns,
      out.unknown_gene_refs
    );
    comp.compile();

    int cur_depth = 0;
    for (const GprInstruction& ins : out.rxn_rpn[r]) {
      if (ins.op == 0u) {
        ++cur_depth;
        if (cur_depth > out.max_stack_depth) {
          out.max_stack_depth = cur_depth;
        }
      } else if (cur_depth >= 2) {
        --cur_depth;
      }
    }
  }

  return out;
}

// [[Rcpp::export]]
Rcpp::LogicalVector cpp_eval_gpr(Rcpp::CharacterVector gpr_rules,
                                 Rcpp::CharacterVector ko_genes) {
  const int n_rxn = static_cast<int>(gpr_rules.size());
  const int n_ko = static_cast<int>(ko_genes.size());
  CompiledGprSet gpr_set = compile_gpr_rules(gpr_rules, ko_genes);

  std::vector<uint8_t> gene_active(n_ko, 0u);
  std::vector<uint8_t> stack_buf(gpr_set.max_stack_depth + 4, 0u);
  Rcpp::LogicalVector active(n_rxn, TRUE);

  for (int r = 0; r < n_rxn; ++r) {
    if (!gpr_set.rxn_rpn[r].empty()) {
      active[r] = eval_rpn_rule(
        gpr_set.rxn_rpn[r], gene_active, stack_buf.data()
      );
    }
  }

  return active;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_map_gpr_expression(Rcpp::CharacterVector gpr_rules,
                                           Rcpp::NumericVector gene_expr,
                                           bool sum_or = false,
                                           bool na_rm = false) {
  std::unordered_map<std::string, double> expr_map;
  if (gene_expr.hasAttribute("names")) {
    Rcpp::CharacterVector gene_names = gene_expr.names();
    const R_xlen_t n_genes = gene_expr.size();
    expr_map.reserve(static_cast<std::size_t>(n_genes));
    for (R_xlen_t k = 0; k < n_genes; ++k) {
      if (!Rcpp::CharacterVector::is_na(gene_names[k]) &&
          !Rcpp::NumericVector::is_na(gene_expr[k])) {
        expr_map[Rcpp::as<std::string>(gene_names[k])] = gene_expr[k];
      }
    }
  }

  const R_xlen_t n_rxn = gpr_rules.size();
  Rcpp::NumericVector rxn_expr(n_rxn, NA_REAL);

  for (R_xlen_t i = 0; i < n_rxn; ++i) {
    if (!Rcpp::CharacterVector::is_na(gpr_rules[i])) {
      const std::string rule = Rcpp::as<std::string>(gpr_rules[i]);
      rxn_expr[i] = eval_gpr_quant(rule, expr_map, sum_or, na_rm);
    }
  }

  return rxn_expr;
}

// [[Rcpp::export]]
Rcpp::DataFrame cpp_single_gene_ko(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    const std::vector<double>& c,
    Rcpp::CharacterVector gpr_rules,
    Rcpp::CharacterVector genes,
    int n_threads = 1,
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

  const HighsModelStatus wt_st = wt_highs.getModelStatus();
  const std::string wt_status = wt_highs.modelStatusToString(wt_st);
  const bool wt_opt = (wt_st == HighsModelStatus::kOptimal);
  const double nonopt_ko_val = maximize ? 0.0 : NA_REAL;
  const double z_wt = wt_opt ? wt_highs.getObjectiveValue() : nonopt_ko_val;
  const std::vector<double> v_wt = wt_highs.getSolution().col_value;
  const HighsBasis wt_basis = wt_highs.getBasis();
  const bool has_v_wt =
      wt_opt && (static_cast<HighsInt>(v_wt.size()) == n_col);
  const double zero_tol = 1e-9;

  std::vector<double> ko_obj(n_genes, z_wt);
  std::vector<std::string> ko_status(n_genes, wt_status);
  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;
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
    for (int g = 0; g < n_genes; ++g) {
      const std::vector<int>& cand_rxns = gpr_set.gene_to_rxns[g];
      if (cand_rxns.empty()) {
        ko_obj[g] = z_wt;
        ko_status[g] = wt_status;
        continue;
      }

      gene_active[g] = 0u;
      blocked_rxns.clear();
      for (int r : cand_rxns) {
        if (!eval_rpn_rule(
                gpr_set.rxn_rpn[r], gene_active, stack_buf.data())) {
          blocked_rxns.push_back(static_cast<HighsInt>(r));
        }
      }
      gene_active[g] = 1u;

      if (blocked_rxns.empty()) {
        ko_obj[g] = z_wt;
        ko_status[g] = wt_status;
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
          ko_obj[g] = z_wt;
          ko_status[g] = wt_status;
          continue;
        }
      }

      for (HighsInt j : blocked_rxns) {
        highs.changeColBounds(j, 0.0, 0.0);
      }

      const HighsModelStatus status =
          run_warm_ko_lp(highs, wt_basis, basis_dirty);
      ko_status[g] = highs.modelStatusToString(status);
      if (status == HighsModelStatus::kOptimal) {
        ko_obj[g] = highs.getObjectiveValue();
      } else {
        ko_obj[g] = nonopt_ko_val;
      }

      for (HighsInt j : blocked_rxns) {
        highs.changeColBounds(j, lb[j], ub[j]);
      }
      if (wt_basis.valid) {
        basis_dirty = true;
      }
    }
  }

  return Rcpp::DataFrame::create(
    Rcpp::Named("gene") = genes,
    Rcpp::Named("obj_val") = ko_obj,
    Rcpp::Named("status") = ko_status
  );
}
