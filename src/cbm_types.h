#ifndef CBM_TYPES_H
#define CBM_TYPES_H

#include <Highs.h>
#include <RcppEigen.h>
#include <cmath>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

struct CbmSolution {
  double obj_val;
  std::vector<double> primal;
  std::vector<double> row_duals;
  std::vector<double> col_duals;
  std::string status;
};

inline Rcpp::List solution_to_list(const CbmSolution& sol) {
  return Rcpp::List::create(
    Rcpp::Named("obj_val") = sol.obj_val,
    Rcpp::Named("primal") = sol.primal,
    Rcpp::Named("row_duals") = sol.row_duals,
    Rcpp::Named("col_duals") = sol.col_duals,
    Rcpp::Named("status") = sol.status
  );
}

namespace detail {

template <typename T, typename = void>
struct HasResetThreadScheduler : std::false_type {};

template <typename T>
struct HasResetThreadScheduler<
    T,
    std::void_t<decltype(T::resetThreadScheduler(false))>> : std::true_type {};

}  // namespace detail

// Compatibility wrapper between HiGHS <= 1.11 and >= 1.12.
template <typename H = Highs>
inline void reset_highs_scheduler(bool blocking = true) {
  if constexpr (detail::HasResetThreadScheduler<H>::value) {
    H::resetThreadScheduler(blocking);
  } else {
    H::resetGlobalScheduler(blocking);
  }
}

// Under MinGW-w64 GCC emulated TLS, stopping HiGHS scheduler worker threads
// segfaults in ~ExecutorHandle() (ERGO-Code/HiGHS#3904). Keep HiGHS MILP
// task scheduler single-threaded on MinGW; OpenMP loops remain parallel.
inline int effective_highs_milp_threads(int n_threads) {
#if defined(__MINGW32__) || defined(__MINGW64__)
  (void)n_threads;
  return 1;
#else
  return (n_threads > 1) ? n_threads : 1;
#endif
}

// RAII guard for HiGHS's global thread pool around multi-threaded MILP solves.
// Declare before the local Highs instance so ~Highs() runs prior to teardown.
struct HighsSchedulerGuard {
  bool reset_on_exit;

  explicit HighsSchedulerGuard(int n_threads)
      : reset_on_exit(effective_highs_milp_threads(n_threads) > 1) {
    if (reset_on_exit) {
      reset_highs_scheduler(true);
    }
  }

  ~HighsSchedulerGuard() {
    if (reset_on_exit) {
      reset_highs_scheduler(true);
    }
  }

  HighsSchedulerGuard(const HighsSchedulerGuard&) = delete;
  HighsSchedulerGuard& operator=(const HighsSchedulerGuard&) = delete;
};

inline void configure_highs_milp(Highs& highs,
                                 double time_limit,
                                 double mip_gap,
                                 int n_threads = 1) {
  const int eff_threads = effective_highs_milp_threads(n_threads);
  highs.setOptionValue("output_flag", false);
  if (eff_threads > 1) {
    highs.setOptionValue("parallel", "on");
    highs.setOptionValue("threads", eff_threads);
  } else {
    highs.setOptionValue("parallel", "off");
    highs.setOptionValue("threads", 1);
  }
  highs.setOptionValue("primal_feasibility_tolerance", 1e-8);
  highs.setOptionValue("dual_feasibility_tolerance", 1e-8);
  highs.setOptionValue("mip_feasibility_tolerance", 1e-7);
  if (time_limit > 0.0) {
    highs.setOptionValue("time_limit", time_limit);
  }
  if (mip_gap >= 0.0) {
    highs.setOptionValue("mip_rel_gap", mip_gap);
  }
}

// In HConst.h: kSolutionStatusInfeasible = 1, kSolutionStatusFeasible = 2.
inline bool has_valid_milp_solution(HighsModelStatus status,
                                    const HighsInfo& info) {
  if (status == HighsModelStatus::kOptimal) {
    return true;
  }
  return status == HighsModelStatus::kTimeLimit &&
         info.primal_solution_status == kSolutionStatusFeasible;
}

// Cap infinite model bounds before inserting them into Big-M MILP matrices.
inline double finite_milp_lb(double lb_val, double cap) {
  return std::isfinite(lb_val) ? lb_val : -cap;
}

inline double finite_milp_ub(double ub_val, double cap) {
  return std::isfinite(ub_val) ? ub_val : cap;
}

// Flat Reverse Polish Notation (RPN) bytecode for boolean GPR rules.
struct GprInstruction {
  uint8_t op;   // 0 = PUSH_GENE, 1 = OP_AND, 2 = OP_OR
  int32_t arg;  // 0-based gene index (-1 for external/unknown gene)
};

struct CompiledGprSet {
  std::vector<std::vector<GprInstruction>> rxn_rpn;
  std::vector<std::vector<int>> gene_to_rxns;
  int max_stack_depth;
  int unknown_gene_refs;
};

CompiledGprSet compile_gpr_rules(const Rcpp::CharacterVector& rules,
                                 const Rcpp::CharacterVector& genes);

inline bool eval_rpn_rule(const std::vector<GprInstruction>& rpn,
                          const std::vector<uint8_t>& gene_active,
                          uint8_t* stack_buf) {
  if (rpn.empty()) {
    return true;
  }
  int sp = 0;
  const std::size_t n_genes = gene_active.size();
  for (const GprInstruction& ins : rpn) {
    if (ins.op == 0u) {
      if (ins.arg >= 0 && static_cast<std::size_t>(ins.arg) < n_genes) {
        stack_buf[sp++] = gene_active[ins.arg];
      } else {
        stack_buf[sp++] = 1u;
      }
    } else if (ins.op == 1u) {
      if (sp >= 2) {
        const uint8_t rhs = stack_buf[--sp];
        stack_buf[sp - 1] = static_cast<uint8_t>(stack_buf[sp - 1] & rhs);
      }
    } else if (ins.op == 2u) {
      if (sp >= 2) {
        const uint8_t rhs = stack_buf[--sp];
        stack_buf[sp - 1] = static_cast<uint8_t>(stack_buf[sp - 1] | rhs);
      }
    }
  }
  return (sp > 0) ? (stack_buf[sp - 1] != 0u) : true;
}

// Initialize a thread-local HiGHS dual-simplex worker for KO sweeps.
inline void init_ko_worker_highs(Highs& highs,
                                 const HighsModel& base_model,
                                 const HighsBasis& wt_basis,
                                 bool& basis_dirty) {
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("parallel", "off");
  highs.setOptionValue("threads", 1);
  highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
  highs.setOptionValue("presolve", "on");
  highs.passModel(base_model);
  basis_dirty = false;
  if (wt_basis.valid) {
    highs.setBasis(wt_basis);
    highs.setOptionValue("presolve", "off");
  }
}

// Run a perturbed KO LP with dual warm-start and presolve fallback.
inline HighsModelStatus run_warm_ko_lp(Highs& highs,
                                       const HighsBasis& wt_basis,
                                       bool& basis_dirty) {
  if (basis_dirty && wt_basis.valid) {
    highs.setBasis(wt_basis);
    basis_dirty = false;
  }
  const HighsStatus rs = highs.run();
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
  } else {
    highs.setOptionValue("presolve", "off");
    if (st != HighsModelStatus::kOptimal) {
      basis_dirty = true;
    }
  }
  return st;
}

#endif
