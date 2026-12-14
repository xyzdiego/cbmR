#include "cbm_types.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <random>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export]]
Rcpp::List cpp_build_metabolic_graph(
    const Eigen::Map<Eigen::SparseMatrix<double>>& S,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    Rcpp::IntegerVector exclude_mets,
    std::string projection = "reaction",
    bool degree_weighted = false,
    bool directed = false) {
  const int m = static_cast<int>(S.rows());
  const int n = static_cast<int>(S.cols());

  if (static_cast<int>(lb.size()) != n || static_cast<int>(ub.size()) != n) {
    Rcpp::stop("Dimensions of lb or ub do not match S.");
  }

  std::vector<bool> excl(m, false);
  for (R_xlen_t k = 0; k < exclude_mets.size(); ++k) {
    const int i = exclude_mets[k];
    if (i >= 0 && i < m) {
      excl[i] = true;
    }
  }

  const int* outer_ptr = S.outerIndexPtr();
  const int* inner_ptr = S.innerIndexPtr();
  const double* val_ptr = S.valuePtr();

  std::vector<int> deg_met(m, 0);
  std::vector<std::vector<int>> met_prod_rxns(m);
  std::vector<std::vector<int>> met_cons_rxns(m);

  for (int j = 0; j < n; ++j) {
    const bool can_fwd = (ub[j] > 0.0);
    const bool can_rev = (lb[j] < 0.0);
    for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
      const int i = inner_ptr[p];
      if (excl[i]) {
        continue;
      }
      const double vij = val_ptr[p];
      if (std::abs(vij) <= 0.0) {
        continue;
      }
      ++deg_met[i];
      if ((vij > 0.0 && can_fwd) || (vij < 0.0 && can_rev)) {
        met_prod_rxns[i].push_back(j);
      }
      if ((vij < 0.0 && can_fwd) || (vij > 0.0 && can_rev)) {
        met_cons_rxns[i].push_back(j);
      }
    }
  }

  const int n_nodes = (projection == "metabolite") ? m : n;
  std::map<std::pair<int, int>, double> edge_map;

  auto add_edge = [&](int u, int v, double w) {
    if (u == v) {
      return;
    }
    int a = u;
    int b = v;
    if (!directed && a > b) {
      std::swap(a, b);
    }
    const std::pair<int, int> key(a, b);
    const auto it = edge_map.find(key);
    if (it == edge_map.end() || w < it->second) {
      edge_map[key] = w;
    }
  };

  if (projection == "metabolite") {
    for (int j = 0; j < n; ++j) {
      const bool can_fwd = (ub[j] > 0.0);
      const bool can_rev = (lb[j] < 0.0);
      std::vector<int> subs;
      std::vector<int> prods;
      for (int p = outer_ptr[j]; p < outer_ptr[j + 1]; ++p) {
        const int i = inner_ptr[p];
        if (excl[i]) {
          continue;
        }
        if (val_ptr[p] < 0.0) {
          subs.push_back(i);
        } else if (val_ptr[p] > 0.0) {
          prods.push_back(i);
        }
      }
      for (int s_met : subs) {
        for (int p_met : prods) {
          const double w_sp =
              degree_weighted ? std::log1p(static_cast<double>(deg_met[p_met]))
                              : 1.0;
          const double w_ps =
              degree_weighted ? std::log1p(static_cast<double>(deg_met[s_met]))
                              : 1.0;
          if (can_fwd) {
            add_edge(s_met, p_met, w_sp);
          }
          if (can_rev) {
            add_edge(p_met, s_met, w_ps);
          }
        }
      }
    }
  } else {
    for (int i = 0; i < m; ++i) {
      if (excl[i]) {
        continue;
      }
      const double w_i =
          degree_weighted ? std::log1p(static_cast<double>(deg_met[i])) : 1.0;
      const std::vector<int>& prods = met_prod_rxns[i];
      const std::vector<int>& conss = met_cons_rxns[i];
      for (int r_u : prods) {
        for (int r_v : conss) {
          add_edge(r_u, r_v, w_i);
        }
      }
    }
  }

  std::vector<int> from_vec;
  std::vector<int> to_vec;
  std::vector<double> weight_vec;
  std::vector<int> degree(n_nodes, 0);

  from_vec.reserve(edge_map.size());
  to_vec.reserve(edge_map.size());
  weight_vec.reserve(edge_map.size());

  for (const auto& kv : edge_map) {
    const int u = kv.first.first;
    const int v = kv.first.second;
    from_vec.push_back(u);
    to_vec.push_back(v);
    weight_vec.push_back(kv.second);
    ++degree[u];
    ++degree[v];
  }

  return Rcpp::List::create(
    Rcpp::Named("n_nodes") = n_nodes,
    Rcpp::Named("projection") = projection,
    Rcpp::Named("directed") = directed,
    Rcpp::Named("edges") = Rcpp::DataFrame::create(
      Rcpp::Named("from") = from_vec,
      Rcpp::Named("to") = to_vec,
      Rcpp::Named("weight") = weight_vec
    ),
    Rcpp::Named("degree") = degree
  );
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_all_pairs_shortest_paths(
    int n_nodes,
    Rcpp::IntegerVector edge_from,
    Rcpp::IntegerVector edge_to,
    Rcpp::NumericVector edge_weight,
    int n_threads = 1,
    bool directed = false) {
  if (n_nodes <= 0) {
    Rcpp::stop("n_nodes must be positive.");
  }
  const int n_edges = static_cast<int>(edge_from.size());
  if (static_cast<int>(edge_to.size()) != n_edges ||
      static_cast<int>(edge_weight.size()) != n_edges) {
    Rcpp::stop("Edge vector lengths are inconsistent.");
  }

  std::vector<std::vector<std::pair<int, double>>> adj(n_nodes);
  for (int e = 0; e < n_edges; ++e) {
    const int u = edge_from[e];
    const int v = edge_to[e];
    const double w = edge_weight[e];
    if (u >= 0 && u < n_nodes && v >= 0 && v < n_nodes && w >= 0.0) {
      adj[u].push_back({v, w});
      if (!directed && u != v) {
        adj[v].push_back({u, w});
      }
    }
  }

  Rcpp::NumericMatrix dist_mat(n_nodes, n_nodes);
  Eigen::Map<Eigen::MatrixXd> d_map(dist_mat.begin(), n_nodes, n_nodes);
  const double inf = std::numeric_limits<double>::infinity();
  d_map.setConstant(inf);

  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
  for (int s = 0; s < n_nodes; ++s) {
    std::vector<double> dist(n_nodes, inf);
    using NodeDist = std::pair<double, int>;
    std::priority_queue<NodeDist, std::vector<NodeDist>, std::greater<NodeDist>>
        pq;

    dist[s] = 0.0;
    pq.push({0.0, s});

    while (!pq.empty()) {
      const NodeDist top = pq.top();
      pq.pop();
      const double d_u = top.first;
      const int u = top.second;
      if (d_u > dist[u]) {
        continue;
      }
      for (const auto& edge : adj[u]) {
        const int v = edge.first;
        const double cand = d_u + edge.second;
        if (cand < dist[v]) {
          dist[v] = cand;
          pq.push({cand, v});
        }
      }
    }

    for (int v = 0; v < n_nodes; ++v) {
      d_map(s, v) = dist[v];
    }
  }

  return dist_mat;
}

namespace {

double eval_set_distance(const Eigen::Map<const Eigen::MatrixXd>& D,
                         const std::vector<int>& set_a,
                         const std::vector<int>& set_b,
                         const std::string& metric) {
  if (set_a.empty() || set_b.empty()) {
    return NA_REAL;
  }

  if (metric == "shortest") {
    double sum_d = 0.0;
    int count = 0;
    for (int a : set_a) {
      for (int b : set_b) {
        const double dab = D(a, b);
        if (std::isfinite(dab)) {
          sum_d += dab;
          ++count;
        }
        const double dba = D(b, a);
        if (std::isfinite(dba)) {
          sum_d += dba;
          ++count;
        }
      }
    }
    return (count > 0) ? (sum_d / static_cast<double>(count)) : NA_REAL;
  }

  if (metric == "kernel") {
    double sum_k = 0.0;
    int count = 0;
    const double nb = static_cast<double>(set_b.size());
    const double na = static_cast<double>(set_a.size());
    for (int a : set_a) {
      double acc = 0.0;
      for (int b : set_b) {
        if (std::isfinite(D(a, b))) {
          acc += std::exp(-(D(a, b) + 1.0));
        }
      }
      if (acc > 0.0) {
        sum_k += -std::log(acc / nb);
        ++count;
      }
    }
    for (int b : set_b) {
      double acc = 0.0;
      for (int a : set_a) {
        if (std::isfinite(D(b, a))) {
          acc += std::exp(-(D(b, a) + 1.0));
        }
      }
      if (acc > 0.0) {
        sum_k += -std::log(acc / na);
        ++count;
      }
    }
    return (count > 0) ? (sum_k / static_cast<double>(count)) : NA_REAL;
  }

  if (metric == "centre") {
    auto find_medoid = [&](const std::vector<int>& nodes) {
      int best_node = nodes[0];
      int best_reach = -1;
      double best_mean = std::numeric_limits<double>::infinity();
      for (int u : nodes) {
        int reach = 0;
        double sum_d = 0.0;
        for (int v : nodes) {
          if (std::isfinite(D(u, v))) {
            sum_d += D(u, v);
            ++reach;
          }
          if (std::isfinite(D(v, u))) {
            sum_d += D(v, u);
            ++reach;
          }
        }
        const double mean_d =
            (reach > 0) ? (sum_d / static_cast<double>(reach))
                        : std::numeric_limits<double>::infinity();
        if (reach > best_reach || (reach == best_reach && mean_d < best_mean)) {
          best_reach = reach;
          best_mean = mean_d;
          best_node = u;
        }
      }
      return best_node;
    };
    const int ca = find_medoid(set_a);
    const int cb = find_medoid(set_b);
    const bool f_ab = std::isfinite(D(ca, cb));
    const bool f_ba = std::isfinite(D(cb, ca));
    if (f_ab && f_ba) {
      return 0.5 * (D(ca, cb) + D(cb, ca));
    }
    if (f_ab) {
      return D(ca, cb);
    }
    if (f_ba) {
      return D(cb, ca);
    }
    return NA_REAL;
  }

  // Symmetric closest distance d_c(A, B).
  double sum_min = 0.0;
  int count = 0;
  for (int a : set_a) {
    double min_d = std::numeric_limits<double>::infinity();
    for (int b : set_b) {
      if (D(a, b) < min_d) {
        min_d = D(a, b);
      }
    }
    if (std::isfinite(min_d)) {
      sum_min += min_d;
      ++count;
    }
  }
  for (int b : set_b) {
    double min_d = std::numeric_limits<double>::infinity();
    for (int a : set_a) {
      if (D(b, a) < min_d) {
        min_d = D(b, a);
      }
    }
    if (std::isfinite(min_d)) {
      sum_min += min_d;
      ++count;
    }
  }

  return (count > 0) ? (sum_min / static_cast<double>(count)) : NA_REAL;
}

// Floyd's O(k) algorithm to draw k distinct nodes from a degree bucket.
void sample_bucket_without_replacement(
    const std::vector<int>& bkt,
    int k,
    std::mt19937_64& rng,
    std::unordered_set<int>& chosen_idx,
    std::vector<int>& out) {
  const int n_bkt = static_cast<int>(bkt.size());
  if (n_bkt <= 0 || k <= 0) {
    return;
  }
  if (k >= n_bkt) {
    for (int u : bkt) {
      out.push_back(u);
    }
    return;
  }
  chosen_idx.clear();
  for (int j = n_bkt - k; j < n_bkt; ++j) {
    std::uniform_int_distribution<int> dist(0, j);
    const int t = dist(rng);
    const int pick = (chosen_idx.find(t) == chosen_idx.end()) ? t : j;
    chosen_idx.insert(pick);
    out.push_back(bkt[pick]);
  }
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List cpp_network_proximity(Rcpp::NumericMatrix dist_mat,
                                 Rcpp::IntegerVector set_a,
                                 Rcpp::IntegerVector set_b,
                                 Rcpp::IntegerVector node_bins,
                                 int n_perm = 1000,
                                 std::string metric = "closest",
                                 int n_threads = 1,
                                 unsigned int seed = 42) {
  const int n_nodes = dist_mat.nrow();
  if (dist_mat.ncol() != n_nodes ||
      static_cast<int>(node_bins.size()) != n_nodes) {
    Rcpp::stop("Dimensions of dist_mat and node_bins are incompatible.");
  }
  if (n_perm < 1) {
    Rcpp::stop("n_perm must be at least 1.");
  }

  Eigen::Map<const Eigen::MatrixXd> D(dist_mat.begin(), n_nodes, n_nodes);

  std::vector<int> vec_a;
  std::vector<int> vec_b;
  std::unordered_set<int> seen_a;
  std::unordered_set<int> seen_b;
  for (R_xlen_t i = 0; i < set_a.size(); ++i) {
    const int u = set_a[i];
    if (u >= 0 && u < n_nodes && seen_a.insert(u).second) {
      vec_a.push_back(u);
    }
  }
  for (R_xlen_t j = 0; j < set_b.size(); ++j) {
    const int u = set_b[j];
    if (u >= 0 && u < n_nodes && seen_b.insert(u).second) {
      vec_b.push_back(u);
    }
  }

  const double d_obs = eval_set_distance(D, vec_a, vec_b, metric);

  std::map<int, std::vector<int>> bin_map;
  for (int u = 0; u < n_nodes; ++u) {
    bin_map[node_bins[u]].push_back(u);
  }

  std::vector<std::vector<int>> buckets;
  std::map<int, int> bin_to_idx;
  for (const auto& kv : bin_map) {
    bin_to_idx[kv.first] = static_cast<int>(buckets.size());
    buckets.push_back(kv.second);
  }

  const std::size_t n_bkt = buckets.size();
  std::vector<int> a_counts(n_bkt, 0);
  std::vector<int> b_counts(n_bkt, 0);
  for (int u : vec_a) {
    ++a_counts[bin_to_idx[node_bins[u]]];
  }
  for (int u : vec_b) {
    ++b_counts[bin_to_idx[node_bins[u]]];
  }

  std::vector<double> perm_vals(n_perm, NA_REAL);
  [[maybe_unused]] const int threads = (n_threads > 0) ? n_threads : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<int> rand_a;
    std::vector<int> rand_b;
    rand_a.reserve(vec_a.size());
    rand_b.reserve(vec_b.size());
    std::unordered_set<int> chosen_idx;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int p = 0; p < n_perm; ++p) {
      // Derive permutation seed independent of OpenMP thread count.
      std::uint64_t z = static_cast<std::uint64_t>(seed) +
          (static_cast<std::uint64_t>(p) + 1ULL) * 0x9e3779b97f4a7c15ULL;
      z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
      z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
      std::mt19937_64 rng(z ^ (z >> 31));

      rand_a.clear();
      rand_b.clear();
      for (std::size_t b = 0; b < n_bkt; ++b) {
        if (a_counts[b] > 0) {
          sample_bucket_without_replacement(
            buckets[b], a_counts[b], rng, chosen_idx, rand_a
          );
        }
        if (b_counts[b] > 0) {
          sample_bucket_without_replacement(
            buckets[b], b_counts[b], rng, chosen_idx, rand_b
          );
        }
      }
      perm_vals[p] = eval_set_distance(D, rand_a, rand_b, metric);
    }
  }

  // Two-pass mean/variance and Phipson-Smyth empirical p-value.
  double sum_p = 0.0;
  int valid_p = 0;
  int le_count = 0;

  for (int p = 0; p < n_perm; ++p) {
    const double val = perm_vals[p];
    if (std::isfinite(val)) {
      sum_p += val;
      ++valid_p;
      if (std::isfinite(d_obs) && val <= d_obs + 1e-12) {
        ++le_count;
      }
    }
  }

  double mu_perm = NA_REAL;
  double sd_perm = NA_REAL;
  double z_score = NA_REAL;
  double p_value = NA_REAL;

  if (valid_p > 1) {
    mu_perm = sum_p / static_cast<double>(valid_p);
    double sum_dev2 = 0.0;
    for (int p = 0; p < n_perm; ++p) {
      const double val = perm_vals[p];
      if (std::isfinite(val)) {
        const double dev = val - mu_perm;
        sum_dev2 += dev * dev;
      }
    }
    sd_perm = std::sqrt(sum_dev2 / static_cast<double>(valid_p - 1));
    if (std::isfinite(d_obs)) {
      z_score = (sd_perm > 1e-12) ? ((d_obs - mu_perm) / sd_perm) : 0.0;
      p_value = static_cast<double>(le_count + 1) /
                static_cast<double>(valid_p + 1);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("d_obs") = d_obs,
    Rcpp::Named("mu_perm") = mu_perm,
    Rcpp::Named("sd_perm") = sd_perm,
    Rcpp::Named("z_score") = z_score,
    Rcpp::Named("p_value") = p_value,
    Rcpp::Named("metric") = metric
  );
}
