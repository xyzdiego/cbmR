# cbmR

`cbmR` is an R package for constraint-based metabolic modeling (COBRA). It
pairs an `R6` sparse-matrix model container (`Matrix::dgCMatrix`) with a C++17
numerical core built around `RcppEigen`, `OpenMP`, and the `HiGHS` LP/QP/MILP
solver.

## Capabilities

- **Model representation and I/O**: `MetabolicModel` (`R6`) stores the
  stoichiometric matrix `S` in compressed sparse column (CSC) format so flux
  bounds, media (`set_medium`), knockouts (`knock_out_rxns`,
  `knock_out_genes`), summaries (`summary`), and objective coefficients can be
  updated in place without copying `S`. Supports reading and writing BiGG JSON,
  SBML (Level 2 and Level 3 FBC v1/v2), MATLAB `.mat` (via `R.matlab`), and
  Matrix Market `.mtx`.
- **Flux, loopless, phenotypic, and dynamic analysis**: FBA (`run_fba`),
  parsimonious FBA (`run_pfba`), parallel warm-started FVA (`run_fva`),
  CycleFreeFlux loopless FBA and Fast-ll-FVA (`run_loopless_fba`,
  `run_loopless_fva`), 1D production envelopes (`production_envelope`), 2D
  phenotypic phase planes (`phenotypic_phase_plane`), robustness scans
  (`run_robustness_analysis`), and batch dynamic FBA (`run_dfba`, supporting
  forward Euler SOA and RK4 via `deSolve`).
- **Diagnostics and genetics**: dead-end metabolite detection (`find_dead_ends`),
  blocked reactions (`find_blocked_reactions`), minimal growth media
  (`find_minimal_media`), and single/double gene knockout screens
  (`simulate_gene_ko`, `simulate_double_gene_ko`) using a compiled RPN GPR
  bytecode evaluator.
- **Perturbation and strain design**: MOMA (`run_moma`), ROOM (`run_room`),
  OptKnock (`run_optknock`), OptForce (`find_must_sets`, `run_optforce`), and
  Minimal Cut Sets (`find_mcs`), with optional multi-threaded MILP (`n_threads`).
- **Omics, enzyme constraints, thermodynamics, and topology**: quantitative GPR
  mapping (`map_gene_expression`), E-Flux (`run_eflux`), GIMME (`run_gimme`),
  iMAT (`run_imat`), tINIT (`run_tinit`), enzyme-constrained sMOMENT and
  proteome allocation (`run_smoment`, `analyze_proteome_allocation`),
  two-binary interval TMFA (`run_tmfa`), parallel ACHRS flux sampling
  (`run_achrs`), metabolic graph projection (`build_metabolic_graph`), and
  degree-stratified network proximity (`calc_network_proximity`).
- **Visualization**: optional `ggplot2` plotting helpers (`plot_fva`,
  `plot_flux_comparison`, `plot_dfba`, `plot_achrs_distributions`,
  `plot_subnetwork`, `plot_production_envelope`, `plot_phase_plane`, and
  `plot_proteome_allocation`).

## Installation

`cbmR` requires a C++17 compiler and CMake. A trimmed copy of the MIT-licensed
HiGHS v1.16.0 C++ sources is bundled inside the package, so installation works
offline without pre-installing HiGHS. If a system installation of HiGHS is
already available (discovered via `pkg-config` or `HIGHS_INC` / `HIGHS_LIB`),
`configure` links against it automatically to shorten build times.

### From source

```r
# Requires cmake on PATH (or a system libhighs installation)
remotes::install_github("xyzdiego/cbmR")
```

### Optional system HiGHS (faster rebuilds during development)

On Linux or macOS, installing system HiGHS avoids compiling the bundled solver:

```bash
# Arch Linux
sudo pacman -S highs pkgconf libxml2

# Ubuntu / Debian
sudo apt-get install -y cmake pkg-config libxml2-dev build-essential
# Optional if packaged for your release: sudo apt-get install -y libhighs-dev

# macOS (Homebrew)
brew install highs libomp pkg-config cmake
```

On Windows with Rtools44+, `configure.win` builds the bundled HiGHS archive
automatically with CMake. To link a pre-built HiGHS instead, set `HIGHS_INC`
and `HIGHS_LIB` before running `R CMD INSTALL`.

## Quick Example

The package ships with the *Escherichia coli* core model (72 metabolites,
95 reactions, 137 genes) in `inst/extdata/`.

```r
library(cbmR)

# Load model (JSON, SBML, MAT, or MTX)
model_path <- system.file("extdata", "ecoli_core.json", package = "cbmR")
mod <- read_model(model_path)
mod

# Flux balance analysis and parallel flux variability analysis
fba <- run_fba(mod)
fva <- run_fva(mod, opt_frac = 0.95, n_threads = 2L)
cat(sprintf("Optimal growth rate: %.4f h^-1\n", fba$obj_val))

# Bilevel strain design for succinate secretion (OptKnock)
candidates <- c("ALCD2x", "LDH_D", "PFL", "ACKr", "PTAr", "FUM", "SUCDi", "CYTBD")
design <- run_optknock(
  model = mod,
  bio_rxn = "Biomass_Ecoli_core",
  target_rxn = "EX_succ_e",
  candidate_rxns = candidates,
  max_ko = 2L,
  min_bio = 0.1
)
cat("Selected knockouts:", paste(design$ko_rxns, collapse = ", "), "\n")
cat(sprintf("Target succinate flux: %.3f mmol/gDW/h\n", design$target_flux))

# Reaction-graph projection and degree-stratified network proximity
cofactors <- grep("^(h2o|h|atp|adp|nad|nadh|nadp|nadph|pi|coa)_",
                  mod$met_ids, value = TRUE)
g <- build_metabolic_graph(mod, exclude_mets = cofactors, n_threads = 2L)
prox <- calc_network_proximity(
  graph = g,
  set_A = c("PFK", "FBA", "TPI", "GAPD"),
  set_B = c("PGK", "PGM", "ENO", "PYK"),
  n_perm = 500L,
  metric = "closest",
  n_threads = 2L
)
cat(sprintf("Observed distance = %.3f | Z = %.2f | p = %.4f\n",
            prox$d_obs, prox$z_score, prox$p_value))

# Optional visualization (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  fva$opt_flux <- fba$fluxes$flux
  print(plot_fva(fva, top_n = 15L))
}
```

## License

MIT (`LICENSE`). Bundled HiGHS solver sources are copyright ERGO-Code under
the MIT License.
