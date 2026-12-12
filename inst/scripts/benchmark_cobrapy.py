#!/usr/bin/env python3
"""Cross-ecosystem cobrapy benchmark under both GLPK and HiGHS backends.

Benchmarks core constraint-based tasks on E. coli core (textbook) and
genome-scale E. coli iJO1366 using:
  - cobrapy with GLPK (default open-source backend)
  - cobrapy with native highspy via optlang's 'hybrid' solver interface
  - cobrapy with SciPy HiGHS via optlang's 'scipy' solver interface (reference)

Outputs: inst/extdata/benchmarks/benchmark_cobrapy.csv
"""

import csv
import gc
import os
import statistics
import time
import warnings

import cobra
from cobra.flux_analysis import (
    flux_variability_analysis,
    loopless_solution,
    pfba,
    single_gene_deletion,
)

warnings.filterwarnings("ignore")

MODEL_DIR = os.environ.get(
    "CBMR_BENCH_MODELS_DIR",
    os.path.join(os.path.expanduser("~"), ".cache", "cbmr_bench_models"),
)
OUT_CSV = os.path.join(
    "inst", "extdata", "benchmarks", "benchmark_cobrapy.csv"
)


def load_benchmark_model(name):
    json_path = os.path.join(MODEL_DIR, f"{name}.json")
    if os.path.exists(json_path):
        return cobra.io.load_json_model(json_path)
    model = cobra.io.load_model(name)
    os.makedirs(MODEL_DIR, exist_ok=True)
    cobra.io.save_json_model(model, json_path)
    return model


def time_task(fn, target_iters=5):
    """Run one warmup call, then adaptively time post-warmup iterations."""
    gc.collect()
    t0 = time.perf_counter()
    res = fn()
    warmup_sec = time.perf_counter() - t0

    if warmup_sec > 25.0:
        # Single long run already gives a clean timing; avoid multi-minute loops
        return warmup_sec, warmup_sec, 1, res
    if warmup_sec > 6.0:
        n_iter = min(target_iters, 2)
    elif warmup_sec > 1.5:
        n_iter = min(target_iters, 3)
    else:
        n_iter = target_iters

    times = []
    for _ in range(n_iter):
        gc.collect()
        ts = time.perf_counter()
        res = fn()
        times.append(time.perf_counter() - ts)

    return statistics.median(times), min(times), n_iter, res


def configure_solver(model, solver_key):
    model.solver = solver_key
    # Keep single-threaded HiGHS inside each worker to prevent oversubscription
    try:
        if hasattr(model.solver, "problem") and hasattr(
            model.solver.problem, "setOptionValue"
        ):
            model.solver.problem.setOptionValue("threads", 1)
    except Exception:
        pass


def benchmark_solver(model_key, solver_key, label, include_multicore=True):
    rows = []
    model = load_benchmark_model(model_key)
    configure_solver(model, solver_key)

    n_fba = 20 if model_key == "textbook" else 10
    n_pfba = 10 if model_key == "textbook" else 5
    n_fva = 3
    n_ko = 3

    # 1. Standard FBA
    med, mn, ni, sol = time_task(lambda: model.optimize(), target_iters=n_fba)
    fba_obj = float(sol.objective_value)
    rows.append({
        "engine": label,
        "solver": solver_key,
        "model": model_key,
        "task": "FBA",
        "threads": 1,
        "median_sec": med,
        "min_sec": mn,
        "obj_val": fba_obj,
        "n_iter": ni,
    })
    print(
        f"[{label:16s}] {model_key:8s} FBA          "
        f"med={med * 1e3:8.2f} ms  obj={fba_obj:.6f} (n={ni})",
        flush=True,
    )

    # 2. Parsimonious FBA (L1)
    med, mn, ni, sol_p = time_task(lambda: pfba(model), target_iters=n_pfba)
    pfba_obj = float(sol_p.fluxes[model.reactions.get_by_id(
        next(r.id for r in model.reactions if r.objective_coefficient != 0)
    ).id])
    rows.append({
        "engine": label,
        "solver": solver_key,
        "model": model_key,
        "task": "pFBA",
        "threads": 1,
        "median_sec": med,
        "min_sec": mn,
        "obj_val": pfba_obj,
        "n_iter": ni,
    })
    print(
        f"[{label:16s}] {model_key:8s} pFBA         "
        f"med={med * 1e3:8.2f} ms  obj={pfba_obj:.6f} (n={ni})",
        flush=True,
    )

    # 3. FVA (100% optimality)
    thread_list = [1, 2, 4, 8] if include_multicore else [1, 8]
    for nt in thread_list:
        med, mn, ni, fva_df = time_task(
            lambda p=nt: flux_variability_analysis(
                model, fraction_of_optimum=1.0, processes=p
            ),
            target_iters=n_fva,
        )
        rows.append({
            "engine": label,
            "solver": solver_key,
            "model": model_key,
            "task": f"FVA_t{nt}",
            "threads": nt,
            "median_sec": med,
            "min_sec": mn,
            "obj_val": fba_obj,
            "n_iter": ni,
        })
        print(
            f"[{label:16s}] {model_key:8s} FVA_t{nt:<7d} "
            f"med={med * 1e3:8.2f} ms  rxns={len(fva_df)} (n={ni})",
            flush=True,
        )

    # 4. Single-gene knockout scan
    ko_threads = [1, 4] if include_multicore else [4]
    for nt in ko_threads:
        med, mn, ni, ko_df = time_task(
            lambda p=nt: single_gene_deletion(model, processes=p),
            target_iters=n_ko,
        )
        rows.append({
            "engine": label,
            "solver": solver_key,
            "model": model_key,
            "task": f"GeneKO_t{nt}",
            "threads": nt,
            "median_sec": med,
            "min_sec": mn,
            "obj_val": fba_obj,
            "n_iter": ni,
        })
        print(
            f"[{label:16s}] {model_key:8s} GeneKO_t{nt:<4d} "
            f"med={med * 1e3:8.2f} ms  genes={len(ko_df)} (n={ni})",
            flush=True,
        )

    # 5. CycleFreeFlux Loopless FBA
    med, mn, ni, sol_ll = time_task(
        lambda: loopless_solution(model),
        target_iters=5 if model_key == "textbook" else 3,
    )
    ll_obj = float(sol_ll.objective_value)
    rows.append({
        "engine": label,
        "solver": solver_key,
        "model": model_key,
        "task": "Loopless_FBA",
        "threads": 1,
        "median_sec": med,
        "min_sec": mn,
        "obj_val": ll_obj,
        "n_iter": ni,
    })
    print(
        f"[{label:16s}] {model_key:8s} Loopless_FBA "
        f"med={med * 1e3:8.2f} ms  obj={ll_obj:.6f} (n={ni})",
        flush=True,
    )

    return rows


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
    all_rows = []
    contexts = [
        ("glpk", "cobrapy_glpk", True),
        ("hybrid", "cobrapy_highs", True),
    ]
    for model_key in ["textbook", "iJO1366"]:
        for solver_key, label, full_mc in contexts:
            all_rows.extend(
                benchmark_solver(model_key, solver_key, label, full_mc)
            )

    fieldnames = [
        "engine",
        "solver",
        "model",
        "task",
        "threads",
        "median_sec",
        "min_sec",
        "obj_val",
        "n_iter",
    ]
    with open(OUT_CSV, "w", newline="", encoding="ascii") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"\nSaved cobrapy benchmarks to {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
