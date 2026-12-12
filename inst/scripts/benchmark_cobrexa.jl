#!/usr/bin/env julia
# Cross-ecosystem COBREXA.jl (v2) + HiGHS.jl benchmark on textbook and iJO1366.
#
# Records post-JIT steady-state median runtime (after explicit warmup) as well
# as first-call TTFX/JIT runtime on each task. Uses Distributed workers for
# parallel FVA and single-gene knockout scans while keeping HiGHS
# single-threaded inside each worker to prevent thread oversubscription.
#
# Output: inst/extdata/benchmarks/benchmark_cobrexa.csv

using Distributed
using Printf
using Statistics

const MODEL_DIR = get(
    ENV,
    "CBMR_BENCH_MODELS_DIR",
    joinpath(homedir(), ".cache", "cbmr_bench_models"),
)
const OUT_CSV = joinpath(
    "inst", "extdata", "benchmarks", "benchmark_cobrexa.csv"
)

# Spawn 8 worker processes up front and load packages on all workers
const MAX_WORKERS = 8
if nworkers() < MAX_WORKERS
    addprocs(MAX_WORKERS; exeflags = ["--project=$(Base.active_project())"])
end

@everywhere begin
    using COBREXA
    using HiGHS
    using AbstractFBCModels
    using JSONFBCModels
end

const WORKER_IDS = workers()
const SOLVER_SETTINGS = [
    silence,
    set_optimizer_attribute("threads", 1),
]

function load_benchmark_model(name::String)
    path = joinpath(MODEL_DIR, "$(name).json")
    if !isfile(path)
        error("Benchmark model not found: $path. Export JSON models first.")
    end
    return load_model(JSONFBCModels.JSONFBCModel, path)
end

function time_task(fn::Function; target_iters::Int = 5)
    # Warmup / first call (captures JIT compilation on first invocation)
    GC.gc()
    t0 = time_ns()
    res = fn()
    first_sec = (time_ns() - t0) / 1e9

    n_iter = if first_sec > 25.0
        1
    elseif first_sec > 6.0
        min(target_iters, 2)
    elseif first_sec > 1.5
        min(target_iters, 3)
    else
        target_iters
    end

    # If the very first call included JIT and was slow, always take >= 1
    # post-JIT measurement so steady-state runtime is strictly separated.
    times = Float64[]
    for _ in 1:n_iter
        GC.gc()
        ts = time_ns()
        res = fn()
        push!(times, (time_ns() - ts) / 1e9)
    end

    return (
        median_sec = median(times),
        min_sec = minimum(times),
        first_sec = first_sec,
        n_iter = n_iter,
        result = res,
    )
end

function benchmark_model(model_key::String)
    rows = NamedTuple[]
    m = load_benchmark_model(model_key)

    n_fba = model_key == "textbook" ? 20 : 10
    n_pfba = model_key == "textbook" ? 10 : 5
    n_fva = 3
    n_ko = 3

    # 1. Standard FBA
    bm = time_task(
        () -> flux_balance_analysis(
            m;
            optimizer = HiGHS.Optimizer,
            settings = SOLVER_SETTINGS,
        );
        target_iters = n_fba,
    )
    fba_obj = Float64(bm.result.objective)
    push!(rows, (
        engine = "cobrexa_highs",
        solver = "HiGHS.jl",
        model = model_key,
        task = "FBA",
        threads = 1,
        median_sec = bm.median_sec,
        min_sec = bm.min_sec,
        first_sec = bm.first_sec,
        obj_val = fba_obj,
        n_iter = bm.n_iter,
    ))
    @printf(
        "[cobrexa_highs   ] %-8s FBA          med=%8.2f ms  1st=%8.2f ms",
        model_key, bm.median_sec * 1e3, bm.first_sec * 1e3
    )
    @printf("  obj=%.6f (n=%d)\n", fba_obj, bm.n_iter)
    flush(stdout)

    # 2. Linear Parsimonious FBA (L1 norm, like cbmR::run_pfba & cobrapy)
    bm = time_task(
        () -> linear_parsimonious_flux_balance_analysis(
            m;
            optimizer = HiGHS.Optimizer,
            settings = SOLVER_SETTINGS,
        );
        target_iters = n_pfba,
    )
    pfba_obj = Float64(bm.result.objective)
    push!(rows, (
        engine = "cobrexa_highs",
        solver = "HiGHS.jl",
        model = model_key,
        task = "pFBA",
        threads = 1,
        median_sec = bm.median_sec,
        min_sec = bm.min_sec,
        first_sec = bm.first_sec,
        obj_val = pfba_obj,
        n_iter = bm.n_iter,
    ))
    @printf(
        "[cobrexa_highs   ] %-8s pFBA         med=%8.2f ms  1st=%8.2f ms",
        model_key, bm.median_sec * 1e3, bm.first_sec * 1e3
    )
    @printf("  obj=%.6f (n=%d)\n", pfba_obj, bm.n_iter)
    flush(stdout)

    # 3. FVA (100% optimality) across 1, 2, 4, 8 workers
    for nt in (1, 2, 4, 8)
        w = nt == 1 ? [myid()] : WORKER_IDS[1:nt]
        bm = time_task(
            () -> flux_variability_analysis(
                m;
                objective_bound = relative_tolerance_bound(1.0),
                optimizer = HiGHS.Optimizer,
                settings = SOLVER_SETTINGS,
                workers = w,
            );
            target_iters = n_fva,
        )
        push!(rows, (
            engine = "cobrexa_highs",
            solver = "HiGHS.jl",
            model = model_key,
            task = "FVA_t$(nt)",
            threads = nt,
            median_sec = bm.median_sec,
            min_sec = bm.min_sec,
            first_sec = bm.first_sec,
            obj_val = fba_obj,
            n_iter = bm.n_iter,
        ))
        @printf(
            "[cobrexa_highs   ] %-8s FVA_t%-7d med=%8.2f ms  1st=%8.2f ms",
            model_key, nt, bm.median_sec * 1e3, bm.first_sec * 1e3
        )
        @printf("  rxns=%d (n=%d)\n", length(bm.result), bm.n_iter)
        flush(stdout)
    end

    # 4. Single-gene knockouts (1 and 4 workers)
    for nt in (1, 4)
        w = nt == 1 ? [myid()] : WORKER_IDS[1:nt]
        bm = time_task(
            () -> gene_knockouts(
                m;
                optimizer = HiGHS.Optimizer,
                settings = SOLVER_SETTINGS,
                workers = w,
            );
            target_iters = n_ko,
        )
        push!(rows, (
            engine = "cobrexa_highs",
            solver = "HiGHS.jl",
            model = model_key,
            task = "GeneKO_t$(nt)",
            threads = nt,
            median_sec = bm.median_sec,
            min_sec = bm.min_sec,
            first_sec = bm.first_sec,
            obj_val = fba_obj,
            n_iter = bm.n_iter,
        ))
        @printf(
            "[cobrexa_highs   ] %-8s GeneKO_t%-4d med=%8.2f ms  1st=%8.2f ms",
            model_key, nt, bm.median_sec * 1e3, bm.first_sec * 1e3
        )
        @printf("  genes=%d (n=%d)\n", length(bm.result), bm.n_iter)
        flush(stdout)
    end

    # 5. Loopless FBA (Schellenberger MILP in COBREXA v2; 60s time limit)
    if model_key == "textbook"
        ll_settings = [
            silence,
            set_optimizer_attribute("threads", 1),
            set_time_limit(60.0),
        ]
        bm = time_task(
            () -> loopless_flux_balance_analysis(
                m;
                optimizer = HiGHS.Optimizer,
                settings = ll_settings,
            );
            target_iters = 5,
        )
        ll_obj = isnothing(bm.result) ? NaN : Float64(bm.result.objective)
        push!(rows, (
            engine = "cobrexa_highs",
            solver = "HiGHS.jl",
            model = model_key,
            task = "Loopless_FBA",
            threads = 1,
            median_sec = bm.median_sec,
            min_sec = bm.min_sec,
            first_sec = bm.first_sec,
            obj_val = ll_obj,
            n_iter = bm.n_iter,
        ))
        @printf(
            "[cobrexa_highs   ] %-8s Loopless_FBA med=%8.2f ms  1st=%8.2f ms",
            model_key, bm.median_sec * 1e3, bm.first_sec * 1e3
        )
        @printf("  obj=%.6f (n=%d)\n", ll_obj, bm.n_iter)
        flush(stdout)
    end

    return rows
end

function main()
    mkpath(dirname(OUT_CSV))
    all_rows = NamedTuple[]
    for model_key in ("textbook", "iJO1366")
        append!(all_rows, benchmark_model(model_key))
    end

    open(OUT_CSV, "w") do io
        cols = "engine,solver,model,task,threads,median_sec,min_sec," *
               "first_sec,obj_val,n_iter"
        println(io, cols)
        for r in all_rows
            @printf(
                io,
                "%s,%s,%s,%s,%d,%.9f,%.9f,%.9f,%.9f,%d\n",
                r.engine, r.solver, r.model, r.task, r.threads,
                r.median_sec, r.min_sec, r.first_sec, r.obj_val, r.n_iter
            )
        end
    end
    println("\nSaved COBREXA.jl benchmarks to ", OUT_CSV)
end

main()
