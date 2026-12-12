#!/usr/bin/env python3
"""Generate cobrapy reference solutions for cbmR tests and benchmarks."""

import json
import time
from pathlib import Path
import cobra
from cobra.io import load_model
from cobra.flux_analysis import (
    flux_variability_analysis,
    pfba,
    single_gene_deletion,
)
import scipy.io as sio


def get_optknock_reference(model: cobra.Model) -> dict:
    """Compute an exact K=2 succinate coupling reference on E. coli core."""
    if model.id not in ("textbook", "e_coli_core"):
        return {}

    target_rxn = "EX_succ_e"
    biomass_rxn = "Biomass_Ecoli_core"
    candidates = [
        "ALCD2x",
        "LDH_D",
        "PFL",
        "ACKr",
        "PTAr",
        "FUM",
        "SUCDi",
        "CYTBD",
    ]
    valid_cands = [r for r in candidates if r in model.reactions]

    best_prod = 0.0
    best_ko = []
    best_growth = 0.0

    # Exhaustive search over reaction pairs (K = 2)
    for i in range(len(valid_cands)):
        for j in range(i + 1, len(valid_cands)):
            ko_pair = [valid_cands[i], valid_cands[j]]
            with model as m_tmp:
                for rxn_id in ko_pair:
                    m_tmp.reactions.get_by_id(rxn_id).knock_out()
                sol = m_tmp.optimize()
                if sol.status == "optimal" and sol.objective_value > 0.1:
                    prod_flux = float(sol.fluxes[target_rxn])
                    if prod_flux > best_prod:
                        best_prod = prod_flux
                        best_ko = ko_pair
                        best_growth = float(sol.fluxes[biomass_rxn])

    return {
        "target_rxn": target_rxn,
        "biomass_rxn": biomass_rxn,
        "candidate_rxns": valid_cands,
        "k_knockouts": 2,
        "min_bio": 0.1,
        "optimal_ko_set": best_ko,
        "target_flux": best_prod,
        "biomass_flux": best_growth,
    }


def export_model_oracle(model_name: str, out_dir: Path) -> None:
    """Export CSC stoichiometry, metadata, and cobrapy reference solutions."""
    out_dir.mkdir(parents=True, exist_ok=True)
    model = load_model(model_name)

    s_csc = cobra.util.array.create_stoichiometric_matrix(
        model, array_type="dok"
    ).tocsc()
    sio.mmwrite(out_dir / f"{model_name}_S.mtx", s_csc)

    rxns = model.reactions
    mets = model.metabolites
    genes = model.genes
    meta = {
        "model_id": model.id,
        "rxn_ids": [r.id for r in rxns],
        "met_ids": [m.id for m in mets],
        "gene_ids": [g.id for g in genes],
        "lb": [float(r.lower_bound) for r in rxns],
        "ub": [float(r.upper_bound) for r in rxns],
        "c": [float(r.objective_coefficient) for r in rxns],
        "gpr": [r.gene_reaction_rule for r in rxns],
    }

    t0 = time.perf_counter()
    sol_fba = model.optimize()
    t_fba = time.perf_counter() - t0

    t0 = time.perf_counter()
    sol_pfba = pfba(model)
    t_pfba = time.perf_counter() - t0

    t0 = time.perf_counter()
    fva_100 = flux_variability_analysis(model, fraction_of_optimum=1.0)
    t_fva = time.perf_counter() - t0
    fva_90 = flux_variability_analysis(model, fraction_of_optimum=0.9)

    t0 = time.perf_counter()
    ko_df = single_gene_deletion(model)
    t_ko = time.perf_counter() - t0
    ko_dict = {
        list(ids_set)[0]: float(val) if val == val else 0.0
        for ids_set, val in zip(ko_df["ids"], ko_df["growth"])
    }

    optknock_ref = get_optknock_reference(model)

    oracle = {
        "model_name": model_name,
        "dimensions": {"metabolites": len(mets), "reactions": len(rxns)},
        "fba": {
            "obj_val": float(sol_fba.objective_value),
            "fluxes": sol_fba.fluxes.to_dict(),
            "reduced_costs": sol_fba.reduced_costs.to_dict(),
            "shadow_prices": sol_fba.shadow_prices.to_dict(),
        },
        "pfba": {
            "total_flux_l1": float(sol_pfba.fluxes.abs().sum()),
            "fluxes": sol_pfba.fluxes.to_dict(),
        },
        "fva_100": {
            "min": fva_100["minimum"].to_dict(),
            "max": fva_100["maximum"].to_dict(),
        },
        "fva_90": {
            "min": fva_90["minimum"].to_dict(),
            "max": fva_90["maximum"].to_dict(),
        },
        "single_gene_ko": ko_dict,
        "optknock_ref": optknock_ref,
        "timings_sec": {
            "fba": t_fba,
            "pfba": t_pfba,
            "fva_100": t_fva,
            "single_gene_ko": t_ko,
        },
    }

    with open(out_dir / f"{model_name}_meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)

    oracle_path = out_dir / f"{model_name}_oracle.json"
    with open(oracle_path, "w", encoding="utf-8") as f:
        json.dump(oracle, f, indent=2)

    print(
        f"[{model_name}] OK | FBA: {sol_fba.objective_value:.6f} "
        f"| FVA(s): {t_fva:.4f} | GeneKO(s): {t_ko:.4f}"
    )


if __name__ == "__main__":
    fixtures_dir = Path("tests/testthat/fixtures/oracle")
    for model_key in ["textbook", "iJO1366"]:
        export_model_oracle(model_key, fixtures_dir)
