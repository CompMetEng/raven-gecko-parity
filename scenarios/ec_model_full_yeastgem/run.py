"""Python side of the genome-scale ecModel pipeline scenario (Tier 4).

Runs the full non-DLKcat pipeline --- make_ec_model, fill_eccodes_from_database,
fuzzy_kcat_matching, apply_kcat_list, apply_kcat_constraints, set_prot_pool_size --- on
GECKO's own yeast-GEM tutorial model. See scenario.yml for why DLKcat is out of scope.
"""

from pathlib import Path

import cobra
import numpy as np

from geckopy import (
    ModelAdapter,
    apply_kcat_constraints,
    apply_kcat_list,
    fill_eccodes_from_database,
    fuzzy_kcat_matching,
    load_brenda_data,
    load_conventional_gem,
    load_phyl_dist,
    load_uniprot_tsv,
    make_ec_model,
    set_prot_pool_size,
)
from geckopy.databases.kegg_loader import load_kegg_tsv


def _adapter(inputs: dict) -> ModelAdapter:
    """geckopy's reading of the full_ecModel tutorial's model_adapter.toml.

    MATLAB reads the same file through TomlAdapter, so both sides take their parameters
    from one TOML.
    """
    adapter = ModelAdapter.from_folder(inputs["adapter_python"])
    fixture = Path(inputs["fixture_dir"])
    adapter.params.path = fixture
    adapter.params.conv_gem = fixture / "models" / "yeast-GEM.yml"
    return adapter


def run(ctx):
    inputs = ctx["inputs"]
    cobra.Configuration().solver = str(inputs["python_solver"])

    adapter = _adapter(inputs)
    conv = load_conventional_gem(adapter)
    conv_counts = {
        "reactions": len(conv.reactions),
        "metabolites": len(conv.metabolites),
        "genes": len(conv.genes),
    }

    model = make_ec_model(conv, adapter, gecko_light=False)
    model.solver = str(inputs["python_solver"])
    model.adapter = adapter
    data = adapter.params.path / "data"
    fill_eccodes_from_database(
        model, load_uniprot_tsv(data / "uniprot.tsv"), kegg_db=load_kegg_tsv(data / "kegg.tsv")
    )

    ec_counts = {
        "ec_rxns": len(model.ec.rxns),
        "enzymes": len(model.ec.enzymes),
        "genes": len(model.ec.genes),
        "eccodes_populated": sum(1 for e in model.ec.eccodes if e),
    }

    brenda = load_brenda_data(Path(inputs["databases_dir"]) / "brenda-2026.1-1")

    phyl_dist = load_phyl_dist(Path(inputs["adapter_matlab"]).parent / "PhylDist.mat")
    fuzzy_df = fuzzy_kcat_matching(model, brenda, phyl_dist)
    apply_kcat_list(model, fuzzy_df, criteria="max")
    apply_kcat_constraints(model)
    set_prot_pool_size(model)

    kcats = sorted(
        (
            {
                "reaction": str(r),
                "kcat": float(model.ec.kcat[i]),
                "source": str(model.ec.source[i]),
            }
            for i, r in enumerate(model.ec.rxns)
        ),
        key=lambda row: row["reaction"],
    )

    pool_rxn = model.reactions.get_by_id("prot_pool_exchange")

    return {
        "expansion": {
            "conv_counts": conv_counts,
            "ec_counts": ec_counts,
            "ec_rxns": sorted(str(r) for r in model.ec.rxns),
            "enzymes": sorted(str(e) for e in model.ec.enzymes),
        },
        "kcats": {
            "pool_ub": float(pool_rxn.upper_bound),
            "nonzero_count": int(np.sum(model.ec.kcat > 0)),
            "rows": kcats,
        },
    }
