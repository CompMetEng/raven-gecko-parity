"""Python side of the scenario on genes that share a UniProt accession; see scenario.yml."""

import shutil
import tempfile
import warnings
from pathlib import Path

import cobra
import numpy as np
from scipy import sparse

from geckopy import (
    ModelAdapter,
    apply_kcat_constraints,
    get_subset_ec_model,
    load_conventional_gem,
    make_ec_model,
    merge_shared_enzymes,
)


def _conventional(adapter: ModelAdapter) -> cobra.Model:
    model = load_conventional_gem(adapter).copy()
    model.reactions.get_by_id("R2").gene_reaction_rule = "G1 and G2 or G3"
    model.reactions.get_by_id("R3").gene_reaction_rule = "G2"
    return model


def _split(ec) -> None:
    """Give the enzyme P1 one entry per gene, each with one copy where it had two."""
    j = list(ec.enzymes).index("P1")
    order = [*range(len(ec.enzymes)), j]
    ec.enzymes = [ec.enzymes[i] for i in order]
    ec.genes = [ec.genes[i] for i in order]
    ec.genes[j], ec.genes[-1] = "G1", "G2"
    ec.sequence = [ec.sequence[i] for i in order]
    ec.mw = np.asarray(ec.mw)[order]
    ec.concs = np.asarray(ec.concs)[order]
    matrix = np.asarray(sparse.csr_matrix(ec.rxn_enz_mat).todense())[:, order]
    two = matrix[:, j] == 2
    matrix[two, j] = 1
    matrix[:, -1] = np.where(two, 1.0, 0.0)
    ec.rxn_enz_mat = sparse.csr_matrix(matrix)


def _summary(model) -> dict:
    ec = model.ec
    matrix = sparse.coo_matrix(ec.rxn_enz_mat)
    return {
        "enzymes": sorted(
            ({"enzyme": str(e), "genes": str(g), "mw": float(m)}
             for e, g, m in zip(ec.enzymes, ec.genes, ec.mw)),
            key=lambda row: (row["enzyme"], row["genes"]),
        ),
        "coupling": sorted(
            ({"reaction": ec.rxns[i], "enzyme": ec.enzymes[j], "copies": float(v)}
             for i, j, v in zip(matrix.row, matrix.col, matrix.data) if v != 0),
            key=lambda row: (row["reaction"], row["enzyme"]),
        ),
        "stoichiometry": sorted(
            ({"reaction": rxn.id, "metabolite": met.id, "coefficient": float(v)}
             for rxn in model.reactions for met, v in rxn.metabolites.items()),
            key=lambda row: (row["reaction"], row["metabolite"]),
        ),
        "genes": sorted(gene.id for gene in model.genes),
    }


def run(ctx):
    inputs = ctx["inputs"]
    with tempfile.TemporaryDirectory() as tmp:
        project = Path(tmp) / "project"
        shutil.copytree(inputs["fixture_dir"], project)
        (project / "data" / "uniprot.tsv").write_text("\n".join(inputs["uniprot"]) + "\n", encoding="utf-8")
        adapter = ModelAdapter.from_folder(inputs["adapter_python"])
        adapter.params.path = project
        adapter.params.conv_gem = project / "models" / "testModel.xml"

        results = {}
        for name, light in (("full", False), ("light", True)):
            model = make_ec_model(_conventional(adapter), adapter, gecko_light=light)
            model.ec.kcat[:] = float(inputs["kcat"])
            apply_kcat_constraints(model)
            built = _summary(model)

            small = _conventional(adapter)
            small.reactions.get_by_id("R2").gene_reaction_rule = "G3"
            unused = [gene for gene in small.genes if not gene.reactions]  # G1, and G4 of R3
            cobra.manipulation.delete.remove_genes(small, unused, remove_reactions=False)
            subset = _summary(get_subset_ec_model(model, small))

            _split(model.ec)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")  # the merge is reported in a warning
                merge_shared_enzymes(model)
            results[name] = {"built": built, "merged": _summary(model), "subset": subset}
    return results
