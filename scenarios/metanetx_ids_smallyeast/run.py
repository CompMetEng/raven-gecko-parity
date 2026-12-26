"""Python side of the MetaNetX scenario."""

import tempfile

from raven_toolbox.annotation import (
    assign_metanetx_ids,
    load_mnxref,
    map_ids_via_mnxref,
    map_kegg_to_model,
)
from raven_toolbox.io import read_yaml_model


def run(ctx):
    inputs = ctx["inputs"]
    with tempfile.TemporaryDirectory() as folder:
        ref = load_mnxref("toy", source_dir=inputs["python_tables"], data_dir=folder)
    model = read_yaml_model(inputs["model"])
    ids = ["C00031", "C00186", "C99999"]
    translated = map_ids_via_mnxref("metabolites", ids, "kegg.compound", "metanetx.chemical", mnxref=ref)

    mapped, kegg = map_kegg_to_model(model, read_yaml_model(inputs["kegg_model"]), mnxref=ref)
    report = assign_metanetx_ids(model, write=True, mnxref=ref)
    return {
        "translated": [";".join(found) for found in translated],
        "metabolites": _rows(report.metabolites, "id status detail proposed new_id candidates evidence"),
        "reactions": _rows(report.reactions, "id status detail proposed new_id candidates evidence"),
        "kegg_metabolites": _rows(kegg.metabolites, "id status model_id evidence candidates n_reactions"),
        "kegg_reactions": _rows(
            kegg.reactions, "id status detail matches unmapped compartments balance equation missing_genes"),
        "mapped_reactions": [
            {
                "id": rxn.id,
                "metabolites": sorted(met.id for met in rxn.metabolites),
                "sum": sum(abs(coef) for coef in rxn.metabolites.values()),
                "genes": sorted(gene.id for gene in rxn.genes),
            }
            for rxn in sorted(mapped.reactions, key=lambda rxn: rxn.id)
        ],
    }


def _rows(table, columns):
    columns = columns.split()
    return [dict(zip(columns, row)) for row in sorted(table[columns].values.tolist())]
