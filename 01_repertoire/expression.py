"""Repeated expression in roots and genotype-by-time tests, by TIR architecture."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
data = ROOT / "data/01_repertoire"
out = ROOT / "output/01_repertoire"
out.mkdir(exist_ok=True, parents=True)


def expression_summary():
    samples = pd.read_csv(data / "plot_inputs/TNL_expression_per_library.tsv", sep="\t")
    genes = pd.read_csv(data / "models.tsv", sep="\t").set_index("id")
    tests = pd.read_csv(
        data / "plot_inputs/TNL_expression_interaction_LRT.tsv", na_values=["."], sep="\t"
    ).set_index("gene")
    identifiers = pd.read_csv(
        data / "expression/TNL_expression_reference_models.tsv", sep="\t"
    ).set_index("reference_gene")["id"]
    genes = genes.loc[identifiers].set_axis(identifiers.index)
    obs = samples.assign(pass_count=samples.unique_fragment_count >= 10)
    repeat = obs.groupby(["gene", "material", "day_after_inoculation"]).pass_count.sum().ge(2)
    matrix = repeat.groupby(["gene", "material"]).any().unstack()
    tab = genes.loc[matrix.index, ["family_type", "TNP_like"]].copy()
    tab["state"] = tab.family_type.mask(tab.TNP_like.astype(bool), "TNP_like")
    tab["DH40_repeated"] = matrix["DH40R"]
    tab["either_repeated"] = matrix.any(axis=1)
    tab["both_repeated"] = matrix.all(axis=1)
    tab["LRT_tested"] = tests.pvalue.notna()
    tab["LRT_BH05"] = tests.padj < 0.05
    tab["models"] = 1
    fields = [
        "models",
        "DH40_repeated",
        "either_repeated",
        "both_repeated",
        "LRT_tested",
        "LRT_BH05",
    ]
    result = tab.groupby("state")[fields].sum()
    result.loc["All"] = result.sum()
    result.to_csv(out / "expression.tsv", sep="\t")


if __name__ == "__main__":
    expression_summary()
