"""Figure 2. Tree membership, fold matches and evidence for coding NB-ARC exons."""

from pathlib import Path

import pandas as pd
from Bio import AlignIO, Phylo

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def backbone():
    rows = []
    for name in ("NB", "TIR"):
        aln = AlignIO.read(DATA / f"alignments/backbone_{name}_iqtree.aln.faa", "fasta")
        tree = Phylo.read(DATA / f"plot_inputs/backbone_{name}_iqtree.treefile", "newick")
        tips = {leaf.name for leaf in tree.get_terminals()}
        assert tips == {s.id for s in aln}
        rows.append(dict(domain=name, tips=len(tips), columns=aln.get_alignment_length()))
    write("backbones.tsv", rows)


def folds():
    models = read("foldseek_queries.tsv")
    # Use the match to the experimental reference, not the LRR decoy.
    models["passes_thresholds"] = (
        (models.exp_tTM >= 0.50)
        & (models.exp_tcov >= 0.70)
        & (models.local_aligned_pLDDT_med >= 70)
    )
    write(
        "folds.tsv",
        models[
            [
                "query_pdb",
                "clade",
                "lineage",
                "exp_tTM",
                "exp_tcov",
                "local_aligned_pLDDT_med",
                "passes_thresholds",
            ]
        ],
    )
    calls = read("plot_inputs/TL87_decisions.tsv")
    write(
        "TL_outcomes.tsv",
        calls.groupby(["decision", "intronic_NB_search"], dropna=False)
        .size()
        .rename("loci")
        .reset_index(),
    )


if __name__ == "__main__":
    backbone()
    folds()
