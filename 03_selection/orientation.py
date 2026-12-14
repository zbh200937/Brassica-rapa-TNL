"""Minimum orientation changes on local gene, flank and accession trees."""

from pathlib import Path

import pandas as pd
from Bio import Phylo

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data/03_selection"
OUT = BASE / "output/03_selection"
OUT.mkdir(exist_ok=True, parents=True)


def fitch_score(tree, states):
    # Ignore missing accessions. A multifurcation is evaluated by dynamic programming.
    costs = {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            state = states.get(node.name)
            costs[node] = [0 if state is None or s == state else float("inf") for s in (0, 1)]
        else:
            costs[node] = [
                sum(min(costs[child][s], costs[child][1 - s] + 1) for child in node.clades)
                for s in (0, 1)
            ]
    assert set(states) <= {x.name for x in tree.get_terminals()}
    return min(costs[tree.root])


def main():
    x = pd.read_csv(DATA / "A08_anchored_pairs.tsv", sep="\t")
    rows = x[x.in_tree].set_index("sample")
    states = rows.geometry.eq("-+").astype(int).to_dict()
    names = sorted((DATA / "alignments").glob("I0065*ML.treefile")) + [
        DATA / "alignments/background_33.nwk"
    ]
    records = []
    for name in names:
        tree = Phylo.read(name, "newick")
        records.append(
            dict(
                tree=name.stem,
                n=len(rows),
                opposed=sum(states.values()),
                strict=int(rows.positive_strict.sum()),
                changes=fitch_score(tree, states),
            )
        )
    pd.DataFrame(records).to_csv(OUT / "orientation.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
