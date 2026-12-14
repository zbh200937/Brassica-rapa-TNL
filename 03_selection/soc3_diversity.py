"""Matched amino acid differences on complete columns and motif positions."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def protein_alignment(path):
    seq = {}
    with (ROOT / "data/shared" / path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                key = line[1:].strip().split()[0]
                seq[key] = ""
            else:
                seq[key] += line.strip()
    return seq


def soc3_diversity():
    """Fig. 3c. Mean amino acid differences on fixed columns in 21 shared accessions."""
    members = read("inputs/SOC3_members.tsv")
    masks = read("inputs/SOC3_columns.tsv")
    rows = []
    for m in masks.itertuples():
        alignment = protein_alignment(m.alignment)
        ids = members.loc[members.series == m.series].sort_values("sample").id
        cols = np.fromstring(m.columns_1based, sep=",", dtype=int) - 1
        aa = np.array([[ord(alignment[key][j]) for j in cols] for key in ids])
        distances = squareform(pdist(aa, metric="hamming")) * 100
        n = len(aa)
        # Omit every accession once, retaining the same homologous positions.
        omit = (distances.sum() - 2 * distances.sum(axis=1)) / ((n - 1) * (n - 2))
        rows.append(
            dict(
                series=m.series,
                region=m.region,
                n_accessions=n,
                complete=len(cols),
                pairs=n * (n - 1) // 2,
                Hamming_pct=distances.sum() / (n * (n - 1)),
                leave_one_min_pct=omit.min(),
                leave_one_max_pct=omit.max(),
            )
        )
    write("SOC3_diversity.tsv", rows)


if __name__ == "__main__":
    soc3_diversity()
