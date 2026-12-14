"""Supplementary Figure 6d. Domain tests for episodic selection."""

from pathlib import Path

import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def summarise():
    fits = read("tables/5i.tsv")
    for model in ("srv", "mns"):
        # Each domain is one alignment. Each model defines a separate family of 256 tests.
        col = "busted_" + model
        p = fits[col + "_p"]
        q = stats.false_discovery_control(p, method="bh")
        fits[model + "_nominal"] = p < 0.05
        fits[model + "_adjusted"] = q < 0.05
    out = fits.groupby(["major_clade", "domain"]).agg(
        n=("tag", "size"),
        SRV_raw=("srv_nominal", "sum"),
        SRV_BH=("srv_adjusted", "sum"),
        MNS_raw=("mns_nominal", "sum"),
        MNS_BH=("mns_adjusted", "sum"),
    )
    write("busted_summary.tsv", out.reset_index())


if __name__ == "__main__":
    summarise()
