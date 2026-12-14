"""Figure 1. Orthogroup discovery and distance among accessions."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from random import Random

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def rarefaction(models):
    """The same seed and accession order are used for all six coverage curves."""
    samples = (
        read("plot_inputs/01_catalog_counts_33.tsv")
        .sort_values("tree_order")["sample"]
        .tolist()
    )
    rnd = Random(20261201)
    curves = {
        name: defaultdict(set)
        for name in [
            "broad_OG",
            "three_domain_OG",
            "unique_proteins_all",
            "unique_proteins_in_resolved_cs",
            "resolved_cs_protein_haplotypes",
            "recurrent_cs_protein_haplotypes_ge2",
        ]
    }
    broad, tnl, all_proteins, assigned_proteins, haplotypes, recurrent = curves.values()
    carriers = defaultdict(set)
    for r in models.itertuples():
        broad[r.sample].add(r.BrOG)
        if r.family_type == "TNL":
            tnl[r.sample].add(r.BrOG)
        all_proteins[r.sample].add(r.protein_hash)
        if pd.notna(r.copy_series) and r.copy_series != ".":
            key = r.copy_series, r.protein_hash
            assigned_proteins[r.sample].add(r.protein_hash)
            haplotypes[r.sample].add(key)
            carriers[key].add(r.sample)
    for sample in samples:
        recurrent[sample] = {k for k in haplotypes[sample] if len(carriers[k]) >= 2}
    records = []
    for metric, entries in curves.items():
        counts = np.empty((500, len(samples)), dtype=int)
        for j in range(len(counts)):
            terms = set()
            for k, accession in enumerate(rnd.sample(samples, len(samples))):
                terms.update(entries[accession])
                counts[j, k] = len(terms)
        total = counts[0, -1]
        for k, observed in enumerate(counts.T, 1):
            lo, hi = np.sort(observed)[[12, 487]]
            records.append(
                dict(
                    metric=metric,
                    k_accessions=k,
                    mean_count=round(observed.mean(), 2),
                    sd_count=round(observed.std(ddof=1), 2),
                    q025=lo,
                    q975=hi,
                    total_observed=total,
                    pct_of_observed=round(100 * observed.mean() / total, 2),
                )
            )
    write("accumulation.tsv", records)


def ranked(values):
    r = stats.rankdata(values)
    r -= r.mean()
    return r / np.linalg.norm(r)


def contrast(samples, pairs, metrics, distances):
    """Permute accession labels jointly. Pairwise observations are not independent."""
    i, j = np.triu_indices(len(samples), k=1)
    scores = np.stack([ranked(x) for x in metrics])
    rng = np.random.default_rng(20261202)
    matrix = np.zeros((len(samples), len(samples)))
    matrix[i, j] = matrix[j, i] = ranked(distances)
    observed = scores @ matrix[i, j]
    diff = observed[0] - observed[1]
    exceed = 0
    for _ in range(9999):
        ids = rng.permutation(len(samples))
        rho = scores @ matrix[ids[i], ids[j]]
        exceed += abs(rho[0] - rho[1]) >= abs(diff) - 1e-12
    return dict(
        pairs=len(pairs),
        member_rho=observed[0],
        dosage_rho=observed[1],
        rho_difference=diff,
        P_two_sided_label_contrast=(exceed + 1) / 10000,
    )


def turnover(models):
    genes = models[models.family_type == "TNL"]
    counts = pd.crosstab(genes["sample"], genes.BrOG)
    samples = counts.index.tolist()
    pairs = list(combinations(samples, 2))
    family = read("brapa_brog_reps.tsv").set_index("BrOG")["Lineage_ID"].loc[counts.columns]
    n = counts.to_numpy()
    i, j = np.triu_indices(len(samples), k=1)
    common = (n[i] > 0) & (n[j] > 0)
    both = np.zeros_like(common)
    for lineage in family.unique():
        cols = (family == lineage).to_numpy()
        present = n[:, cols].sum(axis=1) > 0
        both[:, cols] = (present[i] & present[j])[:, None]
    union = both & ((n[i] + n[j]) > 0)
    delta = abs(n[i] - n[j])
    member = (delta * (union & ~common)).sum(axis=1) / union.sum(axis=1)
    dosage = (delta * common).sum(axis=1) / common.sum(axis=1)
    tree = Phylo.read(DATA / "plot_inputs/background_33.nwk", "newick")
    branch = [tree.distance(a, b) for a, b in pairs]
    mapping = {
        frozenset((r.sample1, r.sample2)): r.neutral
        for r in read("fourfold_distances.tsv").itertuples()
    }
    raw = [mapping[frozenset(p)] for p in pairs]
    frame = pd.DataFrame(pairs, columns=["sample1", "sample2"])
    frame["membership"] = member
    frame["dosage"] = dosage
    frame["patristic"] = branch
    frame["raw_fourfold"] = raw
    frame["equal_TNL_count"] = n[i].sum(1) == n[j].sum(1)
    write("pairwise_turnover.tsv", frame)
    write(
        "permutations.tsv",
        [
            dict(distance=name, **contrast(samples, pairs, [member, dosage], frame[name]))
            for name in ["patristic", "raw_fourfold"]
        ],
    )


if __name__ == "__main__":
    models = read("models.tsv")
    assert models.id.is_unique
    rarefaction(models)
    turnover(models)
