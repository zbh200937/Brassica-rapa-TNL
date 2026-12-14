"""Matched domain divergence and exact tests of marker frequencies."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def domain_pairs():
    """Fig. 6a. Average the nonsynonymous distances over the same pairs in both domains."""
    pairs = read("inputs/A08_CR_pairs.tsv")
    rows = []
    for subset, keep in [
        ("Long", np.ones(len(pairs), dtype=bool)),
        ("Distinct CDS", pairs.in_unique),
        ("Without DH40", ~pairs.sample_1.eq("DH40") & ~pairs.sample_2.eq("DH40")),
        ("Without ECD04", ~pairs.sample_1.eq("ECD04") & ~pairs.sample_2.eq("ECD04")),
        (
            "Without DH40 and ECD04",
            ~pairs.sample_1.isin(["DH40", "ECD04"]) & ~pairs.sample_2.isin(["DH40", "ECD04"]),
        ),
    ]:
        sub = pairs.loc[keep]
        lrr, core = sub.pN_LRR.mean(), sub.pN_C_JID.mean()
        rows.append(
            dict(
                subset=subset,
                pairs=len(sub),
                LRR=lrr,
                C_JID=core,
                LRR_to_CJID=lrr / core if core > 0 else np.nan,
            )
        )
    write("A08_CR_domains.tsv", rows)


def marker_tables():
    """Fig. 6c. Compare the turnip and Chinese cabbage cohorts at six endpoints."""
    accessions = read("inputs/marker_calls.tsv")
    cluster = accessions.A03_T2.eq("Cluster")
    long = accessions.length_T2.str.contains("Long", regex=False)
    short = accessions.length_T2.str.contains("Short", regex=False)
    hap3 = accessions.Deep_T2.str.contains("Hap3", regex=False)
    typed = accessions.Deep_T2.ne("No call")
    all_samples = np.ones(len(accessions), dtype=bool)
    turnips = ("Europe17", "Turnip77")
    cabbage = ("Supp80", "CC65")
    tests = [
        ("A03 cluster T2", cluster, all_samples, turnips),
        ("A03 count = 44", accessions.A03_count.eq(44), all_samples, cabbage),
        ("A03 count >= 44", accessions.A03_count.ge(44), all_samples, cabbage),
        ("A08 long T2", long, all_samples, cabbage),
        ("A08 short T2", short, all_samples, cabbage),
        ("A08-RPP2 Hap3 T2, typed", hap3, typed, cabbage),
        # The additional all-accession contrast is part of the seven-test BH family.
        ("A08-RPP2 Hap3 T2, all", hap3, all_samples, cabbage),
    ]
    rows = []
    for endpoint, hit, eligible, (a, b) in tests:

        def cells(group):
            member = accessions.group.eq(group) & eligible
            return [int((member & hit).sum()), int((member & ~hit).sum())]

        table = np.array([cells(a), cells(b)], dtype=int)
        # Fisher's sample OR is reported with the conditional exact 95% interval.
        estimate, p = stats.fisher_exact(table, alternative="two-sided")
        ci = odds_ratio(table, kind="conditional").confidence_interval(0.95)
        rows.append(
            dict(
                endpoint=endpoint,
                group_A=a,
                group_B=b,
                positive_A=table[0, 0],
                other_A=table[0, 1],
                total_A=table[0].sum(),
                positive_B=table[1, 0],
                other_B=table[1, 1],
                total_B=table[1].sum(),
                OR_sample=estimate,
                exact_low95=ci.low,
                exact_high95=ci.high,
                Fisher_two_sided_P=p,
            )
        )
    cohort = pd.DataFrame(rows)
    cohort["BH_P"] = stats.false_discovery_control(cohort.Fisher_two_sided_P)
    write("cohort_family.tsv", cohort)
    write("marker_tables.tsv", cohort.iloc[:6])


if __name__ == "__main__":
    domain_pairs()
    marker_tables()
