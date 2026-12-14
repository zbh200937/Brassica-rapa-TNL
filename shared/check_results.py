"""Compare newly fitted estimates with the results supplied with the study."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def read(i, name, source="data"):
    folder = next((ROOT / source).glob(f"{i:02}_*"))
    return pd.read_csv(folder / name, sep="\t")


def out(i, name):
    return read(i, name + ".tsv", "output")


def compare(fit, reference, keys, values):
    """Match rows by biological identifiers, not by spreadsheet position."""

    def columns(df):
        assert not df.duplicated(keys).any()
        return df.set_index(keys).sort_index()[values]

    left, right = columns(fit), columns(reference)
    pd.testing.assert_frame_equal(
        left, right, check_dtype=False, check_exact=False, rtol=1e-7, atol=1e-9
    )


def main():
    counts = read(1, "tables/1b.tsv")
    assert counts.id.nunique() == 4048 and counts["sample"].nunique() == 33
    assert (counts.family_type == "TNL").sum() == 3137
    acc = out(1, "accumulation")
    compare(
        acc,
        read(1, "plot_inputs/02_accumulation_curves_fixed.tsv"),
        ["metric", "k_accessions"],
        ["mean_count", "sd_count", "q025", "q975", "total_observed", "pct_of_observed"],
    )
    text = out(1, "expression")
    compare(text, read(1, "tables/3a.tsv"), ["state"], list(text.columns[1:]))
    ref = read(1, "tables/2h.tsv")
    fit = out(1, "permutations").rename(columns={"distance": "ordinary_distance"})
    compare(
        fit,
        ref[ref.scheme == "representative_58"],
        ["ordinary_distance"],
        ["member_rho", "dosage_rho", "rho_difference", "P_two_sided_label_contrast"],
    )
    assert out(1, "pairwise_turnover").equal_TNL_count.sum() == 22
    print("1  Catalogue, six accumulation curves, label permutations and root expression")
    assert out(2, "backbones").set_index("domain").tips.to_dict() == {"NB": 242, "TIR": 383}
    models = out(2, "folds")
    basal = models[(models.clade == "Clade_A_Basal") & models.passes_thresholds]
    assert set(basal.lineage) == {"Basal-1", "Basal-2-CHS3"}
    assert out(2, "TL_outcomes").groupby("decision").loci.sum().to_dict() == {
        "retain_TL": 73,
        "revise_representative": 14,
    }
    print("2  Backbone trees, candidate folds and TL models")
    tests = read(3, "tables/5q.tsv")
    compare(
        out(3, "domain_interactions"),
        tests.query("scenario=='All' and clustering=='lineage'"),
        ["endpoint", "domain"],
        ["series", "clusters", "OR", "CI95_lo", "CI95_hi"],
    )
    fit = out(3, "H2H_partner_sensitivity")
    compare(
        fit,
        read(3, "tables/5u.tsv"),
        ["method", "domains", "coding", "excluded"],
        list(fit.columns[4:]),
    )
    compare(
        out(3, "SOC3_diversity"),
        read(3, "tables/5n.tsv").query("contrast=='Common_21' and panel=='full_48971'"),
        ["series", "region"],
        ["n_accessions", "complete", "Hamming_pct", "leave_one_min_pct", "leave_one_max_pct"],
    )
    compare(
        out(3, "busted_summary"),
        read(3, "busted_summary.tsv"),
        ["major_clade", "domain"],
        ["n", "SRV_raw", "MNS_raw", "SRV_BH", "MNS_BH"],
    )
    fit = out(3, "residue_models")
    compare(fit, read(3, "tables/5r.tsv"), list(fit.columns[:4]), list(fit.columns[4:]))
    compare(
        out(3, "spatial").rename(columns={"series_key": "source_key"}),
        read(3, "tables/5s.tsv"),
        ["source_key"],
        [
            "eligible",
            "events",
            "obs_pair",
            "obs_nn",
            "p_pair",
            "p_nn",
            "q_joint_pair",
            "q_joint_nn",
        ],
    )
    trees = out(3, "orientation")
    assert list(trees.changes) == [3, 3, 1, 1, 3]
    print("3  Domain, pairing and residue models, spatial tests and local orientation")
    compare(
        out(4, "distances_summary"),
        read(4, "tables/7p.tsv"),
        ["interval", "pair", "plot_class"],
        ["comparisons", "median_p", "total_bases", "min_bp", "max_bp", "median_identity"],
    )
    print("4  Local codon divergence and bilateral flanks")
    d = out(5, "relax_comparison").iloc[0]
    assert (d.TNL_hits, d.n_TNL, d.control_hits, d.n_controls) == (7, 16, 10, 24)
    np.testing.assert_allclose(
        [d.sample_OR, d.low, d.high],
        read(5, "tables/9f.tsv")
        .loc[0, ["OR_sample", "exact_low95", "exact_high95"]]
        .to_numpy(float),
    )
    fitted = out(5, "propensity").set_index("taxa").sort_index()
    scores = read(5, "plot_inputs/state3_propensity_259.tsv").set_index("taxa").sort_index()
    pd.testing.assert_index_equal(fitted.index, scores.index)
    # The figure table reports probabilities to six decimal places.
    np.testing.assert_allclose(fitted.score, scores.propensity_oof, rtol=0, atol=5.01e-7)
    np.testing.assert_array_equal(fitted.in_overlap, scores.in_common_support_01_09)
    support = out(5, "overlap").iloc[0]
    assert (support.n, support.leafy, support.overlap) == (259, 81, 14)
    np.testing.assert_allclose(support.auc, 0.9971563323623249, atol=0.0001)
    print("5  RELAX across 40 loci and out-of-fold overlap")
    ratios = out(6, "A08_CR_domains")
    long = ratios[ratios.subset == "Long"].iloc[0]
    assert long.pairs == 28
    np.testing.assert_allclose(long.LRR_to_CJID, 5.05909162764677)
    markers = out(6, "specificity").set_index("index")
    reference = read(6, "tables/12j.tsv").set_index("panel_index_0based")
    assert (
        markers.genes.to_dict()
        == reference.exact_match_ECD04_curated_TIR_family_CDS_either_strand.to_dict()
    )
    tests = read(6, "tables/12a.tsv")
    terms = [
        "positive_A",
        "total_A",
        "positive_B",
        "total_B",
        "OR_sample",
        "exact_low95",
        "exact_high95",
        "Fisher_two_sided_P",
        "BH_P",
    ]
    compare(
        out(6, "cohort_family"), tests[tests.family == "Cohort screen (7)"], ["endpoint"], terms
    )
    print("6  Paired C-terminal divergence, 44 marker placements and seven cohort tests")


if __name__ == "__main__":
    main()
