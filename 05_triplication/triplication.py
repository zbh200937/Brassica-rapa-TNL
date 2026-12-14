"""Figure 5. Population overlap and shifts in selection intensity by locus."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def population_overlap():
    # Keep neutral PCA order so the stratified folds are stable across runs.
    pcs = read("derived/01_v2_neutral_pca_clean_main260.tsv")
    calls = pd.read_csv(
        ROOT / "data/06_resistance/derived/02_v2_kmer_calls_default_T2.tsv",
        sep="\t",
        usecols=["taxa", "ctrl_depth", "I0052_A08_State"],
    )
    obs = pcs.merge(calls, on="taxa", validate="one_to_one", how="left", sort=False)
    if obs[["ctrl_depth", "I0052_A08_State"]].isna().any().any():
        raise ValueError("Missing depth or A08 genotype for a PCA accession")
    obs = obs.loc[obs.I0052_A08_State.ne("ABSENT_OR_LOW")].copy()
    x = obs[["PC1", "PC2", "PC3", "PC4"]].copy()
    x["log_depth"] = np.log(obs.ctrl_depth.clip(lower=1))
    x = (x - x.mean()) / x.std()
    y = obs.morphotype.isin(["Caixin", "Pak choi", "Wutacai"]).astype(int)
    cv = StratifiedKFold(5, shuffle=True, random_state=20261205)
    model = make_pipeline(StandardScaler(), LogisticRegression(C=100, max_iter=1000))
    scores = cross_val_predict(model, x, y, cv=cv, method="predict_proba")[:, 1]
    overlap = (scores > 0.1) & (scores < 0.9)
    write("propensity.tsv", pd.DataFrame(dict(taxa=obs.taxa, score=scores, in_overlap=overlap)))
    write(
        "overlap.tsv",
        [dict(n=len(y), leafy=y.sum(), overlap=overlap.sum(), auc=roc_auc_score(y, scores))],
    )


def branch_tests():
    fits = read("plot_inputs/03_wgt80_updated_n38_global_bh.tsv")
    q = stats.false_discovery_control(fits.p_v2_2_global_SRV)
    # Multiple branch comparisons in one locus contribute a single outcome.
    loci = fits.assign(hit=q < 0.05).groupby(["category", "locus"]).hit.any().reset_index()
    receptor = loci.category.eq("TNL_WGT")
    cells = (
        pd.crosstab(receptor, loci.hit)
        .reindex(index=[True, False], columns=[True, False])
        .to_numpy()
    )
    estimate, p = stats.fisher_exact(cells)
    ci = odds_ratio(cells).confidence_interval()
    write("relax_loci.tsv", loci)
    write(
        "relax_comparison.tsv",
        [
            dict(
                TNL_hits=cells[0, 0],
                n_TNL=cells[0].sum(),
                control_hits=cells[1, 0],
                n_controls=cells[1].sum(),
                sample_OR=estimate,
                low=ci.low,
                high=ci.high,
                P=p,
            )
        ],
    )


if __name__ == "__main__":
    population_overlap()
    branch_tests()
