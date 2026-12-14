"""Candidate-site models with lineage or series clustering and exclusion analyses."""

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
data = ROOT / "data/03_selection"
out = ROOT / "output/03_selection"
out.mkdir(parents=True, exist_ok=True)
site = pd.read_csv(data / "source/panel_48971.tsv.gz", sep="\t")
meta = pd.read_csv(data / "domain_counts.tsv", sep="\t")
names = meta.set_index("source_key").series.to_dict()
m = site.query("domain=='LRR' and plddt>=70").copy()
m["series"] = m.series_key.map(names)
m["positive"] = ((m.fubar_pp_pos >= 0.90) | (m.meme_p <= 0.05)).astype(int)
t = (
    m[m.clade.isin(["Clade_C_Crown", "Clade_B_Deep"]) & (m.paml_dS > 0)]
    .dropna(subset=["rsasa", "esm_mean_llr", "n_acc"])
    .copy()
)
assert t.series.notna().all()
designs = [
    ("All", set(), set()),
    ("Core_Crown", set(), {"N33", "N34"}),
    ("Exclude_tandem8", set(meta[meta.in_tandem_eight].series), set()),
    ("Exclude_all18", set(meta[meta.in_deep_divergence_18].series), set()),
]
for lin in ["N35", "N37", "N38"]:
    designs.append(
        ("Drop_" + meta.loc[meta.source_lineage == lin, "lineage"].iloc[0], set(), {lin})
    )


def z(x):
    return (x - x.mean()) / x.std()


def fit(X, y, group):
    model = sm.GLM(y, X, family=sm.families.Binomial()).fit(
        cov_type="cluster",
        cov_kwds={"groups": np.asarray(group), "use_correction": True},
        use_t=False,
    )
    assert model.converged
    return model


def effect(reg, j):
    return dict(
        OR=np.exp(reg.params[j]),
        CI95_lo=np.exp(reg.conf_int()[j, 0]),
        CI95_hi=np.exp(reg.conf_int()[j, 1]),
        P_raw=2 * stats.norm.sf(abs(reg.tvalues[j])),
    )


r = []
for scenario, remove, drop in designs:
    for threshold in [70, 80] if scenario == "All" else [70]:
        v = t[~t.series.isin(remove) & ~t.lineage.isin(drop) & (t.plddt >= threshold)]
        deep = v.clade.eq("Clade_B_Deep").astype(int)
        X = np.column_stack(
            [
                np.ones(len(v)),
                z(v.rsasa),
                z(v.esm_mean_llr),
                deep,
                z(v.rsasa) * deep,
                z(np.log(v.n_acc)),
                z(np.log(v.paml_dS)),
            ]
        )
        for ep, y in [
            ("AnyPos", v.positive),
            ("FUBAR_ge090", v.fubar_pp_pos >= 0.9),
            ("MEME_le005", v.meme_p <= 0.05),
        ]:
            for cluster in ["lineage", "series_key"]:
                info = dict(
                    scenario=scenario,
                    plddt_min=threshold,
                    endpoint=ep,
                    cluster_by=cluster,
                    n_sites=len(v),
                    n_series=v.series_key.nunique(),
                    n_lineages=v.lineage.nunique(),
                    n_deep_lineages=v.lineage[deep == 1].nunique(),
                    n_pos_total=y.sum(),
                    n_pos_deep=y[deep == 1].sum(),
                    n_deep_sites=deep.sum(),
                )
                if info["n_pos_deep"] == 0:
                    info.update(status="Not estimated, no Deep events")
                else:
                    reg = fit(X, y.to_numpy(int), v[cluster])
                    info.update(
                        status="estimated",
                        **effect(reg, 3),
                        ESM_1SD_OR=np.exp(reg.params[2]),
                        ESM_1SD_P=effect(reg, 2)["P_raw"],
                        ESM_lo=effect(reg, 2)["CI95_lo"],
                        ESM_hi=effect(reg, 2)["CI95_hi"],
                    )
                r.append(info)
pd.DataFrame(r).to_csv(out / "residue_models.tsv", sep="\t", index=False, na_rep="NA")
