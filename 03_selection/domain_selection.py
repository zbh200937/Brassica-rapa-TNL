"""Candidate sites by clade and domain, with and without pairing frequency."""

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / Path(__file__).resolve().parent.name
OUT = ROOT / "output" / Path(__file__).resolve().parent.name
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(DATA / name, sep="\t", float_precision="round_trip")


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / name, sep="\t", index=False, na_rep="NA")


def domain_effects():
    """Fig. 3b. Fit candidate counts separately for each test and domain contrast."""
    counts = read("inputs/domain_counts.tsv")
    # Stack the TIR rows first. Crown and TIR are the reference levels.
    data = pd.concat([counts, counts], ignore_index=True)
    deep = data.clade.eq("Deep").astype(int).to_numpy()
    ct = np.repeat([0, 1], len(counts))
    design = np.column_stack(
        [
            np.ones(len(data)),
            deep,
            ct,
            deep * ct,
            np.log(data.n_acc.clip(lower=2)),
            np.log(data.dS_tree_M0.clip(lower=0.005)),
        ]
    )
    rows = []
    for contrast, regions in [("LRR + C-JID", ["LRR", "C_JID"]), ("LRR", ["LRR"])]:

        def totals(column):
            c_terminal = sum(data[f"{name}_{column}"] for name in regions)
            return np.where(ct, c_terminal, data["TIR_" + column])

        n = totals("sites")
        for method in ("FUBAR", "MEME"):
            k = totals(method.lower() + "_pos")
            fit = sm.GLM(
                np.column_stack([k, n - k]), design, family=sm.families.Binomial()
            ).fit(
                cov_type="cluster",
                cov_kwds={"groups": data.lineage.to_numpy(), "use_correction": True},
                use_t=False,
            )
            if not fit.converged:
                raise RuntimeError(f"Fit did not converge for {method}, {contrast}")
            # The exponentiated interaction compares the domain OR in Deep with that in Crown.
            lo, hi = np.exp(fit.conf_int(alpha=0.05)[3])
            row = dict(
                endpoint=method,
                domain=contrast,
                series=len(counts),
                clusters=counts.lineage.nunique(),
                OR=np.exp(fit.params[3]),
                CI95_lo=lo,
                CI95_hi=hi,
                P_raw=fit.pvalues[3],
            )
            for clade, g in [("Crown", 0), ("Deep", 1)]:
                for domain, b in [("TIR", 0), ("test", 1)]:
                    idx = (deep == g) & (ct == b)
                    row[f"{clade}_{domain}_pos"] = k[idx].sum()
                    row[f"{clade}_{domain}_sites"] = n[idx].sum()
            rows.append(row)
    write("domain_interactions.tsv", rows)


def h2h_partner_sensitivity():
    """Supplementary Table 5u. Adjust domain models for strict H2H partner frequency."""
    counts = read("inputs/domain_counts.tsv")
    models = pd.read_csv(ROOT / "data/shared/catalog/models.tsv", sep="\t", na_values=".")
    models = models.loc[models.alignment_key.isin(counts.alignment_key)].copy()
    models["strict_partner"] = models.h2h_partner_id.notna().astype(int)
    fractions = models.groupby("alignment_key").strict_partner.agg(["size", "sum", "mean"])
    merged = counts.merge(fractions, on="alignment_key", how="left", validate="one_to_one")
    if not (merged["size"] == merged.n_acc).all():
        raise RuntimeError("Model count mismatch against domain_counts.tsv")
    merged["majority"] = merged["mean"].gt(0.5).astype(float)
    merged["any"] = merged["mean"].gt(0.0).astype(float)

    def fit_one(sub, method, contrast, regions, coding, excluded="none"):
        data = pd.concat([sub, sub], ignore_index=True)
        deep = data.clade.eq("Deep").astype(int).to_numpy()
        ct = np.repeat([0, 1], len(sub))
        cols = [
            np.ones(len(data)),
            deep,
            ct,
            deep * ct,
            np.log(data.n_acc.clip(lower=2)),
            np.log(data.dS_tree_M0.clip(lower=0.005)),
        ]
        if coding != "original":
            p = data[coding].to_numpy()
            cols.extend([p, p * ct])
        design = np.column_stack(cols)
        n = np.where(ct, sum(data[f"{r}_sites"] for r in regions), data["TIR_sites"])
        k = np.where(
            ct,
            sum(data[f"{r}_{method.lower()}_pos"] for r in regions),
            data[f"TIR_{method.lower()}_pos"],
        )
        fit = sm.GLM(np.column_stack([k, n - k]), design, family=sm.families.Binomial()).fit(
            cov_type="cluster",
            cov_kwds={"groups": data.lineage.to_numpy(), "use_correction": True},
            use_t=False,
        )
        if not fit.converged:
            raise RuntimeError(
                f"Fit did not converge for {method}, {contrast}, {coding}, {excluded}"
            )
        ci = np.exp(fit.conf_int(alpha=0.05))
        row = dict(
            method=method,
            domains=contrast,
            coding=coding,
            excluded=excluded,
            series=len(sub),
            lineages=sub.lineage.nunique(),
            Deep_C_positives=int(k[(deep * ct) == 1].sum()),
            clade_domain_OR=np.exp(fit.params[3]),
            clade_domain_lo=ci[3, 0],
            clade_domain_hi=ci[3, 1],
            clade_domain_P=fit.pvalues[3],
            partner_domain_OR=np.exp(fit.params[7]) if coding != "original" else np.nan,
            partner_domain_lo=ci[7, 0] if coding != "original" else np.nan,
            partner_domain_hi=ci[7, 1] if coding != "original" else np.nan,
            partner_domain_P=fit.pvalues[7] if coding != "original" else np.nan,
        )
        return row

    rows = []
    deep_lineages = sorted(merged.loc[merged.clade.eq("Deep"), "lineage"].unique())
    for contrast, regions in [("LRR + C-JID", ["LRR", "C_JID"]), ("LRR", ["LRR"])]:
        for method in ("FUBAR", "MEME"):
            for coding in ("original", "mean", "majority", "any"):
                rows.append(fit_one(merged, method, contrast, regions, coding))
            for lin in deep_lineages:
                for coding in ("original", "mean"):
                    rows.append(
                        fit_one(
                            merged.loc[merged.lineage.ne(lin)],
                            method,
                            contrast,
                            regions,
                            coding,
                            lin,
                        )
                    )
    write("H2H_partner_sensitivity.tsv", rows)


if __name__ == "__main__":
    domain_effects()
    h2h_partner_sensitivity()
