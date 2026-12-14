"""Spatial permutation tests for all mapped Crown LRR surfaces (2,000 draws)."""

from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "data/02_phylogeny/structures/pdbs_all"
parse = PDBParser(QUIET=True)
d = pd.read_csv(ROOT / "data/03_selection/source/panel_48971.tsv.gz", sep="\t")
out = ROOT / "output/03_selection"
out.mkdir(parents=True, exist_ok=True)
patch = []
for name, df in [("all_mappable", d)]:
    rng = np.random.default_rng(20261203)
    q = df[
        (df.plddt >= 70)
        & (df.domain == "LRR")
        & (df.rsasa >= 0.25)
        & (df.clade == "Clade_C_Crown")
    ]
    tmp = []
    for sk, h in sorted(q.groupby("series_key")):
        h = h.sort_values("pdb_pos")
        ii = np.flatnonzero(h.any_pos)
        k = len(ii)
        if k < 3 or len(h) < 25:
            continue
        ch = parse.get_structure(sk, PDB / ("HY_" + sk.replace(".", "_") + ".pdb"))[0]["A"]
        xyz = np.stack([ch[int(j)]["CA"].coord for j in h.pdb_pos]).astype(float)
        ds = cdist(xyz, xyz)
        np.fill_diagonal(ds, np.inf)
        upper = np.triu_indices(k, 1)

        def metrics(z):
            m = ds[np.ix_(z, z)]
            return m[upper].mean(), m.min(axis=1).mean()

        obs = np.array(metrics(ii))
        null = np.asarray(
            [metrics(rng.choice(len(h), size=k, replace=False)) for _ in range(2000)]
        )
        pv = (np.sum(null <= obs[None, :] + 1e-12, axis=0) + 1) / 2001
        tmp.append((name, sk, len(h), k, *obs, *pv))
    sr = pd.DataFrame(
        tmp,
        columns="panel series_key eligible events obs_pair obs_nn p_pair p_nn".split(),
    )
    sr["q_pair"] = multipletests(sr.p_pair, method="fdr_bh")[1]
    sr["q_nn"] = multipletests(sr.p_nn, method="fdr_bh")[1]
    q_both = multipletests(sr[["p_pair", "p_nn"]].values.ravel(), method="fdr_bh")[1].reshape(
        -1, 2
    )
    sr["q_joint_min"] = q_both.min(axis=1)
    sr["q_joint_pair"], sr["q_joint_nn"] = q_both.T
    patch.append(sr)
pd.concat(patch).to_csv(out / "spatial.tsv", sep="\t", index=False)
