"""Within-window bidirectional matching, protein-guided codon p-distance."""

import collections
import gzip
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices as sm
from Bio.Seq import Seq

DATA = Path(__file__).resolve().parents[1] / "data/04_local_history"
OUT = DATA.parents[1] / "output/04_local_history"
OUT.mkdir(parents=True, exist_ok=True)


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def write(d, n):
    pd.DataFrame(d).to_csv(OUT / (n + ".tsv"), sep="\t", index=False, float_format="%.10g")


with gzip.open(DATA / "input_windows_alignments.json.gz", "rt") as stream:
    raw = json.load(stream)
I = DATA / "inputs"
cw = json.load(open(I / "crosswalk.json"))
cm = cw["series"]
ma = read(I / "catalogue_keys.tsv.gz").set_index("id")
CDS = {r.id: str(r.seq) for r in SeqIO.parse(I / "curated_CDS.fa", "fasta")}
exons = ma.exons.to_dict()
old = read(I / "legacy_pairs.tsv")
old["old_row"] = range(1, len(old) + 1)
al = Align.PairwiseAligner(
    mode="local",
    substitution_matrix=sm.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)


@lru_cache(None)
def score(x, y):
    return al.score(x, y)


def prot(d):
    p = str(Seq(d[: len(d) // 3 * 3]).translate()).rstrip("*")
    return p.replace("*", "X")


def local(x, y):
    a = al.align(x, y)
    if not a.score:
        return [], []
    p, q = a[0].indices
    keep = (p >= 0) & (q >= 0)
    return p[keep].tolist(), q[keep].tolist()


def ring(s, cs):
    mass = ma[(ma["sample"] == s) & (ma.copy_series == cs)]
    assert len(mass) == 1
    ref = mass.iloc[0]
    c, l, h = ref.raw_chrom, int(ref.start1), int(ref.end1)

    def dist(a, b):
        return b - l if b < l else a - h if a > h else 0

    model = ma.query("sample==@s and raw_chrom==@c and end1>=@l-70000 and start1<=@h+70000")
    df = []
    orig = {}
    lookup = {}
    for gid, mid, ch, a, b, st, parts, seq in raw[s]:
        if ch != c or abs(dist(a, b)) > 70000:
            continue
        ex = [list(map(int, y.split("-"))) for y in parts.split(",")]
        hits = []
        for k, m in model.iterrows():
            if m.strand != st:
                continue
            nx = [list(map(int, y.split("-"))) for y in exons[k].split(",")]
            ov = sum(max(0, min(v, j) - max(u, i) + 1) for u, v in nx for i, j in ex)
            if ov > 0:
                hits.append(k)
                orig.setdefault(k, []).append(gid)
        if hits:
            lookup[gid] = hits
            continue
        lookup[gid] = [gid]
        if any(a <= z.end1 and b >= z.start1 for z in model.itertuples()):
            role = "overlap"
        else:
            role = "flank"
        df.append(
            dict(
                gene=gid,
                orig=gid,
                transcript=mid,
                chrom=c,
                start=a,
                end=b,
                strand=st,
                cds_blocks=parts,
                cds=seq,
                dist=dist(a, b),
                role=role,
                series="",
                lineage="",
                OG="",
            )
        )
    for k, m in model.iterrows():
        a, b = m.start1, m.end1
        role = "focal" if m.copy_series == cs else "neighbor"
        df.append(
            dict(
                gene=k,
                orig="|".join(orig.get(k, [])),
                transcript=k,
                chrom=c,
                start=a,
                end=b,
                strand=m.strand,
                cds_blocks=exons[k],
                cds=CDS[k],
                dist=dist(a, b),
                role=role,
                series=cm.get(m.copy_series, "."),
                lineage=cw["lineages"].get(m.Lineage_ID, m.Lineage_ID),
                OG=m.BrOG,
            )
        )
    for i, r in enumerate(sorted(df, key=lambda m: m["start"]), 1):
        r.update(order=i, prot=prot(r["cds"]), sample=s)
        r["aa"] = len(r["prot"])
        r["frame_ok"] = int(len(r["cds"]) % 3 == 0 and "X" not in r["prot"])
    return {d["gene"]: d for d in df}, lookup


def matched(a, b):
    # Local BLOSUM62 raw alignment scores. Ratio to runner-up computed independently by direction.
    aa, bb = list(a.keys()), list(b.keys())
    scores = np.array([[score(a[x]["prot"], b[y]["prot"]) for y in bb] for x in aa])
    m = {}
    for i, x in enumerate(aa):
        j = np.argmax(scores[i, :])
        y = bb[j]
        s = scores[i, j]
        v = np.max(np.delete(scores[i, :], j))
        w = np.max(np.delete(scores[:, j], i))
        p, q = local(a[x]["prot"], b[y]["prot"])
        sim = sum(a[x]["prot"][u] == b[y]["prot"][v] for u, v in zip(p, q)) / max(len(p), 1)
        fwd = "|".join(bb[k] for k in range(len(bb)) if k != j and scores[i, k] == v)
        rev = "|".join(aa[k] for k in range(len(aa)) if k != i and scores[k, j] == w)
        m[x] = dict(
            y=y,
            score=s,
            runner1=v,
            runner2=w,
            other_second=fwd,
            other_first=rev,
            reciprocal=int(s > max(v, w)),
            margin=(s - max(v, w)) / max(s, 1),
            coverage1=len(p) / len(a[x]["prot"]),
            coverage2=len(q) / len(b[y]["prot"]),
            identity=sim,
        )
    return m


def flag(r):
    if r["reciprocal"] != 1:
        return "not unique reciprocal best"
    if r["margin"] < 0.05:
        return "runner-up within 5%"
    if min(r["coverage1"], r["coverage2"]) < 0.70:
        return "coverage below 70%"
    if r["identity"] < 0.60:
        return "protein identity below 60%"
    return "pass"


def tabpair(cs, h1, h2, legacy):
    s = h1.split("_")[1]
    t = h2.split("_")[1]
    pair = s + "-" + t
    iv = cw["intervals"][cs.split(".")[0]]
    a, g = ring(s, cs)
    b, h = ring(t, cs)
    m = matched(a, b)
    keys = dict(
        interval=iv,
        pair=pair,
        primary_series=cm[cs],
        first=h1.replace("HG", "Hap"),
        second=h2.replace("HG", "Hap"),
    )
    for dat in (a, b):
        for z in sorted(dat.values(), key=lambda z: z["order"]):
            genes.append({**keys, **{k: v for k, v in z.items() if k not in ["prot", "cds"]}})
            seqs[z["sample"] + "|" + z["gene"]] = z["cds"]
    rows = {}
    # Strong unique flanks on both sides, anchored separately by coding orientation and relative position.
    for x, r in m.items():
        y = r["y"]
        u = a[x]
        v = b[y]
        orient = 1 if u["strand"] == v["strand"] else -1
        why = flag(r)
        if "overlap" in (u["role"], v["role"]):
            why = "unresolved overlap with receptor"
        if u["role"] != v["role"]:
            why = "different locus roles"
        if u["role"] in ("focal", "neighbor") and (
            u["series"] == "."
            or u["series"] != v["series"]
            or u["lineage"] != v["lineage"]
            or u["OG"] != v["OG"]
        ):
            why = "series, lineage or OG mismatch"
        if not u["frame_ok"] or not v["frame_ok"]:
            why = "incomplete or ambiguous reading frame"
        row = dict(
            **keys,
            role=u["role"],
            series=u["series"],
            gene1=x,
            gene2=y,
            native1=u["orig"],
            native2=v["orig"],
            start1=u["start"],
            end1=u["end"],
            strand1=u["strand"],
            start2=v["start"],
            end2=v["end"],
            strand2=v["strand"],
            order1=u["order"],
            order2=v["order"],
            dist1=u["dist"],
            dist2=v["dist"],
            orientation=orient,
            reason=why,
            **{k: v for k, v in r.items() if k != "y"},
        )
        rows[x] = row
    anc = [
        r
        for r in rows.values()
        if r["reason"] == "pass"
        and r["role"] == "flank"
        and r["orientation"] * r["dist1"] * r["dist2"] > 0
    ]
    counts = collections.Counter(r["orientation"] for r in anc)
    di = counts.most_common(1)[0][0]
    anc = [r for r in anc if r["orientation"] == di]
    left = [r for r in anc if r["dist1"] < 0]
    right = [r for r in anc if r["dist1"] > 0]

    for r in rows.values():
        u = a[r["gene1"]]
        v = b[r["gene2"]]
        r["left_anchors"] = len(left)
        r["right_anchors"] = len(right)
        if r["reason"] == "pass":
            if (not left or not right) and r["role"] != "flank":
                r["reason"] = "lacks two-sided anchors"
            elif r["orientation"] != di or (
                r["role"] == "flank" and r["dist1"] * r["dist2"] * di <= 0
            ):
                r["reason"] = "inconsistent order or strand"
            elif any(
                (q["order1"] - r["order1"]) * (q["order2"] - r["order2"]) * di < 0 for q in anc
            ):
                r["reason"] = "crosses flank anchor"
        p, q = local(u["prot"], v["prot"])
        cds1 = "".join(u["cds"][3 * i : 3 * i + 3] for i in p)
        cds2 = "".join(v["cds"][3 * i : 3 * i + 3] for i in q)
        assert len(cds1) == len(cds2)
        if r["reason"] == "pass" and len(cds1) < 150:
            r["reason"] = "fewer than 50 aligned codons"
        if r["reason"] == "pass":
            assert set(cds1 + cds2) <= set("ACGT")
            d = sum(x != y for x, y in zip(cds1, cds2))
            r.update(codons=len(p), bases=len(cds1), differences=d, p_distance=d / len(cds1))
            aligned[pair + "|" + u["gene"] + "|first"] = cds1
            aligned[pair + "|" + u["gene"] + "|second"] = cds2
        r["plot_class"] = (
            ("anchor" if abs(r["dist1"]) > 45000 else "flank")
            if r["role"] == "flank"
            else "primary"
            if r["role"] == "focal"
            else "partner"
            if r["series"] in ["A08-RPP2-ALOG", "A03-RPP2-Deep"]
            else "other"
        )
        if (not left or not right) and r["role"] == "flank" and r["reason"] == "pass":
            r["plot_class"] = "one-sided flank"

        pairs.append(r)
    for _, o in legacy.iterrows():
        m1 = g.get(o.gene1, [])
        m2 = h.get(o.gene2, [])
        key = m1[0] if len(m1) == 1 else None
        row = rows.get(key, {})
        retained = row.get("reason") == "pass"
        verdict = (
            "unresolved original overlap"
            if not row
            else row["reason"]
            if not retained
            else "target reassigned"
            if row["gene2"] not in m2
            else "curated model"
            if row["role"] != "flank"
            else "matched"
        )
        ledger.append(
            {
                **o.to_dict(),
                **keys,
                "mapped_first": "|".join(m1),
                "mapped_second": "|".join(m2),
                "selected_second": row.get("gene2") if retained else "",
                "remap_decision": verdict,
                "key_retained": int(retained),
                "updated_bases": row.get("bases"),
                "updated_p": row.get("p_distance"),
            }
        )


if __name__ == "__main__":
    genes = []
    pairs = []
    ledger = []
    seqs = {}
    aligned = {}
    for group, dd in old.groupby(["copy_series", "hap1", "hap2"], sort=False):
        tabpair(*group, dd)
    assert len(ledger) == 102 and sorted(r["old_row"] for r in ledger) == list(range(1, 103))
    write(genes, "models")
    write(pairs, "matching")
    write(sorted(ledger, key=lambda r: r["old_row"]), "legacy_crosswalk")
    for name, d in [("window_CDS", seqs), ("comparable_codons", aligned)]:
        (OUT / (name + ".fa")).write_text("".join(f">{k}\n{v}\n" for k, v in d.items()))
    d = pd.DataFrame(pairs)
    d = d[
        (d.reason == "pass")
        & d.plot_class.isin(["primary", "partner", "flank", "one-sided flank"])
    ].copy()
    assert not d.duplicated(["pair", "gene2"]).any()
    print(d.groupby(["pair", "plot_class"]).p_distance.agg(["size", "median"]))
    z = (
        pd.concat([d, d.assign(pair="Pooled")])
        .groupby(["interval", "pair", "plot_class"], as_index=False)
        .agg(
            comparisons=("bases", "size"),
            median_p=("p_distance", "median"),
            total_bases=("bases", "sum"),
            min_bp=("bases", "min"),
            max_bp=("bases", "max"),
        )
    )
    z["median_identity"] = 1 - z.median_p
    write(z, "distances_summary")
