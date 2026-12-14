"""Convert indexed 31-mer counts to allele-specific coverage summaries."""

import csv
import json
import statistics
import sys
from pathlib import Path

taxa = sys.argv[1]
with open("data/04_local_history/accessions.tsv") as f:
    task = next(row for row in csv.DictReader(f, delimiter="\t") if row["taxa"] == taxa)
srr = task["srr"]
tmp_k = Path(sys.argv[2])
callable_bp = int(sys.argv[3])
groups = json.loads(Path("data/06_resistance/panel/v2_panel_plus_ctrl_meta.json").read_text())[
    "groups"
]
json_p = Path("output/population/kmer_json") / f"{taxa}__{srr}.json"
k_cnt = {}
tot_reads = tot_bases = 0
with open(tmp_k) as f:
    for ln in f:
        if ln.startswith("#reads"):
            p = ln.strip().split("\t")
            tot_reads, tot_bases = int(p[1]), int(p[3])
            continue
        idx_s, c_s = ln.strip().split("\t")
        k_cnt[int(idx_s)] = int(c_s)

ctrl_vals = sorted([k_cnt.get(i, 0) for i in groups["CTRL_NEUTRAL_2000::SINGLE_COPY"]])
ctrl_nz = [v for v in ctrl_vals if v >= 1]
ctrl_med_all = float(statistics.median(ctrl_vals)) if ctrl_vals else 1.0
ctrl_med_nz = float(statistics.median(ctrl_nz)) if ctrl_nz else 1.0
norm_denom = max(1.0, ctrl_med_all if ctrl_med_all >= 3.0 else ctrl_med_nz)

allele_stats = {}
for gname, idxs in groups.items():
    if gname.startswith("CTRL_"):
        continue
    n = len(idxs)
    vals = sorted([k_cnt.get(i, 0) for i in idxs])
    f1 = sum(1 for v in vals if v >= 1) / n
    f2 = sum(1 for v in vals if v >= 2) / n
    f3 = sum(1 for v in vals if v >= 3) / n
    med_all = float(statistics.median(vals))
    p25_all = float(vals[n // 4])
    p75_all = float(vals[(3 * n) // 4])
    nz2 = [v for v in vals if v >= 2]
    med_nz2 = float(statistics.median(nz2)) if nz2 else 0.0
    allele_stats[gname] = {
        "n": n,
        "f1": round(f1, 4),
        "f2": round(f2, 4),
        "f3": round(f3, 4),
        "med_all": round(med_all, 2),
        "norm_med_all": round(med_all / norm_denom, 4),
        "p25_norm": round(p25_all / norm_denom, 4),
        "p75_norm": round(p75_all / norm_denom, 4),
        "med_nz2": round(med_nz2, 2),
        "norm_med_nz2": round(med_nz2 / norm_denom, 4),
    }

out_obj = {
    "taxa": taxa,
    "srr": srr,
    "morphotype": task["morphotype"],
    "cohort": task["cohort"],
    "total_reads": tot_reads,
    "total_bases": tot_bases,
    "ctrl_kmer_med_all": round(ctrl_med_all, 2),
    "ctrl_kmer_med_nz": round(ctrl_med_nz, 2),
    "callable_dp3_bp": callable_bp,
    "alleles": allele_stats,
}
json_p.write_text(json.dumps(out_obj))
