"""Call SNPs, estimate population structure and quantify coding variation."""

import argparse
import collections
import csv
import gzip
import json
import math
import os
import pathlib
import re
import statistics
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import stats

BASE = pathlib.Path(__file__).resolve().parents[2]
EXTERNAL = pathlib.Path(os.environ.get("TNL_EXTERNAL", BASE / "external"))

W4 = BASE / "data/04_local_history/regions"
W5 = BASE / "output/population"

BCFTOOLS = "bcftools"
TABIX = "tabix"
PLINK2 = "plink2"

DH40_FA = EXTERNAL / "DH40.fasta"
DH40_GFF = EXTERNAL / "DH40.gff3"
FAM_GFF = BASE / "data/01_repertoire/intervals/family.gff3"
DOMAIN_GZ = BASE / "data/03_selection/inputs/domain_coordinates.tsv.gz"
MEMBER_META = BASE / "data/03_selection/inputs/member_lineage_master.tsv"
MANIFEST_TSV = W4 / "01_v2_regions_manifest.tsv"
MASK_BED = W4 / "01c_v2_focal_zero_leak_mask.bed"
CODING_BED = W4 / "01e_v2_coding_loci.bed"

BAM_DIR = W5 / "bams"
CALL_DIR = W5 / "callable_beds"
KMER_DIR = W5 / "kmer_json"

CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fa(p):
    d, k, b = {}, None, []
    with open(p) as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if k:
                    d[k] = "".join(b).upper()
                k = ln[1:].split()[0]
                b = []
            else:
                b.append(ln)
    if k:
        d[k] = "".join(b).upper()
    return d


def merge_ivs(ivs):
    if not ivs:
        return []
    ivs = sorted(ivs)
    out = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(x[0], x[1]) for x in out]


def load_samples_with_bams(manifest_path=None):
    samples = {}
    with open(manifest_path or BASE / "data/04_local_history/accessions.tsv") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            code = record["taxa"]
            label = code + "__" + record["srr"]
            paths = {
                "bam": BAM_DIR / (label + ".bam"),
                "cal": CALL_DIR / (label + ".callable_dp3.bed.gz"),
                "kmer_json": KMER_DIR / (label + ".json"),
            }
            for path in paths.values():
                if not path.is_file():
                    raise FileNotFoundError(path)
            samples[code] = dict(
                record,
                **{k: str(v.relative_to(BASE)) for k, v in paths.items()},
                bytes=paths["bam"].stat().st_size,
            )
    return dict(sorted(samples.items()))


def call_region_worker(args):
    rid, chrom, s1, e1, bam_list_file, out_vcf = args
    out_p = pathlib.Path(out_vcf)
    if out_p.exists() and pathlib.Path(out_vcf + ".tbi").exists():
        return (rid, "cached")
    tmp_p = out_p.with_suffix(".tmp.vcf.gz")
    cmd = (
        f"set -o pipefail; "
        f"{BCFTOOLS} mpileup -f {DH40_FA} -b {bam_list_file} -r {chrom}:{s1}-{e1} "
        f"-q 30 -Q 20 --max-depth 250 -a FORMAT/DP,FORMAT/AD -Ou 2>/dev/null | "
        f"{BCFTOOLS} call -mv -Ou 2>/dev/null | "
        f"{BCFTOOLS} +setGT -Ou -- -t q -n . -i 'FMT/DP<3' 2>/dev/null | "
        f"{BCFTOOLS} view -i 'QUAL>=30' -Oz -o {tmp_p} && "
        f"mv {tmp_p} {out_p} && {TABIX} -f -p vcf {out_p}"
    )
    subprocess.run(["bash", "-c", cmd], check=True)
    return (rid, "ok")


def concat_and_filter_vcfs(
    vcf_list, out_all_vcf, out_bi_vcf, main260_file=None, out_main260_bi=None
):
    flist = out_all_vcf.with_suffix(".flist.txt")
    flist.write_text("\n".join(str(x) for x in vcf_list) + "\n")
    if not out_all_vcf.exists():
        tmp = out_all_vcf.with_suffix(".tmp.vcf.gz")
        subprocess.run(
            [
                BCFTOOLS,
                "concat",
                "-a",
                "-d",
                "exact",
                "-f",
                str(flist),
                "-Oz",
                "-o",
                str(tmp),
                "--threads",
                "8",
            ],
            check=True,
        )
        tmp.rename(out_all_vcf)
        subprocess.run([TABIX, "-f", "-p", "vcf", str(out_all_vcf)], check=True)
    if not out_bi_vcf.exists():
        tmp = out_bi_vcf.with_suffix(".tmp.vcf.gz")
        subprocess.run(
            [
                BCFTOOLS,
                "view",
                "-m2",
                "-M2",
                "-v",
                "snps",
                "-i",
                "F_MISSING<=0.15 && MAC>=1",
                "-Oz",
                "-o",
                str(tmp),
                "--threads",
                "8",
                str(out_all_vcf),
            ],
            check=True,
        )
        tmp.rename(out_bi_vcf)
        subprocess.run([TABIX, "-f", "-p", "vcf", str(out_bi_vcf)], check=True)
    if main260_file and out_main260_bi and not out_main260_bi.exists():
        tmp = out_main260_bi.with_suffix(".tmp.vcf.gz")
        subprocess.run(
            [
                BCFTOOLS,
                "view",
                "-S",
                str(main260_file),
                "-m2",
                "-M2",
                "-v",
                "snps",
                "-i",
                "F_MISSING<=0.15 && MAC>=1",
                "-Oz",
                "-o",
                str(tmp),
                "--threads",
                "8",
                str(out_all_vcf),
            ],
            check=True,
        )
        tmp.rename(out_main260_bi)
        subprocess.run([TABIX, "-f", "-p", "vcf", str(out_main260_bi)], check=True)


# PART 2: EXACT EMPIRICAL BAM CALLABLE DENOMINATORS (DP >= 3)


def compute_callable_for_regions(samples_dict, region_intervals):
    """
    Exact empirical callable bp per region and per sample group (DP >= 3).
    region_intervals: list of (rid, chrom, s0, e0)
    Returns:
      per_region_summary: rid -> {L_phys, mean_cov_frac_all, bp_ge_proj30_TU, bp_ge_proj30_CC, bp_ge_proj30_EA, bp_ge_proj30_ALL3}
      per_sample_neutral_bp: taxa -> total neutral callable bp
    """
    by_chr = collections.defaultdict(list)
    for rid, ch, s0, e0 in region_intervals:
        by_chr[ch].append((s0, e0, rid))
    for ch in by_chr:
        by_chr[ch].sort()

    # For fast exact per-base depth-of-callable across cohorts on 14.6 Mb neutral + 8 Mb focal/ctrl:

    r_info = {rid: (ch, s0, e0, e0 - s0) for rid, ch, s0, e0 in region_intervals}
    diff_all = {
        rid: np.zeros(e0 - s0 + 1, dtype=np.int32) for rid, ch, s0, e0 in region_intervals
    }
    diff_tu = {
        rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in region_intervals
    }
    diff_cc = {
        rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in region_intervals
    }
    diff_ea = {
        rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in region_intervals
    }

    per_samp_neut = {}
    n_tu = n_cc = n_ea = n_260 = 0
    for taxa, info in samples_dict.items():
        is_260 = info["cohort"] == "reseq_panel_260"
        m = info["morphotype"]
        is_tu = is_260 and (m == "Turnip")
        is_cc = is_260 and (m == "Chinese cabbage")
        is_ea = is_260 and (m in ("Oilseed", "Pak choi", "Caixin", "Wutacai"))
        if is_260:
            n_260 += 1
        if is_tu:
            n_tu += 1
        if is_cc:
            n_cc += 1
        if is_ea:
            n_ea += 1
        neut_bp = 0
        with gzip.open(info["cal"], "rt") as f:
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                ch, a, b = p[0], int(p[1]), int(p[2])
                regs = by_chr.get(ch)
                if not regs:
                    continue
                # Binary search first region with e0 > a
                lo, hi = 0, len(regs)
                while lo < hi:
                    mid = (lo + hi) // 2
                    if regs[mid][1] <= a:
                        lo = mid + 1
                    else:
                        hi = mid
                for i in range(lo, len(regs)):
                    s0, e0, rid = regs[i]
                    if s0 >= b:
                        break
                    oa = max(a, s0) - s0
                    ob = min(b, e0) - s0
                    if ob > oa:
                        if rid.startswith("NEUT_"):
                            neut_bp += ob - oa
                        if is_260:
                            diff_all[rid][oa] += 1
                            diff_all[rid][ob] -= 1
                        if is_tu:
                            diff_tu[rid][oa] += 1
                            diff_tu[rid][ob] -= 1
                        if is_cc:
                            diff_cc[rid][oa] += 1
                            diff_cc[rid][ob] -= 1
                        if is_ea:
                            diff_ea[rid][oa] += 1
                            diff_ea[rid][ob] -= 1
        per_samp_neut[taxa] = neut_bp

    # Convert difference arrays -> exact per-bp callable counts

    min_260 = int(math.ceil(0.85 * n_260))
    summary = {}
    for rid, (ch, s0, e0, L) in r_info.items():
        c_all = np.cumsum(diff_all[rid][:-1])
        c_tu = np.cumsum(diff_tu[rid][:-1])
        c_cc = np.cumsum(diff_cc[rid][:-1])
        c_ea = np.cumsum(diff_ea[rid][:-1])
        summary[rid] = {
            "chrom": ch,
            "s0": s0,
            "e0": e0,
            "L_phys": L,
            "mean_callable_frac_main260": round(float(c_all.mean() / max(1, n_260)), 6),
            "bp_fmiss15_main260": int((c_all >= min_260).sum()),
            "bp_ge15dip_TU": int((c_tu >= 15).sum()),
            "bp_ge15dip_CC": int((c_cc >= 15).sum()),
            "bp_ge15dip_EA": int((c_ea >= 15).sum()),
            "bp_ge15dip_ALL3": int(((c_tu >= 15) & (c_cc >= 15) & (c_ea >= 15)).sum()),
            "bp_ge15dip_ALL3_and_fmiss15": int(
                ((c_tu >= 15) & (c_cc >= 15) & (c_ea >= 15) & (c_all >= min_260)).sum()
            ),
        }
    return summary, per_samp_neut


# PART 3: CLEAN NEUTRAL PANEL QC + FULL-AXIS PCA


def run_neutral_qc_and_pca(neut_vcf, out_dir, samples_dict):
    out_dir.mkdir(parents=True, exist_ok=True)
    # Step A: Raw LD-pruned QC (BEFORE HWE excess-het filtering)
    subprocess.run(
        [
            PLINK2,
            "--threads",
            "16",
            "--vcf",
            str(neut_vcf),
            "--allow-extra-chr",
            "--set-all-var-ids",
            "@:#",
            "--new-id-max-allele-len",
            "50",
            "--maf",
            "0.05",
            "--geno",
            "0.15",
            "--indep-pairwise",
            "50",
            "10",
            "0.2",
            "--out",
            str(out_dir / "prune_raw"),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [
            PLINK2,
            "--threads",
            "16",
            "--vcf",
            str(neut_vcf),
            "--allow-extra-chr",
            "--set-all-var-ids",
            "@:#",
            "--new-id-max-allele-len",
            "50",
            "--extract",
            str(out_dir / "prune_raw.prune.in"),
            "--het",
            "--hardy",
            "midp",
            "--make-king-table",
            "--out",
            str(out_dir / "raw_qc"),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )

    def summarize_qc(pref):
        # Parse .hardy
        n_tot = n_het80 = n_exhet_1e6 = 0
        exhet_ids = set()
        with open(f"{pref}.hardy") as f:
            hdr = f.readline().lstrip("#").strip().split()
            i_id = hdr.index("ID")
            i_oh = hdr.index("O(HET_A1)") if "O(HET_A1)" in hdr else hdr.index("O(HET)")
            i_eh = hdr.index("E(HET_A1)") if "E(HET_A1)" in hdr else hdr.index("E(HET)")
            i_p = hdr.index("MIDP") if "MIDP" in hdr else hdr.index("P")
            for ln in f:
                p = ln.strip().split()
                n_tot += 1
                oh, eh, pv = float(p[i_oh]), float(p[i_eh]), float(p[i_p])
                if oh > 0.80:
                    n_het80 += 1
                if oh > eh and pv < 1e-6:
                    n_exhet_1e6 += 1
                    exhet_ids.add(p[i_id])
        # Parse .het
        f_vals = []
        with open(f"{pref}.het") as f:
            hdr = f.readline().lstrip("#").strip().split()
            i_f = hdr.index("F")
            for ln in f:
                p = ln.strip().split()
                f_vals.append(float(p[i_f]))
        # Parse .kin0
        kings = []
        with open(f"{pref}.kin0") as f:
            hdr = f.readline().lstrip("#").strip().split()
            i_k = hdr.index("KINSHIP")
            for ln in f:
                p = ln.strip().split()
                kings.append(float(p[i_k]))
        return {
            "n_pruned_snps": n_tot,
            "n_snps_ohet_gt80pct": n_het80,
            "frac_snps_ohet_gt80pct": round(n_het80 / max(1, n_tot), 6),
            "n_snps_exhet_midp_1e6": n_exhet_1e6,
            "frac_snps_exhet_midp_1e6": round(n_exhet_1e6 / max(1, n_tot), 6),
            "n_samples": len(f_vals),
            "median_F": round(statistics.median(f_vals), 6) if f_vals else None,
            "n_pairs": len(kings),
            "king_median": round(statistics.median(kings), 6) if kings else None,
            "king_min": round(min(kings), 6) if kings else None,
            "king_max": round(max(kings), 6) if kings else None,
            "n_pairs_king_gt_0177": sum(1 for x in kings if x > 0.177),
            "n_pairs_king_gt_0354": sum(1 for x in kings if x > 0.354),
        }, exhet_ids

    raw_stats, exhet_ids = summarize_qc(str(out_dir / "raw_qc"))
    exhet_file = out_dir / "exclude_exhet_1e6.txt"
    exhet_file.write_text("\n".join(sorted(exhet_ids)) + "\n")

    n_samps = raw_stats["n_samples"]
    n_pcs = max(10, n_samps - 1)  # Retain all nonzero axes to compute the total variance.

    subprocess.run(
        [
            PLINK2,
            "--threads",
            "16",
            "--vcf",
            str(neut_vcf),
            "--allow-extra-chr",
            "--set-all-var-ids",
            "@:#",
            "--new-id-max-allele-len",
            "50",
            "--extract",
            str(out_dir / "prune_raw.prune.in"),
            "--pca",
            str(n_pcs),
            "--out",
            str(out_dir / "pca_raw_full"),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )

    cmd_cln = [
        PLINK2,
        "--threads",
        "16",
        "--vcf",
        str(neut_vcf),
        "--allow-extra-chr",
        "--set-all-var-ids",
        "@:#",
        "--new-id-max-allele-len",
        "50",
        "--extract",
        str(out_dir / "prune_raw.prune.in"),
    ]
    if exhet_ids:
        cmd_cln += ["--exclude", str(exhet_file)]
    cmd_cln += [
        "--het",
        "--hardy",
        "midp",
        "--make-king-table",
        "--pca",
        str(n_pcs),
        "--out",
        str(out_dir / "hwe_clean"),
    ]
    subprocess.run(cmd_cln, check=True, stdout=subprocess.DEVNULL)

    clean_stats, _ = summarize_qc(str(out_dir / "hwe_clean"))

    def parse_full_pca(pref):
        evs = [
            float(x) for x in pathlib.Path(f"{pref}.eigenval").read_text().split() if x.strip()
        ]
        tot = sum(evs)
        top10 = sum(evs[:10])
        vecs = {}
        with open(f"{pref}.eigenvec") as f:
            hdr = f.readline().strip().split()
            off = 2 if hdr[0].startswith("#FID") else 1
            for ln in f:
                p = ln.strip().split()
                iid = p[1] if off == 2 else p[0]
                vecs[iid] = [float(x) for x in p[off : off + 10]]
        return evs, tot, top10, vecs

    ev_raw, tot_raw, top10_raw, vec_raw = parse_full_pca(str(out_dir / "pca_raw_full"))
    ev_cln, tot_cln, top10_cln, vec_cln = parse_full_pca(str(out_dir / "hwe_clean"))

    common_ids = sorted(set(vec_raw) & set(vec_cln))
    pc1_corr = abs(
        float(
            np.corrcoef(
                [vec_raw[i][0] for i in common_ids], [vec_cln[i][0] for i in common_ids]
            )[0, 1]
        )
    )
    pc2_corr = abs(
        float(
            np.corrcoef(
                [vec_raw[i][1] for i in common_ids], [vec_cln[i][1] for i in common_ids]
            )[0, 1]
        )
    )

    # Write clean PCA table (all 10 PCs, using HWE-filtered clean panel + raw PC1/PC2 check)
    pca_rows = []
    for iid in common_ids:
        m = samples_dict.get(iid, {}).get("morphotype", "NA")
        coh = samples_dict.get(iid, {}).get("cohort", "NA")
        row = {"taxa": iid, "cohort": coh, "morphotype": m}
        for k in range(10):
            row[f"PC{k + 1}"] = round(vec_cln[iid][k], 6)
        row["PC1_raw"] = round(vec_raw[iid][0], 6)
        row["PC2_raw"] = round(vec_raw[iid][1], 6)
        pca_rows.append(row)
    with open(out_dir / "01_v2_neutral_pca_clean_main260.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pca_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pca_rows)

    qc_json = {
        "raw_full_dh40_neutral": raw_stats,
        "hwe_exhet_filtered_neutral": clean_stats,
        "pca_n_axes_computed": len(ev_cln),
        "pca_raw_true_pct_var_top4": [round(100.0 * v / tot_raw, 3) for v in ev_raw[:4]],
        "pca_clean_true_pct_var_top4": [round(100.0 * v / tot_cln, 3) for v in ev_cln[:4]],
        "pca_clean_top10_only_pct_top4_FOR_REF": [
            round(100.0 * v / top10_cln, 3) for v in ev_cln[:4]
        ],
        "abs_corr_raw_vs_clean_PC1": round(pc1_corr, 6),
        "abs_corr_raw_vs_clean_PC2": round(pc2_corr, 6),
    }
    (out_dir / "01_v2_neutral_qc_summary.json").write_text(json.dumps(qc_json, indent=2))
    return qc_json, vec_cln


# PART 4: 33-GENOME-UNIQUE 31-MER PANEL GENOTYPING (ALL 3 THRESHOLDS + REGRESSION)


def run_kmer_panel_genotyping(samples_dict, pca_vecs, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    # Load all k-mer JSON files
    all_kdata = {}
    for taxa, info in samples_dict.items():
        all_kdata[taxa] = json.loads(pathlib.Path(info["kmer_json"]).read_text())

    # Organize groups by locus_arm -> list of alleles
    sample0 = next(iter(all_kdata.values()))
    locus_alleles = collections.defaultdict(list)
    for gname in sorted(sample0["alleles"].keys()):
        if gname.startswith("CTRL_"):
            continue
        la, al = gname.split("::", 1)
        locus_alleles[la].append(al)

    THRESHOLDS = [
        ("T1_035_015", 0.35, 0.15),
        ("T2_050_025", 0.50, 0.25),
        ("T3_065_025", 0.65, 0.25),
    ]

    def call_locus(kdata, la, alleles, f_cut, r_cut):
        pos = []
        scores = {}
        for al in alleles:
            g = kdata["alleles"].get(f"{la}::{al}", {})
            f2 = float(g.get("f2", 0.0))
            rm = float(g.get("norm_med_all", 0.0))
            scores[al] = (f2, rm)
            if f2 >= f_cut and rm >= r_cut:
                pos.append((f2, rm, al))
        pos.sort(reverse=True)
        called = sorted([x[2] for x in pos])
        if not called:
            return "ABSENT_OR_LOW", called, scores
        return "+".join(called), called, scores

    per_samp_rows = []
    calls_by_thresh = {t[0]: collections.defaultdict(dict) for t in THRESHOLDS}
    for taxa, info in sorted(samples_dict.items()):
        kd = all_kdata[taxa]
        row = {
            "taxa": taxa,
            "srr": info["srr"],
            "cohort": info["cohort"],
            "morphotype": info["morphotype"],
            "ctrl_depth": round(float(kd["ctrl_kmer_med_all"]), 2),
        }
        for tname, fc, rc in THRESHOLDS:
            for la, alleles in sorted(locus_alleles.items()):
                gt_str, called, scores = call_locus(kd, la, alleles, fc, rc)
                calls_by_thresh[tname][la][taxa] = (gt_str, called, scores)
                if tname == "T2_050_025":
                    row[la] = gt_str
                    # Also save top allele frac_ge2/rel_depth for focal loci
                    top_al = max(alleles, key=lambda a: scores[a][0])
                    row[f"{la}__top_f2"] = round(scores[top_al][0], 4)
        per_samp_rows.append(row)

    with open(out_dir / "02_v2_kmer_calls_default_T2.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_samp_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(per_samp_rows)

    PAIRED_CHECKS = [
        ("I0065_4HG_c01_vs_c02", "I0065_c01", "I0065_c02"),
        ("I0046_2clade_c01_vs_c02", "I0046_c01_2clade", "I0046_c02_2clade"),
        ("I0046_3clade_c01_vs_island", "I0046_c01", "I0046_island_3clade"),
    ]
    pair_rows = []
    exc_rows = []
    cohorts_map = {
        "main_260": [t for t, r in samples_dict.items() if r["cohort"] == "reseq_panel_260"],
        "cr_supp_72": [
            t for t, r in samples_dict.items() if r["cohort"] == "reseq_ma2026_cr_supplement"
        ],
        "public_cr_donors": [
            t for t, r in samples_dict.items() if r["cohort"] == "reseq_public_cr_donors"
        ],
        "all_panel": list(samples_dict.keys()),
    }

    def norm_hg_tag(al):
        # Extract shared HG prefix (e.g. HG1_TBA -> HG1, HG23_PC1_TC1 -> HG23)
        return al.split("_")[0]

    for cname, slist in cohorts_map.items():
        for tname, fc, rc in THRESHOLDS:
            for pname, la1, la2 in PAIRED_CHECKS:
                if la1 not in locus_alleles or la2 not in locus_alleles:
                    continue
                n_both_typed = n_exact_set = n_overlap = n_disjoint = 0
                n_dbl_single = n_dbl_single_match = 0
                for t in slist:
                    g1, c1, sc1 = calls_by_thresh[tname][la1][t]
                    g2, c2, sc2 = calls_by_thresh[tname][la2][t]
                    if not c1 or not c2:
                        continue
                    n_both_typed += 1
                    s1 = {norm_hg_tag(x) for x in c1}
                    s2 = {norm_hg_tag(x) for x in c2}
                    if s1 == s2:
                        n_exact_set += 1
                    if s1 & s2:
                        n_overlap += 1
                    else:
                        n_disjoint += 1
                    if len(s1) == 1 and len(s2) == 1:
                        n_dbl_single += 1
                        if s1 == s2:
                            n_dbl_single_match += 1
                    if s1 != s2 and cname == "all_panel":
                        exc_rows.append(
                            {
                                "pair_check": pname,
                                "threshold": tname,
                                "taxa": t,
                                "cohort": samples_dict[t]["cohort"],
                                "morphotype": samples_dict[t]["morphotype"],
                                "ctrl_depth": round(
                                    float(all_kdata[t]["ctrl_kmer_med_all"]), 2
                                ),
                                "arm1_call": g1,
                                "arm2_call": g2,
                                "type": "DISJOINT" if not (s1 & s2) else "PARTIAL_OVERLAP",
                            }
                        )
                pair_rows.append(
                    {
                        "cohort": cname,
                        "threshold": tname,
                        "f_cut": fc,
                        "r_cut": rc,
                        "pair_check": pname,
                        "n_both_typed": n_both_typed,
                        "n_exact_set_match": n_exact_set,
                        "frac_exact_set": round(n_exact_set / max(1, n_both_typed), 4),
                        "n_overlap": n_overlap,
                        "n_disjoint": n_disjoint,
                        "n_double_single": n_dbl_single,
                        "n_double_single_match": n_dbl_single_match,
                        "frac_double_single": round(
                            n_dbl_single_match / max(1, n_dbl_single), 4
                        ),
                    }
                )

    with open(out_dir / "02b_v2_paired_cotransmission_3thresholds.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

    if exc_rows:
        with open(
            out_dir / "02c_v2_paired_exceptions_all_thresholds.tsv", "w", newline=""
        ) as f:
            w = csv.DictWriter(f, fieldnames=list(exc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(exc_rows)

    # Morphotype frequency breakdown (main_260 & cr_supp_72) for ALL focal loci at T2 (0.50/0.25)
    freq_rows = []
    for cname, slist in cohorts_map.items():
        by_m = collections.defaultdict(list)
        for t in slist:
            by_m[samples_dict[t]["morphotype"]].append(t)
        for m, mlist in sorted(by_m.items()):
            for la, alleles in sorted(locus_alleles.items()):
                cnt_gt = collections.Counter()
                cnt_carrier = collections.Counter()
                for t in mlist:
                    g, c, _ = calls_by_thresh["T2_050_025"][la][t]
                    cnt_gt[g] += 1
                    for a in c:
                        cnt_carrier[a] += 1
                freq_rows.append(
                    {
                        "cohort": cname,
                        "morphotype": m,
                        "n_samples": len(mlist),
                        "locus_arm": la,
                        "carrier_counts": "; ".join(
                            f"{a}:{cnt_carrier[a]}/{len(mlist)}" for a in alleles
                        ),
                        "top_genotypes": "; ".join(
                            f"{k}:{v}" for k, v in cnt_gt.most_common(5)
                        ),
                    }
                )
    with open(out_dir / "02d_v2_allele_frequencies_by_morphotype.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(freq_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(freq_rows)

    from scipy.optimize import minimize

    s3_reg = {}
    if "I0052_A08_State" in locus_alleles:
        y_list, x_ea, pcs_list, dep_list = [], [], [], []
        for t in cohorts_map["main_260"]:
            if t not in pca_vecs:
                continue
            g, c, _ = calls_by_thresh["T2_050_025"]["I0052_A08_State"][t]
            if not c:
                continue
            y_list.append(1.0 if "State3_Excised238bp" in c else 0.0)
            m = samples_dict[t]["morphotype"]
            x_ea.append(1.0 if m in ("Caixin", "Pak choi", "Wutacai") else 0.0)
            pcs_list.append(pca_vecs[t][:4])
            dep_list.append(math.log(max(1.0, float(all_kdata[t]["ctrl_kmer_med_all"]))))
        y_arr = np.array(y_list)
        ea_arr = np.array(x_ea)
        pcs_arr = np.array(pcs_list)
        dep_arr = np.array(dep_list)

        def fit_logit(X, y):
            def nll(b):
                z = np.clip(X @ b, -30, 30)
                return float(np.sum(np.log1p(np.exp(z)) - y * z) + 1e-4 * np.sum(b[1:] ** 2))

            def grad(b):
                z = np.clip(X @ b, -30, 30)
                p = 1.0 / (1.0 + np.exp(-z))
                g = X.T @ (p - y)
                g[1:] += 2e-4 * b[1:]
                return g

            res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
            b = res.x
            z = np.clip(X @ b, -30, 30)
            p = 1.0 / (1.0 + np.exp(-z))
            W = p * (1.0 - p)
            H = (X.T * W) @ X + np.diag([0.0] + [2e-4] * (X.shape[1] - 1))
            cov = np.linalg.pinv(H)
            se = np.sqrt(np.maximum(1e-12, np.diag(cov)))
            zval = b / se
            pval = 2.0 * (1.0 - stats.norm.cdf(np.abs(zval)))
            return b, se, pval

        # Unadjusted EA_leafy (Caixin/Pak choi/Wutacai) vs rest
        X0 = np.column_stack([np.ones(len(y_arr)), ea_arr])
        b0, se0, p0 = fit_logit(X0, y_arr)
        # Adjusted for clean neutral PC1-PC4 + log(depth)
        X1 = np.column_stack([np.ones(len(y_arr)), ea_arr, pcs_arr, dep_arr])
        b1, se1, p1 = fit_logit(X1, y_arr)
        s3_reg = {
            "n_typed_main260": int(len(y_arr)),
            "n_state3_carriers": int(y_arr.sum()),
            "unadjusted_EAleafy_OR": round(math.exp(b0[1]), 4),
            "unadjusted_EAleafy_CI95": [
                round(math.exp(b0[1] - 1.96 * se0[1]), 4),
                round(math.exp(b0[1] + 1.96 * se0[1]), 4),
            ],
            "unadjusted_EAleafy_P": float(p0[1]),
            "adjusted_PC1to4_depth_EAleafy_OR": round(math.exp(b1[1]), 4),
            "adjusted_PC1to4_depth_EAleafy_CI95": [
                round(math.exp(b1[1] - 1.96 * se1[1]), 4),
                round(math.exp(b1[1] + 1.96 * se1[1]), 4),
            ],
            "adjusted_PC1to4_depth_EAleafy_P": float(p1[1]),
        }
        (out_dir / "02e_v2_i0052_state3_structure_adjusted_logit.json").write_text(
            json.dumps(s3_reg, indent=2)
        )
    return pair_rows, s3_reg


# PART 5: EXACT PER-SITE AN & CALLABLE-BED CODING piN/piS & PROJECTED TAJIMA'S D


def run_exact_coding_popgen(coding_all_vcf, samples_dict, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    dh40 = read_fa(DH40_FA)
    # Load clade & domain info for DH40 TNL models
    mem_meta = {}
    if MEMBER_META.exists():
        for r in csv.DictReader(open(MEMBER_META), delimiter="\t"):
            if r.get("sample") == "DH40":
                mem_meta[r["id"]] = r
    dom_coords = collections.defaultdict(list)
    if DOMAIN_GZ.exists():
        with gzip.open(DOMAIN_GZ, "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["id"].startswith("DH40__"):
                    dom_coords[r["id"]].append(
                        (r["domain"], int(r["aa_start"]), int(r["aa_end"]))
                    )

    def get_aa_domain(gid, aa_pos1):
        hits = dom_coords.get(gid, [])
        for dname, s, e in hits:
            if s <= aa_pos1 <= e:
                if dname in ("TIR", "TIR_2", "TIR_3"):
                    return "TIR"
                if dname in ("NB-ARC", "RefPlantNLR_extended"):
                    return "NB_ARC"
                if "LRR" in dname:
                    return "LRR"
                if "C-JID" in dname or "CJID" in dname or "PL_C_JID" in dname:
                    return "C_JID"
        return "Other"

    # Load coding loci from 01e_v2_coding_loci.bed
    loci = []
    with open(CODING_BED) as f:
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 4:
                loci.append((p[0], int(p[1]), int(p[2]), p[3]))

    # Parse own CDS exons for DH40 TNLs (from family.gff3) and DH40 ORD genes (from DH40.gff3)
    cds_by_id = collections.defaultdict(list)
    strand_by_id = {}
    with open(FAM_GFF) as f:
        for ln in f:
            if not ln or ln[0] == "#":
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            m = re.search(r"Parent=([^;]+)", p[8])
            if not m:
                continue
            pid = m.group(1).split(",")[0]
            if pid.startswith("DH40__"):
                cds_by_id[pid].append((p[0], int(p[3]), int(p[4])))
                strand_by_id[pid] = p[6]

    # Map DH40 gene_id -> longest-CDS mRNA from DH40.gff3
    g_to_m = collections.defaultdict(list)
    dh_cds_by_m = collections.defaultdict(list)
    dh_str_by_m = {}
    with open(DH40_GFF) as f:
        for ln in f:
            if not ln or ln[0] == "#":
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            if p[2] in ("mRNA", "transcript"):
                mid = re.search(r"ID=([^;]+)", p[8])
                par = re.search(r"Parent=([^;]+)", p[8])
                if mid and par:
                    g_to_m[par.group(1).split(",")[0]].append(mid.group(1))
            elif p[2] == "CDS":
                par = re.search(r"Parent=([^;]+)", p[8])
                if par:
                    mid = par.group(1).split(",")[0]
                    dh_cds_by_m[mid].append((p[0], int(p[3]), int(p[4])))
                    dh_str_by_m[mid] = p[6]

    # Build exact site-level degeneracy table for every locus
    # site_info[(chrom, pos1)] = (locus_tag, clade, domain, degen_class)  degen_class in ("0fold","2fold","4fold")
    locus_sites = {}
    all_site_map = {}
    for ch, s0, e0, tag in loci:
        kind, raw_id = tag.split(":", 1)
        exons = []
        strand = "+"
        clade = "Ordinary"
        fam_gid = None
        if kind == "TNL":
            # Match DH40__<raw_id>* in cds_by_id
            cands = [
                k
                for k in cds_by_id
                if k == f"DH40__{raw_id}"
                or k.startswith(f"DH40__{raw_id}.")
                or k.startswith(f"DH40__{raw_id}_")
            ]
            if not cands:
                # Fallback: match by coordinate overlap in DH40 family.gff3
                for k, exs in cds_by_id.items():
                    if (
                        exs[0][0] == ch
                        and min(x[1] for x in exs) <= e0
                        and max(x[2] for x in exs) >= s0
                    ):
                        cands.append(k)
            if cands:
                fam_gid = max(cands, key=lambda k: sum(x[2] - x[1] + 1 for x in cds_by_id[k]))
                exons = sorted(cds_by_id[fam_gid])
                strand = strand_by_id[fam_gid]
                clade = mem_meta.get(fam_gid, {}).get("major_clade", "TNL_other")
        if not exons:
            mids = g_to_m.get(raw_id, [raw_id])
            best_m = max(
                mids,
                key=lambda m: sum(x[2] - x[1] + 1 for x in dh_cds_by_m.get(m, [])),
                default=None,
            )
            if best_m and dh_cds_by_m.get(best_m):
                exons = sorted(dh_cds_by_m[best_m])
                strand = dh_str_by_m[best_m]
        if not exons:
            continue

        # Assemble genomic coordinates in 5'->3' coding order
        coords = []
        if strand == "+":
            for _, a, b in exons:
                for pos in range(a, b + 1):
                    coords.append(pos)
        else:
            for _, a, b in reversed(exons):
                for pos in range(b, a - 1, -1):
                    coords.append(pos)
        n_cod = len(coords) // 3
        if n_cod < 30:
            continue
        cseq = dh40[ch]
        l_sites = []
        for ci in range(n_cod):
            c_pos = coords[3 * ci : 3 * ci + 3]
            bases = [cseq[p - 1] for p in c_pos]
            cod = "".join(bases) if strand == "+" else "".join(b.translate(COMP) for b in bases)
            if set(cod) - set("ACGT"):
                continue
            aa = CODON_TABLE.get(cod, "*")
            if aa == "*" and ci < n_cod - 1:
                continue
            dom = get_aa_domain(fam_gid, ci + 1) if fam_gid else "Ordinary"
            for bi in range(3):
                # Count how many of the 3 alternative nucleotide substitutions are synonymous
                n_syn = 0
                orig_b = cod[bi]
                for nb in "ACGT":
                    if nb == orig_b:
                        continue
                    nc = cod[:bi] + nb + cod[bi + 1 :]
                    if CODON_TABLE.get(nc, "*") == aa:
                        n_syn += 1
                dcls = "4fold" if n_syn == 3 else ("0fold" if n_syn == 0 else "2fold")
                gp = c_pos[bi]
                l_sites.append((gp, dcls, dom))
                all_site_map[(ch, gp)] = (tag, clade, dom, dcls, ci + 1, strand, cod, bi)
        locus_sites[tag] = {
            "chrom": ch,
            "s0": s0,
            "e0": e0,
            "clade": clade,
            "fam_gid": fam_gid or raw_id,
            "sites": l_sites,
        }

    main260_taxa = [t for t, r in samples_dict.items() if r["cohort"] == "reseq_panel_260"]
    n_260 = len(main260_taxa)
    # Build per-locus difference arrays covering [min_pos, max_pos]
    loc_by_chr = collections.defaultdict(list)
    loc_diff = {}
    for tag, info in locus_sites.items():
        ps = [x[0] for x in info["sites"]]
        lo_p, hi_p = min(ps) - 1, max(ps)  # 0-based [lo_p, hi_p)
        loc_by_chr[info["chrom"]].append((lo_p, hi_p, tag))
        loc_diff[tag] = (lo_p, np.zeros(hi_p - lo_p + 1, dtype=np.int32))
    for ch in loc_by_chr:
        loc_by_chr[ch].sort()

    for taxa in main260_taxa:
        with gzip.open(samples_dict[taxa]["cal"], "rt") as f:
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                ch, a, b = p[0], int(p[1]), int(p[2])
                lst = loc_by_chr.get(ch)
                if not lst:
                    continue
                lo, hi = 0, len(lst)
                while lo < hi:
                    mid = (lo + hi) // 2
                    if lst[mid][1] <= a:
                        lo = mid + 1
                    else:
                        hi = mid
                for i in range(lo, len(lst)):
                    s0, e0, tag = lst[i]
                    if s0 >= b:
                        break
                    oa = max(a, s0) - s0
                    ob = min(b, e0) - s0
                    if ob > oa:
                        loc_diff[tag][1][oa] += 1
                        loc_diff[tag][1][ob] -= 1

    # Exact callable counts per site (pos1 -> n_callable_diploids in main_260)
    site_callable_n = {}
    for tag, (lo_p, darr) in loc_diff.items():
        cov = np.cumsum(darr[:-1])
        ch = locus_sites[tag]["chrom"]
        for gp, _, _ in locus_sites[tag]["sites"]:
            idx = (gp - 1) - lo_p
            if 0 <= idx < len(cov):
                site_callable_n[(ch, gp)] = int(cov[idx])

    m260_file = out_dir / "_tmp_main260.txt"
    m260_file.write_text("\n".join(sorted(main260_taxa)) + "\n")
    cmd = [BCFTOOLS, "view", "-S", str(m260_file), "-c", "1", "-v", "snps", str(coding_all_vcf)]
    p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(
        [BCFTOOLS, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN\n"],
        stdin=p1.stdout,
        stdout=subprocess.PIPE,
        text=True,
    )
    p1.stdout.close()

    n_biallelic_in_cds = 0
    n_multiallelic_in_cds = 0
    snp_by_site = {}
    for ln in p2.stdout:
        ch, pos_s, ref, alt, ac_s, an_s = ln.rstrip("\n").split("\t")
        pos1 = int(pos_s)
        if (ch, pos1) not in all_site_map:
            continue
        alts = alt.split(",")
        if len(alts) > 1:
            n_multiallelic_in_cds += 1
            continue
        if len(ref) != 1 or len(alts[0]) != 1:
            continue
        ac, an = int(ac_s), int(an_s)
        if an < 40 or ac <= 0 or ac >= an:
            continue
        n_biallelic_in_cds += 1
        snp_by_site[(ch, pos1)] = (ref, alts[0], ac, an)
    p2.wait()
    p1.wait()

    # Exact projected Tajima's D helper at fixed m=40 haploid chromosomes (20 diploids)
    def tajimas_d_projected(ac_an_list, m=40):

        if not ac_an_list:
            return np.nan, 0.0, 0.0
        a1 = sum(1.0 / i for i in range(1, m))
        a2 = sum(1.0 / (i * i) for i in range(1, m))
        b1 = (m + 1.0) / (3.0 * (m - 1.0))
        b2 = 2.0 * (m * m + m + 3.0) / (9.0 * m * (m - 1.0))
        c1 = b1 - 1.0 / a1
        c2 = b2 - (m + 2.0) / (a1 * m) + a2 / (a1 * a1)
        e1 = c1 / a1
        e2 = c2 / (a1 * a1 + a2)
        S_exp = 0.0
        pi_sum = 0.0
        for ac, an in ac_an_list:
            if an < m:
                continue
            p = ac / an
            pi_sum += 2.0 * p * (1.0 - p) * (an / (an - 1.0))
            # Exact prob that subsample of size m is polymorphic = 1 - C(an-ac, m)/C(an, m) - C(ac, m)/C(an, m)
            p_mon0 = math.comb(an - ac, m) / math.comb(an, m) if (an - ac) >= m else 0.0
            p_mon1 = math.comb(ac, m) / math.comb(an, m) if ac >= m else 0.0
            S_exp += max(0.0, 1.0 - p_mon0 - p_mon1)
        if S_exp < 3.0:
            return np.nan, pi_sum, S_exp
        theta_w = S_exp / a1
        var_d = e1 * S_exp + e2 * S_exp * (S_exp - 1.0)
        if var_d <= 0:
            return np.nan, pi_sum, S_exp
        return (pi_sum - theta_w) / math.sqrt(var_d), pi_sum, S_exp

    gene_rows = []
    dom_agg = collections.defaultdict(
        lambda: [0.0, 0, 0.0, 0, 0]
    )  # [pi0_sum, L0_cal, pi4_sum, L4_cal, n_genes]
    dom_agg_strict80 = collections.defaultdict(lambda: [0.0, 0, 0.0, 0, 0])
    min_strict80 = int(math.ceil(0.80 * n_260))

    for tag, info in sorted(locus_sites.items()):
        ch, clade = info["chrom"], info["clade"]
        L0_cal = L4_cal = L_all_cal = 0
        pi0_sum = pi4_sum = 0.0
        L0_s80 = L4_s80 = 0
        pi0_s80 = pi4_s80 = 0.0
        ac_an_all = []
        ac_an_s80 = []
        dom_seen = set()
        for gp, dcls, dom in info["sites"]:
            ncal = site_callable_n.get((ch, gp), 0)
            if ncal < 20:
                continue
            L_all_cal += 1
            dom_seen.add((clade, dom))
            if dcls == "0fold":
                L0_cal += 1
                dom_agg[(clade, dom)][1] += 1
                if ncal >= min_strict80:
                    L0_s80 += 1
                    dom_agg_strict80[(clade, dom)][1] += 1
            elif dcls == "4fold":
                L4_cal += 1
                dom_agg[(clade, dom)][3] += 1
                if ncal >= min_strict80:
                    L4_s80 += 1
                    dom_agg_strict80[(clade, dom)][3] += 1
            snp = snp_by_site.get((ch, gp))
            if snp:
                ref, alt, ac, an = snp

                het = 2.0 * (ac / an) * (1.0 - ac / an) * (an / (an - 1.0))
                ac_an_all.append((ac, an))
                if dcls == "0fold":
                    pi0_sum += het
                    dom_agg[(clade, dom)][0] += het
                    if ncal >= min_strict80 and an >= 2 * min_strict80:
                        pi0_s80 += het
                        dom_agg_strict80[(clade, dom)][0] += het
                elif dcls == "4fold":
                    pi4_sum += het
                    dom_agg[(clade, dom)][2] += het
                    if ncal >= min_strict80 and an >= 2 * min_strict80:
                        pi4_s80 += het
                        dom_agg_strict80[(clade, dom)][2] += het
                if ncal >= min_strict80 and an >= 2 * min_strict80:
                    ac_an_s80.append((ac, an))
        for k in dom_seen:
            dom_agg[k][4] += 1
            dom_agg_strict80[k][4] += 1

        td_m40, _, s_m40 = tajimas_d_projected(ac_an_all, m=40)
        td_s80, _, s_s80 = tajimas_d_projected(ac_an_s80, m=40)
        pi0 = pi0_sum / L0_cal if L0_cal >= 50 else np.nan
        pi4 = pi4_sum / L4_cal if L4_cal >= 20 else np.nan
        ratio = (
            (pi0 / pi4) if (not math.isnan(pi0) and not math.isnan(pi4) and pi4 > 0) else np.nan
        )
        gene_rows.append(
            {
                "locus_tag": tag,
                "fam_gid": info["fam_gid"],
                "clade": clade,
                "chrom": ch,
                "L_cds_total": len(info["sites"]),
                "L_cal_ge20dip": L_all_cal,
                "L0_cal_ge20dip": L0_cal,
                "L4_cal_ge20dip": L4_cal,
                "pi0_exactAN": "" if math.isnan(pi0) else round(pi0, 6),
                "pi4_exactAN": "" if math.isnan(pi4) else round(pi4, 6),
                "pi0_pi4_exactAN": "" if math.isnan(ratio) else round(ratio, 4),
                "n_snps_ge20dip": len(ac_an_all),
                "TajimasD_proj_m40": "" if math.isnan(td_m40) else round(td_m40, 4),
                "L0_strict80": L0_s80,
                "L4_strict80": L4_s80,
                "TajimasD_proj_m40_strict80": "" if math.isnan(td_s80) else round(td_s80, 4),
            }
        )

    with open(out_dir / "03_v2_coding_gene_exactAN_popgen.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gene_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(gene_rows)

    dom_rows = []
    for (clade, dom), v in sorted(dom_agg.items()):
        v80 = dom_agg_strict80[(clade, dom)]
        pi0 = v[0] / v[1] if v[1] > 0 else np.nan
        pi4 = v[2] / v[3] if v[3] > 0 else np.nan
        pi0_80 = v80[0] / v80[1] if v80[1] > 0 else np.nan
        pi4_80 = v80[2] / v80[3] if v80[3] > 0 else np.nan
        dom_rows.append(
            {
                "clade": clade,
                "domain": dom,
                "n_genes": v[4],
                "L0_cal_ge20dip": v[1],
                "L4_cal_ge20dip": v[3],
                "pi0_ge20dip": round(pi0, 6) if not math.isnan(pi0) else "NA",
                "pi4_ge20dip": round(pi4, 6) if not math.isnan(pi4) else "NA",
                "pi0_pi4_ge20dip": round(pi0 / pi4, 4)
                if (not math.isnan(pi0) and not math.isnan(pi4) and pi4 > 0)
                else "NA",
                "L0_strict80": v80[1],
                "L4_strict80": v80[3],
                "pi0_strict80": round(pi0_80, 6) if not math.isnan(pi0_80) else "NA",
                "pi4_strict80": round(pi4_80, 6) if not math.isnan(pi4_80) else "NA",
                "pi0_pi4_strict80": round(pi0_80 / pi4_80, 4)
                if (not math.isnan(pi0_80) and not math.isnan(pi4_80) and pi4_80 > 0)
                else "NA",
            }
        )
    with open(out_dir / "03b_v2_coding_domain_exactAN_piN_piS.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dom_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(dom_rows)

    coding_meta = {
        "n_loci_processed": len(gene_rows),
        "n_biallelic_cds_snps_ge20dip": n_biallelic_in_cds,
        "n_multiallelic_cds_snps_excluded_and_logged": n_multiallelic_in_cds,
    }
    (out_dir / "03c_v2_coding_meta.json").write_text(json.dumps(coding_meta, indent=2))
    return dom_rows, coding_meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort-tag", default="clean368")
    ap.add_argument("--extra-manifest", default=None)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    out_root = W5 / f"popgen_{args.cohort_tag}"
    vcf_dir = out_root / "vcfs"
    reg_dir = vcf_dir / "per_region"
    res_dir = out_root / "results"
    for d in (out_root, vcf_dir, reg_dir, res_dir):
        d.mkdir(parents=True, exist_ok=True)

    samples = load_samples_with_bams(args.extra_manifest)
    main260 = [t for t, r in samples.items() if r["cohort"] == "reseq_panel_260"]
    print(
        f"[genotyping] cohort={args.cohort_tag} | total_samples={len(samples)} | main_260={len(main260)}",
        flush=True,
    )

    # Save master sample manifest & bam list
    with open(res_dir / "00_v2_samples_manifest.tsv", "w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "taxa",
                "srr",
                "cohort",
                "morphotype",
                "bytes",
                "bam",
                "cal",
                "kmer_json",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(samples.values())
    bam_list_f = vcf_dir / "all_bams.list"
    bam_list_f.write_text("\n".join(r["bam"] for r in samples.values()) + "\n")
    m260_f = vcf_dir / "main260_samples.txt"
    m260_f.write_text("\n".join(sorted(main260)) + "\n")

    # Load region manifest
    neut_regs, fc_regs, all_reg_ivs = [], [], []
    with open(MANIFEST_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid, cat, ch = r["region_id"], r["category"], r["chrom"]
            s0, e0 = int(r["win_s0"]), int(r["win_e0"])
            all_reg_ivs.append((rid, ch, s0, e0))
            if cat == "Neutral_UniqMap_100kb":
                neut_regs.append((rid, ch, s0 + 1, e0))
            else:
                fc_regs.append((rid, ch, s0 + 1, e0))
    cod_regs = []
    with open(CODING_BED) as f:
        for idx, ln in enumerate(f, 1):
            p = ln.strip().split("\t")
            if len(p) >= 4:
                cod_regs.append(
                    (f"COD_{idx:03d}_{p[3].replace(':', '_')}", p[0], int(p[1]) + 1, int(p[2]))
                )

    # Step 1: Parallel joint SNP calling across ALL regions
    print(
        f"[Step 1] Joint SNP calling across {len(neut_regs)} neutral + {len(fc_regs)} focal/ctrl + {len(cod_regs)} coding regions (workers={args.workers})...",
        flush=True,
    )
    t0 = time.time()
    jobs = []
    neut_vcfs, fc_vcfs, cod_vcfs = [], [], []
    for rid, ch, s1, e1 in neut_regs:
        vp = str(reg_dir / f"{rid}.vcf.gz")
        neut_vcfs.append(pathlib.Path(vp))
        jobs.append((rid, ch, s1, e1, str(bam_list_f), vp))
    for rid, ch, s1, e1 in fc_regs:
        vp = str(reg_dir / f"{rid}.vcf.gz")
        fc_vcfs.append(pathlib.Path(vp))
        jobs.append((rid, ch, s1, e1, str(bam_list_f), vp))
    for rid, ch, s1, e1 in cod_regs:
        vp = str(reg_dir / f"{rid}.vcf.gz")
        cod_vcfs.append(pathlib.Path(vp))
        jobs.append((rid, ch, s1, e1, str(bam_list_f), vp))

    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        done = 0
        for rid, st in ex.map(call_region_worker, jobs):
            done += 1
            if done % 50 == 0 or done == len(jobs):
                print(
                    f"  [{done:3d}/{len(jobs)}] last={rid} ({st}) elapsed={time.time() - t0:.1f}s",
                    flush=True,
                )

    # Concatenate & filter into clean master VCFs
    print("[Step 1b] Concatenating & indexing clean VCFs...", flush=True)
    concat_and_filter_vcfs(
        neut_vcfs,
        vcf_dir / "v2_neutral_all_raw.vcf.gz",
        vcf_dir / "v2_neutral_all_bi.vcf.gz",
        m260_f,
        vcf_dir / "v2_neutral_main260_bi.vcf.gz",
    )
    concat_and_filter_vcfs(
        fc_vcfs,
        vcf_dir / "v2_focal_ctrl_all_raw.vcf.gz",
        vcf_dir / "v2_focal_ctrl_all_bi.vcf.gz",
        m260_f,
        vcf_dir / "v2_focal_ctrl_main260_bi.vcf.gz",
    )
    concat_and_filter_vcfs(
        cod_vcfs,
        vcf_dir / "v2_coding_all_raw.vcf.gz",
        vcf_dir / "v2_coding_all_bi.vcf.gz",
        m260_f,
        vcf_dir / "v2_coding_main260_bi.vcf.gz",
    )

    # Step 2: Exact empirical BAM callable denominators
    print(
        "[Step 2] Computing exact empirical BAM callable denominators (DP >= 3)...", flush=True
    )
    cal_sum, per_samp_neut = compute_callable_for_regions(samples, all_reg_ivs)
    with open(res_dir / "00b_v2_empirical_callable_by_region.tsv", "w", newline="") as f:
        rows = [{"region_id": rid, **d} for rid, d in sorted(cal_sum.items())]
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    neut_cal_tot = sum(
        d["bp_ge15dip_ALL3"] for rid, d in cal_sum.items() if rid.startswith("NEUT_")
    )
    neut_phys_tot = sum(d["L_phys"] for rid, d in cal_sum.items() if rid.startswith("NEUT_"))
    print(
        f"  Neutral empirical callable (>=15 dip in ALL 3 pops): {neut_cal_tot:,} / {neut_phys_tot:,} bp ({100 * neut_cal_tot / neut_phys_tot:.2f}%)",
        flush=True,
    )

    # Step 3: Clean Neutral Panel QC + Full-Axis PCA
    print(
        "[Step 3] Running Neutral Panel QC (PLINK2 het/hardy/KING) + Full-Axis PCA...",
        flush=True,
    )
    qc_json, pca_vecs = run_neutral_qc_and_pca(
        vcf_dir / "v2_neutral_main260_bi.vcf.gz", res_dir / "01_neutral_qc_pca", samples
    )
    print("  [NEUTRAL QC] Raw:", qc_json["raw_full_dh40_neutral"], flush=True)
    print("  [NEUTRAL QC] HWE-clean:", qc_json["hwe_exhet_filtered_neutral"], flush=True)
    print(
        "  [NEUTRAL PCA] True % var top4 (all axes):",
        qc_json["pca_clean_true_pct_var_top4"],
        flush=True,
    )

    # Step 4: 33-Genome-Unique 31-mer Panel Genotyping (All 3 Thresholds + Exceptions + Structure-Adjusted Logit)
    print(
        "[Step 4] Aggregating 33-genome-unique 31-mer panel calls across all samples...",
        flush=True,
    )
    pair_rows, s3_reg = run_kmer_panel_genotyping(samples, pca_vecs, res_dir / "02_kmer_panel")
    print("  [I0052 State3 Logit]:", s3_reg, flush=True)

    # Step 5: Exact Per-Site AN Coding piN/piS & Projected Tajima's D
    print(
        "[Step 5] Computing exact per-site AN & callable-BED coding piN/piS & projected Tajima's D...",
        flush=True,
    )
    dom_rows, cod_meta = run_exact_coding_popgen(
        vcf_dir / "v2_coding_all_raw.vcf.gz", samples, res_dir / "03_coding_popgen"
    )
    print("  [Coding Meta]:", cod_meta, flush=True)
    for r in dom_rows:
        if r["domain"] in ("TIR", "NB_ARC", "LRR", "C_JID", "Ordinary"):
            print(
                f"    {r['clade']:16s} {r['domain']:8s} n={r['n_genes']:2d} | pi0/pi4(>=20dip)={r['pi0_pi4_ge20dip']} | pi0/pi4(strict80)={r['pi0_pi4_strict80']}",
                flush=True,
            )

    print("\nJoint genotyping complete.", flush=True)


if __name__ == "__main__":
    main()
