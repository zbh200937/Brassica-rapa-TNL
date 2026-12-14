"""Demographic models, outgroup polarization, balancing selection and local genealogies."""

import argparse
import bisect
import collections
import csv
import gzip
import json
import math
import os
import pathlib
import random
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

BASE = pathlib.Path(__file__).resolve().parents[2]
EXTERNAL = pathlib.Path(os.environ.get("TNL_EXTERNAL", BASE / "external"))

WORKERS = max(1, int(os.environ.get("THREADS", "2")))
W4 = BASE / "data/04_local_history/regions"
W5 = BASE / "output/population"
TOOLS = EXTERNAL / "tools"

PY = "python3"
BCFTOOLS = "bcftools"
TABIX = "tabix"
BEAGLE = "beagle"
FSC28 = "fsc28"
BALLERMIX = str(TOOLS / "BalLeRMix/BalLeRMix+_v1.py")
BETASCAN = str(TOOLS / "BetaScan/BetaScan.py")

SINGER_MASTER = "singer_master"
CLUES_DIR = TOOLS / "CLUES2"

MANIFEST_TSV = W4 / "01_v2_regions_manifest.tsv"
MASK_BED = W4 / "01c_v2_focal_zero_leak_mask.bed"

OUTGROUP_FILES = {
    "BolJZS": (
        W4 / "02_outgroup_BolJZS_callable.bed",
        W4 / "02_outgroup_BolJZS_ancestral_bases.tsv.gz",
    ),
    "BniNi100": (
        W4 / "02_outgroup_BniNi100_callable.bed",
        W4 / "02_outgroup_BniNi100_ancestral_bases.tsv.gz",
    ),
}

# HELPERS: ZERO-LEAK MASKING & TRUE GENOMIC OUTGROUP POLARIZER


def load_mask_intervals():
    by_chr = collections.defaultdict(list)
    by_rid = collections.defaultdict(list)
    with open(MASK_BED) as f:
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 4:
                ch, s0, e0, rid = p[0], int(p[1]), int(p[2]), p[3]
                by_chr[ch].append((s0 + 1, e0))  # 1-based inclusive
                by_rid[rid].append((s0 + 1, e0))
    for k in by_chr:
        by_chr[k].sort()
    for k in by_rid:
        by_rid[k].sort()
    return by_chr, by_rid


def is_masked_pos1(ivs, pos1):
    for a, b in ivs:
        if a <= pos1 <= b:
            return True
        if a > pos1:
            break
    return False


class OutgroupPolarizer:
    """Exact genomic outgroup ancestral base lookup using MAPQ>=40 callable BED + substitution TSV."""

    def __init__(self, bed_path, sub_gz_path):
        self.starts = collections.defaultdict(list)
        self.ends = collections.defaultdict(list)
        with open(bed_path) as f:
            for ln in f:
                p = ln.strip().split("\t")
                if len(p) >= 3:
                    self.starts[p[0]].append(int(p[1]))  # 0-based start
                    self.ends[p[0]].append(int(p[2]))  # 0-based end
        self.subs = {}
        with gzip.open(sub_gz_path, "rt") as f:
            hdr = f.readline()
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 3:
                    self.subs[(p[0], int(p[1]))] = p[2].upper()

    def is_callable(self, chrom, pos1):
        st = self.starts.get(chrom)
        if not st:
            return False
        p0 = pos1 - 1
        idx = bisect.bisect_right(st, p0) - 1
        return idx >= 0 and p0 < self.ends[chrom][idx]

    def ancestral_base(self, chrom, pos1, ref_base):
        if not self.is_callable(chrom, pos1):
            return None
        return self.subs.get((chrom, pos1), ref_base.upper())


def read_vcf_region_gt(vcf_path, chrom, s1, e1, mask_ivs=None):
    """Returns (samples, pos1_array, ref_list, alt_list, gt_int8 [n_sites x n_samp])."""
    samps = subprocess.check_output(
        [BCFTOOLS, "query", "-l", str(vcf_path)], text=True
    ).splitlines()
    cmd = [
        BCFTOOLS,
        "query",
        "-r",
        f"{chrom}:{s1}-{e1}",
        "-f",
        "%POS\t%REF\t%ALT[\t%GT]\n",
        str(vcf_path),
    ]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    gt_map = {"0/0": 0, "0|0": 0, "0/1": 1, "1/0": 1, "0|1": 1, "1|0": 1, "1/1": 2, "1|1": 2}
    poss, refs, alts, rows = [], [], [], []
    for ln in p.stdout:
        parts = ln.rstrip("\n").split("\t")
        pos1 = int(parts[0])
        if mask_ivs and is_masked_pos1(mask_ivs, pos1):
            continue
        ref, alt = parts[1].upper(), parts[2].upper()
        if len(ref) != 1 or len(alt) != 1:
            continue
        poss.append(pos1)
        refs.append(ref)
        alts.append(alt)
        rows.append([gt_map.get(g, -1) for g in parts[3:]])
    p.wait()
    arr = np.array(rows, dtype=np.int8) if rows else np.zeros((0, len(samps)), dtype=np.int8)
    return samps, np.array(poss, dtype=np.int32), refs, alts, arr


def af_vec(gt_sub, min_an=6):
    valid = gt_sub >= 0
    an = 2 * valid.sum(axis=1)
    ac = np.where(valid, gt_sub, 0).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.where(an >= min_an, ac / an, np.nan)
    return p, ac, an


# MODULE 1: EMPIRICAL CALLABLE SFS + MULTI-MODEL FSC28 + FIXED MSPRIME NULL


def run_demography_and_msprime(
    neut_vcf, samples_meta, callable_by_reg, exhet_ids_file, out_dir
):
    out_dir.mkdir(parents=True, exist_ok=True)
    PROJ_N = 30  # 15 diploids per lineage

    main260 = [t for t, r in samples_meta.items() if r["cohort"] == "reseq_panel_260"]
    TU = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Turnip"])
    CC = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Chinese cabbage"])
    EA = sorted(
        [
            t
            for t in main260
            if samples_meta[t]["morphotype"] in ("Oilseed", "Pak choi", "Caixin", "Wutacai")
        ]
    )

    callable_bp_emp = sum(
        d["bp_ge15dip_ALL3_and_fmiss15"]
        for rid, d in callable_by_reg.items()
        if rid.startswith("NEUT_")
    )
    phys_bp_tot = sum(
        d["L_phys"] for rid, d in callable_by_reg.items() if rid.startswith("NEUT_")
    )
    print(
        f"  [Demography] Exact BAM callable neutral bp = {callable_bp_emp:,} / {phys_bp_tot:,} ({100 * callable_bp_emp / phys_bp_tot:.2f}%)",
        flush=True,
    )

    # Filter out any HWE excess-het SNPs from neutral VCF for clean SFS (if file exists)
    ex_set = set()
    if exhet_ids_file.exists():
        for ln in exhet_ids_file.read_text().splitlines():
            if ":" in ln:
                ch, ps = ln.strip().split(":", 1)
                ex_set.add((ch, int(ps)))

    for pnm, plist in [("TU", TU), ("CC", CC), ("EA", EA)]:
        (out_dir / f"pop_{pnm}.txt").write_text("\n".join(plist) + "\n")

    def extract_pop_acan(pnm):
        cmd1 = [
            BCFTOOLS,
            "view",
            "-S",
            str(out_dir / f"pop_{pnm}.txt"),
            "--threads",
            "4",
            "-Ou",
            str(neut_vcf),
        ]
        p1 = subprocess.Popen(cmd1, stdout=subprocess.PIPE)
        p2 = subprocess.Popen(
            [BCFTOOLS, "query", "-f", "%CHROM\t%POS\t%AC\t%AN\n"],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
            bufsize=1 << 20,
        )
        p1.stdout.close()
        acs, ans = [], []
        for ln in p2.stdout:
            ch, ps, a, b = ln.rstrip("\n").split("\t")
            if (ch, int(ps)) in ex_set:
                continue
            acs.append(int(a))
            ans.append(int(b))
        p2.wait()
        p1.wait()
        return pnm, np.array(acs, dtype=np.int32), np.array(ans, dtype=np.int32)

    pop_res = {}
    with ThreadPoolExecutor(max_workers=min(3, WORKERS)) as ex:
        for pnm, ac, an in ex.map(extract_pop_acan, ["TU", "CC", "EA"]):
            pop_res[pnm] = (ac, an)
    ac0, an0 = pop_res["TU"]
    ac1, an1 = pop_res["CC"]
    ac2, an2 = pop_res["EA"]
    ok = (an0 >= PROJ_N) & (an1 >= PROJ_N) & (an2 >= PROJ_N)
    ac0, an0, ac1, an1, ac2, an2 = ac0[ok], an0[ok], ac1[ok], an1[ok], ac2[ok], an2[ok]
    print(
        f"  [Demography] Clean neutral segregating SNPs (excl {len(ex_set):,} HWE-exhet): {len(ac0):,}",
        flush=True,
    )

    rng = np.random.default_rng(20261203)
    sfs_10 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    sfs_20 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    sfs_21 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    sfs_1d = [np.zeros(PROJ_N + 1, dtype=np.float64) for _ in range(3)]
    N_REP = 10
    for _ in range(N_REP):
        d0 = rng.hypergeometric(ac0, an0 - ac0, PROJ_N)
        d1 = rng.hypergeometric(ac1, an1 - ac1, PROJ_N)
        d2 = rng.hypergeometric(ac2, an2 - ac2, PROJ_N)
        for da, db, mat in [(d1, d0, sfs_10), (d2, d0, sfs_20), (d2, d1, sfs_21)]:
            tot = da + db
            flip = tot > PROJ_N
            fa = np.where(flip, PROJ_N - da, da)
            fb = np.where(flip, PROJ_N - db, db)
            np.add.at(mat, (fa, fb), 1.0 / N_REP)
        for k, dk in enumerate((d0, d1, d2)):
            fk = np.minimum(dk, PROJ_N - dk)
            np.add.at(sfs_1d[k], fk, 1.0 / N_REP)

    for mat in (sfs_10, sfs_20, sfs_21):
        seg = mat.sum() - mat[0, 0]
        mat[0, 0] = max(1.0, callable_bp_emp - seg)

    def pi_from_1d(sfs, m, L_bp):
        num = S = 0.0
        for k in range(1, m // 2 + 1):
            p = k / m
            num += sfs[k] * 2.0 * p * (1.0 - p) * (m / (m - 1.0))
            S += sfs[k]
        a1 = sum(1.0 / i for i in range(1, m))
        return num / L_bp, (S / a1) / L_bp

    neut_emp = {}
    for nm, k in [("Turnip", 0), ("Chinese_cabbage", 1), ("EA_NonHeading", 2)]:
        pi_v, th_w = pi_from_1d(sfs_1d[k], PROJ_N, callable_bp_emp)
        neut_emp[nm] = {
            "pi": round(float(pi_v), 6),
            "theta_W": round(float(th_w), 6),
            "Ne_est_mu7e9": int(round(float(pi_v) / (4.0 * 7e-9))),
            "callable_bp_emp": int(callable_bp_emp),
        }
    print("  [Empirical Neutral Diversity (Exact BAM Callable BP)]:", neut_emp, flush=True)

    def write_joint_maf(path, mat, p_row, p_col):
        with open(path, "w") as f:
            f.write("1 observations\n")
            f.write("\t" + "\t".join(f"d{p_col}_{j}" for j in range(mat.shape[1])) + "\n")
            for i in range(mat.shape[0]):
                f.write(
                    f"d{p_row}_{i}\t"
                    + "\t".join(f"{mat[i, j]:.1f}" for j in range(mat.shape[1]))
                    + "\n"
                )

    MODELS = {
        "M0_nomig": (
            7,
            f"""//Number of population samples (demes)
3
//Population effective sizes (number of genes)
N_TURNIP
N_CHINCAB
N_EANHEAD
//Sample sizes
{PROJ_N}
{PROJ_N}
{PROJ_N}
//Growth rates
0
0
0
//Number of migration matrices
0
//historical event
2 historical event
T_CC_EA 1 2 1 RES_EANC 0 0
T_TU_EA 2 0 1 RES_ROOT 0 0
//Number of independent loci
1 0
//Per chromosome: Number of linkage blocks
1
//per Block
FREQ 1 0 7e-9 OUTEXP
""",
            """[PARAMETERS]
1 N_TURNIP  logunif 10000 5000000 output
1 N_CHINCAB logunif 5000  3000000 output
1 N_EANHEAD logunif 5000  3000000 output
1 N_ROOT    logunif 20000 6000000 output
1 N_EANC    logunif 5000  3000000 output
1 T_CC_EA   logunif 100   100000  output
1 T_PLUS    logunif 100   200000  output
[COMPLEX PARAMETERS]
1 T_TU_EA  = T_CC_EA + T_PLUS   output
0 RES_EANC = N_EANC / N_EANHEAD hide
0 RES_ROOT = N_ROOT / N_TURNIP  hide
""",
        ),
        "M1_symmig": (
            10,
            f"""//Number of population samples (demes)
3
//Population effective sizes (number of genes)
N_TURNIP
N_CHINCAB
N_EANHEAD
//Sample sizes
{PROJ_N}
{PROJ_N}
{PROJ_N}
//Growth rates
0
0
0
//Number of migration matrices
3
//Migration matrix 0 (present)
0 MIG_TC MIG_TE
MIG_TC 0 MIG_CE
MIG_TE MIG_CE 0
//Migration matrix 1 (after CC merges into EA at T_CC_EA: TU <-> EAANC active!)
0 0 MIG_TE
0 0 0
MIG_TE 0 0
//Migration matrix 2 (ancestral)
0 0 0
0 0 0
0 0 0
//historical event
2 historical event
T_CC_EA 1 2 1 RES_EANC 0 1
T_TU_EA 2 0 1 RES_ROOT 0 2
//Number of independent loci
1 0
//Per chromosome: Number of linkage blocks
1
//per Block
FREQ 1 0 7e-9 OUTEXP
""",
            """[PARAMETERS]
1 N_TURNIP  logunif 10000 5000000 output
1 N_CHINCAB logunif 5000  3000000 output
1 N_EANHEAD logunif 5000  3000000 output
1 N_ROOT    logunif 20000 6000000 output
1 N_EANC    logunif 5000  3000000 output
1 T_CC_EA   logunif 100   100000  output
1 T_PLUS    logunif 100   200000  output
0 MIG_TC    logunif 1e-7  5e-3    output
0 MIG_TE    logunif 1e-7  5e-3    output
0 MIG_CE    logunif 1e-7  5e-3    output
[COMPLEX PARAMETERS]
1 T_TU_EA  = T_CC_EA + T_PLUS   output
0 RES_EANC = N_EANC / N_EANHEAD hide
0 RES_ROOT = N_ROOT / N_TURNIP  hide
""",
        ),
    }

    fsc_json = out_dir / "01_v2_fsc28_multimodel_mle.json"
    if not fsc_json.exists():
        model_results = {}
        for mname, (n_params, tpl_txt, est_txt) in MODELS.items():
            mdir = out_dir / mname
            mdir.mkdir(exist_ok=True)
            write_joint_maf(mdir / f"{mname}_jointMAFpop1_0.obs", sfs_10, 1, 0)
            write_joint_maf(mdir / f"{mname}_jointMAFpop2_0.obs", sfs_20, 2, 0)
            write_joint_maf(mdir / f"{mname}_jointMAFpop2_1.obs", sfs_21, 2, 1)
            (mdir / f"{mname}.tpl").write_text(tpl_txt)
            (mdir / f"{mname}.est").write_text(est_txt)

            def run_rep(rep_i):
                rdir = mdir / f"rep_{rep_i:02d}"
                rdir.mkdir(exist_ok=True)
                for fn in (
                    f"{mname}.tpl",
                    f"{mname}.est",
                    f"{mname}_jointMAFpop1_0.obs",
                    f"{mname}_jointMAFpop2_0.obs",
                    f"{mname}_jointMAFpop2_1.obs",
                ):
                    shutil.copy2(mdir / fn, rdir / fn)
                subprocess.run(
                    [
                        FSC28,
                        "-t",
                        f"{mname}.tpl",
                        "-e",
                        f"{mname}.est",
                        "-m",
                        "-0",
                        "-n",
                        "40000",
                        "-L",
                        "35",
                        "-s0",
                        "-M",
                        "-c",
                        "4",
                        "-q",
                    ],
                    cwd=str(rdir),
                    check=True,
                )
                bl = rdir / mname / f"{mname}.bestlhoods"
                if not bl.exists():
                    return None
                lines = bl.read_text().strip().splitlines()
                d = {k: float(v) for k, v in zip(lines[0].split("\t"), lines[1].split("\t"))}
                d["rep"] = rep_i
                d["delta_lhood"] = round(d["MaxObsLhood"] - d["MaxEstLhood"], 3)
                d["AIC"] = round(2.0 * n_params - 2.0 * d["MaxEstLhood"] * math.log(10.0), 2)
                return d

            print(f"  [fsc28] Running 8 replicates for {mname}...", flush=True)
            with ThreadPoolExecutor(max_workers=min(8, WORKERS)) as ex:
                reps = [r for r in ex.map(run_rep, range(1, 9)) if r is not None]
            reps.sort(key=lambda x: -x["MaxEstLhood"])
            model_results[mname] = {"n_params": n_params, "best": reps[0], "all_reps": reps}
            print(
                f"    {mname}: best MaxEst={reps[0]['MaxEstLhood']:.1f} (Delta={reps[0]['delta_lhood']:.1f}, AIC={reps[0]['AIC']:.1f})",
                flush=True,
            )

        best_model = min(model_results.keys(), key=lambda m: model_results[m]["best"]["AIC"])
        out_obj = {"best_model": best_model, "neutral_emp": neut_emp, "models": model_results}
        fsc_json.write_text(json.dumps(out_obj, indent=2))

    fsc_obj = json.loads(fsc_json.read_text())
    best_m = fsc_obj["best_model"]
    best_fsc = fsc_obj["models"][best_m]["best"]

    msp_json = out_dir / "02_v2_msprime_null_200x135kb_FIXED_MIG.json"
    if not msp_json.exists():
        print(
            "  [msprime] Simulating 200 x 135 kb demographic-null chromosomes (WITH TU<->EAANC migration restored!)...",
            flush=True,
        )
        import msprime

        N_tu = max(2000.0, best_fsc["N_TURNIP"] / 2.0)
        N_cc = max(2000.0, best_fsc["N_CHINCAB"] / 2.0)
        N_ea = max(2000.0, best_fsc["N_EANHEAD"] / 2.0)
        N_eaanc = max(2000.0, best_fsc["N_EANC"] / 2.0)
        N_anc = max(5000.0, best_fsc["N_ROOT"] / 2.0)
        T_ce = max(100.0, best_fsc["T_CC_EA"])
        T_te = max(T_ce + 100.0, best_fsc["T_TU_EA"])
        mig_tc = min(1e-3, best_fsc.get("MIG_TC", 0.0))
        mig_te = min(1e-3, best_fsc.get("MIG_TE", 0.0))
        mig_ce = min(1e-3, best_fsc.get("MIG_CE", 0.0))

        def sim_one(seed):
            dem = msprime.Demography()
            dem.add_population(name="TU", initial_size=N_tu)
            dem.add_population(name="CC", initial_size=N_cc)
            dem.add_population(name="EA", initial_size=N_ea)
            dem.add_population(name="EAANC", initial_size=N_eaanc)
            dem.add_population(name="ANC", initial_size=N_anc)
            if mig_tc > 0:
                dem.set_symmetric_migration_rate(["TU", "CC"], mig_tc)
            if mig_te > 0:
                dem.set_symmetric_migration_rate(["TU", "EA"], mig_te)
            if mig_ce > 0:
                dem.set_symmetric_migration_rate(["CC", "EA"], mig_ce)
            dem.add_population_split(time=T_ce, derived=["CC", "EA"], ancestral="EAANC")

            if mig_te > 0:
                dem.add_symmetric_migration_rate_change(
                    time=T_ce, populations=["TU", "EAANC"], rate=mig_te
                )
                dem.add_symmetric_migration_rate_change(
                    time=T_te, populations=["TU", "EAANC"], rate=0.0
                )
            dem.add_population_split(time=T_te, derived=["TU", "EAANC"], ancestral="ANC")
            dem.sort_events()
            ts = msprime.sim_ancestry(
                samples={"TU": 15, "CC": 15, "EA": 15},
                demography=dem,
                sequence_length=135000,
                recombination_rate=1.05e-8,
                random_seed=seed,
            )
            mts = msprime.sim_mutations(ts, rate=7e-9, random_seed=seed + 20000)
            s_tu = list(mts.samples(population=0))
            s_cc = list(mts.samples(population=1))
            s_ea = list(mts.samples(population=2))
            s_all = s_tu + s_cc + s_ea
            wins = np.linspace(0, 135000, 14)
            pi_all = mts.diversity(sample_sets=s_all, windows=wins)
            td_all = mts.Tajimas_D(sample_sets=s_all, windows=wins)
            td_cc = mts.Tajimas_D(sample_sets=s_cc, windows=wins)
            td_tu = mts.Tajimas_D(sample_sets=s_tu, windows=wins)
            ts_cc = mts.simplify(s_cc)
            ts_tu = mts.simplify(s_tu)
            ts_ea = mts.simplify(s_ea)

            t_all, t_cc, t_tu, t_ea = [], [], [], []
            for pos in range(500, 134500, 1000):
                r0 = mts.at(pos)
                t_all.append(float(r0.time(r0.root)))
                rc = ts_cc.at(pos)
                t_cc.append(float(rc.time(rc.root)))
                rt = ts_tu.at(pos)
                t_tu.append(float(rt.time(rt.root)))
                re_ = ts_ea.at(pos)
                t_ea.append(float(re_.time(re_.root)))

            def cliff(arr):
                near5 = [
                    arr[i]
                    for i in range(len(arr))
                    if abs((i * 1000 + 500) - 67500) <= 10000
                    and abs((i * 1000 + 500) - 67500) >= 5000
                ]
                far40 = [
                    arr[i] for i in range(len(arr)) if abs((i * 1000 + 500) - 67500) >= 40000
                ]
                return max(near5) / max(1.0, float(np.median(far40)))

            return {
                "pi_all": [float(x) for x in pi_all if not math.isnan(x)],
                "td_all": [float(x) for x in td_all if not math.isnan(x)],
                "td_cc": [float(x) for x in td_cc if not math.isnan(x)],
                "td_tu": [float(x) for x in td_tu if not math.isnan(x)],
                "tmrca_all": t_all,
                "tmrca_cc": t_cc,
                "tmrca_tu": t_tu,
                "tmrca_ea": t_ea,
                "max_tmrca_135kb_all": max(t_all),
                "max_tmrca_135kb_cc": max(t_cc),
                "max_tmrca_135kb_tu": max(t_tu),
                "max_tmrca_135kb_ea": max(t_ea),
                "cliff_ratio_all": cliff(t_all),
                "cliff_ratio_cc": cliff(t_cc),
            }

        agg = collections.defaultdict(list)
        with ThreadPoolExecutor(max_workers=min(24, WORKERS)) as ex:
            for r in ex.map(sim_one, range(2001, 2201)):
                for k, v in r.items():
                    if isinstance(v, list):
                        agg[k].extend(v)
                    else:
                        agg[k].append(v)
        msum = {}
        for k, vals in agg.items():
            a = np.array(vals, dtype=float)
            msum[k] = {
                "mean": round(float(a.mean()), 4),
                "median": round(float(np.median(a)), 4),
                "p95": round(float(np.percentile(a, 95)), 4),
                "p99": round(float(np.percentile(a, 99)), 4),
            }
        msum["mig_tu_eaanc_restored"] = True
        msum["seq_len_bp"] = 135000
        msp_json.write_text(json.dumps(msum, indent=2))
        print(
            "  [msprime FIXED NULL]",
            {
                k: v["p99"]
                for k, v in msum.items()
                if isinstance(v, dict) and ("max_tmrca" in k or "cliff" in k)
            },
            flush=True,
        )

    return fsc_obj, json.loads(msp_json.read_text())


# MODULE 2: TRUE OUTGROUP SYMMETRIC 4-POP ABBA-BABA + BLOCK JACKKNIFE + ARM NULL


def compute_symmetric_4pop_abba(p1, p2, p3, q_anc_is_alt):
    """
    Polarize alleles with an outgroup for Patterson's D, Martin's f_d and Malinsky's f_dM.
    q_anc_is_alt: bool array where True means outgroup carries ALT (so derived = REF -> 1-p).
    Exclude triallelic sites and missing outgroup calls before polarization.
    Return site contributions for the block jackknife.
    """
    q1 = np.where(q_anc_is_alt, 1.0 - p1, p1)
    q2 = np.where(q_anc_is_alt, 1.0 - p2, p2)
    q3 = np.where(q_anc_is_alt, 1.0 - p3, p3)

    abba = (1.0 - q1) * q2 * q3
    baba = q1 * (1.0 - q2) * q3
    pD = np.maximum(q2, q3)
    fd_den_pos = (1.0 - q1) * pD * pD - q1 * (1.0 - pD) * pD
    pM = np.maximum(q1, q3)
    fd_den_neg = pM * (1.0 - q2) * pM - (1.0 - pM) * q2 * pM
    return abba, baba, fd_den_pos, fd_den_neg


def block_jackknife_D(block_nums, block_dens):
    """50-kb block jackknife estimate of Patterson's D, SE, and Z-score."""
    nums = np.array(block_nums, dtype=float)
    dens = np.array(block_dens, dtype=float)
    tot_n, tot_d = float(nums.sum()), float(dens.sum())
    if tot_d <= 1e-6:
        return np.nan, np.nan, np.nan
    D_full = tot_n / tot_d
    K = len(nums)
    if K < 3:
        return D_full, np.nan, np.nan
    leave_d = []
    for i in range(K):
        dn = tot_n - nums[i]
        dd = tot_d - dens[i]
        if dd > 1e-6:
            leave_d.append(dn / dd)
    if len(leave_d) < 3:
        return D_full, np.nan, np.nan
    ld = np.array(leave_d)
    m = len(ld)
    se = math.sqrt(((m - 1.0) / m) * float(np.sum((ld - ld.mean()) ** 2)))
    z = D_full / se if se > 1e-9 else np.nan
    return D_full, se, z


def run_true_outgroup_abba_and_dxy(
    fc_vcf, neut_vcf, samples_meta, manifest, mask_by_chr, kmer_calls_tsv, out_dir
):
    out_dir.mkdir(parents=True, exist_ok=True)
    # Load true outgroups (BolJZS + BniNi100)
    polarizers = {nm: OutgroupPolarizer(bp, sp) for nm, (bp, sp) in OUTGROUP_FILES.items()}

    # Load k-mer calls for Origin-vs-Spread D_xy decoupling
    kcalls = {}
    if kmer_calls_tsv.exists():
        for r in csv.DictReader(open(kmer_calls_tsv), delimiter="\t"):
            kcalls[r["taxa"]] = r

    main260 = [t for t, r in samples_meta.items() if r["cohort"] == "reseq_panel_260"]
    cr72 = [t for t, r in samples_meta.items() if r["cohort"] == "reseq_ma2026_cr_supplement"]
    euro_cr = [
        t
        for t, r in samples_meta.items()
        if r["cohort"] == "reseq_public_cr_donors" and t.startswith("M")
    ]
    CC = [t for t in main260 if samples_meta[t]["morphotype"] == "Chinese cabbage"]
    TU = [t for t in main260 if samples_meta[t]["morphotype"] == "Turnip"]
    EA = [
        t
        for t in main260
        if samples_meta[t]["morphotype"] in ("Oilseed", "Pak choi", "Caixin", "Wutacai")
    ]

    samps_all = subprocess.check_output(
        [BCFTOOLS, "query", "-l", str(fc_vcf)], text=True
    ).splitlines()
    sidx = {s: i for i, s in enumerate(samps_all)}
    i_cc = [sidx[s] for s in CC if s in sidx]
    i_cr = [sidx[s] for s in cr72 if s in sidx]
    i_tu = [sidx[s] for s in TU if s in sidx]
    i_ea = [sidx[s] for s in EA if s in sidx]
    i_eu = [sidx[s] for s in euro_cr if s in sidx]
    i_260 = [sidx[s] for s in main260 if s in sidx]

    CONTRASTS = [
        ("CR72_from_TU", i_cc, i_cr, i_tu),
        ("EANH_from_TU", i_cc, i_ea, i_tu),
    ]
    if len(i_eu) >= 5:
        CONTRASTS.append(("CR72_from_EuroCRDonors", i_cc, i_cr, i_eu))

    print(
        "  [ABBA-BABA] Computing true-outgroup neutral baseline across 146 neutral 100-kb windows (BolJZS + BniNi100)...",
        flush=True,
    )
    neut_regs = [
        (rid, m) for rid, m in sorted(manifest.items()) if m["cat"] == "Neutral_UniqMap_100kb"
    ]
    neut_win_blocks = {
        (og, cname): [] for og in polarizers for cname, *_ in CONTRASTS
    }  # list of (rid, num, den, n_pol_snps)

    for rid, m in neut_regs:
        ch, s1, e1 = m["chrom"], m["win_s0"] + 1, m["win_e0"]
        _, poss, refs, alts, gt = read_vcf_region_gt(neut_vcf, ch, s1, e1, mask_ivs=None)
        if len(poss) == 0:
            continue
        p_cc, _, _ = af_vec(gt[:, i_cc])
        p_cr, _, _ = af_vec(gt[:, i_cr])
        p_tu, _, _ = af_vec(gt[:, i_tu])
        p_ea, _, _ = af_vec(gt[:, i_ea])
        p_eu, _, _ = af_vec(gt[:, i_eu]) if i_eu else (None, None, None)
        for og_name, pol in polarizers.items():
            anc = [pol.ancestral_base(ch, int(pos), ref) for pos, ref in zip(poss, refs)]
            valid_og = np.array(
                [a is not None and (a == r or a == al) for a, r, al in zip(anc, refs, alts)],
                dtype=bool,
            )
            if valid_og.sum() < 10:
                continue
            anc_is_alt = np.array([a == al for a, al in zip(anc, alts)], dtype=bool)
            for cname, idx1, idx2, idx3 in CONTRASTS:
                p1 = p_cc
                p2 = p_cr if cname.startswith("CR72_") else p_ea
                p3 = p_eu if cname == "CR72_from_EuroCRDonors" else p_tu
                ok = valid_og & ~np.isnan(p1) & ~np.isnan(p2) & ~np.isnan(p3)
                if ok.sum() < 10:
                    continue
                abba, baba, _, _ = compute_symmetric_4pop_abba(
                    p1[ok], p2[ok], p3[ok], anc_is_alt[ok]
                )
                # Split 100-kb window into two 50-kb blocks for jackknife AND store whole 100-kb window for 4-block null
                neut_win_blocks[(og_name, cname)].append(
                    (rid, float((abba - baba).sum()), float((abba + baba).sum()), int(ok.sum()))
                )

    rng_null = np.random.default_rng(20261203)
    neut_null_D = {}
    neut_summary = {}
    for (og_name, cname), blks in neut_win_blocks.items():
        nums = np.array([x[1] for x in blks])
        dens = np.array([x[2] for x in blks])
        D_gw, se_gw, z_gw = block_jackknife_D(nums, dens)

        K = len(blks)
        if K >= 10:
            idx4 = rng_null.integers(0, K, size=(10000, 4))
            d4 = nums[idx4].sum(axis=1) / np.maximum(1e-6, dens[idx4].sum(axis=1))
        else:
            d4 = np.array([D_gw])
        neut_null_D[(og_name, cname)] = d4
        neut_summary[f"{og_name}__{cname}"] = {
            "n_neutral_windows": K,
            "n_polarized_snps": int(sum(x[3] for x in blks)),
            "genomewide_neutral_D": round(float(D_gw), 5) if not math.isnan(D_gw) else None,
            "jackknife_SE": round(float(se_gw), 5) if not math.isnan(se_gw) else None,
            "jackknife_Z": round(float(z_gw), 3) if not math.isnan(z_gw) else None,
            "emp400kb_p025": round(float(np.percentile(d4, 2.5)), 5),
            "emp400kb_p975": round(float(np.percentile(d4, 97.5)), 5),
        }
    (out_dir / "01_v2_true_outgroup_neutral_abba_summary.json").write_text(
        json.dumps(neut_summary, indent=2)
    )
    print(
        "  [ABBA-BABA Neutral Summary]:",
        {k: (v["genomewide_neutral_D"], v["jackknife_Z"]) for k, v in neut_summary.items()},
        flush=True,
    )

    fc_regs = [
        (rid, m) for rid, m in sorted(manifest.items()) if m["cat"] != "Neutral_UniqMap_100kb"
    ]
    island_abba_rows = []
    shell_rows = []
    fc_cache = {}
    for rid, m in fc_regs:
        ch, s1, e1 = m["chrom"], m["win_s0"] + 1, m["win_e0"]
        m_ivs = mask_by_chr.get(ch, [])
        _, poss, refs, alts, gt = read_vcf_region_gt(fc_vcf, ch, s1, e1, mask_ivs=m_ivs)
        fc_cache[rid] = (poss, refs, alts, gt)
        if len(poss) == 0:
            continue
        p_cc, _, _ = af_vec(gt[:, i_cc])
        p_cr, _, _ = af_vec(gt[:, i_cr])
        p_tu, _, _ = af_vec(gt[:, i_tu])
        p_ea, _, _ = af_vec(gt[:, i_ea])
        p_eu, _, _ = af_vec(gt[:, i_eu]) if i_eu else (None, None, None)

        for og_name, pol in polarizers.items():
            anc = [pol.ancestral_base(ch, int(pos), ref) for pos, ref in zip(poss, refs)]
            valid_og = np.array(
                [a is not None and (a == r or a == al) for a, r, al in zip(anc, refs, alts)],
                dtype=bool,
            )
            anc_is_alt = np.array([a == al for a, al in zip(anc, alts)], dtype=bool)
            for cname, _, _, _ in CONTRASTS:
                p1 = p_cc
                p2 = p_cr if cname.startswith("CR72_") else p_ea
                p3 = p_eu if cname == "CR72_from_EuroCRDonors" else p_tu
                ok = valid_og & ~np.isnan(p1) & ~np.isnan(p2) & ~np.isnan(p3)
                if ok.sum() < 20:
                    continue
                abba, baba, fd_pos, fd_neg = compute_symmetric_4pop_abba(
                    p1[ok], p2[ok], p3[ok], anc_is_alt[ok]
                )
                # 50-kb block jackknife within island
                b_ids = (poss[ok] - s1) // 50000
                b_nums, b_dens = [], []
                for bid in sorted(set(b_ids)):
                    sel = b_ids == bid
                    b_nums.append(float((abba[sel] - baba[sel]).sum()))
                    b_dens.append(float((abba[sel] + baba[sel]).sum()))
                D_isl, se_isl, z_isl = block_jackknife_D(b_nums, b_dens)
                num_tot = float((abba - baba).sum())
                fd_tot = num_tot / float(fd_pos.sum()) if float(fd_pos.sum()) > 1e-6 else np.nan
                fdm_den = float(fd_pos.sum()) if num_tot >= 0 else float(fd_neg.sum())
                fdm_tot = num_tot / fdm_den if fdm_den > 1e-6 else np.nan
                d4 = neut_null_D[(og_name, cname)]
                emp_p_2side = float(
                    np.mean(np.abs(d4 - np.median(d4)) >= abs(D_isl - np.median(d4)))
                )
                island_abba_rows.append(
                    {
                        "outgroup": og_name,
                        "contrast": cname,
                        "region_id": rid,
                        "category": m["cat"],
                        "chrom": ch,
                        "n_polarized_snps": int(ok.sum()),
                        "n_50kb_blocks": len(b_nums),
                        "D_sym_true_outgroup": round(D_isl, 5),
                        "jackknife_SE": round(se_isl, 5) if not math.isnan(se_isl) else "NA",
                        "jackknife_Z": round(z_isl, 3) if not math.isnan(z_isl) else "NA",
                        "Martin_fd": round(fd_tot, 5) if not math.isnan(fd_tot) else "NA",
                        "Malinsky_fdM": round(fdm_tot, 5) if not math.isnan(fdm_tot) else "NA",
                        "emp_400kb_2sided_P": round(emp_p_2side, 4),
                    }
                )

        cs, ce = m["core_s0"] + 1, m["core_e0"]
        for s_lbl, d_lo, d_hi in [
            ("0_5kb", 0, 5000),
            ("5_15kb", 5000, 15000),
            ("15_40kb", 15000, 40000),
            ("40_150kb", 40000, 150000),
        ]:
            sel = ((poss >= cs - d_hi) & (poss < cs - d_lo)) | (
                (poss > ce + d_lo) & (poss <= ce + d_hi)
            )
            if sel.sum() < 5:
                continue
            sub_g = gt[sel, :]
            win_bp = 2 * (d_hi - d_lo)
            p260, ac260, an260 = af_vec(sub_g[:, i_260])
            ok260 = ~np.isnan(p260) & (ac260 > 0) & (ac260 < an260)
            pi_260 = (
                float(
                    np.sum(
                        2.0
                        * p260[ok260]
                        * (1.0 - p260[ok260])
                        * an260[ok260]
                        / (an260[ok260] - 1.0)
                    )
                )
                / win_bp
            )
            pa_tu, _, _ = af_vec(sub_g[:, i_tu])
            pa_cc, _, _ = af_vec(sub_g[:, i_cc])
            ok_tc = ~np.isnan(pa_tu) & ~np.isnan(pa_cc)
            dxy_tc = (
                float(
                    np.sum(
                        pa_tu[ok_tc] * (1 - pa_cc[ok_tc]) + (1 - pa_tu[ok_tc]) * pa_cc[ok_tc]
                    )
                )
                / win_bp
                if ok_tc.sum()
                else np.nan
            )
            shell_rows.append(
                {
                    "region_id": rid,
                    "category": m["cat"],
                    "shell": s_lbl,
                    "n_snps_masked": int(sel.sum()),
                    "pi_main260": round(pi_260, 6),
                    "dxy_TU_CC": round(dxy_tc, 6) if not math.isnan(dxy_tc) else "NA",
                }
            )

    with open(out_dir / "02_v2_true_outgroup_abba_baba_islands.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(island_abba_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(island_abba_rows)
    with open(out_dir / "02b_v2_flanking_shells_zero_leak.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(shell_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(shell_rows)

    print("  [ABBA-BABA Focal Islands (BolJZS true outgroup, CR72_from_TU)]:", flush=True)
    for r in island_abba_rows:
        if (
            r["outgroup"] == "BolJZS"
            and r["contrast"] == "CR72_from_TU"
            and r["category"] == "Focal_Immune"
        ):
            print(
                f"    {r['region_id']:24s}: D={r['D_sym_true_outgroup']:+.4f} (Z={r['jackknife_Z']}, empP={r['emp_400kb_2sided_P']}, fd={r['Martin_fd']}, n={r['n_polarized_snps']})",
                flush=True,
            )

    dec_rows = []

    def add_dec(locus, rid, cname, listA, listB):
        gA = [sidx[s] for s in listA if s in sidx]
        gB = [sidx[s] for s in listB if s in sidx]
        if len(gA) < 4 or len(gB) < 4 or rid not in fc_cache:
            return
        poss, _, _, gt = fc_cache[rid]
        cs, ce = manifest[rid]["core_s0"] + 1, manifest[rid]["core_e0"]
        row = {"locus": locus, "contrast": cname, "nA": len(gA), "nB": len(gB)}
        for s_lbl, d_lo, d_hi in [
            ("0_5kb", 0, 5000),
            ("5_15kb", 5000, 15000),
            ("15_40kb", 15000, 40000),
            ("40_150kb", 40000, 150000),
        ]:
            sel = ((poss >= cs - d_hi) & (poss < cs - d_lo)) | (
                (poss > ce + d_lo) & (poss <= ce + d_hi)
            )
            sub = gt[sel, :]
            pA, _, _ = af_vec(sub[:, gA])
            pB, _, _ = af_vec(sub[:, gB])
            ok = ~np.isnan(pA) & ~np.isnan(pB)
            val = (
                float(np.sum(pA[ok] * (1 - pB[ok]) + (1 - pA[ok]) * pB[ok]))
                / (2 * (d_hi - d_lo))
                if ok.sum()
                else np.nan
            )
            row[f"dxy_{s_lbl}"] = round(val, 6) if not math.isnan(val) else "NA"
        dec_rows.append(row)

    add_dec(
        "I0052",
        "FOCAL_I0052_A08_UMF2",
        "Within_State3:EA_vs_TU",
        [s for s in EA if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"],
        [s for s in TU if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"],
    )
    add_dec(
        "I0052",
        "FOCAL_I0052_A08_UMF2",
        "Between_State:EA_S3_vs_CC_S1",
        [s for s in EA if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"],
        [s for s in CC if kcalls.get(s, {}).get("I0052_A08_State") == "State1_Intact2Model"],
    )
    add_dec(
        "I0052",
        "FOCAL_I0052_A08_UMF2",
        "Between_State:TU_S3_vs_TU_S1",
        [s for s in TU if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"],
        [s for s in TU if kcalls.get(s, {}).get("I0052_A08_State") == "State1_Intact2Model"],
    )
    add_dec(
        "I0032",
        "FOCAL_I0032_A03_UMF1",
        "Within_HG1:CC_vs_TU",
        [s for s in CC if kcalls.get(s, {}).get("I0032_c02") == "HG1_CC1"],
        [s for s in TU if kcalls.get(s, {}).get("I0032_c02") == "HG1_CC1"],
    )
    add_dec(
        "I0032",
        "FOCAL_I0032_A03_UMF1",
        "Between_HG:CC_HG1_vs_CC_HG2",
        [s for s in CC if kcalls.get(s, {}).get("I0032_c02") == "HG1_CC1"],
        [s for s in CC if kcalls.get(s, {}).get("I0032_c02") == "HG2_BRO"],
    )
    add_dec(
        "I0065",
        "FOCAL_I0065_A08_UMF2",
        "Between_HG:HG1_vs_HG4",
        [s for s in main260 if kcalls.get(s, {}).get("I0065_c02") == "HG1_TBA"],
        [s for s in main260 if kcalls.get(s, {}).get("I0065_c02") == "HG4_CX1"],
    )
    add_dec(
        "I0046",
        "FOCAL_I0046_A03_RMF2",
        "Between_Clade:HG1_CC2_vs_HG23",
        [s for s in main260 if kcalls.get(s, {}).get("I0046_c01_2clade") == "HG1_CC2"],
        [s for s in main260 if kcalls.get(s, {}).get("I0046_c01_2clade") == "HG23_PC1_TC1"],
    )
    add_dec(
        "I0036",
        "FOCAL_I0036_A03_N06",
        "CR72_CRa_vs_TU_CRa",
        [
            s
            for s in cr72
            if "HG1_sub_ECD04_CRa" in kcalls.get(s, {}).get("I0036_c01_CRaSub", "")
        ],
        [s for s in TU if "HG1_sub_ECD04_CRa" in kcalls.get(s, {}).get("I0036_c01_CRaSub", "")],
    )
    add_dec(
        "I0036",
        "FOCAL_I0036_A03_N06",
        "CC260_nonCRa_vs_TU_CRa",
        [
            s
            for s in CC
            if "HG1_sub_ECD04_CRa" not in kcalls.get(s, {}).get("I0036_c01_CRaSub", "")
        ],
        [s for s in TU if "HG1_sub_ECD04_CRa" in kcalls.get(s, {}).get("I0036_c01_CRaSub", "")],
    )

    if dec_rows:
        with open(out_dir / "02c_v2_origin_vs_spread_dxy.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(dec_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(dec_rows)
    return polarizers, kcalls


def run_complete_balancing_scans(
    fc_vcf_260, neut_vcf_260, samples_meta, manifest, mask_by_chr, out_dir, workers=24
):
    out_dir.mkdir(parents=True, exist_ok=True)
    main260 = sorted([t for t, r in samples_meta.items() if r["cohort"] == "reseq_panel_260"])
    CC = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Chinese cabbage"])
    TU = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Turnip"])

    COHORTS = {
        "main_260": (main260, min(160, int(len(main260) * 1.4) // 2 * 2)),
        "CC_alone": (CC, min(60, int(len(CC) * 1.5) // 2 * 2)),
        "TU_alone": (TU, min(60, int(len(TU) * 1.5) // 2 * 2)),
    }
    for cname, (slist, _) in COHORTS.items():
        (out_dir / f"samps_{cname}.txt").write_text("\n".join(slist) + "\n")

    def write_projected_bm_and_bs(
        vcf_path, region_str, sfile, m_proj, bm_in, bs_in, mask_ivs=None, seed=42
    ):
        rng = np.random.default_rng(seed)
        cmd = [BCFTOOLS, "view", "-S", str(sfile), "-c", "1:minor", "-m2", "-M2", "-v", "snps"]
        if region_str:
            cmd += ["-r", region_str]
        cmd.append(str(vcf_path))
        p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE)
        p2 = subprocess.Popen(
            [BCFTOOLS, "query", "-f", "%POS\t%AC\t%AN\n"],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
        )
        p1.stdout.close()
        n_bm = n_bs = 0
        f_bm = open(bm_in, "w")
        f_bm.write("position\tphysPos\tx\tn\n")
        f_bs = open(bs_in, "w") if bs_in else None
        for ln in p2.stdout:
            pos_s, ac_s, an_s = ln.strip().split("\t")
            pos = int(pos_s)
            ac = int(ac_s)
            an = int(an_s)
            if mask_ivs and is_masked_pos1(mask_ivs, pos):
                continue
            if an < m_proj or ac <= 0 or ac >= an:
                continue

            x_raw = int(rng.hypergeometric(ac, an - ac, m_proj))
            x_fold = min(x_raw, m_proj - x_raw)
            if x_fold >= 1:
                f_bm.write(f"{pos}\t{pos}\t{x_fold}\t{m_proj}\n")
                n_bm += 1
            if f_bs is not None:
                mac = min(ac, an - ac)
                if mac >= 1:
                    f_bs.write(f"{pos}\t{mac}\t{an}\n")
                    n_bs += 1
        f_bm.close()
        if f_bs:
            f_bs.close()
        p2.wait()
        p1.wait()
        return n_bm, n_bs

    for cname, (_, m_proj) in COHORTS.items():
        spect_p = out_dir / f"neutral_spect_{cname}.txt"
        if not spect_p.exists():
            neut_in = out_dir / f"neutral_in_{cname}.txt"
            write_projected_bm_and_bs(
                neut_vcf_260,
                None,
                out_dir / f"samps_{cname}.txt",
                m_proj,
                neut_in,
                None,
                mask_ivs=None,
                seed=2026,
            )
            # Ensure every folded bin 1..m_proj//2 appears at least once (Laplace pseudocount = 1 site if any high bin missing)
            seen_x = set()
            with open(neut_in) as f:
                f.readline()
                for ln in f:
                    seen_x.add(int(ln.split("\t")[2]))
            with open(neut_in, "a") as f:
                dummy_pos = 999_000_000
                for x in range(1, m_proj // 2 + 1):
                    if x not in seen_x:
                        dummy_pos += 100
                        f.write(f"{dummy_pos}\t{dummy_pos}\t{x}\t{m_proj}\n")
            subprocess.run(
                [
                    PY,
                    BALLERMIX,
                    "-i",
                    str(neut_in),
                    "--getSpect",
                    "--noSub",
                    "--MAF",
                    "--spect",
                    str(spect_p),
                ],
                check=True,
            )

    fc_rids = [
        rid for rid, m in sorted(manifest.items()) if m["cat"] != "Neutral_UniqMap_100kb"
    ]

    def run_one(arg):
        rid, cname = arg
        m = manifest[rid]
        m_proj = COHORTS[cname][1]
        reg_str = f"{m['chrom']}:{m['win_s0'] + 1}-{m['win_e0']}"
        m_ivs = mask_by_chr.get(m["chrom"], [])
        sfile = out_dir / f"samps_{cname}.txt"
        spect = out_dir / f"neutral_spect_{cname}.txt"
        b_in, b_out = (
            out_dir / f"bm_in_{rid}_{cname}.txt",
            out_dir / f"bm_out_{rid}_{cname}.txt",
        )
        bs_in, bs_out = (
            out_dir / f"bs_in_{rid}_{cname}.txt",
            out_dir / f"bs_out_{rid}_{cname}.txt",
        )
        if not b_out.exists() or not bs_out.exists():
            n_bm, n_bs = write_projected_bm_and_bs(
                fc_vcf_260,
                reg_str,
                sfile,
                m_proj,
                b_in,
                bs_in,
                mask_ivs=m_ivs,
                seed=abs(hash((rid, cname))) % (2**31),
            )
            if not b_out.exists() and n_bm >= 40:
                subprocess.run(
                    [
                        PY,
                        BALLERMIX,
                        "-i",
                        str(b_in),
                        "-o",
                        str(b_out),
                        "--spect",
                        str(spect),
                        "--noSub",
                        "--MAF",
                        "--findBal",
                        "--usePhysPos",
                        "--rec",
                        "2e-6",
                        "-w",
                        "40",
                        "-s",
                        "10",
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
            if not bs_out.exists() and n_bs >= 40:
                subprocess.run(
                    [
                        PY,
                        BETASCAN,
                        "-i",
                        str(bs_in),
                        "-o",
                        str(bs_out),
                        "-fold",
                        "-m",
                        "0.1",
                        "-w",
                        "2500",
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
        return (
            rid,
            cname,
            b_out.exists() and b_out.stat().st_size > 20,
            bs_out.exists() and bs_out.stat().st_size > 20,
        )

    jobs = [(r, c) for r in fc_rids for c in COHORTS]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        statuses = list(ex.map(run_one, jobs))
    n_bm_ok = sum(1 for x in statuses if x[2])
    n_bs_ok = sum(1 for x in statuses if x[3])
    print(
        f"  [Balancing Scans] Completed: BalLeRMix+ {n_bm_ok}/{len(jobs)} | BetaScan2 {n_bs_ok}/{len(jobs)}",
        flush=True,
    )

    rows = []
    for cname in COHORTS:
        for rid in fc_rids:
            m = manifest[rid]
            cs, ce = m["core_s0"] + 1, m["core_e0"]
            b_out = out_dir / f"bm_out_{rid}_{cname}.txt"
            bs_out = out_dir / f"bs_out_{rid}_{cname}.txt"
            bm_near, bm_far, bs_near, bs_far = [], [], [], []
            if b_out.exists():
                with open(b_out) as f:
                    hdr = f.readline().strip().split()
                    clr_i = hdr.index("CLR") if "CLR" in hdr else 2
                    for ln in f:
                        p = ln.strip().split()
                        if len(p) <= clr_i:
                            continue
                        pos = float(p[0])
                        clr = float(p[clr_i])
                        d = min(abs(pos - cs), abs(pos - ce))
                        if d <= 25000:
                            bm_near.append(clr)
                        elif d >= 50000:
                            bm_far.append(clr)
            if bs_out.exists():
                with open(bs_out) as f:
                    f.readline()
                    for ln in f:
                        p = ln.strip().split()
                        if len(p) < 2:
                            continue
                        pos = float(p[0])
                        bv = float(p[1])
                        d = min(abs(pos - cs), abs(pos - ce))
                        if d <= 25000:
                            bs_near.append(bv)
                        elif d >= 50000:
                            bs_far.append(bv)
            rows.append(
                {
                    "cohort": cname,
                    "region_id": rid,
                    "category": m["cat"],
                    "bm_present": int(len(bm_near) > 0),
                    "bs_present": int(len(bs_near) > 0),
                    "bm_max_near25kb": round(max(bm_near), 3) if bm_near else "NA",
                    "bm_p95_near25kb": round(float(np.percentile(bm_near, 95)), 3)
                    if bm_near
                    else "NA",
                    "bm_med_far50kb": round(float(np.median(bm_far)), 3) if bm_far else "NA",
                    "beta_max_near25kb": round(max(bs_near), 3) if bs_near else "NA",
                    "beta_p95_near25kb": round(float(np.percentile(bs_near, 95)), 3)
                    if bs_near
                    else "NA",
                    "beta_med_far50kb": round(float(np.median(bs_far)), 3) if bs_far else "NA",
                }
            )
    with open(out_dir / "03_v2_balancing_60of60_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows, n_bm_ok, n_bs_ok


# Phasing, local genealogies and CLUES2 for the 20 focal regions


def run_phasing_singer_and_gated_clues2(
    fc_vcf_260,
    samples_meta,
    manifest,
    mask_by_chr,
    fsc_obj,
    polarizers,
    kcalls,
    out_dir,
    workers=24,
):
    phase_dir = out_dir / "phased_vcfs"
    arg_dir = out_dir / "singer_arg"
    clues_dir = out_dir / "clues2_gated"
    for d in (phase_dir, arg_dir, clues_dir):
        d.mkdir(parents=True, exist_ok=True)

    fc_rids = [
        rid for rid, m in sorted(manifest.items()) if m["cat"] != "Neutral_UniqMap_100kb"
    ]

    def phase_one(rid):
        ph_vcf = phase_dir / f"{rid}_phased260.vcf.gz"
        if ph_vcf.exists():
            return rid
        raw_vcf = phase_dir / f"{rid}_masked260.vcf.gz"
        m = manifest[rid]
        ch, cs, ce = m["chrom"], m["core_s0"] + 1, m["core_e0"]
        m_ivs = mask_by_chr.get(ch, [])
        win_s = max(m["win_s0"] + 1, cs - 100000)
        win_e = min(m["win_e0"], ce + 100000)

        mask_f = phase_dir / f"{rid}_mask.bed"
        with open(mask_f, "w") as mf:
            for a, b in m_ivs:
                mf.write(f"{ch}\t{a - 1}\t{b}\n")
        cmd = [
            BCFTOOLS,
            "view",
            "-r",
            f"{ch}:{win_s}-{win_e}",
            "-m2",
            "-M2",
            "-v",
            "snps",
            "-i",
            "F_MISSING<=0.15 && MAC>=2",
        ]
        if m_ivs:
            cmd += ["-T", f"^{mask_f}"]
        cmd += ["-Oz", "-o", str(raw_vcf), str(fc_vcf_260)]
        subprocess.run(cmd, check=True)
        subprocess.run([TABIX, "-f", "-p", "vcf", str(raw_vcf)], check=True)
        pref = phase_dir / f"{rid}_phased260"
        subprocess.run(
            [BEAGLE, f"gt={raw_vcf}", f"out={pref}", "nthreads=3", "ne=100000"],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        subprocess.run([TABIX, "-f", "-p", "vcf", str(ph_vcf)], check=True)
        return rid

    print(
        f"  [Phasing] Phasing ALL {len(fc_rids)} focal+control islands with BEAGLE 5.5 (strict zero-leak mask)...",
        flush=True,
    )
    with ThreadPoolExecutor(max_workers=min(10, workers)) as ex:
        list(ex.map(phase_one, fc_rids))

    main260 = sorted([t for t, r in samples_meta.items() if r["cohort"] == "reseq_panel_260"])
    CC = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Chinese cabbage"])
    TU = sorted([t for t in main260 if samples_meta[t]["morphotype"] == "Turnip"])
    EA = sorted(
        [
            t
            for t in main260
            if samples_meta[t]["morphotype"] in ("Oilseed", "Pak choi", "Caixin", "Wutacai")
        ]
    )

    rng_sub = random.Random(20261203)
    SINGER_SETS = {
        "CC_25": sorted(rng_sub.sample(CC, min(25, len(CC)))),
        "TU_25": sorted(rng_sub.sample(TU, min(25, len(TU)))),
        "EA_25": sorted(rng_sub.sample(EA, min(25, len(EA)))),
        "MIX_30": sorted(
            rng_sub.sample(TU, min(10, len(TU)))
            + rng_sub.sample(CC, min(10, len(CC)))
            + rng_sub.sample(EA, min(10, len(EA)))
        ),
    }
    for sname, slist in SINGER_SETS.items():
        (arg_dir / f"set_{sname}.txt").write_text("\n".join(slist) + "\n")

    Ne_singer = max(20000, int(round(fsc_obj["neutral_emp"]["Turnip"]["Ne_est_mu7e9"])))
    print(
        f"  [SINGER ARG] Ne={Ne_singer}, ALL 8 focal + ALL 12 matched controls...", flush=True
    )

    def run_singer_one(job):
        rid, sname = job
        jdir = arg_dir / f"{rid}__{sname}"
        jdir.mkdir(exist_ok=True)
        done_j = jdir / "tmrca_profile.json"
        if done_j.exists():
            return (rid, sname, "cached")
        m = manifest[rid]
        ch, cs, ce = m["chrom"], m["core_s0"] + 1, m["core_e0"]
        s_start = max(m["win_s0"] + 1, cs - 60000)
        s_end = min(m["win_e0"], ce + 60000)
        sub_pref = jdir / "input"
        sub_vcf = jdir / "input.vcf"
        subprocess.run(
            [
                BCFTOOLS,
                "view",
                "-S",
                str(arg_dir / f"set_{sname}.txt"),
                "-r",
                f"{ch}:{s_start}-{s_end}",
                "-c",
                "1:minor",
                "-Ov",
                "-o",
                str(sub_vcf),
                str(phase_dir / f"{rid}_phased260.vcf.gz"),
            ],
            check=True,
        )
        n_snps = sum(1 for ln in open(sub_vcf) if ln and ln[0] != "#")
        if n_snps < 80:
            return (rid, sname, f"SKIP_LOW_SNP({n_snps})")
        out_pref = jdir / "singer_out"
        if not (jdir / "singer_out_nodes_24.txt").exists():
            subprocess.run(
                [
                    SINGER_MASTER,
                    "-Ne",
                    str(Ne_singer),
                    "-m",
                    "7e-9",
                    "-ratio",
                    "1.5",
                    "-polar",
                    "0.5",
                    "-vcf",
                    str(sub_pref),
                    "-output",
                    str(out_pref),
                    "-start",
                    str(s_start),
                    "-end",
                    str(s_end),
                    "-n",
                    "25",
                    "-thin",
                    "15",
                    "-seed",
                    "42",
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
        import tskit

        ts_dir = jdir / "trees"
        ts_dir.mkdir(exist_ok=True)
        for k_idx in range(10, 25):
            tf = ts_dir / f"post_{k_idx}.trees"
            if tf.exists():
                continue
            nf, bf, mf = (
                jdir / f"singer_out_nodes_{k_idx}.txt",
                jdir / f"singer_out_branches_{k_idx}.txt",
                jdir / f"singer_out_muts_{k_idx}.txt",
            )
            if not (nf.exists() and bf.exists() and mf.exists()):
                continue
            node_time = np.loadtxt(nf)
            edge_span = np.loadtxt(bf)
            edge_span = edge_span[edge_span[:, 2] >= 0, :]
            length = float(np.max(edge_span[:, 1]))
            tables = tskit.TableCollection(sequence_length=length)
            prev_t = -1.0
            for t in node_time:
                if t == 0:
                    tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
                else:
                    t = max(prev_t + 1e-4, float(t))
                    tables.nodes.add_row(time=t)
                    prev_t = t
            tables.edges.set_columns(
                left=edge_span[:, 0],
                right=edge_span[:, 1],
                parent=edge_span[:, 2].astype(np.int32),
                child=edge_span[:, 3].astype(np.int32),
            )
            muts = np.loadtxt(mf)
            if muts.ndim == 1 and muts.size >= 4:
                muts = muts.reshape(1, -1)
            if muts.size >= 4:
                m_pos = muts[:, 0]
                m_node = muts[:, 1].astype(np.int32)
                m_nt = np.array([tables.nodes.time[n] for n in m_node])
                muts = muts[np.lexsort((-m_nt, m_pos))]
                last_pos = -1.0
                for row_m in muts:
                    pos_m = float(row_m[0])
                    if pos_m >= length:
                        continue
                    if pos_m != last_pos:
                        tables.sites.add_row(position=pos_m, ancestral_state="0")
                        last_pos = pos_m
                    tables.mutations.add_row(
                        site=tables.sites.num_rows - 1,
                        node=int(row_m[1]),
                        derived_state=str(int(row_m[3])),
                    )
            tables.sort()
            tables.build_index()
            tables.compute_mutation_parents()
            tables.tree_sequence().dump(str(tf))

        tree_files = sorted(ts_dir.glob("post_*.trees"))
        if not tree_files:
            return (rid, sname, "NO_TREES")
        grid = list(range(s_start + 500, s_end - 500, 1000))
        tmrca_acc = np.zeros(len(grid), dtype=np.float64)
        tmrca_cnt = np.zeros(len(grid), dtype=np.int32)
        for tf in tree_files:
            ts = tskit.load(str(tf))
            lo_t, hi_t = ts.first().interval.left, ts.sequence_length
            for gi, pos in enumerate(grid):
                p_rel = pos - s_start
                if lo_t <= p_rel < hi_t:
                    tr = ts.at(p_rel)
                    tmrca_acc[gi] += float(tr.time(tr.root))
                    tmrca_cnt[gi] += 1
        tmrca_mean = [float(a / max(1, c)) for a, c in zip(tmrca_acc, tmrca_cnt)]
        m_ivs = mask_by_chr.get(ch, [])
        near5, near15, far40 = [], [], []
        for pos, tv in zip(grid, tmrca_mean):
            if is_masked_pos1(m_ivs, pos):
                continue
            d = min(abs(pos - cs), abs(pos - ce))
            if d <= 5000:
                near5.append(tv)
            elif d <= 15000:
                near15.append(tv)
            elif d >= 35000:
                far40.append(tv)
        prof = {
            "rid": rid,
            "set": sname,
            "category": m["cat"],
            "n_snps": n_snps,
            "n_trees": len(tree_files),
            "s_start": s_start,
            "s_end": s_end,
            "tmrca_max_0_5kb": round(max(near5), 1) if near5 else 0.0,
            "tmrca_mean_0_5kb": round(float(np.mean(near5)), 1) if near5 else 0.0,
            "tmrca_mean_5_15kb": round(float(np.mean(near15)), 1) if near15 else 0.0,
            "tmrca_med_35_60kb": round(float(np.median(far40)), 1) if far40 else 0.0,
            "cliff_ratio_5kb_vs_far": round(max(near5) / max(1.0, float(np.median(far40))), 3)
            if near5 and far40
            else 0.0,
        }
        done_j.write_text(json.dumps(prof))
        return (rid, sname, "ok")

    singer_jobs = [(r, s) for r in fc_rids for s in ("CC_25", "TU_25", "MIX_30")]
    for r in (
        "FOCAL_I0052_A08_UMF2",
        "FOCAL_I0032_A03_UMF1",
        "FOCAL_I0065_A08_UMF2",
        "FOCAL_I0046_A03_RMF2",
        "CTRL_A03_01",
        "CTRL_A03_02",
        "CTRL_A08_01",
        "CTRL_A08_02",
    ):
        singer_jobs.append((r, "EA_25"))

    print(
        f"  Launching {len(singer_jobs)} SINGER Bayesian ARG runs across {workers} workers...",
        flush=True,
    )
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(run_singer_one, singer_jobs):
            if res[2] not in ("ok", "cached"):
                print("   [SINGER NOTE]", res, flush=True)
    print(f"  SINGER ARG completed in {(time.time() - t0) / 60:.1f} min!", flush=True)

    arg_rows = []
    for rid, sname in singer_jobs:
        pj = arg_dir / f"{rid}__{sname}/tmrca_profile.json"
        if not pj.exists():
            continue
        d = json.loads(pj.read_text())
        arg_rows.append(d)
    with open(out_dir / "04_v2_singer_arg_20islands_tmrca.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(arg_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(arg_rows)

    # CLUES2 eligibility criteria

    print("  [CLUES2] Running strictly 3-gate verified CLUES2 audit...", flush=True)
    import tskit

    pol_bol = polarizers["BolJZS"]

    CLUES_TARGETS = [
        (
            "I0052_State3_in_EA25",
            "FOCAL_I0052_A08_UMF2",
            "EA_25",
            lambda s: (
                1.0
                if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"
                else (
                    0.5
                    if "State3_Excised238bp" in kcalls.get(s, {}).get("I0052_A08_State", "")
                    else 0.0
                )
            ),
        ),
        (
            "I0052_State3_in_MIX30",
            "FOCAL_I0052_A08_UMF2",
            "MIX_30",
            lambda s: (
                1.0
                if kcalls.get(s, {}).get("I0052_A08_State") == "State3_Excised238bp"
                else (
                    0.5
                    if "State3_Excised238bp" in kcalls.get(s, {}).get("I0052_A08_State", "")
                    else 0.0
                )
            ),
        ),
        (
            "I0032_HG1_in_CC25",
            "FOCAL_I0032_A03_UMF1",
            "CC_25",
            lambda s: (
                1.0
                if kcalls.get(s, {}).get("I0032_c02") == "HG1_CC1"
                else (0.5 if "HG1_CC1" in kcalls.get(s, {}).get("I0032_c02", "") else 0.0)
            ),
        ),
        (
            "I0065_HG4_in_MIX30",
            "FOCAL_I0065_A08_UMF2",
            "MIX_30",
            lambda s: (
                1.0
                if kcalls.get(s, {}).get("I0065_c02") == "HG4_CX1"
                else (0.5 if "HG4_CX1" in kcalls.get(s, {}).get("I0065_c02", "") else 0.0)
            ),
        ),
        (
            "I0046_HG1_in_MIX30",
            "FOCAL_I0046_A03_RMF2",
            "MIX_30",
            lambda s: (
                1.0
                if kcalls.get(s, {}).get("I0046_c01_2clade") == "HG1_CC2"
                else (
                    0.5 if "HG1_CC2" in kcalls.get(s, {}).get("I0046_c01_2clade", "") else 0.0
                )
            ),
        ),
    ]

    clues_rows = []
    best_m = fsc_obj["best_model"]
    Ne_clues = max(20000, int(round(fsc_obj["models"][best_m]["best"]["N_TURNIP"] / 2.0)))

    for lbl, rid, sname, tfn in CLUES_TARGETS:
        jdir = arg_dir / f"{rid}__{sname}"
        sub_vcf = jdir / "input.vcf"
        if not sub_vcf.exists():
            continue
        m = manifest[rid]
        ch, cs, ce = m["chrom"], m["core_s0"] + 1, m["core_e0"]
        s_start = max(m["win_s0"] + 1, cs - 60000)

        s_all, poss_all, refs_all, alts_all, gt_all = read_vcf_region_gt(
            phase_dir / f"{rid}_phased260.vcf.gz", ch, max(1, cs - 25000), ce + 25000
        )
        disc_set = set(SINGER_SETS[sname])
        disc_idx = [i for i, s in enumerate(s_all) if s in disc_set]
        oos_idx = [i for i, s in enumerate(s_all) if s not in disc_set]
        y_disc = np.array([tfn(s_all[i]) for i in disc_idx], dtype=float)
        y_oos = np.array([tfn(s_all[i]) for i in oos_idx], dtype=float)

        # Restrict candidates to sites actually present in SINGER input.vcf
        singer_pos = set()
        with open(sub_vcf) as f:
            for ln in f:
                if ln and ln[0] != "#":
                    singer_pos.add(int(ln.split("\t", 3)[1]))

        best = None
        for i, pos in enumerate(poss_all):
            if int(pos) not in singer_pos:
                continue
            if min(abs(int(pos) - cs), abs(int(pos) - ce)) > 25000:
                continue
            xd = gt_all[i, disc_idx].astype(float)
            xo = gt_all[i, oos_idx].astype(float)
            if np.std(xd) < 1e-6 or np.std(xo) < 1e-6:
                continue
            af_alt = float(xd.mean() / 2.0)
            if af_alt < 0.08 or af_alt > 0.92:
                continue
            r_d = float(np.corrcoef(xd, y_disc)[0, 1])
            r_o = float(np.corrcoef(xo, y_oos)[0, 1])
            r2_d, r2_o = r_d * r_d, r_o * r_o
            if best is None or r2_o > best[0]:
                best = (r2_o, r2_d, r_d, int(pos), refs_all[i], alts_all[i], af_alt)

        if best is None:
            clues_rows.append({"target": lbl, "status": "NO_CANDIDATE_SNP"})
            continue
        r2_o, r2_d, r_d, pos, ref, alt, af_alt = best
        anc = pol_bol.ancestral_base(ch, pos, ref)
        og_ok = anc is not None and anc in (ref, alt)
        # Target allele is ALT if r_d > 0 else REF; derived allele is ALT if anc == REF else REF
        target_is_alt = r_d >= 0
        derived_is_alt = (anc == ref) if og_ok else None
        derived_matches_target = (target_is_alt == derived_is_alt) if og_ok else False

        # Gate C: Count single-mutation trees across 15 SINGER posterior trees
        rel_pos = pos - s_start
        ts_dir = jdir / "trees"
        tfs = sorted(ts_dir.glob("post_*.trees"))
        n_single_mut = 0
        for tf in tfs:
            ts = tskit.load(str(tf))
            for site in ts.sites():
                if abs(site.position - rel_pos) < 0.5:
                    if len(site.mutations) == 1:
                        n_single_mut += 1
                    break
        frac_single = n_single_mut / max(1, len(tfs))

        failed = []
        if r2_o < 0.80:
            failed.append(f"GATE_A_OOS_R2={r2_o:.3f}<0.80")
        if not og_ok:
            failed.append("GATE_B_NO_BOLJZS_OUTGROUP")
        elif not derived_matches_target:
            failed.append("GATE_B_TARGET_IS_ANCESTRAL_NOT_DERIVED")
        if frac_single < 0.80:
            failed.append(f"GATE_C_SINGLE_MUT={n_single_mut}/{len(tfs)}<80%")

        row = {
            "target": lbl,
            "rid": rid,
            "set": sname,
            "best_pos1": pos,
            "disc_r2": round(r2_d, 4),
            "oos_r2": round(r2_o, 4),
            "disc_r": round(r_d, 4),
            "alt_af": round(af_alt, 4),
            "boljzs_anc": anc or "UNPOLARIZED",
            "derived_matches_target": int(derived_matches_target),
            "single_mut_trees": f"{n_single_mut}/{len(tfs)}",
            "gate_status": "PASS_ALL_3_GATES" if not failed else "FAILED:" + "|".join(failed),
            "clues2_logLR": "GATED_OUT",
            "clues2_summary": "GATED_OUT",
        }
        if not failed:
            cdir = clues_dir / lbl
            cdir.mkdir(exist_ok=True)
            out_pref = cdir / lbl
            try:
                subprocess.run(
                    [
                        PY,
                        str(CLUES_DIR / "SingerToCLUES.py"),
                        "--position",
                        str(rel_pos),
                        "--tree_path",
                        str(ts_dir),
                        "--output",
                        str(out_pref),
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
                times_f = pathlib.Path(str(out_pref) + "_times.txt")
                if times_f.exists() and times_f.stat().st_size > 10:
                    pop_freq = af_alt if derived_is_alt else (1.0 - af_alt)
                    log_txt = subprocess.check_output(
                        [
                            PY,
                            str(CLUES_DIR / "inference.py"),
                            "--times",
                            str(times_f),
                            "--popFreq",
                            f"{pop_freq:.4f}",
                            "--N",
                            str(Ne_clues),
                            "--tCutoff",
                            "5000",
                            "--df",
                            "100",
                            "--out",
                            str(out_pref),
                        ],
                        text=True,
                        stderr=subprocess.STDOUT,
                    )
                    (cdir / "clues2.log").write_text(log_txt)
                    inf_f = pathlib.Path(str(out_pref) + "_inference.txt")
                    inf_str = (
                        inf_f.read_text().strip().replace("\n", " | ")
                        if inf_f.exists()
                        else log_txt.strip().splitlines()[-1]
                    )
                    m_lr = re.search(r"logLR\s*[:=]\s*([-0-9.eE]+)", log_txt)
                    row["clues2_logLR"] = m_lr.group(1) if m_lr else "NA"
                    row["clues2_summary"] = inf_str[:220]
            except Exception as e:
                row["clues2_summary"] = f"ERR:{e}"
        clues_rows.append(row)
        print(
            f"    [CLUES2] {lbl:22s}: oos_r2={r2_o:.3f} | single_mut={n_single_mut}/{len(tfs)} | {row['gate_status']}",
            flush=True,
        )

    with open(out_dir / "05_v2_clues2_strict_3gate_audit.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(clues_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(clues_rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort-tag", default="clean368")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    out_root = W5 / f"popgen_{args.cohort_tag}"
    vcf_dir = out_root / "vcfs"
    res_dir = out_root / "results"

    samples_meta = {
        r["taxa"]: r
        for r in csv.DictReader(open(res_dir / "00_v2_samples_manifest.tsv"), delimiter="\t")
    }
    callable_by_reg = {
        r["region_id"]: {
            k: (
                int(v)
                if k.startswith(("s0", "e0", "L_", "bp_"))
                else (float(v) if k.startswith("mean_") else v)
            )
            for k, v in r.items()
            if k != "region_id"
        }
        for r in csv.DictReader(
            open(res_dir / "00b_v2_empirical_callable_by_region.tsv"), delimiter="\t"
        )
    }
    manifest = {}
    with open(MANIFEST_TSV) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            manifest[r["region_id"]] = {
                "cat": r["category"],
                "chrom": r["chrom"],
                "win_s0": int(r["win_s0"]),
                "win_e0": int(r["win_e0"]),
                "core_s0": int(r["core_s0"]),
                "core_e0": int(r["core_e0"]),
            }
    mask_by_chr, _ = load_mask_intervals()

    print(
        f"[genealogy] Starting Demography, True-Outgroup ABBA-BABA, 60/60 Balancing & 20-Island ARG ({args.cohort_tag})...",
        flush=True,
    )
    fsc_obj, msp_null = run_demography_and_msprime(
        vcf_dir / "v2_neutral_main260_bi.vcf.gz",
        samples_meta,
        callable_by_reg,
        res_dir / "01_neutral_qc_pca/exclude_exhet_1e6.txt",
        res_dir / "04_demography_null",
    )
    polarizers, kcalls = run_true_outgroup_abba_and_dxy(
        vcf_dir / "v2_focal_ctrl_all_bi.vcf.gz",
        vcf_dir / "v2_neutral_all_bi.vcf.gz",
        samples_meta,
        manifest,
        mask_by_chr,
        res_dir / "02_kmer_panel/02_v2_kmer_calls_default_T2.tsv",
        res_dir / "05_true_outgroup_abba_dxy",
    )
    run_complete_balancing_scans(
        vcf_dir / "v2_focal_ctrl_main260_bi.vcf.gz",
        vcf_dir / "v2_neutral_main260_bi.vcf.gz",
        samples_meta,
        manifest,
        mask_by_chr,
        res_dir / "06_balancing_60of60",
        workers=args.workers,
    )
    run_phasing_singer_and_gated_clues2(
        vcf_dir / "v2_focal_ctrl_main260_bi.vcf.gz",
        samples_meta,
        manifest,
        mask_by_chr,
        fsc_obj,
        polarizers,
        kcalls,
        res_dir / "07_singer_arg_clues2",
        workers=args.workers,
    )
    print("\nGenealogy analyses complete.", flush=True)


if __name__ == "__main__":
    main()
