"""Fit the demographic models with callable-site and SNP-conditioned likelihoods."""

import collections
import csv
import gzip
import json
import math
import os
import pathlib
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

BASE = pathlib.Path(__file__).resolve().parents[2]
EXTERNAL = pathlib.Path(os.environ.get("TNL_EXTERNAL", BASE / "external"))

WORKERS = max(1, int(os.environ.get("THREADS", "2")))
W4 = BASE / "data/04_local_history/regions"
W5 = BASE / "output/population"
TOOLS = EXTERNAL / "tools"

BCFTOOLS = "bcftools"
FSC28 = "fsc28"
MANIFEST = W4 / "01_v2_regions_manifest.tsv"
POP_ROOT = W5 / "popgen_clean368"
VCF_NEUT = POP_ROOT / "vcfs/v2_neutral_main260_bi.vcf.gz"
SAMP_TSV = POP_ROOT / "results/00_v2_samples_manifest.tsv"
EXHET_F = POP_ROOT / "results/01_neutral_qc_pca/exclude_exhet_1e6.txt"
OUT = POP_ROOT / "results/04b_calibrated_demography_v2_2"
OUT.mkdir(parents=True, exist_ok=True)


def build_exact_neutral_callable_mask(samples_meta, neut_regs):
    """Exact 1-bp difference-array callable mask across 146 NEUT_ regions."""
    by_chr = collections.defaultdict(list)
    r_info = {}
    for rid, ch, s0, e0 in neut_regs:
        by_chr[ch].append((s0, e0, rid))
        r_info[rid] = (ch, s0, e0, e0 - s0)
    for ch in by_chr:
        by_chr[ch].sort()

    diff_all = {rid: np.zeros(e0 - s0 + 1, dtype=np.int32) for rid, ch, s0, e0 in neut_regs}
    diff_tu = {rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in neut_regs}
    diff_cc = {rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in neut_regs}
    diff_ea = {rid: np.zeros(e0 - s0 + 1, dtype=np.int16) for rid, ch, s0, e0 in neut_regs}

    n_260 = n_tu = n_cc = n_ea = 0
    for taxa, info in samples_meta.items():
        if info["cohort"] != "reseq_panel_260":
            continue
        n_260 += 1
        m = info["morphotype"]
        is_tu = m == "Turnip"
        is_cc = m == "Chinese cabbage"
        is_ea = m in ("Oilseed", "Pak choi", "Caixin", "Wutacai")
        if is_tu:
            n_tu += 1
        if is_cc:
            n_cc += 1
        if is_ea:
            n_ea += 1
        cal_p = W5 / "callable_beds" / f"{taxa}__{info['srr']}.callable_dp3.bed.gz"
        with gzip.open(cal_p, "rt") as f:
            for ln in f:
                p = ln.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                ch, a, b = p[0], int(p[1]), int(p[2])
                regs = by_chr.get(ch)
                if not regs:
                    continue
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

    min_260 = int(math.ceil(0.85 * n_260))
    mask_by_rid = {}
    tot_bp = 0
    for rid, (ch, s0, e0, L) in r_info.items():
        c_all = np.cumsum(diff_all[rid][:-1])
        c_tu = np.cumsum(diff_tu[rid][:-1])
        c_cc = np.cumsum(diff_cc[rid][:-1])
        c_ea = np.cumsum(diff_ea[rid][:-1])
        ok = (c_all >= min_260) & (c_tu >= 15) & (c_cc >= 15) & (c_ea >= 15)
        mask_by_rid[rid] = ok
        tot_bp += int(ok.sum())
    print(
        f"  [CallableMask] Exact main_260 (n={n_260}, TU={n_tu}, CC={n_cc}, EA={n_ea}) callable bp = {tot_bp:,}",
        flush=True,
    )
    return mask_by_rid, by_chr, tot_bp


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


def run_fsc_suite(
    suite_name, use_minus0, fixed_n_tu, sfs_10, sfs_20, sfs_21, proj_n, suite_dir
):
    suite_dir.mkdir(parents=True, exist_ok=True)
    if fixed_n_tu is None:
        ntu_line = "1 N_TURNIP  logunif 20000 5000000 output"
        n_par_m0, n_par_m1 = 7, 10
    else:
        ntu_line = ""
        n_par_m0, n_par_m1 = 6, 9

    def make_est(with_mig):
        lines = ["[PARAMETERS]"]
        if fixed_n_tu is None:
            lines.append("1 N_TURNIP  logunif 50000 5000000 output")
        lines += [
            "1 N_CHINCAB logunif 5000  3000000 output",
            "1 N_EANHEAD logunif 5000  3000000 output",
            "1 N_ROOT    logunif 50000 8000000 output",
            "1 N_EANC    logunif 5000  3000000 output",
            "1 T_CC_EA   logunif 50    200000  output",
            "1 T_PLUS    logunif 50    400000  output",
        ]
        if with_mig:
            lines += [
                "0 MIG_TC    logunif 1e-8  5e-3    output",
                "0 MIG_TE    logunif 1e-8  5e-3    output",
                "0 MIG_CE    logunif 1e-8  5e-3    output",
            ]
        lines += [
            "[COMPLEX PARAMETERS]",
            "1 T_TU_EA  = T_CC_EA + T_PLUS   output",
            "0 RES_EANC = N_EANC / N_EANHEAD hide",
        ]
        if fixed_n_tu is None:
            lines.append("0 RES_ROOT = N_ROOT / N_TURNIP  hide")
        else:
            lines.append(f"0 RES_ROOT = N_ROOT / {fixed_n_tu} hide")
        return "\n".join(lines) + "\n"

    ntu_tpl = "N_TURNIP" if fixed_n_tu is None else str(fixed_n_tu)
    tpl_m0 = f"""//Number of population samples (demes)
3
//Population effective sizes (number of genes)
{ntu_tpl}
N_CHINCAB
N_EANHEAD
//Sample sizes
{proj_n}
{proj_n}
{proj_n}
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
"""
    tpl_m1 = f"""//Number of population samples (demes)
3
//Population effective sizes (number of genes)
{ntu_tpl}
N_CHINCAB
N_EANHEAD
//Sample sizes
{proj_n}
{proj_n}
{proj_n}
//Growth rates
0
0
0
//Number of migration matrices
2
//Migration matrix 0: symmetric contemporary migration
0      MIG_TC MIG_TE
MIG_TC 0      MIG_CE
MIG_TE MIG_CE 0
//Migration matrix 1: ancestral TU <-> EA_anc migration after CC+EA merge
0      0      MIG_TE
0      0      0
MIG_TE 0      0
//historical event
2 historical event
T_CC_EA 1 2 1 RES_EANC 0 1
T_TU_EA 2 0 1 RES_ROOT 0 0
//Number of independent loci
1 0
//Per chromosome: Number of linkage blocks
1
//per Block
FREQ 1 0 7e-9 OUTEXP
"""

    MODELS = [
        ("M0_nomig", n_par_m0, tpl_m0, make_est(False)),
        ("M1_symmig", n_par_m1, tpl_m1, make_est(True)),
    ]
    res_models = {}
    for mname, n_par, tpl_txt, est_txt in MODELS:
        mdir = suite_dir / mname
        mdir.mkdir(exist_ok=True)
        write_joint_maf(mdir / f"{mname}_jointMAFpop1_0.obs", sfs_10, 1, 0)
        write_joint_maf(mdir / f"{mname}_jointMAFpop2_0.obs", sfs_20, 2, 0)
        write_joint_maf(mdir / f"{mname}_jointMAFpop2_1.obs", sfs_21, 2, 1)
        (mdir / f"{mname}.tpl").write_text(tpl_txt)
        (mdir / f"{mname}.est").write_text(est_txt)

        def run_seed(idx):
            seed = 1001 + idx * 137 + (0 if mname == "M0_nomig" else 5000)
            rdir = mdir / f"seed_{seed}"
            rdir.mkdir(exist_ok=True)
            for fn in (
                f"{mname}.tpl",
                f"{mname}.est",
                f"{mname}_jointMAFpop1_0.obs",
                f"{mname}_jointMAFpop2_0.obs",
                f"{mname}_jointMAFpop2_1.obs",
            ):
                shutil.copy2(mdir / fn, rdir / fn)
            cmd = [
                FSC28,
                "-t",
                f"{mname}.tpl",
                "-e",
                f"{mname}.est",
                "-m",
                "-n",
                "50000",
                "-L",
                "40",
                "-s0",
                "-M",
                "-c",
                "4",
                "-r",
                str(seed),
                "-q",
            ]
            if use_minus0:
                cmd.insert(6, "-0")
            t0 = time.time()
            subprocess.run(cmd, cwd=str(rdir), check=True)
            dt = round(time.time() - t0, 1)
            bl = rdir / mname / f"{mname}.bestlhoods"
            if not bl.exists():
                return None
            lines = bl.read_text().strip().splitlines()
            d = {k: float(v) for k, v in zip(lines[0].split("\t"), lines[1].split("\t"))}
            if fixed_n_tu is not None:
                d["N_TURNIP"] = float(fixed_n_tu)
            d["seed"] = seed
            d["elapsed_s"] = dt
            d["delta_lhood"] = round(d["MaxObsLhood"] - d["MaxEstLhood"], 3)
            # Composite-likelihood AIC (CLIC-style)
            d["cAIC"] = round(2.0 * n_par - 2.0 * d["MaxEstLhood"] * math.log(10.0), 2)
            return d

        print(
            f"  [fsc28:{suite_name}] Running 8 explicit seeds for {mname} (use_minus0={use_minus0}, fixed_N_TU={fixed_n_tu})...",
            flush=True,
        )
        with ThreadPoolExecutor(max_workers=min(8, WORKERS)) as ex:
            reps = [r for r in ex.map(run_seed, range(8)) if r is not None]
        reps.sort(key=lambda x: x["MaxEstLhood"], reverse=True)
        res_models[mname] = {"n_params": n_par, "best": reps[0], "all_8_seeds": reps}
        b = reps[0]
        print(
            f"    -> {mname} BEST (seed={b['seed']}): MaxEst={b['MaxEstLhood']:.2f} (Δobs={b['delta_lhood']:.1f}) | "
            f"N_TU(2Ne)={b['N_TURNIP']:.0f}, N_CC={b['N_CHINCAB']:.0f}, N_EA={b['N_EANHEAD']:.0f}, "
            f"T_CC_EA={b['T_CC_EA']:.0f}, T_TU_EA={b['T_TU_EA']:.0f}",
            flush=True,
        )

    return {
        "suite": suite_name,
        "use_minus0": use_minus0,
        "fixed_N_TURNIP_haploid": fixed_n_tu,
        "models": res_models,
        "delta_cAIC_M0_minus_M1": round(
            res_models["M0_nomig"]["best"]["cAIC"] - res_models["M1_symmig"]["best"]["cAIC"], 2
        ),
        "delta_log10L_M1_minus_M0": round(
            res_models["M1_symmig"]["best"]["MaxEstLhood"]
            - res_models["M0_nomig"]["best"]["MaxEstLhood"],
            3,
        ),
    }


def main():
    t_start = time.time()
    samples_meta = {r["taxa"]: r for r in csv.DictReader(open(SAMP_TSV), delimiter="\t")}
    neut_regs = []
    with open(MANIFEST) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["region_id"].startswith("NEUT_"):
                neut_regs.append(
                    (r["region_id"], r["chrom"], int(r["win_s0"]), int(r["win_e0"]))
                )

    mask_by_rid, by_chr, callable_bp = build_exact_neutral_callable_mask(
        samples_meta, neut_regs
    )

    # Filter HWE excess-het
    ex_set = set()
    if EXHET_F.exists():
        for ln in EXHET_F.read_text().splitlines():
            if ":" in ln:
                ch, ps = ln.strip().split(":", 1)
                ex_set.add((ch, int(ps)))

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
    for pnm, plist in [("TU", TU), ("CC", CC), ("EA", EA)]:
        (OUT / f"pop_{pnm}.txt").write_text("\n".join(plist) + "\n")

    def in_callable_mask(ch, pos1):
        regs = by_chr.get(ch)
        if not regs:
            return False
        p0 = pos1 - 1
        lo, hi = 0, len(regs)
        while lo < hi:
            mid = (lo + hi) // 2
            if regs[mid][1] <= p0:
                lo = mid + 1
            else:
                hi = mid
        if lo < len(regs):
            s0, e0, rid = regs[lo]
            if s0 <= p0 < e0:
                return bool(mask_by_rid[rid][p0 - s0])
        return False

    def extract_pop(pnm):
        p1 = subprocess.Popen(
            [
                BCFTOOLS,
                "view",
                "-S",
                str(OUT / f"pop_{pnm}.txt"),
                "--threads",
                "4",
                "-Ou",
                str(VCF_NEUT),
            ],
            stdout=subprocess.PIPE,
        )
        p2 = subprocess.Popen(
            [BCFTOOLS, "query", "-f", "%CHROM\t%POS\t%AC\t%AN\n"],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
            bufsize=1 << 20,
        )
        p1.stdout.close()
        acs, ans, keep_mask = [], [], []
        n_tot = n_off = 0
        for ln in p2.stdout:
            ch, ps, a, b = ln.rstrip("\n").split("\t")
            p1i = int(ps)
            if (ch, p1i) in ex_set:
                continue
            n_tot += 1
            ok_m = in_callable_mask(ch, p1i)
            if not ok_m:
                n_off += 1
            acs.append(int(a))
            ans.append(int(b))
            keep_mask.append(ok_m)
        p2.wait()
        p1.wait()
        return (
            pnm,
            np.array(acs, dtype=np.int32),
            np.array(ans, dtype=np.int32),
            np.array(keep_mask, dtype=bool),
            n_tot,
            n_off,
        )

    with ThreadPoolExecutor(max_workers=min(3, WORKERS)) as ex:
        pop_res = {r[0]: r[1:] for r in ex.map(extract_pop, ["TU", "CC", "EA"])}

    PROJ_N = 30
    ac0, an0, mk0, nt0, noff0 = pop_res["TU"]
    ac1, an1, _, _, _ = pop_res["CC"]
    ac2, an2, _, _, _ = pop_res["EA"]
    ok_an = (an0 >= PROJ_N) & (an1 >= PROJ_N) & (an2 >= PROJ_N)
    n_before_mask = int(ok_an.sum())
    ok = ok_an & mk0
    n_after_mask = int(ok.sum())
    print(
        f"  [SameMaskSFS] AN>=30 SNPs before callable filter = {n_before_mask:,} | off-mask removed = {n_before_mask - n_after_mask:,} | strictly inside mask = {n_after_mask:,}",
        flush=True,
    )

    ac0, an0 = ac0[ok], an0[ok]
    ac1, an1 = ac1[ok], an1[ok]
    ac2, an2 = ac2[ok], an2[ok]

    def exact_pi(ac, an, L_bp):
        p = ac / an
        num = np.sum(2.0 * p * (1.0 - p) * an / np.maximum(1, an - 1))
        return float(num / L_bp)

    pi_tu = exact_pi(ac0, an0, callable_bp)
    pi_cc = exact_pi(ac1, an1, callable_bp)
    pi_ea = exact_pi(ac2, an2, callable_bp)
    n_tu_emp_hap = int(round(pi_tu / (2.0 * 7e-9)))  # 2*Ne = pi / (2*mu)
    print(
        f"  [SameMaskPi] TU={pi_tu:.6f} (emp 2Ne={n_tu_emp_hap:,}), CC={pi_cc:.6f}, EA={pi_ea:.6f}",
        flush=True,
    )

    # Project 2D folded SFS (20 hypergeometric replicates)
    rng = np.random.default_rng(20261205)
    sfs_10 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    sfs_20 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    sfs_21 = np.zeros((PROJ_N + 1, PROJ_N + 1), dtype=np.float64)
    N_REP = 20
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
    for mat in (sfs_10, sfs_20, sfs_21):
        seg = mat.sum() - mat[0, 0]
        mat[0, 0] = max(1.0, callable_bp - seg)

    suite_A = run_fsc_suite(
        "SuiteA_FullSFS_WithMonomorphic",
        False,
        None,
        sfs_10,
        sfs_20,
        sfs_21,
        PROJ_N,
        OUT / "SuiteA_FullSFS",
    )
    suite_B = run_fsc_suite(
        "SuiteB_CondSFS_FixedEmpNTurnip",
        True,
        n_tu_emp_hap,
        sfs_10,
        sfs_20,
        sfs_21,
        PROJ_N,
        OUT / "SuiteB_FixedNTU",
    )

    import msprime

    def check_gof_and_null(best_p, label):
        N_tu = max(1000.0, best_p["N_TURNIP"] / 2.0)
        N_cc = max(1000.0, best_p["N_CHINCAB"] / 2.0)
        N_ea = max(1000.0, best_p["N_EANHEAD"] / 2.0)
        N_eaanc = max(1000.0, best_p["N_EANC"] / 2.0)
        N_anc = max(1000.0, best_p["N_ROOT"] / 2.0)
        T_ce = max(50.0, best_p["T_CC_EA"])
        T_te = max(T_ce + 50.0, best_p["T_TU_EA"])
        mig_tc = best_p.get("MIG_TC", 0.0)
        mig_te = best_p.get("MIG_TE", 0.0)
        mig_ce = best_p.get("MIG_CE", 0.0)

        def make_dem():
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
            return dem

        def sim_rep(sd):
            dem = make_dem()
            ts = msprime.sim_ancestry(
                samples={"TU": 25, "CC": 25, "EA": 25},
                demography=dem,
                sequence_length=135000,
                recombination_rate=1.05e-8,
                random_seed=sd,
            )
            mts = msprime.sim_mutations(ts, rate=7e-9, random_seed=sd + 50000)
            s_tu = list(mts.samples(population=0))
            s_cc = list(mts.samples(population=1))
            s_ea = list(mts.samples(population=2))
            s_mix = s_tu[:20] + s_cc[:20] + s_ea[:20]
            pi_t = float(mts.diversity(sample_sets=s_tu))
            pi_c = float(mts.diversity(sample_sets=s_cc))
            pi_e = float(mts.diversity(sample_sets=s_ea))
            out_r = {"pi_TU": pi_t, "pi_CC": pi_c, "pi_EA": pi_e}
            for tag, sset in [
                ("TU_25", s_tu),
                ("CC_25", s_cc),
                ("EA_25", s_ea),
                ("MIX_30", s_mix),
            ]:
                sub_ts = mts.simplify(sset)
                tms = [
                    float(sub_ts.at(p).time(sub_ts.at(p).root))
                    for p in range(500, 134500, 1000)
                ]
                near5 = [
                    tms[i]
                    for i in range(len(tms))
                    if 5000 <= abs((i * 1000 + 500) - 67500) <= 10000
                ]
                far40 = [
                    tms[i] for i in range(len(tms)) if abs((i * 1000 + 500) - 67500) >= 40000
                ]
                out_r[f"max_tmrca_{tag}"] = max(tms)
                out_r[f"med_tmrca_{tag}"] = float(np.median(tms))
                out_r[f"cliff_{tag}"] = max(near5) / max(1.0, float(np.median(far40)))
            return out_r

        print(
            f"  [msprime:{label}] Simulating 200 x 135 kb matched-sample (25/25/25 & MIX_30) replicates...",
            flush=True,
        )
        with ProcessPoolExecutor(max_workers=min(16, WORKERS)) as ex:
            sims = list(ex.map(sim_rep, range(7001, 7201)))
        summ = {
            "label": label,
            "pred_mean_pi_TU": round(float(np.mean([r["pi_TU"] for r in sims])), 6),
            "pred_mean_pi_CC": round(float(np.mean([r["pi_CC"] for r in sims])), 6),
            "pred_mean_pi_EA": round(float(np.mean([r["pi_EA"] for r in sims])), 6),
            "obs_pi_TU": round(pi_tu, 6),
            "obs_pi_CC": round(pi_cc, 6),
            "obs_pi_EA": round(pi_ea, 6),
        }
        for tag in ("TU_25", "CC_25", "EA_25", "MIX_30"):
            mx = [r[f"max_tmrca_{tag}"] for r in sims]
            md = [r[f"med_tmrca_{tag}"] for r in sims]
            cf = [r[f"cliff_{tag}"] for r in sims]
            summ[tag] = {
                "med_tmrca_median": round(float(np.median(md)), 1),
                "max_tmrca_p95": round(float(np.percentile(mx, 95)), 1),
                "max_tmrca_max": round(float(np.max(mx)), 1),
                "cliff_p95": round(float(np.percentile(cf, 95)), 3),
                "cliff_max": round(float(np.max(cf)), 3),
            }
        return summ

    gof_A = check_gof_and_null(suite_A["models"]["M1_symmig"]["best"], "SuiteA_FullSFS_M1")
    gof_B = check_gof_and_null(suite_B["models"]["M1_symmig"]["best"], "SuiteB_FixedNTU_M1")

    final_obj = {
        "callable_bp_exact": int(callable_bp),
        "snps_AN30_before_mask": n_before_mask,
        "snps_off_mask_removed": n_before_mask - n_after_mask,
        "snps_same_mask": n_after_mask,
        "exact_same_mask_pi": {
            "TU": round(pi_tu, 6),
            "CC": round(pi_cc, 6),
            "EA": round(pi_ea, 6),
        },
        "empirical_N_TURNIP_haploid_2Ne": n_tu_emp_hap,
        "SuiteA_FullSFS_WithMonomorphic": suite_A,
        "SuiteB_CondSFS_FixedEmpNTurnip": suite_B,
        "msprime_matched_null_SuiteA": gof_A,
        "msprime_matched_null_SuiteB": gof_B,
        "total_elapsed_s": round(time.time() - t_start, 1),
    }
    (OUT / "01_v2_2_calibrated_fsc28_and_msprime.json").write_text(
        json.dumps(final_obj, indent=2)
    )
    print(f"Demographic fits completed in {final_obj['total_elapsed_s']}s! ===", flush=True)


if __name__ == "__main__":
    main()
