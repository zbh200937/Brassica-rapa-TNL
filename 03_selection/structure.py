"""Display mapped sites and substitution scores on the LRR."""

import csv
import gzip
import math
from pathlib import Path

import numpy as np
from PIL import Image
from pymol import cmd

BASE = Path(__file__).resolve().parents[1]
PDB_DIR = BASE / "data/02_phylogeny/structures/pdbs_all"
SITES_GZ = BASE / "data/03_selection/source/01_v2_95series_exact_sites.tsv.gz"
OUT_DIR = BASE / "output/structures/03_selection"
WORK_DIR = BASE / "output/structures/03_selection/intermediates"
OUT_DIR.mkdir(parents=True, exist_ok=True)
WORK_DIR.mkdir(parents=True, exist_ok=True)

ESM_MIN, ESM_MAX = -8.0, -1.5


def load_site_table(target_series):
    data = {sk: {} for sk in target_series}
    with gzip.open(SITES_GZ, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            sk = r["series_key"]
            if sk not in data:
                continue
            pos = int(r["pdb_pos"])
            plddt = float(r["plddt"]) if r["plddt"] not in ("", "NA", "nan") else 0.0
            esm = (
                float(r["esm_mean_llr"]) if r["esm_mean_llr"] not in ("", "NA", "nan") else -5.0
            )
            fubar = (
                float(r["fubar_pp_pos"]) if r["fubar_pp_pos"] not in ("", "NA", "nan") else 0.0
            )
            meme = float(r["meme_p"]) if r["meme_p"] not in ("", "NA", "nan") else 1.0
            is_pos = (plddt >= 70.0) and ((fubar >= 0.90) or (meme <= 0.05))
            data[sk][pos] = {
                "domain": r["domain"],
                "lrr_1d": r["lrr_1d_class"],
                "plddt": plddt,
                "esm": esm,
                "is_pos": is_pos,
            }
    return data


def write_esm_bfactor_pdb(
    in_pdb: Path, out_pdb: Path, site_map: dict, res_lo: int, res_hi: int
):
    """Subset LRR residues and write clamped ESM_LLR into B-factor column."""
    lines = []
    with open(in_pdb) as f:
        for line in f:
            if line.startswith("ATOM"):
                resn = int(line[22:26].strip())
                if res_lo <= resn <= res_hi:
                    esm = site_map.get(resn, {}).get("esm", -5.0)
                    esm_c = max(ESM_MIN, min(ESM_MAX, esm))
                    new_line = f"{line[:60]}{esm_c:6.2f}{line[66:]}"
                    lines.append(new_line)
            elif line.startswith(("TER", "END")):
                lines.append(line)
    with open(out_pdb, "w") as out:
        out.writelines(lines)


def get_ca_coords(pdb_path: Path):
    coords = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                resn = int(line[22:26].strip())
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords[resn] = np.array([x, y, z], dtype=float)
    return coords


def compute_concave_frame(coords: dict, site_map: dict):
    """Return 3x3 rotation matrix R (rows = new X, Y, Z axes) that puts:
    - X axis along N -> C span of the LRR horseshoe
    - Z axis facing out of the concave beta-sheet toward the camera
    - Y axis completing right-handed frame (arch curvature upward)
    """
    res_sorted = sorted(coords.keys())
    all_pts = np.array([coords[r] for r in res_sorted])
    center = all_pts.mean(axis=0)

    n_k = max(20, len(res_sorted) // 6)
    n_term = np.array([coords[r] for r in res_sorted[:n_k]]).mean(axis=0)
    c_term = np.array([coords[r] for r in res_sorted[-n_k:]]).mean(axis=0)

    # PCA for principal horseshoe length axis, oriented N -> C
    centered = all_pts - center
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    x_axis = vt[0]
    if np.dot(x_axis, c_term - n_term) < 0:
        x_axis = -x_axis
    x_axis = x_axis / np.linalg.norm(x_axis)

    # Concave direction: from convex outer helices (LRR_nonbeta) to concave beta-sheet (LRR_beta_exposed)
    exp_pts = np.array(
        [
            coords[r]
            for r in res_sorted
            if site_map.get(r, {}).get("lrr_1d") == "LRR_beta_exposed"
        ]
    )
    non_pts = np.array(
        [coords[r] for r in res_sorted if site_map.get(r, {}).get("lrr_1d") == "LRR_nonbeta"]
    )
    z_raw = exp_pts.mean(axis=0) - non_pts.mean(axis=0)
    z_axis = z_raw - np.dot(z_raw, x_axis) * x_axis
    z_axis = z_axis / np.linalg.norm(z_axis)

    y_axis = np.cross(z_axis, x_axis)
    y_axis = y_axis / np.linalg.norm(y_axis)
    # Re-orthogonalize z
    z_axis = np.cross(x_axis, y_axis)
    z_axis = z_axis / np.linalg.norm(z_axis)

    # Slight ergonomic tilt (pitch 32 deg around X, yaw -10 deg around Y) to display both horseshoe curve and concave beta-sheet clearly
    R_base = np.vstack([x_axis, y_axis, z_axis])
    a_x = math.radians(32.0)
    a_y = math.radians(-8.0)
    Rx = np.array(
        [
            [1, 0, 0],
            [0, math.cos(a_x), -math.sin(a_x)],
            [0, math.sin(a_x), math.cos(a_x)],
        ]
    )
    Ry = np.array(
        [
            [math.cos(a_y), 0, math.sin(a_y)],
            [0, 1, 0],
            [-math.sin(a_y), 0, math.cos(a_y)],
        ]
    )
    R_final = Rx @ Ry @ R_base
    return center, R_final


def transform_pdb(in_pdb: Path, out_pdb: Path, center: np.ndarray, R: np.ndarray):
    out_lines = []
    with open(in_pdb) as f:
        for line in f:
            if line.startswith("ATOM"):
                v = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                vp = R @ (v - center)
                out_lines.append(f"{line[:30]}{vp[0]:8.3f}{vp[1]:8.3f}{vp[2]:8.3f}{line[54:]}")
            else:
                out_lines.append(line)
    with open(out_pdb, "w") as out:
        out.writelines(out_lines)


def setup_studio_style():
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("ray_trace_mode", 0)
    cmd.set("ray_shadows", 1)
    cmd.set("ray_shadow_decay_factor", 0.18)
    cmd.set("ambient", 0.34)
    cmd.set("direct", 0.56)
    cmd.set("reflect", 0.25)
    cmd.set("specular", 0.16)
    cmd.set("shininess", 18.0)
    cmd.set("light_count", 2)
    cmd.set("light", [-0.35, 0.45, -1.0])
    cmd.set("light2", [0.45, -0.25, -0.75])
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_loop_radius", 0.27)
    cmd.set("cartoon_rect_length", 1.40)
    cmd.set("cartoon_rect_width", 0.44)
    cmd.set("cartoon_oval_length", 1.28)
    cmd.set("cartoon_oval_width", 0.30)
    cmd.set("surface_quality", 1)
    cmd.set("transparency_mode", 2)
    cmd.set("sphere_quality", 3)
    cmd.set("sphere_scale", 0.88)


def main():
    site_data = load_site_table(["N04__I0026.c01", "N37__I0020.c01"])

    n04_raw = WORK_DIR / "n04_lrr_bfac.pdb"
    n37_raw = WORK_DIR / "n37_lrr_bfac.pdb"
    write_esm_bfactor_pdb(
        PDB_DIR / "HY_N04__I0026_c01.pdb", n04_raw, site_data["N04__I0026.c01"], 74, 436
    )
    write_esm_bfactor_pdb(
        PDB_DIR / "HY_N37__I0020_c01.pdb", n37_raw, site_data["N37__I0020.c01"], 66, 384
    )

    # Pre-orient N04 so concave beta-sheet faces camera cleanly, N -> C left to right
    coords_n04 = get_ca_coords(n04_raw)
    center, R = compute_concave_frame(coords_n04, site_data["N04__I0026.c01"])
    n04_oriented = WORK_DIR / "n04_lrr_oriented.pdb"
    transform_pdb(n04_raw, n04_oriented, center, R)

    cmd.reinitialize()
    cmd.set("max_threads", 2)
    setup_studio_style()

    # Define rich sequential blue-to-ice-white palette for ESM_LLR (deep constraint -> tolerant)
    cmd.set_color("esm_deep", [0.082, 0.196, 0.412])  # #153269 (strong constraint <= -8.0)
    cmd.set_color("esm_mid", [0.290, 0.545, 0.765])  # #4A8BC3 (-4.75)
    cmd.set_color("esm_light", [0.910, 0.945, 0.976])  # #E8F1F9 (tolerant >= -1.5)
    cmd.set_color("pos_red", [0.863, 0.149, 0.149])  # #DC2626 (positively selected residue)

    cmd.load(str(n04_oriented), "n04")
    cmd.load(str(n37_raw), "n37")

    # Align N37 strictly onto pre-oriented N04 LRR horseshoe
    aln = cmd.cealign("n04", "n37")
    print(f"cealign N37 -> N04 LRR: {aln}")

    cmd.dss("n04")
    cmd.dss("n37")
    for obj in ("n04", "n37"):
        cmd.hide("everything", obj)
        cmd.show("cartoon", obj)
        cmd.spectrum("b", "esm_deep esm_mid esm_light", obj, minimum=ESM_MIN, maximum=ESM_MAX)
        cmd.show("surface", obj)
        cmd.set("transparency", 0.78, obj)

    # Highlight positively selected strict LRR residues on N04 WITHOUT recoloring the underlying ESM-2 surface/cartoon
    n04_pos_res = sorted(
        [
            pos
            for pos, info in site_data["N04__I0026.c01"].items()
            if 74 <= pos <= 436 and info["is_pos"]
        ]
    )
    n37_pos_res = sorted(
        [
            pos
            for pos, info in site_data["N37__I0020.c01"].items()
            if 66 <= pos <= 384 and info["is_pos"]
        ]
    )
    print(
        f"Positively selected strict LRR sites: N04 = {len(n04_pos_res)}, N37 = {len(n37_pos_res)}"
    )
    assert len(n04_pos_res) == 41 and len(n37_pos_res) == 0

    sel_pos = "n04 and resi " + "+".join(map(str, n04_pos_res)) + " and name CA"
    cmd.select("n04_pos_ca", sel_pos)
    cmd.show("spheres", "n04_pos_ca")
    cmd.set("sphere_color", "pos_red", "n04_pos_ca")
    sel_sc = "n04 and resi " + "+".join(map(str, n04_pos_res)) + " and (sidechain or name CA)"
    cmd.select("n04_pos_sc", sel_sc)
    cmd.show("sticks", "n04_pos_sc")
    cmd.set("stick_radius", 0.21, "n04_pos_sc")
    cmd.set("stick_color", "pos_red", "n04_pos_sc")

    # Lock identical camera framing both superposed objects with comfortable margins
    cmd.reset()
    cmd.zoom("n04 or n37", buffer=3.5, complete=1)
    locked_view = cmd.get_view()

    W, H = 1600, 1280

    # Render N04 alone
    cmd.disable("n37")
    cmd.enable("n04")
    cmd.set_view(locked_view)
    p_n04 = WORK_DIR / "n04_concave.png"
    cmd.ray(W, H)
    cmd.png(str(p_n04), dpi=300)

    # Render N37 alone under 100% identical camera
    cmd.disable("n04")
    cmd.enable("n37")
    cmd.set_view(locked_view)
    p_n37 = WORK_DIR / "n37_concave.png"
    cmd.ray(W, H)
    cmd.png(str(p_n37), dpi=300)

    # Composite side-by-side onto clean pure white canvas with tight, symmetric crop
    im1 = Image.open(p_n04).convert("RGBA")
    im2 = Image.open(p_n37).convert("RGBA")

    # Compute union bounding box of non-transparent pixels across both renders so scale/alignment remain 100% locked
    b1 = im1.getbbox()
    b2 = im2.getbbox()
    x0 = max(0, min(b1[0], b2[0]) - 28)
    y0 = max(0, min(b1[1], b2[1]) - 28)
    x1 = min(W, max(b1[2], b2[2]) + 28)
    y1 = min(H, max(b1[3], b2[3]) + 28)

    c1 = im1.crop((x0, y0, x1, y1))
    c2 = im2.crop((x0, y0, x1, y1))

    gap = 48
    out_w = c1.width
    out_h = c1.height + c2.height + gap
    canvas = Image.new("RGBA", (out_w, out_h), (255, 255, 255, 255))
    canvas.alpha_composite(c1, (0, 0))
    canvas.alpha_composite(c2, (0, c1.height + gap))

    # Save individual tightly-cropped white-background PNGs for exact placement in R
    c1_white = Image.new("RGBA", c1.size, (255, 255, 255, 255))
    c1_white.alpha_composite(c1)
    c2_white = Image.new("RGBA", c2.size, (255, 255, 255, 255))
    c2_white.alpha_composite(c2)

    out_pair = OUT_DIR / "fig3c_lrr_pair_stacked.png"
    out_left = OUT_DIR / "fig3c_n04_crown_lrr.png"
    out_right = OUT_DIR / "fig3c_n37_deep_lrr.png"
    canvas.convert("RGB").save(out_pair, dpi=(300, 300))
    c1_white.convert("RGB").save(out_left, dpi=(300, 300))
    c2_white.convert("RGB").save(out_right, dpi=(300, 300))
    print(
        f"Saved studio renders: {out_pair} ({out_w}x{out_h} px), top & bottom ({c1.width}x{c1.height} px)"
    )


if __name__ == "__main__":
    main()
