"""Display charged and aromatic residues on solvent-exposed surfaces."""

import math
from pathlib import Path

import numpy as np
from PIL import Image
from pymol import cmd

BASE = Path(__file__).resolve().parents[1]
PDB_DIR = BASE / "data/06_resistance/structures/n06_structures"
OUT_DIR = BASE / "output/structures/06_resistance"
WORK_DIR = BASE / "output/structures/06_resistance/intermediates"
OUT_DIR.mkdir(parents=True, exist_ok=True)
WORK_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    ("N06_I0047_PubAle1_ECD04", "fig6b_I0047_ECD04.png"),
    ("N06_I0047_PubAle2_OI1", "fig6b_I0047_OI1.png"),
    ("N06_I0047_PubAle3_DH40", "fig6b_I0047_DH40.png"),
    ("N06_I0036_PubAle1_ECD04", "fig6b_I0036_ECD04.png"),
    ("N06_I0036_PubAle2_Z1", "fig6b_I0036_Z1.png"),
    ("N06_I0036_PubAle3_MIZ1", "fig6b_I0036_MIZ1.png"),
]

MAX_ASA = {
    "ALA": 129.0,
    "ARG": 274.0,
    "ASN": 195.0,
    "ASP": 193.0,
    "CYS": 167.0,
    "GLN": 225.0,
    "GLU": 223.0,
    "GLY": 104.0,
    "HIS": 224.0,
    "ILE": 197.0,
    "LEU": 201.0,
    "LYS": 236.0,
    "MET": 224.0,
    "PHE": 240.0,
    "PRO": 159.0,
    "SER": 155.0,
    "THR": 172.0,
    "TRP": 285.0,
    "TYR": 263.0,
    "VAL": 174.0,
}


def compute_canonical_frame(pdb_path: Path):
    """Orient LRR horseshoe (resi 1-420):
    X = N -> C span along horseshoe
    Z = pointing out of the concave beta-sheet face toward camera (from H helices to S strands)
    Y = right-handed upward arch
    """
    cmd.reinitialize()
    cmd.set("max_threads", 2)
    cmd.load(str(pdb_path), "ref")
    cmd.dss("ref")
    ca_all, ca_strand, ca_helix = {}, [], []
    for a in cmd.get_model("ref and name CA and resi 1-420").atom:
        r = int(a.resi)
        v = np.array(a.coord, dtype=float)
        ca_all[r] = v
        if a.ss == "S":
            ca_strand.append(v)
        elif a.ss == "H":
            ca_helix.append(v)

    r_sorted = sorted(ca_all.keys())
    pts = np.array([ca_all[r] for r in r_sorted])
    center = pts.mean(axis=0)

    n_k = max(20, len(r_sorted) // 6)
    n_term = np.array([ca_all[r] for r in r_sorted[:n_k]]).mean(axis=0)
    c_term = np.array([ca_all[r] for r in r_sorted[-n_k:]]).mean(axis=0)

    _, _, vt = np.linalg.svd(pts - center, full_matrices=False)
    x_axis = vt[0]
    if np.dot(x_axis, c_term - n_term) < 0:
        x_axis = -x_axis
    x_axis = x_axis / np.linalg.norm(x_axis)

    # Concave face: from outer alpha-helices (convex back) toward inner beta-strands (concave front)
    z_raw = np.mean(ca_strand, axis=0) - np.mean(ca_helix, axis=0)
    z_axis = z_raw - np.dot(z_raw, x_axis) * x_axis
    z_axis = z_axis / np.linalg.norm(z_axis)

    y_axis = np.cross(z_axis, x_axis)
    y_axis = y_axis / np.linalg.norm(y_axis)
    z_axis = np.cross(x_axis, y_axis)
    z_axis = z_axis / np.linalg.norm(z_axis)

    # Ergonomic gentle tilt so both concave recognition groove and overall horseshoe curve read cleanly
    R_base = np.vstack([x_axis, y_axis, z_axis])
    a_x = math.radians(22.0)
    a_y = math.radians(-6.0)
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
    return center, Rx @ Ry @ R_base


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
    cmd.set("ray_shadow_decay_factor", 0.16)
    cmd.set("ambient", 0.36)
    cmd.set("direct", 0.56)
    cmd.set("reflect", 0.24)
    cmd.set("specular", 0.14)
    cmd.set("shininess", 16.0)
    cmd.set("light_count", 2)
    cmd.set("light", [-0.30, 0.42, -1.0])
    cmd.set("light2", [0.42, -0.22, -0.78])
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("surface_quality", 1)
    cmd.set("surface_mode", 0)
    cmd.set("solvent_radius", 1.4)
    cmd.set("transparency_mode", 2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_loop_radius", 0.24)


def main():
    ref_tid = TARGETS[0][0]
    ref_pdb = PDB_DIR / f"{ref_tid}.pdb"
    center, R = compute_canonical_frame(ref_pdb)
    ref_aligned = WORK_DIR / f"{ref_tid}_canonical.pdb"
    transform_pdb(ref_pdb, ref_aligned, center, R)

    # First align all 6 structures to the canonical reference and inspect global bounding box
    cmd.reinitialize()
    cmd.set("max_threads", 2)
    setup_studio_style()
    cmd.load(str(ref_aligned), ref_tid)

    cmd.set_color("surf_neutral", [0.91, 0.93, 0.96])  # clean cool pearl #E8EDF5
    cmd.set_color("surf_tail", [0.84, 0.87, 0.91])  # softer slate for low-pLDDT / C-JID tail
    cmd.set_color("surf_basic", [0.145, 0.388, 0.922])  # vivid cobalt blue #2563EB (K, R)
    cmd.set_color("surf_acidic", [0.863, 0.149, 0.149])  # vivid crimson-coral #DC2626 (D, E)
    cmd.set_color("surf_arom", [0.922, 0.580, 0.043])  # rich warm amber-gold #EB940B (F, Y, W)
    cmd.set_color("cart_inner", [0.58, 0.64, 0.72])

    for tid, _ in TARGETS[1:]:
        cmd.load(str(PDB_DIR / f"{tid}.pdb"), tid)
        # Structural alignment of LRR core onto canonical reference
        cmd.cealign(f"{ref_tid} and resi 1-420", f"{tid} and resi 1-420")

    # Compute per-object surface residue classes (pLDDT >= 70 & rSASA >= 0.25)
    # Orient the LRR and C-JID core without the disordered termini.
    sel_info = {}
    for tid, _ in TARGETS:
        plddt_map, resn_map = {}, {}
        for a in cmd.get_model(f"{tid} and name CA").atom:
            r = int(a.resi)
            plddt_map[r] = a.b
            resn_map[r] = a.resn.strip().upper()
        # Trim only very disordered N/C terminal tails (keep longest contiguous high-confidence fold)
        hi = [r for r, b in sorted(plddt_map.items()) if b >= 65.0]
        r_lo, r_hi = (min(hi), max(hi)) if hi else (1, max(plddt_map))
        # Calculate SASA on intact loaded structure
        cmd.set("dot_solvent", 1)
        cmd.set("dot_density", 2)
        cmd.get_area(tid, load_b=1)
        area_map = {}
        for a in cmd.get_model(tid).atom:
            r = int(a.resi)
            area_map[r] = area_map.get(r, 0.0) + a.b

        basic_res, acidic_res, arom_res = [], [], []
        for r, b in plddt_map.items():
            if r < r_lo or r > r_hi or b < 70.0:
                continue
            rsasa = area_map.get(r, 0.0) / MAX_ASA.get(resn_map[r], 200.0)
            if rsasa < 0.25:
                continue
            if resn_map[r] in ("LYS", "ARG"):
                basic_res.append(r)
            elif resn_map[r] in ("ASP", "GLU"):
                acidic_res.append(r)
            elif resn_map[r] in ("PHE", "TYR", "TRP"):
                arom_res.append(r)
        sel_info[tid] = (r_lo, r_hi, basic_res, acidic_res, arom_res)
        print(
            f"{tid:24s}: trim={r_lo}..{r_hi}, exposed basic={len(basic_res)}, acidic={len(acidic_res)}, arom={len(arom_res)}"
        )

        cmd.remove(f"{tid} and not resi {r_lo}-{r_hi}")

    # Set a SINGLE shared camera framing all 6 aligned objects identically
    cmd.hide("everything", "all")
    cmd.show("surface", "all")
    cmd.zoom("all", buffer=3.5, complete=1)
    shared_view = cmd.get_view()

    raw_pngs = []
    for tid, out_name in TARGETS:
        r_lo, r_hi, basic_res, acidic_res, arom_res = sel_info[tid]
        cmd.hide("everything", "all")
        cmd.show("cartoon", tid)
        cmd.color("cart_inner", tid)
        cmd.show("surface", tid)
        cmd.set("transparency", 0.08, tid)
        cmd.color("surf_neutral", tid)
        if basic_res:
            sel = "+".join(map(str, basic_res))
            cmd.color("surf_basic", f"{tid} and resi {sel}")
        if acidic_res:
            sel = "+".join(map(str, acidic_res))
            cmd.color("surf_acidic", f"{tid} and resi {sel}")
        if arom_res:
            sel = "+".join(map(str, arom_res))
            cmd.color("surf_arom", f"{tid} and resi {sel}")

        cmd.set_view(shared_view)
        raw_p = WORK_DIR / f"raw_{out_name}"
        cmd.png(str(raw_p), width=1100, height=820, dpi=300, ray=1)
        raw_pngs.append((raw_p, OUT_DIR / out_name))

    bboxes = []
    for raw_p, _ in raw_pngs:
        im = Image.open(raw_p).convert("RGBA")
        alpha = np.array(im)[:, :, 3]
        ys, xs = np.where(alpha > 8)
        bboxes.append((xs.min(), ys.min(), xs.max(), ys.max()))
    x0 = max(0, min(b[0] for b in bboxes) - 18)
    y0 = max(0, min(b[1] for b in bboxes) - 18)
    x1 = min(1100, max(b[2] for b in bboxes) + 18)
    y1 = min(820, max(b[3] for b in bboxes) + 18)
    print(f"Shared crop box: ({x0}, {y0}, {x1}, {y1}) -> size {x1 - x0}x{y1 - y0}")

    for raw_p, dst_p in raw_pngs:
        im = Image.open(raw_p).convert("RGBA").crop((x0, y0, x1, y1))
        im.save(dst_p)
        print("Saved:", dst_p)


if __name__ == "__main__":
    main()
