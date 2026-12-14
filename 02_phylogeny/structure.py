"""Superpose the candidate C-JID folds on the RPP1 reference."""

from pathlib import Path

import pymol
from PIL import Image
from pymol import cmd

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data/02_phylogeny/structures"
OUT = BASE / "output/structures/02_phylogeny"
OUT.mkdir(parents=True, exist_ok=True)


def composite_rgba_crop(png_path: Path, box_ref=None, pad_frac: float = 0.05):
    im = Image.open(png_path).convert("RGBA")
    alpha = im.split()[3]
    bbox = alpha.getbbox() if box_ref is None else box_ref
    if bbox is None:
        return None
    x0, y0, x1, y1 = bbox
    w, h = im.size
    bw, bh = x1 - x0, y1 - y0
    px = int(round(bw * pad_frac))
    py = int(round(bh * pad_frac))
    cx0, cy0 = max(0, x0 - px), max(0, y0 - py)
    cx1, cy1 = min(w, x1 + px), min(h, y1 + py)
    cropped = im.crop((cx0, cy0, cx1, cy1))
    bg = Image.new("RGBA", cropped.size, (255, 255, 255, 255))
    bg.alpha_composite(cropped)
    out_rgb = bg.convert("RGB")
    out_rgb.save(png_path, dpi=(300, 300))
    return bbox


def main():
    pymol.finish_launching(["pymol", "-cq"])
    cmd.reinitialize()
    cmd.set("max_threads", 2)

    cmd.load(str(RAW / "7CRB_A_1082_1221.pdb"), "rpp1_raw")
    cmd.load(str(RAW / "pdbs_all/BROG_BrOG035_N40.pdb"), "n40_raw")
    cmd.load(str(RAW / "pdbs_all/BROG_BrOG092_N41.pdb"), "n41_raw")

    cmd.create("ref_cjid", "rpp1_raw and chain A and resi 1082-1221")
    cmd.create("n40_cjid", "n40_raw and resi 421-547")
    cmd.create("n41_cjid", "n41_raw and resi 414-545")
    cmd.delete("rpp1_raw")
    cmd.delete("n40_raw")
    cmd.delete("n41_raw")

    cmd.dss("all")
    r40 = cmd.cealign("ref_cjid", "n40_cjid")
    r41 = cmd.cealign("ref_cjid", "n41_cjid")
    print(f"cealign N40: n={r40['alignment_length']}, RMSD={r40['RMSD']:.2f} A")
    print(f"cealign N41: n={r41['alignment_length']}, RMSD={r41['RMSD']:.2f} A")

    # Studio colors harmonizing with Fig. 2
    cmd.set_color("col_ref", [0.44, 0.54, 0.68])  # cool slate-blue cryo-EM scaffold
    cmd.set_color("col_n40", [0.92, 0.56, 0.16])  # warm rich amber for Basal N40
    cmd.set_color("col_n41", [0.82, 0.22, 0.12])  # crisp coral-vermilion for Basal N41

    cmd.hide("everything", "all")
    cmd.show("cartoon", "all")
    cmd.color("col_ref", "ref_cjid")
    cmd.color("col_n40", "n40_cjid")
    cmd.color("col_n41", "n41_cjid")

    cmd.set("cartoon_transparency", 0.45, "ref_cjid")
    cmd.set("cartoon_transparency", 0.0, "n40_cjid")
    cmd.set("cartoon_transparency", 0.0, "n41_cjid")

    # Silky studio 3D lighting (Nature Structural Biology style; pure alpha background)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("light_count", 2)
    cmd.set("ambient", 0.36)
    cmd.set("direct", 0.62)
    cmd.set("reflect", 0.42)
    cmd.set("specular", 0.32)
    cmd.set("spec_reflect", 0.30)
    cmd.set("shininess", 32)
    cmd.set("ray_trace_mode", 0)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_rect_length", 1.28)
    cmd.set("cartoon_rect_width", 0.30)
    cmd.set("cartoon_oval_length", 1.18)
    cmd.set("cartoon_oval_width", 0.24)
    cmd.set("cartoon_loop_radius", 0.18)
    cmd.set("cartoon_sampling", 14)

    # Lock ONE optimal camera orientation showing full jelly-roll beta-sandwich
    cmd.orient("ref_cjid")
    cmd.turn("y", 18)
    cmd.turn("x", -10)
    cmd.zoom("all", 2.5)
    view_mat = cmd.get_view()

    # Render 1: 7CRB + N40
    cmd.disable("n41_cjid")
    cmd.enable("ref_cjid")
    cmd.enable("n40_cjid")
    cmd.set_view(view_mat)
    p40 = OUT / "fig2c_7crb_n40.png"
    cmd.ray(1600, 1200)
    cmd.png(str(p40), dpi=300)

    cmd.disable("n40_cjid")
    cmd.enable("ref_cjid")
    cmd.enable("n41_cjid")
    cmd.set_view(view_mat)
    p41 = OUT / "fig2c_7crb_n41.png"
    cmd.ray(1600, 1200)
    cmd.png(str(p41), dpi=300)

    im40 = Image.open(p40).convert("RGBA")
    im41 = Image.open(p41).convert("RGBA")
    b40 = im40.split()[3].getbbox()
    b41 = im41.split()[3].getbbox()
    shared_box = (
        min(b40[0], b41[0]),
        min(b40[1], b41[1]),
        max(b40[2], b41[2]),
        max(b40[3], b41[3]),
    )
    composite_rgba_crop(p40, box_ref=shared_box, pad_frac=0.05)
    composite_rgba_crop(p41, box_ref=shared_box, pad_frac=0.05)

    # Also build one clean side-by-side stitched plate (exact identical scale)
    s40 = Image.open(p40)
    s41 = Image.open(p41)
    gap = int(round(s40.width * 0.08))
    plate = Image.new("RGB", (s40.width + s41.width + gap, s40.height), (255, 255, 255))
    plate.paste(s40, (0, 0))
    plate.paste(s41, (s40.width + gap, 0))
    plate_path = OUT / "fig2c_cjid_pair_studio.png"
    plate.save(plate_path, dpi=(300, 300))
    print(f"C-JID superpositions {plate.size} saved to {plate_path}")


if __name__ == "__main__":
    main()
