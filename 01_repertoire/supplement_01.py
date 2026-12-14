"""Draw the four steps used to curate TIR-family gene models."""

import subprocess
from pathlib import Path
from xml.sax.saxutils import escape

OUT_DIR = Path("output/figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)

SVG_PATH = OUT_DIR / "Supplementary_Fig1.svg"
PDF_PATH = OUT_DIR / "Supplementary_Fig1.pdf"
PNG_PATH = OUT_DIR / "Supplementary_Fig1.png"

# Canvas in SVG user units = pt (1 mm = 2.83464567 pt; 180 x 62 mm = 510.24 x 175.75 pt)
MM = 72.0 / 25.4
W_MM = 180.0
H_MM = 62.0
W = W_MM * MM  # 510.236 pt
H = H_MM * MM  # 175.748 pt

PAL = {
    "navy": "#14263C",
    "ink": "#1E293B",
    "ink_sub": "#475569",
    "ink_muted": "#64748B",
    "hairline": "#CBD5E1",
    "grid_soft": "#E2E8F0",
    # Domain gradients (top -> bottom) & crisp strokes
    "tir_top": "#5797D4",
    "tir_bot": "#316CA8",
    "tir_str": "#225080",
    "nb_top": "#35B396",
    "nb_bot": "#1C876E",
    "nb_str": "#146350",
    "lrr_top": "#E8925A",
    "lrr_bot": "#C96A2E",
    "lrr_str": "#964A1C",
    "cjid_top": "#937EC2",
    "cjid_bot": "#6D569E",
    "cjid_str": "#4E3C75",
    "rem_top": "#A3D4C8",
    "rem_bot": "#7EB8AA",
    "rem_str": "#4F8A7C",
    "stop": "#D13B52",
    "stop_dark": "#9E2438",
    # Stage accents
    "s1": "#425B76",
    "s1_soft": "#EEF3F8",
    "s1_top": "#F4F7FB",
    "s1_bot": "#FBFCFE",
    "s2": "#2A72B8",
    "s2_soft": "#E8F2FC",
    "s2_top": "#F0F7FE",
    "s2_bot": "#FAFDFE",
    "s3": "#C97524",
    "s3_soft": "#FDF3E6",
    "s3_top": "#FEF8F0",
    "s3_bot": "#FFFDFA",
    "s4": "#17856C",
    "s4_soft": "#E6F7F2",
    "s4_top": "#EFFAF6",
    "s4_bot": "#FAFEFC",
    # Provenance badge colors
    "prov_orig": "#CBD5E1",
    "prov_reproj": "#3B82C4",
    "prov_review": "#239B7E",
    "prov_denovo": "#8264B5",
}

FONT = "Arial, Helvetica, sans-serif"


def tx(
    x,
    y,
    s,
    size=6.0,
    weight="400",
    fill=PAL["ink"],
    anchor="start",
    italic=False,
    tracking=None,
    extra="",
):
    st = "italic" if italic else "normal"
    ls = f' letter-spacing="{tracking}"' if tracking else ""
    return (
        f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size:.2f}" '
        f'font-weight="{weight}" font-style="{st}" fill="{fill}" text-anchor="{anchor}"'
        f"{ls} {extra}>{escape(s)}</text>"
    )


def exon_capsule(
    x, y, w, h, grad_id, stroke, rx=2.2, arrow_right=False, dashed=False, opacity=1.0
):
    dash = ' stroke-dasharray="2.0,1.4"' if dashed else ""
    op = f' opacity="{opacity:.2f}"' if opacity < 1.0 else ""
    if not arrow_right or w < 5.0:
        return (
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'rx="{rx:.2f}" ry="{rx:.2f}" fill="url(#{grad_id})" stroke="{stroke}" '
            f'stroke-width="0.48"{dash}{op}/>'
        )
    tip = min(3.4, h * 0.45, w * 0.35)
    r = min(rx, h * 0.4)
    x0, x1, xm = x, x + w, x + w - tip
    y0, y1, ym = y, y + h, y + h / 2.0
    d = (
        f"M {x0 + r:.2f} {y0:.2f} "
        f"L {xm:.2f} {y0:.2f} "
        f"L {x1:.2f} {ym:.2f} "
        f"L {xm:.2f} {y1:.2f} "
        f"L {x0 + r:.2f} {y1:.2f} "
        f"Q {x0:.2f} {y1:.2f} {x0:.2f} {y1 - r:.2f} "
        f"L {x0:.2f} {y0 + r:.2f} "
        f"Q {x0:.2f} {y0:.2f} {x0 + r:.2f} {y0:.2f} Z"
    )
    return (
        f'<path d="{d}" fill="url(#{grad_id})" stroke="{stroke}" '
        f'stroke-width="0.48" stroke-linejoin="round"{dash}{op}/>'
    )


def intron_bridge(x1, x2, y_mid, lift=3.2, stroke="#64748B", dashed=False, sw=0.65):
    xm = (x1 + x2) / 2.0
    dash = ' stroke-dasharray="1.8,1.2"' if dashed else ""
    return (
        f'<path d="M {x1:.2f} {y_mid:.2f} L {xm:.2f} {y_mid - lift:.2f} L {x2:.2f} {y_mid:.2f}" '
        f'fill="none" stroke="{stroke}" stroke-width="{sw:.2f}" stroke-linecap="round" '
        f'stroke-linejoin="round"{dash}/>'
    )


def bezier_ribbon(x0_l, x0_r, y0, x1_l, x1_r, y1, fill, opacity=0.22):
    ym1 = y0 + (y1 - y0) * 0.45
    ym2 = y0 + (y1 - y0) * 0.55
    d = (
        f"M {x0_l:.2f} {y0:.2f} "
        f"C {x0_l:.2f} {ym1:.2f}, {x1_l:.2f} {ym2:.2f}, {x1_l:.2f} {y1:.2f} "
        f"L {x1_r:.2f} {y1:.2f} "
        f"C {x1_r:.2f} {ym2:.2f}, {x0_r:.2f} {ym1:.2f}, {x0_r:.2f} {y0:.2f} Z"
    )
    return f'<path d="{d}" fill="{fill}" opacity="{opacity:.2f}" stroke="none"/>'


def mini_chrom_pill(cx, cy, w=2.5, h=14.0, fill="#64748B", cent_y=0.42):
    r = w / 2.0
    y_top = cy - h / 2.0
    y_bot = cy + h / 2.0
    y_c = y_top + h * cent_y
    h1 = max(2.0, y_c - y_top - 0.5)
    h2 = max(2.0, y_bot - y_c - 0.5)
    return (
        f'<g opacity="0.90">'
        f'<rect x="{cx - r:.2f}" y="{y_top:.2f}" width="{w:.2f}" height="{h1:.2f}" rx="{r:.2f}" fill="{fill}"/>'
        f'<rect x="{cx - r:.2f}" y="{y_c + 0.5:.2f}" width="{w:.2f}" height="{h2:.2f}" rx="{r:.2f}" fill="{fill}"/>'
        f'<circle cx="{cx:.2f}" cy="{y_c:.2f}" r="0.82" fill="#FFFFFF" stroke="{fill}" stroke-width="0.52"/>'
        f"</g>"
    )


def build_svg():
    """Four frameless stages. Reuse the order and domain grammar of the main gene models."""
    parts = [
        f'<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="{W_MM}mm" height="{H_MM}mm" viewBox="0 0 {W:.2f} {H:.2f}">',
        "<title>Native genome curation of TIR-family models</title>",
        "<desc>Candidate loci, protein projection, transcript and coding evidence, and four domain classes. Schematic.</desc>",
        "<defs>",
    ]
    add = parts.append
    colors = dict(
        TIR=("#27A58E", "#1C7D67"),
        NB=("#EA9938", "#B86014"),
        LRR=("#789DBF", "#486F9B"),
        CJID=("#597891", "#364F67"),
        REM=("#F9CB81", "#A75F18"),
        GFF=("#BDCCDA", "#64748B"),
    )
    for name, (top, edge) in colors.items():
        add(
            f'<linearGradient id="{name}" x1="0" x2="0" y1="0" y2="1"><stop stop-color="{top}" offset="0"/><stop stop-color="{top}" offset="1"/></linearGradient>'
        )
    add("</defs>")
    add(f'<rect width="{W:.1f}" height="{H:.1f}" fill="#FFFFFF"/>')

    def label(x, y, message, size=7.0, ink="#1E354C", weight="400", anchor="start"):
        add(tx(x, y, message, size=size, weight=weight, fill=ink, anchor=anchor))

    def line(x1, y1, x2, y2, colour="#56758D", width=0.54, dash=""):
        add(
            f'<path d="M{x1} {y1} L{x2} {y2}" stroke="{colour}" stroke-width="{width}" fill="none" '
            + (f'stroke-dasharray="{dash}"' if dash else "")
            + "/>"
        )

    def brick(x, y, w, kind, arrow=False, h=8, dotted=False):
        add(
            exon_capsule(
                x,
                y - h / 2,
                w,
                h,
                kind,
                colors[kind][1],
                rx=0.80,
                arrow_right=arrow,
                dashed=dotted,
            )
        )

    def track(x, y, segments, width=93):
        line(x, y, x + width, y)
        for (start, w, kind), (nextx, _, _) in zip(segments, segments[1:]):
            if nextx - start - w > 4 and kind != "GFF":
                add(intron_bridge(x + start + w, x + nextx, y, 3.4))
        for idx, (start, w, kind) in enumerate(segments):
            brick(
                x + start,
                y,
                w,
                kind,
                idx == len(segments) - 1 and kind != "GFF",
                dotted=kind in ("GFF", "REM"),
            )

    def evidence(x, y):
        for start, w, k in [(4, 15, "TIR"), (26, 22, "NB"), (55, 21, "LRR"), (80, 12, "CJID")]:
            line(x + start, y, x + start + w, y, colors[k][0], 2.6)

    starts = [8, 126, 244, 362]
    for idx, (x, title) in enumerate(
        zip(starts, ["Candidate loci", "Projection", "Evidence", "Domain classes"])
    ):
        ink = "#236E9D"
        add(f'<g id="stage{idx + 1}">')
        label(x, 17, f"0{idx + 1}", 7, ink, "700")
        label(x + 15, 17, title, 7, "#183750", "700")
        line(x, 24, x + (101 if idx < 3 else 139), 24, ink, 0.68)
        if idx < 3:
            line(x + 103, 14, x + 112, 14, "#59758F", 0.8)
            add(f'<path d="M{x + 109} 10.7 L{x + 114} 14 L{x + 109} 17.3Z" fill="#59758F"/>')
        add("</g>")
    # Input annotations and independently detected domains.
    add('<g id="candidate-models">')
    x = starts[0]
    for j, (h, c) in enumerate(zip([14, 17, 12, 15, 11], ["#377FB0"] * 5)):
        add(mini_chrom_pill(x + 4 + j * 5, 39, 3.7, h, c, 0.34 + j * 0.05))
    label(x + 33, 41, "33 assemblies", 7.0)
    for y, lab, seg in [
        (63, "Intact", [(4, 15, "TIR"), (26, 22, "NB"), (55, 21, "LRR"), (80, 12, "CJID")]),
        (104, "Fragmented", [(4, 15, "GFF"), (55, 21, "GFF")]),
        (145, "Unannotated", []),
    ]:
        label(x + 2, y, lab)
        track(x + 2, y + 11, seg, 99)
        evidence(x + 2, y + 19)
    add("</g>")
    # Native exons and the donor protein align through one ribbon per domain.
    add('<g id="native-projection">')
    x = starts[1] + 2
    label(x, 40, "Donor protein")
    donor = [(5, 17, "TIR"), (23, 29, "NB"), (53, 27, "LRR"), (81, 14, "CJID")]
    target = [(2, 15, "TIR"), (27, 22, "NB"), (58, 20, "LRR"), (85, 13, "CJID")]
    for (sx, sw, k), (dx, dw, _) in zip(donor, target):
        add(bezier_ribbon(x + sx, x + sx + sw, 57, x + dx, x + dx + dw, 92, colors[k][0], 0.49))
        brick(x + sx, 52, sw, k, k == "CJID", 10)
    track(x, 96, target, 100)
    label(x, 113, "Native DNA")
    # Two site-context search radii, schematic only.
    for idx, (l, r, lab, c) in enumerate(
        [(23, 77, "±1.5 kb", "#376D9D"), (2, 98, "±15 kb", "#203F5C")]
    ):
        y = 134 + idx * 22
        line(x + l, y, x + 50 - 15, y, c, 0.8)
        line(x + 50 + 15, y, x + r, y, c, 0.8)
        for xx in [x + l, x + r]:
            line(xx, y - 3, xx, y + 3, c, 0.8)
        label(x + 50, y + 2.5, lab, 7, "#1E354C", anchor="middle")
    add("</g>")
    # RNA support, intronic homology and coding-disruption examples.
    add('<g id="coding-evidence">')
    x = starts[2] + 2
    label(x, 40, "Splice junctions")
    for j, (start, width) in enumerate([(2, 19), (33, 29), (75, 22)]):
        for m in range(5):
            a = x + start + ((m + j + 1) * 7) % max(2, width // 2)
            line(a, 67 - 2.7 * m, a + width * 0.55, 67 - 2.7 * m, "#277FB9", 1.6)
    for lo, hi in [(19, 34), (61, 76)]:
        add(
            f'<path d="M{x + lo} 69 Q{x + (lo + hi) / 2} 48 {x + hi} 69" stroke="#236BA0" fill="none" stroke-width="1.1"/>'
        )
    track(x, 76, [(2, 19, "TIR"), (33, 29, "NB"), (75, 22, "LRR")], 100)
    label(x, 100, "Intronic NB-ARC")
    line(x, 114, x + 100, 114)
    add(intron_bridge(x + 21, x + 75, 114, 10, stroke="#70869A"))
    brick(x + 2, 114, 19, "TIR")
    brick(x + 75, 114, 22, "LRR", True)
    brick(x + 34, 114, 28, "REM", dotted=True)
    label(x, 141, "Premature stop")
    track(x, 155, [(2, 19, "TIR"), (33, 29, "NB")], 100)
    brick(x + 75, 155, 22, "GFF", dotted=True)
    add(f'<circle cx="{x + 67}" cy="155" r="4.8" fill="#C63D55"/>')
    line(x + 64.7, 152.7, x + 69.3, 157.3, "white", 1.2)
    line(x + 64.7, 157.3, x + 69.3, 152.7, "white", 1.2)
    add("</g>")
    add('<g id="domain-classes">')
    x = starts[3] + 2
    for j, (title, segments) in enumerate(
        [
            ("TNL", ["TIR", "NB", "LRR"]),
            ("TN / TNP", ["TIR", "NB"]),
            ("TL", ["TIR", "LRR"]),
            ("NB remnant", ["TIR", "REM", "LRR"]),
        ]
    ):
        y = 40 + j * 34
        label(x, y, title, 7, "#183750", "400")
        px = x
        for i, k in enumerate(segments):
            width = {"TIR": 17, "LRR": 28, "NB": 23, "REM": 19}[k]
            if j == 3 and k == "LRR":
                add(
                    exon_capsule(
                        px,
                        y + 7.5,
                        width,
                        9,
                        k,
                        colors[k][1],
                        rx=0.80,
                        arrow_right=True,
                        dashed=True,
                        opacity=0.42,
                    )
                )
            else:
                brick(px, y + 12, width, k, i == len(segments) - 1, 9, k == "REM")
            px += width + 2
    add("</g>")
    # Use one compact side key for the four stages.
    add('<g id="domain-key">')
    for j, (k, key) in enumerate(
        [
            ("TIR", "TIR"),
            ("NB", "NB-ARC"),
            ("LRR", "LRR"),
            ("CJID", "C-JID"),
            ("REM", "NB trace"),
            ("GFF", "Fragment"),
        ]
    ):
        y = 64 + j * 10
        brick(452, y, 5.1, k, h=4.6, dotted=k in ("REM", "GFF"))
        label(460.5, y + 1.75, key, 5.0, "#405265")
    add("</g></svg>")
    return "\n".join(parts)


def main():
    svg_str = build_svg()
    SVG_PATH.write_text(svg_str, encoding="utf-8")

    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(PDF_PATH), str(SVG_PATH)], check=True
    )
    subprocess.run(
        [
            "rsvg-convert",
            "-f",
            "png",
            "-d",
            "300",
            "-p",
            "300",
            "-o",
            str(PNG_PATH),
            str(SVG_PATH),
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
