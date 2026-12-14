"""Preserve the native SVG viewport when exporting the manuscript plates."""
import datetime
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from xml.sax.saxutils import escape

import fitz
from PIL import Image, PngImagePlugin

folder = Path("output/figures")
author = os.environ.get("FIGURE_AUTHOR", "").strip()


def publish(doc, path, title):
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("D:%Y%m%d%H%M%SZ")
    doc.set_metadata(dict(author=author, creator=author, title=title,
                          creationDate=stamp, modDate=stamp))
    if author:
        ref = int(doc.xref_get_key(-1, "Info")[1].split()[0])
        doc.xref_set_key(ref, "LastModifiedBy", fitz.get_pdf_str(author))
    doc.save(path, garbage=4, deflate=True)
    with fitz.open(path) as check:
        assert check.metadata["author"] == check.metadata["creator"] == author
        if author:
            ref = int(check.xref_get_key(-1, "Info")[1].split()[0])
            assert check.xref_get_key(ref, "LastModifiedBy")[1] == author


def prepare(svg):
    text = svg.read_text(encoding="utf-8")
    if author and "dc:creator" not in text:
        j = text.index(">", text.index("<svg ")) + 1
        note = ('<metadata xmlns:dc="http://purl.org/dc/elements/1.1/">'
                f'<dc:creator>{escape(author)}</dc:creator></metadata>')
        svg.write_text(text[:j] + note + text[j:], encoding="utf-8")

    png = svg.with_suffix(".png")
    with Image.open(png) as image:
        image.load()
        info = PngImagePlugin.PngInfo()
        if author:
            for key in ("Author", "Creator", "LastModifiedBy"):
                info.add_itxt(key, author)
        image.save(png, dpi=(300, 300), pnginfo=info)

    title = svg.stem.replace("Supplementary_Fig", "Supplementary Figure ")
    if svg.stem.startswith("Fig"):
        title = "Figure " + svg.stem[3:]
    with tempfile.TemporaryDirectory() as tmp:
        vector = Path(tmp) / "panel.pdf"
        subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(vector), str(svg)], check=True)
        with fitz.open(vector) as doc:
            publish(doc, svg.with_suffix(".pdf"), title)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        prepare(folder / (name + ".svg"))
