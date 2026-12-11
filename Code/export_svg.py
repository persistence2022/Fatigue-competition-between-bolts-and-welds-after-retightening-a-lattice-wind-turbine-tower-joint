from __future__ import annotations

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import pymupdf


def tag(element):
    return element.tag.rsplit("}", 1)[-1]


def characters(text):
    return Counter(re.sub(r"\s+", "", text))


def export_one(source: Path, destination: Path) -> None:

    with pymupdf.open(source) as doc:
        if doc.page_count != 1 or doc[0].get_images():
            raise ValueError(f"Expected a single vector page in {source.name}")
        page = doc[0]
        for font in page.get_fonts():
            if not any(name in font[3].replace(" ", "") for name in ("TimesNewRoman","CambriaMath")) or not doc.extract_font(font[0])[-1]:
                raise ValueError(f"Embed the text and mathematics fonts in {source.name}")
        svg = page.get_svg_image(text_as_path=False)
        pdf_text = page.get_text()

    svg = re.sub(r'font-family="TimesNewRomanPS(?:MT)?"',
                 'font-family="Times New Roman"', svg)
    svg = re.sub(r' (width|height)="([\d.]+)"', r' \1="\2pt"', svg, count=2)
    svg = svg.replace('font-family="CambriaMath"', 'font-family="Cambria Math"')
    page = ET.fromstring(svg)
    types = Counter(tag(node) for node in page.iter())
    if not types["path"] or not types["text"] or any(
            types[k] for k in ("image", "script", "foreignObject")):
        raise ValueError(f"Unexpected SVG objects in {source.name}")
    labels = [node for node in page.iter() if tag(node) == "text"]
    if any(node.get("font-family") not in ("Times New Roman","Cambria Math") for node in labels):
        raise ValueError(f"Unexpected font family in {source.name}")
    if characters("".join("".join(n.itertext()) for n in labels)) != characters(pdf_text):
        raise ValueError(f"PDF and SVG text differ in {source.name}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(svg.encode("utf-8"))


def main() -> None:
    parser = ArgumentParser(description='Export editable SVG text and paths from the single-page figure PDFs.')
    parser.add_argument("--figures", type=Path,
                        default=Path(__file__).resolve().parents[1] / "Figures")
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()
    inputs = sorted(args.figures.rglob("Figure_*.pdf"))
    if not inputs:
        parser.error("No Figure_*.pdf files found in the input tree")
    for pdf in inputs:
        name = pdf.relative_to(args.figures).with_suffix(".svg")
        export_one(pdf, (args.output or args.figures) / name)
        print(name.as_posix())


if __name__ == "__main__":
    main()
