from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import os
import re

import pymupdf as pdf




LABELS = {
    "Figure_3": (394, [
        ("−31.25", 83.69, 356.01, "centre", "242E3D",
         "c7491d90a1d9342bd7f65f3495e4a4a89c68ddd55c4d9d21202e20717632b422"),
    ]),
    "Figure_12": (403, [
        ("−34.1 blocks", 392.82, 59.32, "right", "596675",
         "700bf6eb0e63ecee054df88f778d6f6dceeb0bfb1b16e54d783b16c51ad46296"),
        ("−150°", 438.02, 277.05, "left", "000000",
         "c6adec05f094a9ff4b507683a0e0feeb2b89464cc6bc102d2494d20d604d6bcc"),
    ]),
    "Figure_S2": (387, [
        ("−0.5", 430.96, 168.56, "centre", "212933",
         "1821ab187902bd657dae2303e0a59a9975a3198b45794fa008b87f06a384db5a"),
        ("−3", 177.35, 362.52, "centre", "212933",
         "3770377fef2485cd13b495457d1d1c4a58d1c2fd51e8284368e5fb127095b9eb"),
    ]),
}
PATH = re.compile(rb"[-0-9.]+ [-0-9.]+ m\s+[-.\d cmhl\s]+f\*?")


def typeset(path, font_file):
    height, labels = LABELS[path.stem]
    with pdf.open(path) as doc:
        page = doc[0]
        if all(label[0] in page.get_text().replace("\u00a0", " ") for label in labels):
            return
        if len(doc) != 1 or page.rect != pdf.Rect(0, 0, 510, height):
            raise ValueError(f"Different panel geometry in {path.name}")
        contents = page.get_contents()
        if len(contents) != 1:
            raise ValueError(f"Expected one MATLAB page stream in {path.name}")
        original = page.read_contents()
        paths = {sha256(m[0]).hexdigest(): m[0] for m in PATH.finditer(original)}
        updated = original
        for *_, signature in labels:
            if signature not in paths or original.count(paths[signature]) != 1:
                raise ValueError(f"Unrecognised label outline in {path.name}")
            updated = updated.replace(paths[signature], b"\n", 1)
        doc.update_stream(contents[0], updated)
        font = pdf.Font(fontfile=str(font_file))
        if not font.has_glyph(0x2212):
            raise ValueError("The selected typeface does not include U+2212")

        overlay = pdf.open()
        labels_page = overlay.new_page(width=page.rect.width, height=page.rect.height)
        for text, x, y, align, colour, _ in labels:
            offset = {"centre": 0.5, "right": 1.0, "left": 0.0}[align]
            start = x - offset * font.text_length(text, fontsize=9)
            rgb = tuple(channel / 255 for channel in bytes.fromhex(colour))
            labels_page.insert_text((start, y), text, fontfile=str(font_file),
                             fontname="PlotRoman", fontsize=9, color=rgb)
        overlay.subset_fonts()
        page.show_pdf_page(page.rect, overlay, 0, overlay=True)
        overlay.close()
        data = doc.tobytes(garbage=4, deflate=True, no_new_id=True)
    with pdf.open(stream=data, filetype="pdf") as test:
        if test[0].get_images() or not all(
                row[0] in test[0].get_text().replace("\u00a0", " ") for row in labels):
            raise ValueError(f"Invalid text conversion in {path.name}")
        if updated.strip() not in test[0].read_contents():
            raise ValueError(f"Unexpected change in plotted content of {path.name}")
    path.write_bytes(data)


if __name__ == "__main__":
    parser = ArgumentParser(description='Restore five outlined negative labels in the MATLAB figure PDFs as text.')
    parser.add_argument("--figures", type=Path,
                        default=Path(__file__).resolve().parents[1] / "Figures")
    fonts = Path(os.environ.get("STUDY_FONTS",
                                Path(os.environ.get("WINDIR", "")) / "Fonts"))
    parser.add_argument("--font", type=Path, default=fonts / "times.ttf")
    args = parser.parse_args()
    for name in LABELS:
        for item in sorted(args.figures.rglob(name + ".pdf")):
            typeset(item, args.font)
            print(item.name)
