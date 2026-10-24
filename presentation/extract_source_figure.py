"""Extract the credited Figure 4A crop from the supplied 8 April 2025 PDF.

Usage: python presentation/extract_source_figure.py /path/to/exam_paper.pdf
Requires PyMuPDF. Only use the verified source version; later layouts may differ.
The crop is CC BY 4.0 Harju et al., not Apache-licensed project artwork.
"""
from pathlib import Path
import argparse
import fitz

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('source_pdf', type=Path)
args = parser.parse_args()
output = Path(__file__).resolve().parent.parent / 'figures' / 'source_harju_fig4A.png'
output.parent.mkdir(exist_ok=True)
with fitz.open(args.source_pdf) as doc:
    if len(doc) < 7 or 'Harju' not in doc[0].get_text():
        raise ValueError('Expected the supplied Harju main paper, not its supplement.')
    doc[6].get_pixmap(matrix=fitz.Matrix(5, 5), clip=fitz.Rect(314, 50, 446, 146)).save(output)
print(output)
