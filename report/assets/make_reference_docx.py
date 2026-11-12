"""Builds reference.docx: the Word template (header, footer, heading colours) used by report.qmd.

Usage: python make_reference_docx.py default_reference.docx   (requires python-docx)
The default is obtained with: pandoc --print-default-data-file reference.docx > default_reference.docx
"""
import sys
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

here = Path(__file__).parent
NAVY, TEAL, GREY = RGBColor(0x06, 0x33, 0x71), RGBColor(0x0B, 0x94, 0xAA), RGBColor(0x52, 0x51, 0x4E)

doc = Document(sys.argv[1])
section = doc.sections[0]
section.page_width, section.page_height = Cm(21.0), Cm(29.7)          # A4
section.left_margin = section.right_margin = Cm(2.3)
section.top_margin, section.bottom_margin = Cm(3.2), Cm(2.3)
section.header_distance, section.footer_distance = Cm(0.9), Cm(1.0)
text_width = section.page_width - section.left_margin - section.right_margin


def border(target, side, size=8, colour="0B94AA"):
    """Rule beside a paragraph or a paragraph style (size in eighths of a point)."""
    paragraph = target
    borders = OxmlElement("w:pBdr")
    line = OxmlElement(f"w:{side}")
    for key, value in (("val", "single"), ("sz", str(size)), ("space", "6"), ("color", colour)):
        line.set(qn(f"w:{key}"), value)
    borders.append(line)
    paragraph._element.get_or_add_pPr().append(borders)


def field(run, code):
    for kind in ("begin", None, "end"):
        if kind:
            el = OxmlElement("w:fldChar")
            el.set(qn("w:fldCharType"), kind)
        else:
            el = OxmlElement("w:instrText")
            el.set(qn("xml:space"), "preserve")
            el.text = code
        run._r.append(el)


# Header: logo on the left, document title on the right
header = section.header.paragraphs[0]
header.paragraph_format.tab_stops.add_tab_stop(text_width, WD_TAB_ALIGNMENT.RIGHT)
header.add_run().add_picture(str(here / "appgenomics_logo.png"), height=Cm(1.15))
title = header.add_run("\tGenome assembly report")
title.font.size, title.font.color.rgb = Pt(9), GREY
border(header, "bottom")

# Footer: company on the left, page number on the right
footer = section.footer.paragraphs[0]
footer.paragraph_format.tab_stops.add_tab_stop(text_width, WD_TAB_ALIGNMENT.RIGHT)
left = footer.add_run("AppGenomics\tPage ")
page = footer.add_run()
field(page, "PAGE")
for run in (left, page):
    run.font.size, run.font.color.rgb = Pt(9), GREY
border(footer, "top")

# Title block
title_style = doc.styles["Title"]
title_style.font.color.rgb, title_style.font.size, title_style.font.bold = NAVY, Pt(30), True
title_style.paragraph_format.space_before, title_style.paragraph_format.space_after = Pt(48), Pt(6)
title_style.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
border(title_style, "bottom", size=24, colour="6CA80B")
for name in ("Subtitle", "Author", "Date"):
    style = doc.styles[name]
    style.font.color.rgb = TEAL if name == "Subtitle" else GREY
    style.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
doc.styles["Subtitle"].font.size = Pt(15)

# Section headings: navy with a teal bar on the left, generous space above
h1 = doc.styles["Heading 1"]
h1.font.color.rgb, h1.font.size, h1.font.bold = NAVY, Pt(18), True
h1.paragraph_format.space_before, h1.paragraph_format.space_after = Pt(36), Pt(12)
h1.paragraph_format.keep_with_next = True
border(h1, "left", size=36)
h2 = doc.styles["Heading 2"]
h2.font.color.rgb, h2.font.size, h2.font.bold = TEAL, Pt(13), True
h2.paragraph_format.space_before, h2.paragraph_format.space_after = Pt(22), Pt(8)
border(h2, "bottom", size=4, colour="D5E6EA")
doc.styles["Heading 3"].font.color.rgb = TEAL

# Body text: justified
for name in ("Body Text", "First Paragraph", "Compact"):
    fmt = doc.styles[name].paragraph_format
    fmt.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    if name != "Compact":
        fmt.space_after, fmt.line_spacing = Pt(8), 1.2
for name in ("Image Caption", "Table Caption"):
    doc.styles[name].font.color.rgb = GREY

doc.save(here / "reference.docx")
