"""Synthetic stand-ins for the Surface Science Spectra Word and Excel
templates (the journal's files are other people's material and are not in the
repository). They carry the same content-control names, table headings and
sheet names, laid out as plainly as possible."""

from __future__ import annotations

import io
from xml.sax.saxutils import escape

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
W14 = "http://schemas.microsoft.com/office/word/2010/wordml"


def _run(text, extra=""):
    return (f'<w:r>{extra}<w:t xml:space="preserve">{escape(text)}</w:t></w:r>')


def sdt(alias, placeholder, showing=True, items=()):
    pr = f'<w:alias w:val="{alias}"/>' if alias else ""
    if showing:
        pr += "<w:showingPlcHdr/>"
    if items:
        pr += "<w:dropDownList>" + "".join(
            f'<w:listItem w:displayText="{escape(i)}" w:value="{escape(i)}"/>'
            for i in items) + "</w:dropDownList>"
    return (f"<w:sdt><w:sdtPr>{pr}</w:sdtPr><w:sdtContent>"
            + _run(placeholder) + "</w:sdtContent></w:sdt>")


def checkbox():
    return ('<w:sdt><w:sdtPr><w:alias w:val="Publish in SSS"/>'
            f'<w14:checkbox xmlns:w14="{W14}"><w14:checked w14:val="0"/>'
            '</w14:checkbox></w:sdtPr><w:sdtContent>' + _run("☐")
            + "</w:sdtContent></w:sdt>")


def para(*parts, brk=False):
    body = "".join(p if p.startswith("<w:") else _run(p) for p in parts)
    if brk:
        body += '<w:r><w:br w:type="page"/></w:r>'
    return f"<w:p>{body}</w:p>"


def cell(*paras, span=1, vmerge=None):
    pr = '<w:tcW w:w="3000" w:type="dxa"/>'
    if span > 1:
        pr += f'<w:gridSpan w:val="{span}"/>'
    if vmerge is not None:
        pr += f'<w:vMerge w:val="{vmerge}"/>' if vmerge else "<w:vMerge/>"
    return f"<w:tc><w:tcPr>{pr}</w:tcPr>{''.join(paras) or '<w:p/>'}</w:tc>"


def table(*rows, cols=2):
    grid = "".join('<w:gridCol w:w="3000"/>' for _ in range(cols))
    return (f'<w:tbl><w:tblPr><w:tblW w:w="0" w:type="auto"/></w:tblPr>'
            f"<w:tblGrid>{grid}</w:tblGrid>"
            + "".join(f"<w:tr>{''.join(r)}</w:tr>" for r in rows) + "</w:tbl>")


def field(label, alias, placeholder="Enter.", showing=True, items=(),
          tail=""):
    parts = [f"{label}: ", sdt(alias, placeholder, showing, items)]
    if tail:
        parts.append(tail)
    return para(*parts)


TECH = ("Choose an item.", "REELS", "UPS", "XPS")
SOURCES = ("Choose an item.", "Al Kα", "Al Kα monochromatic", "Mg Kα")


def features_table(title, rows):
    head = [cell(para(h)) for h in (
        "Spectrum ID #", "Element/ Transition", "Peak Energy (eV)",
        "Peak Width FWHM (eV)", "Peak Area",
        "Sensitivity Factor", "Concentration (at. %)", "Peak Assignment")]
    head[4] = cell(para("Peak Area"), para(sdt("Choose an item",
                   "Choose an item.", True, ("(eV x cts)", "(eV x cts/s)"))))
    return table([cell(para(title), span=8)], head,
                 *[[cell(para("…")) for _ in range(8)] for _ in range(rows)],
                 cols=8)


def guide_table(rows):
    head = [cell(para(h)) for h in (
        "Spectrum ID #", "Element/ Transition", "Voltage Shift*",
        "Multiplier", "Baseline", "Comment #")]
    return table([cell(para("GUIDE TO FIGURES"), span=6)], head,
                 *[[cell(para("…")) for _ in range(6)] for _ in range(rows)],
                 cols=6)


def survey_table():
    def row(label, alias, items=()):
        return [cell(para(label)), cell(para(sdt(alias, "Enter.", True, items)))]
    return table(
        [cell(para("Insert survey here"), span=2)],
        [cell(), cell(para("Publish in Surface Science Spectra: ", "Yes ",
                           checkbox(), " No ", checkbox()))],
        [cell(para("Accession #")),
         cell(para(sdt("Accession Number", "Enter Accession Number.", False)))],
        row("Specimen", "Specimen"), row("Technique", "Technique", TECH),
        [cell(para("Spectral Region")), cell(para("Survey"))],
        row("Instrument", "Instrument Manufacturer and Model"),
        row("Excitation Source", "Excitation Source", SOURCES),
        row("Source Energy", "Source Energy"),
        row("Source Size", "Source Size"),
        row("Number of Scans", "Number of Scans"),
        row("Total Signal Accumulation Time", "Total Signal Accumulation Time"),
        row("Total Elapsed Time", "Total Elapsed Time"),
        row("Analyzer Pass Energy", "Analyzer Constant Value"),
        row("Comments", "Comments"), cols=2)


def hires_table():
    def row(label, alias, items=()):
        return [cell(vmerge=""),
                cell(para(f"{label}: ", sdt(alias, "Enter.", True, items)))]
    return table(
        [cell(para("Insert high-resolution spectrum here"), vmerge="restart"),
         cell(para("Publish in SSS: Yes ", checkbox(), " No ", checkbox()))],
        [cell(vmerge=""), cell(para("Accession #: ", sdt(
            "Accession Number", "Enter Accession Number.", False)))],
        row("Specimen", "Specimen"), row("Technique", "Technique", TECH),
        row("Spectral Region", "Spectral Region"),
        row("Instrument", "Instrument Manufacturer and Model"),
        row("Excitation Source", "Excitation Source", SOURCES),
        row("Source Energy", "Source Energy"),
        row("Number of Scans", "Number of Scans"),
        row("Analyzer Pass Energy", "Analyzer Constant Value"),
        row("Comments", "Comments"), cols=2)


def body_xml(feature_rows=3, guide_rows=2):
    parts = [
        para(sdt("Title", "Click here to enter title.")),
        table([cell(field("Accession#", "Accession Number",
                          "Enter Accession Number."),
                    field("Technique", "Technique", items=TECH),
                    field("Specimen", "Specimen", "Enter specimen(s)."),
                    field("Instrument", "Instrument Manufacturer and Model"),
                    field("Published Spectra", "Published Spectra"))], cols=1),
        para("INTRODUCTION"),
        para(sdt("Introduction Text", "Enter any comments.")),
        para("SPECIMEN DESCRIPTION (ACCESSION # ",
             sdt("Accession Number", "Enter Accession Number.)", False)),
        field("Specimen", "Specimen", "Describe the specimen."),
        field("Composition", "Composition", "List elements."),
        field("Charge Control", "Charge control Conditions and Procedures",
              "Enter charge control procedure."),
        field("Pre-analysis Beam Exposure", "Pre-analysis Beam Exposure Time"),
        para("INSTRUMENT DESCRIPTION"),
        field("Manufacturer and Model", "Instrument Manufacturer and Model"),
        field("Analyzer Type", "Analyzer Type",
              items=("Choose an item.", "spherical sector", "other")),
        para("INSTRUMENT PARAMETERS COMMON TO ALL SPECTRA"),
        field("Analyzer Mode", "Analyzer Mode",
              items=("Choose an item.", "constant pass energy",
                     "constant retard ratio")),
        field("Excitation Source", "Excitation Source", items=SOURCES),
        field("Source Energy", "Source Energy"),
        field("Emission Angle", "Emission Angle", "Enter emission angle."),
        field("Energy", "Ion Beam Energy", "Enter ion beam energy."),
        para("Energy Scale Correction: ", sdt("", "Enter correction.")),
        field("Recommended Energy Scale Shift",
              "Recommended Energy Scale Shift"),
        field("Peak Shape and Background Method",
              "Peak Shape and Background Method", "Enter peak shape."),
        field("Quantitation Method", "Quantitation Method",
              "Enter quantitation method."),
        features_table("SPECTRAL FEATURES TABLE", feature_rows),
        para(),
        features_table("ANALYZER CALIBRATION TABLE", 2),
        para(brk=True),
        guide_table(guide_rows),
        para(brk=True),
        para(),
        para(),
        survey_table(),
        para(),
        hires_table(),
        para(),
    ]
    return "".join(parts)


def make_docx(path, **kw):
    """Write the synthetic Word template to ``path``."""
    from docx import Document
    from docx.oxml import parse_xml
    doc = Document()
    body = doc.element.body
    for child in list(body):
        if not child.tag.endswith("}sectPr"):
            body.remove(child)
    wrapped = parse_xml(f'<w:body xmlns:w="{W}">{body_xml(**kw)}</w:body>')
    sect = body[-1]
    for child in list(wrapped):
        sect.addprevious(child)
    doc.save(path)
    return path


def make_xlsx(path):
    """A two-sheet workbook (Survey, HighResolution), each with a Cu example
    of three points and a scatter chart."""
    import openpyxl
    from openpyxl.chart import Reference, ScatterChart, Series
    wb = openpyxl.Workbook()
    for i, (name, start) in enumerate((("Survey", 1100.0),
                                       ("HighResolution", 970.0))):
        ws = wb.active if i == 0 else wb.create_sheet()
        ws.title = name
        ws.append(["Binding energy (eV)", "Counts/s"])
        for k, v in enumerate((100, 200, 300)):
            ws.append([start - k, v])
        chart = ScatterChart()
        chart.x_axis.title = "Binding energy (eV)"
        chart.y_axis.title = "Counts/s"
        series = Series(Reference(ws, min_col=2, min_row=2, max_row=4),
                        Reference(ws, min_col=1, min_row=2, max_row=4))
        chart.series.append(series)
        chart.x_axis.delete = False
        chart.y_axis.delete = False
        ws.add_chart(chart, "D3")
    buf = io.BytesIO()
    wb.save(buf)
    with open(path, "wb") as fh:
        fh.write(buf.getvalue())
    return path
