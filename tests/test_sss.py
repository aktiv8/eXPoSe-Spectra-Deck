"""The Surface Science Spectra submission (sss.py): numbering, what is taken
from the files, the filled Word template, the Excel workbook and the data
files. Synthetic spectra and synthetic templates only.

Set ``XPS_SSS_TEMPLATES`` to a folder holding the journal's
``XPS_Blank_Template*.docx`` and ``XPS_Figure_Template*.xlsx`` to also fill
the real ones.

Run:  python -m unittest tests.test_sss
"""

import copy
import glob
import io
import os
import shutil
import sys
import tempfile
import unittest
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import casafit  # noqa: E402
import sss  # noqa: E402
import sss_fixtures  # noqa: E402
from readers.base import Region  # noqa: E402

try:
    import docx  # noqa: F401
    import matplotlib  # noqa: F401
    import numpy  # noqa: F401
    HAVE = True
except ImportError:
    HAVE = False
try:
    import openpyxl  # noqa: F401
    HAVE_XL = True
except ImportError:
    HAVE_XL = False


def region(name="C 1s", sample="PET", hv=1486.6, start=295.0, n=101,
           step=0.1, survey=False, **kw):
    energy = [start - i * step for i in range(n)]
    counts = [1000.0 + 5000.0 * 2.718 ** (-((e - (start - 10)) ** 2))
              for e in energy]
    r = Region(name, 0, 0, sample=sample, energy=energy, counts=counts,
               decodable=True, photon_energy=hv, pass_energy=20.0, dwell=0.5,
               step=step, **kw)
    r.extra.setdefault("n_scans", 2)
    return r


def md(**kw):
    d = {"Instrument": "Kratos AXIS Ultra", "Anode": "Al Kα (mono)",
         "Source power (W)": "150", "Analyser mode":
         "Constant analyser energy (CAE)"}
    d.update(kw)
    return d


def item(r=None, raw=None, meta=None, **kw):
    r = r or region()
    return sss.Item(region=r, raw=raw or r, md=meta or md(), doc="f1", **kw)


def survey_item(sample="PET"):
    r = region("Survey", sample, start=1200.0, n=1201, step=1.0)
    return item(r)


def shifted(r, shift):
    q = copy.copy(r)
    q.energy = [e + shift for e in r.energy]
    q.photon_energy = r.photon_energy + shift
    q.shift_applied = shift
    return item(q, raw=r)


class NumberingTest(unittest.TestCase):
    def test_letters_by_specimen_and_figures_in_order(self):
        items = [survey_item("PET"), item(region("C 1s", "PET")),
                 survey_item("PTFE"), item(region("O 1s", "PET"))]
        sss.number(items)
        self.assertEqual([i.letter for i in items], ["A", "A", "B", "A"])
        self.assertEqual([i.figure for i in items], [1, 2, 3, 4])
        self.assertEqual([i.spectrum_id for i in items],
                         ["A01_Survey", "A02_C1s", "B03_Survey", "A04_O1s"])

    def test_letters_run_past_z(self):
        self.assertEqual([sss.letter(i) for i in (0, 25, 26, 27)],
                         ["A", "Z", "AA", "AB"])

    def test_renumbering_after_a_move(self):
        items = [item(region("C 1s", "PET")), item(region("C 1s", "PTFE"))]
        sss.number(items)
        items.reverse()
        sss.number(items)
        self.assertEqual([(i.raw.sample, i.letter, i.figure) for i in items],
                         [("PTFE", "A", 1), ("PET", "B", 2)])

    def test_default_order_is_by_specimen_survey_first(self):
        items = [item(region("C 1s", "PET")), survey_item("PTFE"),
                 survey_item("PET")]
        out = sss.default_order(items)
        self.assertEqual([(i.raw.sample, i.raw.name) for i in out],
                         [("PET", "Survey"), ("PET", "C 1s"),
                          ("PTFE", "Survey")])


class FactsTest(unittest.TestCase):
    def test_counts_become_counts_per_second_when_the_time_is_known(self):
        r = region()
        y, unit = sss.intensity(r)
        self.assertEqual(unit, "Counts/s")
        self.assertAlmostEqual(y[0], r.counts[0] / (0.5 * 2))

    def test_counts_stay_counts_without_a_dwell(self):
        r = region()
        r.dwell = None
        y, unit = sss.intensity(r)
        self.assertEqual((y, unit), (r.counts, "Counts"))

    def test_the_shift_is_in_binding_energy(self):
        self.assertEqual(sss.shift_text(shifted(region(), 1.25)), "+1.25")
        self.assertEqual(sss.shift_text(item()), "0")

    def test_no_correction_no_corrected_axis(self):
        for tiny in (0.0, 0.001, -0.004):
            self.assertEqual(sss.axis_label(shifted(region(), tiny)),
                             "Binding energy (eV)", tiny)

    def test_the_named_instruments_and_silver_settle_the_source(self):
        for name in ("K-Alpha", "K-Alpha+", "NEXSA", "Nexsa G2"):
            for anode in ("", "Al", "Al Kα"):
                self.assertEqual(sss.source_choice(anode, name),
                                 "Al Kα monochromatic", (anode, name))
        self.assertEqual(sss.source_choice("Al Kα", "AXIS Ultra"), "")
        self.assertEqual(sss.source_choice("Ag", "AXIS Supra"),
                         "Ag Lα monochromatic")

    def test_an_auger_spectrum_is_on_kinetic_energy(self):
        i = item(region("C KLL"))
        self.assertAlmostEqual(sss.x_values(i)[0], 1486.6 - 295.0)
        self.assertEqual(sss.axis_label(i), "Kinetic energy (eV)")
        self.assertEqual(sss.comment_text(i), "Energy scale as measured.")
        i = shifted(region("C KLL"), 0.2)
        self.assertAlmostEqual(sss.x_values(i)[0], 1486.6 - 295.2)
        self.assertEqual(sss.axis_label(i), "Corrected kinetic energy (eV)")
        self.assertEqual(sss.shift_text(i), "+0.20")
        sss.number([i])
        with tempfile.TemporaryDirectory() as d:
            [path] = sss.write_data_files(d, [i])
            with open(path, encoding="utf-8") as fh:
                head, first = fh.read().splitlines()[:2]
        self.assertTrue(head.startswith("Kinetic Energy (eV)"), head)
        self.assertTrue(first.startswith("1191.6\t"), first)

    def test_dropdown_values_only_when_the_file_says_so(self):
        self.assertEqual(sss.source_choice("Al Kα (mono)"),
                         "Al Kα monochromatic")
        self.assertEqual(sss.source_choice("Al Kα (non-mono)"), "Al Kα")
        self.assertEqual(sss.source_choice("Mg Kα"), "Mg Kα")
        self.assertEqual(sss.source_choice("Al Kα"), "")   # which of the two?
        self.assertEqual(sss.source_choice(""), "")
        self.assertEqual(sss.mode_choice("Constant analyser energy (CAE)"),
                         "constant pass energy")
        self.assertEqual(sss.mode_choice(""), "")

    def test_elapsed_time_only_from_a_window_no_other_spectrum_shares(self):
        a = region()
        a.extra.update(t_start="2026-05-01T10:00:00",
                       t_end="2026-05-01T10:02:00")
        self.assertEqual(sss.elapsed_seconds(a, [a]), 120)
        b = region("O 1s")
        b.extra.update(a.extra)
        self.assertIsNone(sss.elapsed_seconds(a, [a, b]))
        self.assertIsNone(sss.elapsed_seconds(region(), []))


def fitted(sample="PET"):
    r = region("C 1s", sample)
    lines = ["CASA region (*C 1s*) (*Shirley*) 1191.6 1201.5 0.278 "
             "0 0 0 0 0 0 (*C 1s*) 12.011 (*C 1s*)"]
    hv = 1486.6
    for name, be in (("C-C", 285.0), ("C-O", 286.5)):
        lines.append(
            f"CASA comp (*{name}*) (*GL(30)*) Area 1000 1e-020 -1 1 MFWHM 1.2 "
            f"0.1 6 1 MFWHM Position {hv - be} 0 2000 -1 1 RSF 0.278 MASS "
            "12.011 INDEX -1 (*C 1s*)")
    r.fit = casafit.parse(lines)
    return r


def flat(r, level=140.0, noise=8.0):
    """``r`` with no structure: a high level and a little noise."""
    r.counts = [level + noise * ((i * 7) % 11) / 10.0
                for i in range(len(r.energy))]
    return r


@unittest.skipUnless(HAVE, "needs python-docx, matplotlib and numpy")
class IntensityRangeTest(unittest.TestCase):
    def test_a_spectrum_with_a_real_peak_starts_at_zero(self):
        lo, hi, raised = sss.y_range(item())
        self.assertEqual((lo, raised), (0.0, False))
        self.assertGreater(hi, 6000.0)

    def test_noise_on_a_high_level_fills_the_figure(self):
        it = item(flat(region()))
        y = sss.intensity(it.region)[0]
        lo, hi, raised = sss.y_range(it)
        span = max(y) - min(y)
        self.assertTrue(raised)
        self.assertTrue(min(y) - span <= lo < min(y))
        self.assertTrue(max(y) < hi <= max(y) + span)
        self.assertGreater(span / (hi - lo), 0.5)

    def test_components_stand_on_the_background_of_a_raised_axis(self):
        r = flat(fitted())
        cols = dict(sss._columns(item(r), True))
        bg, comp = cols["Background"], cols["C-C"]
        inside = [i for i, v in enumerate(bg) if v == v]
        self.assertTrue(inside)
        self.assertTrue(all(comp[i] >= bg[i] - 1e-6 for i in inside))
        plain = dict(sss._columns(item(fitted()), True))
        self.assertLess(plain["C-C"][inside[0]], plain["Background"][inside[0]])


@unittest.skipUnless(HAVE, "needs python-docx, matplotlib and numpy")
class PeakTableTest(unittest.TestCase):
    def test_one_row_per_fitted_component_with_concentration(self):
        items = [item(fitted())]
        sss.number(items)
        rows = sss.peak_rows(items)
        self.assertEqual(len(rows), 2)
        self.assertEqual([r["assignment"] for r in rows], ["C-C", "C-O"])
        self.assertEqual(rows[0]["id"], "A01_C1s")
        self.assertEqual(rows[0]["transition"], "C 1s")
        self.assertEqual(rows[0]["energy"], "285.0")
        self.assertEqual(rows[0]["fwhm"], "1.20")
        self.assertEqual(rows[0]["rsf"], "0.278")
        self.assertAlmostEqual(sum(float(r["at_pct"]) for r in rows), 100.0,
                               delta=0.15)

    def test_no_fit_no_rows(self):
        items = [item()]
        sss.number(items)
        self.assertEqual(sss.peak_rows(items), [])

    def test_large_areas_are_written_out_in_full(self):
        self.assertEqual(sss._g(2596412.0), "2596412")
        self.assertEqual(sss._g(3350.834), "3350.83")
        self.assertEqual(sss._g(0.278), "0.278")

    def test_figure_is_a_png(self):
        items = [item(fitted(), labels=[(285.0, "C 1s", False)])]
        sss.number(items)
        png = sss.figure_png(items[0])
        self.assertEqual(png[:8], b"\x89PNG\r\n\x1a\n")


def doc_text(path):
    from docx import Document
    from docx.oxml.ns import qn
    body = Document(path).element.body
    out = []
    for p in body.iter(qn("w:p")):
        out.append("".join(t.text or "" for t in p.iter(qn("w:t"))))
    return "\n".join(out)


@unittest.skipUnless(HAVE, "needs python-docx, matplotlib and numpy")
class WordTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.tpl = sss_fixtures.make_docx(os.path.join(self.tmp, "t.docx"))
        self.out = os.path.join(self.tmp, "out.docx")

    def fill(self, items, **kw):
        sss.number(items)
        return sss.fill_word(self.tpl, self.out, items, **kw)

    def body(self):
        from docx import Document
        return Document(self.out).element.body

    def test_first_figure_starts_right_after_the_page_break(self):
        from docx.oxml.ns import qn
        self.fill([survey_item()])
        kids = list(self.body())
        at = next(n for n, e in enumerate(kids)
                  if e.tag == qn("w:tbl")
                  and "Publish in" in "".join(e.itertext()))
        self.assertTrue(list(kids[at - 1].iter(qn("w:br"))))

    def test_long_spectrum_ids_get_a_wider_column(self):
        from docx.oxml.ns import qn

        def widths():
            t = next(e for e in self.body() if e.tag == qn("w:tbl")
                     and "SPECTRAL FEATURES" in "".join(e.itertext()))
            grid = [int(c.get(qn("w:w"))) for c in t.iter(qn("w:gridCol"))]
            last = t.findall(qn("w:tr"))[-1]
            return grid, [int(w.get(qn("w:w"))) for w in last.iter(qn("w:tcW"))]

        self.fill([item(fitted())])                     # A01_C1s
        short = widths()
        it = item(fitted())
        it.region.name = it.raw.name = "Survey"         # A01_Survey
        self.fill([it])
        grid, cells = widths()
        self.assertGreater(grid[0], short[0][0])
        self.assertGreater(cells[0], short[1][0])
        self.assertEqual(sum(grid), sum(short[0]))
        self.assertEqual(sum(cells), sum(short[1]))

    def test_template_is_not_modified(self):
        with open(self.tpl, "rb") as fh:
            before = fh.read()
        self.fill([survey_item(), item()])
        with open(self.tpl, "rb") as fh:
            self.assertEqual(fh.read(), before)

    def test_one_figure_page_per_spectrum_with_its_number(self):
        self.fill([survey_item(), item(), item(region("O 1s", start=540.0))])
        text = doc_text(self.out)
        for k, sid in enumerate(("A01_Survey", "A02_C1s", "A03_O1s"), 1):
            # no caption under the picture; the IDs are in the guide
            self.assertNotIn(f"Spectrum ID {sid}", text)
            self.assertIn(sid, text)
        self.assertNotIn("Insert survey here", text)
        self.assertNotIn("Insert high-resolution spectrum here", text)
        from docx.oxml.ns import qn
        self.assertEqual(len(list(self.body().iter(qn("w:drawing")))), 3)

    def test_drawing_ids_are_unique(self):
        self.fill([survey_item(), item(), item(region("O 1s", start=540.0))])
        from docx.oxml.ns import qn
        ids = [e.get("id") for e in self.body().iter(qn("wp:docPr"))]
        self.assertEqual(len(ids), len(set(ids)))

    def test_recorded_fields_are_filled_and_the_rest_keep_placeholders(self):
        self.fill([item()])
        text = doc_text(self.out)
        self.assertIn("Instrument: Kratos AXIS Ultra", text)
        self.assertIn("Excitation Source: Al Kα monochromatic", text)
        self.assertIn("Source Energy: 1486.6", text)
        self.assertIn("Analyzer Mode: constant pass energy", text)
        self.assertIn("Specimen: PET", text)
        self.assertIn("Published Spectra: 1", text)
        # nothing records these: the template's prompt stays for the author
        self.assertIn("Click here to enter title.", text)
        self.assertIn("List elements.", text)
        self.assertIn("Enter emission angle.", text)
        self.assertIn("Enter ion beam energy.", text)

    def test_specimen_section_is_repeated_per_specimen(self):
        self.fill([item(region("C 1s", "PET")), item(region("C 1s", "PTFE"))])
        text = doc_text(self.out)
        self.assertIn("SPECIMEN DESCRIPTION (ACCESSION # A)", text)
        self.assertIn("SPECIMEN DESCRIPTION (ACCESSION # B)", text)
        self.assertIn("Specimen: PTFE", text)
        self.assertIn("Accession#: A, B", text)

    def test_guide_table_has_one_row_per_spectrum(self):
        self.fill([shifted(region(), 1.25), item(region("O 1s", start=540.0)),
                   survey_item()])
        from docx.oxml.ns import qn
        tables = self.body().findall(qn("w:tbl"))
        guide = [t for t in tables if "GUIDE TO FIGURES" in "".join(
            x.text or "" for x in t.iter(qn("w:t")))][0]
        rows = ["|".join("".join(x.text or "" for x in c.iter(qn("w:t")))
                         for c in tr.findall(qn("w:tc")))
                for tr in guide.findall(qn("w:tr"))][2:]
        self.assertEqual(len(rows), 3)
        self.assertEqual(rows[0], "A01_C1s|C 1s|+1.25|1|0|")

    def test_shift_statement(self):
        self.fill([shifted(region(), 1.25)],
                  statement="Binding energies were shifted by +1.25 eV.")
        text = doc_text(self.out)
        self.assertIn("Binding energies were shifted by +1.25 eV.", text)
        self.assertIn("Recommended Energy Scale Shift: +1.25", text)

    def test_no_shift_says_none_and_zero(self):
        self.fill([item()])
        text = doc_text(self.out)
        self.assertIn("Energy Scale Correction: None", text)
        self.assertIn("Recommended Energy Scale Shift: 0", text)

    def test_peak_table_grows_past_the_template_rows(self):
        items = [item(fitted("PET")), item(fitted("PTFE"))]
        self.fill(items)
        from docx.oxml.ns import qn
        first = [t for t in self.body().findall(qn("w:tbl"))
                 if "SPECTRAL FEATURES" in "".join(
                     x.text or "" for x in t.iter(qn("w:t")))][0]
        self.assertEqual(len(first.findall(qn("w:tr"))), 2 + 4)
        self.assertIn("(eV x cts/s)", doc_text(self.out))

    def test_publish_box_is_ticked(self):
        self.fill([item(), item(region("O 1s", start=540.0), publish=False)])
        from docx.oxml.ns import qn
        states = [e.get(qn("w14:val")) if False else e.get(
            "{%s}val" % sss_fixtures.W14)
            for e in self.body().iter("{%s}checked" % sss_fixtures.W14)]
        self.assertEqual(states, ["1", "0", "0", "1"])
        self.assertIn("Published Spectra: 1", doc_text(self.out))

    def test_a_survey_only_choice_drops_the_high_resolution_page(self):
        self.fill([survey_item()])
        self.assertNotIn("Insert high-resolution", doc_text(self.out))

    def test_a_missing_part_of_the_template_is_said(self):
        from docx import Document
        d = Document()
        d.add_paragraph("not the template")
        d.save(self.tpl)
        with self.assertRaises(sss.SssError):
            self.fill([item()])


@unittest.skipUnless(HAVE and HAVE_XL, "needs openpyxl")
class ExcelTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.tpl = sss_fixtures.make_xlsx(os.path.join(self.tmp, "t.xlsx"))
        self.out = os.path.join(self.tmp, "out.xlsx")

    def fill(self, items):
        sss.number(items)
        sss.fill_excel(self.tpl, self.out, items)
        return openpyxl.load_workbook(self.out)

    def test_cu_example_is_kept_and_spectra_appended(self):
        wb = self.fill([survey_item(), item()])
        self.assertEqual(wb.sheetnames, ["Survey", "HighResolution",
                                         "1 Survey", "2 C 1s"])
        old = openpyxl.load_workbook(self.tpl)
        for name in ("Survey", "HighResolution"):
            self.assertEqual([[c.value for c in row] for row in wb[name]],
                             [[c.value for c in row] for row in old[name]])

    def test_appended_sheet_holds_the_plotted_data(self):
        it = shifted(region(), 1.0)
        wb = self.fill([it])
        ws = wb["1 C 1s"]
        self.assertEqual([c.value for c in ws[1]],
                         ["Corrected binding energy (eV)", "Counts/s"])
        self.assertAlmostEqual(ws["A2"].value, it.region.energy[0])
        self.assertAlmostEqual(ws["B2"].value, it.region.counts[0] / 1.0)
        self.assertEqual(ws.max_row, 1 + len(it.region.energy))

    def test_each_appended_sheet_has_its_own_chart_of_its_own_data(self):
        self.fill([survey_item(), item()])
        with zipfile.ZipFile(self.out) as z:
            charts = [z.read(n).decode("utf-8") for n in z.namelist()
                      if n.startswith("xl/charts/chart") and n.endswith(".xml")]
        self.assertEqual(len(charts), 4)
        self.assertEqual(sum("'1 Survey'!" in c for c in charts), 1)
        self.assertEqual(sum("'2 C 1s'!$A$2:$A$102" in c for c in charts), 1)

    def test_chart_axes_have_round_ticks_and_three_figures_at_most(self):
        r = region()
        r.energy = [e + 0.3 for e in r.energy]              # 280.3 - 295.3
        r.counts = [c * 100 for c in r.counts]
        self.fill([item(r)])
        with zipfile.ZipFile(self.out) as z:
            xml = next(z.read(n).decode("utf-8") for n in z.namelist()
                       if n.startswith("xl/charts/chart") and n.endswith(".xml")
                       and "'1 C 1s'!" in z.read(n).decode("utf-8"))
        from lxml import etree
        ns = {"c": sss.NS_C}
        xax, yax = etree.fromstring(xml.encode("utf-8")).findall(
            ".//c:valAx", ns)[:2]

        def val(ax, path):
            return float(ax.find(path, ns).get("val"))

        step = val(xax, "c:majorUnit")
        lo, hi = val(xax, "c:scaling/c:min"), val(xax, "c:scaling/c:max")
        self.assertIn(step, (1, 2, 5, 10, 20, 50, 100, 200))
        self.assertEqual((lo % step, hi % step), (0, 0))
        self.assertTrue(lo <= min(r.energy) and hi >= max(r.energy))
        divisor = val(yax, "c:dispUnits/c:custUnit")
        self.assertLess(max(r.counts) / divisor, 1000)
        self.assertGreaterEqual(max(r.counts) / divisor, 100)
        self.assertIsNone(yax.find("c:dispUnits/c:dispUnitsLbl", ns))

    def test_survey_energy_axis_has_little_empty_room(self):
        self.assertEqual(sss._round_axis([-5.0, 1350.0]), (0.0, 1400.0, 200.0))
        self.assertEqual(sss._round_axis([278.1, 298.0]), (278.0, 298.0, 2.0))

    def test_noise_on_a_high_level_raises_the_chart_axis(self):
        self.fill([item(flat(region()))])
        with zipfile.ZipFile(self.out) as z:
            xml = next(z.read(n) for n in z.namelist()
                       if n.startswith("xl/charts/chart") and n.endswith(".xml")
                       and b"'1 C 1s'!" in z.read(n))
        from lxml import etree
        ns = {"c": sss.NS_C}
        yax = etree.fromstring(xml).findall(".//c:valAx", ns)[1]
        lo = float(yax.find("c:scaling/c:min", ns).get("val"))
        hi = float(yax.find("c:scaling/c:max", ns).get("val"))
        step = float(yax.find("c:majorUnit", ns).get("val"))
        self.assertTrue(120.0 < lo <= 140.0, lo)       # counts/s: 140 - 148
        self.assertTrue(148.0 <= hi < 170.0, hi)
        self.assertEqual((lo % step, hi % step), (0, 0))

    def test_same_region_name_twice_gets_two_sheets(self):
        wb = self.fill([item(region("C 1s", "PET")),
                        item(region("C 1s", "PTFE"))])
        self.assertEqual(wb.sheetnames[2:], ["1 C 1s", "2 C 1s"])

    def test_fit_curves_are_extra_columns(self):
        wb = self.fill([item(fitted())])
        head = [c.value for c in wb["1 C 1s"][1]]
        self.assertEqual(head[2:], ["Background", "C-C", "C-O", "Envelope"])

    def test_template_without_the_two_sheets_is_refused(self):
        wb = openpyxl.Workbook()
        wb.save(self.tpl)
        with self.assertRaises(sss.SssError):
            self.fill([item()])


@unittest.skipUnless(HAVE, "needs numpy")
class DataFileTest(unittest.TestCase):
    def test_raw_two_column_tab_delimited(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        items = [shifted(region(), 1.25)]
        sss.number(items)
        paths = sss.write_data_files(tmp, items)
        self.assertEqual([os.path.basename(p) for p in paths], ["A01_C1s.txt"])
        with open(paths[0], encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        self.assertEqual(lines[0], "Binding Energy (eV)\tCounts/s")
        x, y = lines[1].split("\t")
        self.assertAlmostEqual(float(x), 295.0)          # not the shifted one
        self.assertAlmostEqual(float(y), items[0].raw.counts[0] / 1.0)


@unittest.skipUnless(HAVE and HAVE_XL and os.environ.get("XPS_SSS_TEMPLATES"),
                     "set XPS_SSS_TEMPLATES to the journal's templates")
class RealTemplateTest(unittest.TestCase):
    def test_both_real_templates_fill(self):
        folder = os.environ["XPS_SSS_TEMPLATES"]
        word = glob.glob(os.path.join(folder, "XPS_Blank_Template*.docx"))[0]
        excel = glob.glob(os.path.join(folder, "XPS_Figure_Template*.xlsx"))[0]
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        items = [survey_item(), item(fitted()), item(fitted("PTFE"))]
        sss.number(items)
        sss.fill_word(word, os.path.join(tmp, "o.docx"), items)
        text = doc_text(os.path.join(tmp, "o.docx"))
        for want in ("A01_Survey", "A02_C1s", "B03_C1s", "C-O",
                     "SPECIMEN DESCRIPTION (ACCESSION # B)"):
            self.assertIn(want, text)
        sss.fill_excel(excel, os.path.join(tmp, "o.xlsx"), items)
        wb = openpyxl.load_workbook(os.path.join(tmp, "o.xlsx"))
        self.assertEqual(wb.sheetnames, ["Survey", "HighResolution",
                                         "1 Survey", "2 C 1s", "3 C 1s"])


if __name__ == "__main__":
    unittest.main()
