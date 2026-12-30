"""The Surface Science Spectra dialog in the running window (sss_ui.py):
choosing, ordering and numbering spectra, and the files it writes.

Run:  python -m unittest tests.test_sss_app
"""

import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

try:
    import tkinter as tk
    import spectradeck as ee
    HAVE = ee.HAVE_MPL
except Exception:                                   # pragma: no cover
    tk, ee, HAVE = None, None, False

import sss_fixtures
from annotations import sample_key
from readers import SpectrumFile
from test_sss import HAVE_XL, doc_text, region

try:
    import docx  # noqa: F401
    import numpy  # noqa: F401
except ImportError:
    HAVE = False


@unittest.skipUnless(HAVE and HAVE_XL, "needs Tk, python-docx and openpyxl")
class SssDialogTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import matplotlib
        cls._rc = matplotlib.rcParams.copy()
        try:
            cls.root = tk.Tk()
        except tk.TclError:
            raise unittest.SkipTest("no display")
        cls.root.withdraw()
        cls.dir = tempfile.mkdtemp(prefix="sss_app_")
        cls.data = os.path.join(cls.dir, "a.vms")
        with open(cls.data, "wb") as fh:
            fh.write(b"stand-in for an instrument file")
        cls._load = ee.load_file
        cls._boxes = (ee.messagebox.showinfo, ee.messagebox.showwarning,
                      ee.messagebox.showerror)
        ee.messagebox.showinfo = ee.messagebox.showwarning = \
            ee.messagebox.showerror = lambda *a, **k: None

    @classmethod
    def tearDownClass(cls):
        (ee.messagebox.showinfo, ee.messagebox.showwarning,
         ee.messagebox.showerror) = cls._boxes
        ee.load_file = cls._load
        cls.root.destroy()
        import matplotlib
        matplotlib.rcParams.update(cls._rc)
        shutil.rmtree(cls.dir, ignore_errors=True)

    def setUp(self):
        regions = [region("C 1s", "PET"),
                   region("Survey", "PET", start=1200.0, n=1201, step=1.0),
                   region("O 1s", "PET", start=540.0)]

        f = SpectrumFile()
        f.path = self.data
        f.format_name = "VAMAS"
        f.regions = regions
        f.instrument = {}
        f._finish()
        ee.load_file = lambda p: f
        self.ws = ee.Workspace(self.root)
        self.addCleanup(self._close)
        self.ws._add_file(self.data)
        self.regions = regions
        out = os.path.join(self.dir, self.id().rsplit(".", 1)[1])
        os.makedirs(out, exist_ok=True)
        self.out = out
        self.word = sss_fixtures.make_docx(os.path.join(out, "tpl.docx"))
        self.excel = sss_fixtures.make_xlsx(os.path.join(out, "tpl.xlsx"))

    def _close(self):
        for w in self.root.winfo_children():
            w.destroy()

    def dialog(self):
        d = self.ws.open_sss()
        d.set_templates(self.word, self.excel)
        return d

    def names(self, d):
        return [(r["region"], r["figure"], r["id"]) for r in d.rows()]

    def test_opens_surveys_first_numbered(self):
        d = self.dialog()
        self.assertEqual(
            [n[0] for n in self.names(d)], ["Survey", "C 1s", "O 1s"])
        self.assertEqual([n[1] for n in self.names(d)], [1, 2, 3])
        self.assertEqual(self.names(d)[1][2], "A02_C1s")

    def test_starts_from_the_ticked_spectra(self):
        self.ws.checked = {id(self.regions[2])}
        d = self.dialog()
        self.assertEqual([r["region"] for r in d.rows() if r["include"]],
                         ["O 1s"])
        self.assertEqual([r["figure"] for r in d.rows()
                          if r["include"]], [1])
        self.assertEqual([i.raw.name for i in d.chosen()], ["O 1s"])

    def test_leaving_one_out_and_moving_renumbers(self):
        d = self.dialog()
        d.toggle_include(1)                      # C 1s out
        self.assertEqual([n[1] for n in self.names(d)], [1, "", 2])
        d.move(2, -1)
        d.move(1, -1)                            # O 1s to the top
        self.assertEqual([(i.raw.name, i.figure) for i in d.chosen()],
                         [("O 1s", 1), ("Survey", 2)])

    def test_renamed_sample_and_publish_choice_reach_the_document(self):
        fid = self.ws.file_ids[id(self.ws.docs[0])]
        self.ws.ann.set_name("sample_names", sample_key(fid, "PET"),
                             "Mylar film", "PET")
        self.ws._ann_changed()
        d = self.dialog()
        d.toggle_publish(2)
        d.export(os.path.join(self.out, "sub.docx"))
        text = doc_text(os.path.join(self.out, "sub.docx"))
        self.assertIn("Specimen: Mylar film", text)
        self.assertIn("Published Spectra: 2", text)

    def test_export_writes_word_excel_and_data_files(self):
        d = self.dialog()
        written = d.export(os.path.join(self.out, "sub.docx"))
        names = sorted(os.path.relpath(p, self.out).replace(os.sep, "/")
                       for p in written)
        self.assertEqual(names, [
            "sub.docx", "sub.xlsx", "sub_data/A01_Survey.txt",
            "sub_data/A02_C1s.txt", "sub_data/A03_O1s.txt"])
        for p in written:
            self.assertTrue(os.path.getsize(p) > 0)

    def test_data_files_can_be_left_out(self):
        d = self.dialog()
        d.data_var.set(False)
        written = d.export(os.path.join(self.out, "sub.docx"))
        self.assertEqual(len(written), 2)

    def test_nothing_chosen_writes_nothing(self):
        d = self.dialog()
        d.set_all(False)
        self.assertEqual(d.export(os.path.join(self.out, "sub.docx")), [])
        self.assertFalse(os.path.exists(os.path.join(self.out, "sub.docx")))


if __name__ == "__main__":
    unittest.main()
