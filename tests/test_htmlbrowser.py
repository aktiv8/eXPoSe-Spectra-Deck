"""The offline HTML data browser: payload building, encoding, the page it is
written into, and (with Node installed) the JavaScript against Python results.

Run:  python -m unittest discover tests
"""

import base64
import copy
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import zlib

ROOT =os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import annotations  # noqa: E402
import casaquant  # noqa: E402
import exporters  # noqa: E402
import holder  # noqa: E402
import htmlbrowser as hb  # noqa: E402
import plots  # noqa: E402
import reportspec  # noqa: E402
import themes  # noqa: E402
from readers import ImageBlob, Region, SpectrumFile  # noqa: E402

try:
    from PIL import Image
    HAVE_PIL = True
except Exception:
    HAVE_PIL = False

sys.path.insert(0, os.path.join(ROOT, "tests"))
try:
    from test_casafit import fitted_region
    HAVE_FIT = True
except Exception:
    HAVE_FIT = False


def region(name="C 1s", sample="S1", n=41, lo=280.0, hi=292.0, peak=286.0,
           level=None, etch=None, scale=1.0, hv=1486.6, regular=True):
    e = [hi - i * (hi - lo) / (n - 1) for i in range(n)]
    if not regular:
        e = [x + (0.013 if i % 3 == 0 else 0.0) for i, x in enumerate(e)]
    c = [scale * (100 + 900 * 2.718 ** (-((x - peak) / 1.0) ** 2))
         for x in e]
    return Region(name=name, index=0, offset=0, energy=e, counts=c,
                  decodable=True, sample=sample, photon_energy=hv,
                  pass_energy=20.0, dwell=0.1, step=(hi - lo) / (n - 1),
                  etch_level=level, etch_time=etch, source="a.vms",
                  count_units="counts/s")


def doc(path, regions, positions=None, images=None, instrument=None):
    f = SpectrumFile()
    f.path = path
    f.format_name = "Test"
    f.regions = regions
    f.instrument = instrument or {"Instrument": "Test Spec"}
    f.images = images or []
    f._sample_pos = positions or {}
    f._finish()
    return f


def jpeg(w=64, h=48):
    import io
    buf = io.BytesIO()
    Image.new("RGB", (w, h), (120, 90, 60)).save(buf, "JPEG")
    return buf.getvalue()


class TestNumbers(unittest.TestCase):
    def test_round_sig(self):
        self.assertEqual(hb.round_sig(1234.56789012), 1234.568)
        self.assertEqual(hb.round_sig(0), 0)
        self.assertEqual(hb.round_sig(-0.000123456789), -0.0001234568)
        self.assertIsNone(hb.round_sig(float("nan")))

    def test_regular_axis_is_packed_as_start_step_count(self):
        xs = [292.0 - i * 0.3 for i in range(41)]
        ax = hb.pack_axis(xs)
        self.assertEqual(set(ax), {"x0", "dx", "n"})
        self.assertEqual(ax["n"], 41)
        back = [ax["x0"] + ax["dx"] * i for i in range(ax["n"])]
        for a, b in zip(xs, back):
            self.assertAlmostEqual(a, b, 5)

    def test_irregular_axis_is_kept_as_a_list(self):
        xs = [1.0, 2.0, 2.5, 4.0, 4.1]
        self.assertEqual(hb.pack_axis(xs), xs)
        self.assertEqual(hb.pack_axis([1.0, 2.0]), [1.0, 2.0])

    def test_jpeg_size(self):
        if not HAVE_PIL:
            self.skipTest("Pillow not installed")
        self.assertEqual(hb.jpeg_size(jpeg(64, 48)), (64, 48))
        self.assertEqual(hb.jpeg_size(jpeg(301, 17)), (301, 17))
        self.assertIsNone(hb.jpeg_size(b"not a jpeg"))
        self.assertIsNone(hb.jpeg_size(b"\xff\xd8\xff\xe0\x00"))


def survey(n=1101, hv=1486.6):
    """A wide scan with a strong C 1s (285 eV) and O 1s (532 eV)."""
    e = [1100.0 - i * 1100.0 / (n - 1) for i in range(n)]
    c = [50 + 900 * 2.718 ** (-((x - 285.0) / 2.0) ** 2)
         + 1500 * 2.718 ** (-((x - 532.0) / 2.0) ** 2) for x in e]
    return Region(name="Survey", index=0, offset=0, energy=e, counts=c,
                  decodable=True, sample="S1", photon_energy=hv,
                  pass_energy=160.0, dwell=0.1, step=1.0, source="a.vms",
                  count_units="counts/s")


class TestElementIdentification(unittest.TestCase):
    def test_line_table_is_shipped(self):
        el = hb.build_payload([doc("a.vms", [region()])])["elements"]
        import xpslines
        self.assertEqual(len(el["lines"]), len(xpslines.load_lines()))
        self.assertEqual(el["lines"][0][:2], ["Li", "1s"])
        self.assertIn("C", el["common"])
        self.assertEqual(el["hv"], xpslines.DEFAULT_HV)
        # an Auger line has a kinetic energy and no binding energy
        auger = [x for x in el["lines"] if x[2] is None]
        self.assertTrue(auger and all(x[3] is not None for x in auger))

    def test_no_lines_no_table_rows(self):
        p = hb.build_payload([doc("a.vms", [survey()])], lines=[])
        self.assertEqual(p["elements"]["lines"], [])
        self.assertNotIn("auto", p["samples"][0]["regions"][0])

    def test_surveys_get_automatic_labels(self):
        reg = hb.build_payload([doc("a.vms", [survey()])])["samples"][0]["regions"][0]
        labels = {a["label"]: a["be"] for a in reg["auto"]}
        self.assertAlmostEqual(labels["C 1s"], 285.0, delta=1.0)
        self.assertAlmostEqual(labels["O 1s"], 532.0, delta=1.0)

    def test_narrow_scans_get_none(self):
        p = hb.build_payload([doc("a.vms", [region("C 1s")])])
        self.assertNotIn("auto", p["samples"][0]["regions"][0])

    def test_labels_follow_the_shifted_axis(self):
        r = survey()
        shifted = hb.build_payload(
            [doc("a.vms", [r])],
            display=lambda x: __import__("dataclasses").replace(
                x, energy=[e + 1.0 for e in x.energy]))
        labels = {a["label"]: a["be"]
                  for a in shifted["samples"][0]["regions"][0]["auto"]}
        self.assertAlmostEqual(labels["C 1s"], 286.0, delta=1.0)


class TestPaths(unittest.TestCase):
    """A page that goes to a customer must not say where the data lived."""

    def test_scrub_paths(self):
        s = hb.scrub_paths
        self.assertEqual(s(r"e:\some\path.vms"), "path.vms")
        self.assertEqual(s(r"saved to Z:\HAXPES-data\JB_MXene\ ok"),
                         "saved to JB_MXene ok")
        self.assertEqual(s("see C:/Users/dm/data/a.vms now"), "see a.vms now")
        self.assertEqual(s("\\\\srv\\share\\d\\x.avg"), "x.avg")
        self.assertEqual(s("/home/u/x/y.spe done"), "y.spe done")

    def test_a_folder_name_with_spaces_does_not_stay_behind(self):
        s = hb.scrub_paths
        self.assertEqual(
            s(r"from C:\Users\Ann Other\My Data 2\run 1\a.vms today"),
            "from a.vms today")
        self.assertEqual(s(r"\\srv\Lab Share\X Y\b.kal"), "b.kal")
        self.assertEqual(s("/Users/Ann Other/My Data/c.spe"), "c.spe")
        self.assertEqual(s("C:/Users/Ann Other/d.vms"), "d.vms")
        # words after a path are kept, also with a slash or a second path
        self.assertEqual(s(r"C:\lab\a.vms and/or the other"),
                         "a.vms and/or the other")
        self.assertEqual(s(r"C:\lab\a.vms then D:\more\b.vms"),
                         "a.vms then b.vms")

    def test_ordinary_text_is_left_alone(self):
        for t in ("http://example.org/a/b", "3/4 and a:b", "Al Kα 1486.6 eV",
                  "https://host/Users/x", "x/home/y", "file.vms"):
            self.assertEqual(hb.scrub_paths(t), t, t)

    def test_metadata_in_the_payload_has_no_paths(self):
        r = region("C 1s")
        d = doc("a.vms", [r], instrument={"Data file": r"C:\lab\a\b.vms",
                                          "Note": "/home/u/run/x.vms"})
        blob = json.dumps(hb.build_payload([d]))
        self.assertNotIn("C:\\\\lab", blob)         # as JSON escapes it
        self.assertNotIn("/home/u", blob)
        self.assertEqual(hb.build_payload([d])["files"][0]["name"], "a.vms")


class TestPayload(unittest.TestCase):
    def test_structure(self):
        d = doc("dir/a.vms", [region("C 1s", "A"), region("O 1s", "A", lo=525,
                                                        hi=540, peak=532),
                              region("C 1s", "B")])
        p = hb.build_payload([d], details={"title": "T", "summary": "S",
                                           "customer": "ACME"},
                             methods_text="How.", calibration="Shifted.")
        self.assertEqual(p["v"], hb.FORMAT_VERSION)
        self.assertEqual([s["name"] for s in p["samples"]], ["A", "B"])
        self.assertEqual([len(s["regions"]) for s in p["samples"]], [2, 1])
        self.assertEqual(p["files"], [{"name": "a.vms", "format": "Test"}])
        self.assertEqual(p["details"]["customer"], "ACME")
        self.assertEqual((p["methods"], p["calibration"]), ("How.", "Shifted."))
        ids = [r["id"] for s in p["samples"] for r in s["regions"]]
        self.assertEqual(ids, ["s0r0", "s0r1", "s1r0"])
        r = p["samples"][0]["regions"][0]
        self.assertTrue(r["binding"])
        self.assertEqual(r["hv"], 1486.6)
        self.assertEqual(r["yunits"], "counts/s")
        self.assertEqual(r["meta"]["Pass energy (eV)"], "20")
        self.assertNotIn("Aperture", r["meta"])          # empty values dropped
        self.assertEqual(p["palette"]["light"], list(themes.PALETTES["Light"]["cycle"]))
        self.assertEqual(len(p["palette"]["dark"]), len(themes.PALETTES["Dark"]["cycle"]))

    def test_no_spectra_is_an_error(self):
        bad = Region(name="X", index=0, offset=0, decodable=False, sample="S")
        with self.assertRaises(hb.ViewerError):
            hb.build_payload([doc("a.vms", [bad])])
        with self.assertRaises(hb.ViewerError):
            hb.build_payload([])

    def test_depth_profile_levels(self):
        regs = [region("C 1s", "P", level=i, etch=30.0 * i) for i in range(4)]
        p = hb.build_payload([doc("a.vms", regs)])
        rs = p["samples"][0]["regions"]
        self.assertEqual([r["level"] for r in rs], [0, 1, 2, 3])
        self.assertEqual(rs[3]["etch"], 90.0)
        self.assertEqual(rs[3]["meta"]["Etch level"], "3")

    def test_display_hook_renames_and_shifts(self):
        d = doc("a.vms", [region("C 1s", "raw")])

        def display(r):
            q = copy.copy(r)
            q.sample, q.name = "Renamed", "Carbon"
            q.energy = [e + 0.5 for e in r.energy]
            return q
        p = hb.build_payload([d], display)
        s = p["samples"][0]
        self.assertEqual((s["name"], s["regions"][0]["name"]),
                         ("Renamed", "Carbon"))
        ax = s["regions"][0]["e"]
        self.assertAlmostEqual(ax["x0"], 292.5, 4)

    def test_notes_and_markers_come_from_the_annotations(self):
        d = doc("a.vms", [region("C 1s", "S1")])
        ann = annotations.Annotations()
        d.annotations, d.file_id = ann, "f1"
        ann.set_note("sample_notes", annotations.sample_key("f1", "S1"),
                     "sample note")
        ann.set_note("region_notes", annotations.region_key("f1", "S1", "C 1s"),
                     "region note")
        ann.add_marker("f1", "S1", "C 1s", 285.0, "C 1s")
        ann.set_shift(annotations.sample_key("f1", "S1"), 0.8)
        p = hb.build_payload([d])
        s = p["samples"][0]
        self.assertEqual(s["note"], "sample note")
        self.assertEqual(s["regions"][0]["note"], "region note")
        self.assertEqual(s["regions"][0]["markers"],
                         [{"be": 285.8, "label": "C 1s"}])

    def test_unregular_axis_survives(self):
        p = hb.build_payload([doc("a.vms", [region(regular=False)])])
        e = p["samples"][0]["regions"][0]["e"]
        self.assertIsInstance(e, list)
        self.assertEqual(len(e), 41)

    def test_figures(self):
        d = doc("a.vms", [region()])
        p = hb.build_payload([d], figures=[
            {"name": "Fig", "caption": "cap", "pages": [b"\x89PNGdata"]},
            {"name": "Empty", "caption": "", "pages": []}])
        self.assertEqual(len(p["figures"]), 1)
        self.assertTrue(p["figures"][0]["pages"][0].startswith(
            "data:image/png;base64,"))
        self.assertEqual(p["figures"][0]["caption"], "cap")

    def test_several_files_and_samples_keep_their_file(self):
        a = doc("a.vms", [region("C 1s", "S1")])
        b = doc("b.vms", [region("C 1s", "S1")])
        p = hb.build_payload([a, b])
        self.assertEqual([s["file"] for s in p["samples"]], [0, 1])
        self.assertEqual([f["name"] for f in p["files"]], ["a.vms", "b.vms"])

    @unittest.skipUnless(HAVE_PIL, "Pillow not installed")
    def test_holder_photo_with_calibrated_positions(self):
        blob = ImageBlob(name="Holder", offset=0, data=jpeg(200, 100),
                         is_jpeg_intact=True)
        d = doc("a.vms", [region("C 1s", "S1"), region("C 1s", "S2")],
                positions={"S1": (0.0, 0.0), "S2": (10.0, 0.0)}, images=[blob])
        calib = dict(holder.DEFAULT, mm_per_px=0.5)
        p = hb.build_payload([d], calib=calib)
        self.assertEqual(len(p["holders"]), 1)
        hd = p["holders"][0]
        self.assertEqual((hd["w"], hd["h"]), (200, 100))
        self.assertTrue(hd["photo"].startswith("data:image/jpeg;base64,"))
        self.assertEqual(hd["points"]["S1"], [100.0, 50.0])
        self.assertEqual(hd["points"]["S2"], [120.0, 50.0])
        # without a calibration the photo is kept but no markers are placed
        p = hb.build_payload([d])
        self.assertEqual(p["holders"][0]["points"], {})


try:
    import numpy as np
    HAVE_NP = True
except Exception:
    HAVE_NP = False

CAMERA_CAL = {"width": 64, "height": 48, "um_per_px_x": 50.0,
              "um_per_px_y": 50.0, "x_mm": 10.0, "y_mm": 20.0}


def eighths(v):
    """A value the page stores exactly (multiples of 1/8)."""
    return round(v * 8) / 8


def map_cube(nx=6, ny=4, ne=40, seed=1):
    """A small SnapMap: a peak on a sloping baseline, brighter to one side,
    with reproducible noise; every value a multiple of 1/8."""
    import snapmap
    energy = [300.0 - 0.25 * i for i in range(ne)]
    rng = np.random.RandomState(seed)
    blocks = []
    for iy in range(ny):
        for ix in range(nx):
            f = 1.0 + 0.1 * ix + 0.05 * iy
            y = [eighths(20 + 0.5 * c + 60 * f * 2.718 ** (-((c - 18) / 3.0) ** 2)
                         + rng.uniform(-3, 3)) for c in range(ne)]
            blocks.append(((ix, iy), y))
    cube = snapmap.build(energy, nx, ny, -25.0, 10.0, -15.0, 10.0, blocks)
    cube.stage_x_mm, cube.stage_y_mm = 10.0, 20.0
    return cube


def cube_region(cube, name="C 1s", sample="S1"):
    r = region(name, sample, n=cube.n_energy)
    r.energy = list(cube.energy)
    r.counts = cube.total()
    r.extra["cube"] = cube
    return r


def camera_blob(name="S1 Pt #001a  10:00"):
    from readers.imaging import encode_png
    px = bytes((x * 4) % 256 if c == 0 else (y * 5) % 256 if c == 1 else 90
               for y in range(48) for x in range(64) for c in range(3))
    return ImageBlob(name=name, offset=0, data=encode_png(64, 48, px),
                     is_jpeg_intact=False, fmt="png", sample="S1",
                     calib=dict(CAMERA_CAL))


@unittest.skipUnless(HAVE_NP and HAVE_PIL, "numpy and Pillow needed")
def casa_quant_of(**samples):
    """A ``casaquant.CasaQuant`` from ``{name: {"survey":[(el,pct),...],
    "regions":[(name,pos,pct),...], "dparam":[(name,fwhm),...]}}``."""
    cq = casaquant.CasaQuant(folder="")
    for name, data in samples.items():
        cq.samples[name] = casaquant.SampleQuant(
            survey=[{"element": e, "pct": p}
                   for e, p in data.get("survey", ())],
            regions=[{"name": n, "position": pos, "at_pct": p}
                    for n, pos, p in data.get("regions", ())],
            dparam=[{"name": n, "fwhm": f} for n, f in data.get("dparam", ())])
    return cq


class TestCasaxpsPayload(unittest.TestCase):
    """CasaXPS's own exported quantification (Quant_survey.txt etc., see
    casaquant.py) is preferred over the fit-derived breakdown for a sample
    it names, in the page's Quantification tab; the regions themselves
    (and any embedded fit) are unaffected."""

    def test_a_named_sample_gets_a_casaxps_block(self):
        cq = casa_quant_of(A=dict(survey=[("O 1s", 1.82), ("C 1s", 27.46)],
                                  regions=[("C 1s (Ring)", 284.69, 16.84)],
                                  dparam=[("C KVV", 13.5)]))
        d = doc("a.vms", [region("C 1s", "A"), region("O 1s", "B")])
        p = hb.build_payload([d], casa_quant=cq)
        by_name = {s["name"]: s for s in p["samples"]}
        self.assertIn("casaxps", by_name["A"])
        self.assertNotIn("casaxps", by_name["B"])
        cx = by_name["A"]["casaxps"]
        self.assertEqual(cx["survey"], [{"element": "O 1s", "pct": 1.82},
                                        {"element": "C 1s", "pct": 27.46}])
        self.assertEqual(cx["regions"], [{"name": "C 1s (Ring)",
                                         "position": 284.69, "at_pct": 16.84}])
        self.assertEqual(cx["dparam"], [{"name": "C KVV", "fwhm": 13.5}])
        # the region itself is still there, untouched
        self.assertEqual(by_name["A"]["regions"][0]["name"], "C 1s")

    def test_no_casa_quant_means_no_key(self):
        p = hb.build_payload([doc("a.vms", [region("C 1s", "A")])])
        self.assertNotIn("casaxps", p["samples"][0])

    def test_matches_past_a_sample_name_prefix(self):
        cq = casa_quant_of(A=dict(survey=[("O 1s", 1.0)]))
        d = doc("a.vms", [region("C 1s", "Sample Name: A")])
        p = hb.build_payload([d], casa_quant=cq)
        self.assertIn("casaxps", p["samples"][0])

    def test_matches_the_display_name_not_the_raw_one(self):
        cq = casa_quant_of(Renamed=dict(survey=[("O 1s", 1.0)]))
        d = doc("a.vms", [region("C 1s", "raw")])

        def display(r):
            q = copy.copy(r)
            q.sample = "Renamed"
            return q
        p = hb.build_payload([d], display, casa_quant=cq)
        self.assertIn("casaxps", p["samples"][0])

    def test_a_note_is_added(self):
        cq = casa_quant_of(A=dict(survey=[("O 1s", 1.0)]))
        p = hb.build_payload([doc("a.vms", [region("C 1s", "A")])],
                             casa_quant=cq)
        self.assertTrue(any("CasaXPS's own exported result" in n
                            for n in p["build_notes"]))


class TestCamerasAndMaps(unittest.TestCase):
    def payload(self, **kw):
        cube = map_cube()
        d = doc("a.vgd", [region("C 1s", "S2"), cube_region(cube)],
                positions={"S1": (10.0, 20.0), "S2": (10.1, 20.1)},
                images=[camera_blob()])
        return hb.build_payload([d], **kw), cube

    def test_the_picture_is_shrunk_and_carries_its_points(self):
        p, _cube = self.payload()
        (cam,) = p["cameras"]
        self.assertTrue(cam["img"].startswith("data:image/jpeg;base64,"))
        self.assertEqual((cam["w"], cam["h"]), (64, 48))
        self.assertEqual(cam["fov"], [3.2, 2.4])
        self.assertEqual(cam["sample"], "S1")
        self.assertEqual(cam["bar_px"], 20.0)               # 1 mm at 50 um/px
        # image x runs against stage X, y with stage Y (snapshot.py)
        self.assertEqual(cam["points"]["S1"], [32.0, 24.0])
        self.assertEqual(cam["points"]["S2"], [30.0, 26.0])
        (out,) = cam["maps"]
        self.assertEqual(out["sample"], "S1")
        left, top, w, h = out["rect"]
        self.assertAlmostEqual(left + w / 2, 32.0, places=1)
        self.assertAlmostEqual(top + h / 2, 24.0, places=1)
        self.assertAlmostEqual(w, 6 * 10 / 50, places=1)       # 60 um at 50 um/px

    def test_a_large_picture_is_scaled_down_and_points_follow(self):
        from readers.imaging import encode_png
        w, h = 1600, 1200
        blob = ImageBlob("big", 0, encode_png(w, h, bytes(w * h * 3)), False,
                         fmt="png", sample="S1",
                         calib=dict(CAMERA_CAL, width=w, height=h,
                                    um_per_px_x=5.0, um_per_px_y=5.0))
        d = doc("a.vgd", [region("C 1s", "S1")], positions={"S1": (10.0, 20.0)},
                images=[blob])
        (cam,) = hb.build_payload([d])["cameras"]
        self.assertEqual((cam["w"], cam["h"]), (800, 600))
        self.assertEqual(cam["points"]["S1"], [400.0, 300.0])     # centre, halved
        self.assertEqual(cam["bar_px"], 100.0)                    # 1 mm = 200 px, halved

    def test_map_pixels_survive_the_round_trip(self):
        p, cube = self.payload()
        (m,) = p["maps"]
        self.assertEqual((m["nx"], m["ny"], m["n"]), (6, 4, 40))
        raw = np.frombuffer(zlib.decompress(base64.b64decode(m["z"])), "<u2")
        got = raw.reshape(4, 6, 40).astype(float) * m["q"]
        self.assertEqual(m["q"], hb.MAP_STEP)
        self.assertLessEqual(np.abs(got - cube.array3d()).max(), m["q"] / 2)
        self.assertTrue(np.array_equal(got, cube.array3d()))     # eighths: exact
        self.assertEqual(hb.pack_axis(list(cube.energy)), m["e"])
        self.assertEqual((m["x0"], m["dx"], m["y0"], m["dy"]),
                         (-25.0, 10.0, -15.0, 10.0))
        # linked both ways: the spectrum knows its map, the map its spectrum
        reg = [r for s in p["samples"] for r in s["regions"] if r.get("map")][0]
        self.assertEqual(reg["map"], m["id"])
        self.assertEqual(m["region"], reg["id"])
        self.assertEqual((m["sample"], m["name"]), ("S1", "C 1s"))

    def test_the_map_knows_which_picture_it_lies_on(self):
        p, _cube = self.payload()
        (m,) = p["maps"]
        self.assertEqual(m["cam"]["id"], p["cameras"][0]["id"])
        # the picture's edges in the map's own micrometres (map centred on it)
        self.assertEqual(m["cam"]["ext"], [-1600.0, 1600.0, 1200.0, -1200.0])
        self.assertEqual(m["stage"], [10.0, 20.0])

    def test_switches_leave_things_out(self):
        p, _c = self.payload(cameras=False)
        self.assertEqual(p["cameras"], [])
        self.assertIsNone(p["maps"][0]["cam"])
        p, _c = self.payload(snapmaps=False)
        self.assertEqual(p["maps"], [])
        self.assertTrue(all("map" not in r for s in p["samples"]
                            for r in s["regions"]))
        self.assertEqual(len(p["cameras"]), 1)

    def test_no_maps_or_pictures_still_gives_the_keys(self):
        p = hb.build_payload([doc("a.vms", [region("C 1s", "S1")])])
        self.assertEqual((p["cameras"], p["maps"], p["build_notes"]), ([], [], []))

    def test_an_uncalibrated_picture_is_not_a_camera_view(self):
        blob = ImageBlob("holder", 0, jpeg(50, 40), True)
        p = hb.build_payload([doc("a.vms", [region("C 1s", "S1")], images=[blob])])
        self.assertEqual(p["cameras"], [])

    def test_maps_are_thinned_to_fit_a_size_budget(self):
        items = [(map_cube(seed=s), map_cube().energy) for s in (1, 2, 3)]
        full = sum(n for _e, n in (hb.pack_cube(c, e) for c, e in items))
        half = sum(n for _e, n in (hb.pack_cube(c, e, 2) for c, e in items))
        self.assertLess(half, full)
        entries, rebin, dropped = hb.pack_maps(items, budget=full)
        self.assertEqual((len(entries), rebin, dropped), (3, 1, 0))
        entries, rebin, dropped = hb.pack_maps(items, budget=(full + half) // 2)
        self.assertEqual((len(entries), rebin, dropped), (3, 2, 0))
        self.assertEqual(entries[0]["n"], 20)
        self.assertEqual(entries[0]["e"]["n"], 20)
        entries, rebin, dropped = hb.pack_maps(items, budget=1)
        self.assertEqual((entries, dropped), ([], 3))

    def test_the_payload_says_when_it_thinned_or_dropped_maps(self):
        cube = map_cube()
        d = doc("a.vgd", [cube_region(cube)], positions={"S1": (10.0, 20.0)})
        full = hb.pack_cube(cube, cube.energy)[1]
        half = hb.pack_cube(cube, cube.energy, 2)[1]
        old = hb.MAP_BUDGET
        self.addCleanup(setattr, hb, "MAP_BUDGET", old)
        hb.MAP_BUDGET = (full + half) // 2
        p = hb.build_payload([d])
        self.assertEqual(p["maps"][0]["n"], 20)
        self.assertTrue(any("2 energy channels summed" in n
                            for n in p["build_notes"]))
        hb.MAP_BUDGET = 1
        p = hb.build_payload([d])
        self.assertEqual(p["maps"], [])
        self.assertTrue(any("left out" in n for n in p["build_notes"]))
        # and the spectrum stays, with no link to a map that is not there
        self.assertNotIn("map", p["samples"][0]["regions"][0])

    def test_rebinned_map_sums_the_channels(self):
        cube = map_cube()
        entry, _n = hb.pack_cube(cube, cube.energy, rebin=2)
        raw = np.frombuffer(zlib.decompress(base64.b64decode(entry["z"])), "<u2")
        got = raw.reshape(4, 6, 20) * entry["q"]
        want = cube.array3d().reshape(4, 6, 20, 2).sum(axis=3)
        self.assertLessEqual(np.abs(got - want).max(), entry["q"] / 2 + 1e-9)


def image_map_region(k, name="Au 4f", ke=1402.69, x_mm=10.0, z_um=900.0,
                     when="2017-09-08 09:00:00", position="P1", nx=14, ny=11,
                     hv=1486.6):
    """A Kratos imaging map as the reader makes it: a non-plottable region
    holding a one-channel cube of integer counts (a bright blob whose width
    and position depend on ``k``, plus noise)."""
    import kratosmap
    rng = np.random.default_rng(100 + k)
    yy, xx = np.mgrid[0:ny, 0:nx]
    blob = 40 * np.exp(-((xx - 6.0 - 0.2 * k) ** 2 + (yy - 5.0) ** 2)
                       / (2 * (1.5 + 0.4 * k) ** 2))
    vals = np.rint(blob + rng.poisson(4, size=(ny, nx))).astype(float)
    o = {"# points per line in map": str(nx), "# lines in map": str(ny),
         "step size x coord": f"{2 / (nx - 1):.6g}",
         "step size y coord": f"{2 / (ny - 1):.6g}",
         "Full Scale Deflection X": "0.236 mm",
         "Full Scale Deflection Y": "0.236 mm",
         "Map energy/mass": f"{ke} eV",
         "Stage X Position": f"{x_mm / 1000} m", "Stage Y Position": "0.001 m"}
    cube = kratosmap.build_cube(o, vals.ravel().tolist())
    cube.energy = [round(hv - ke, 6)]
    return Region(
        name=name, index=k, offset=k, technique="XPS imaging", decodable=False,
        sample=position, photon_energy=hv, pass_energy=160.0, dwell=120.0,
        date=when, pos_x=x_mm, pos_y=1.0, energy_label="Binding Energy",
        extra={"cube": cube, "map_ke": ke, "acq_mode": "Stigmatic map",
               "position_name": position, "stage_z_um": z_um, "n_scans": 1})


def image_series():
    """Six maps: a focus series at P1 (Z steps), then Au 4f and Cu 2p at P2
    (same height; two of them at one time, so only the frame number tells them
    apart): every kind of series the page has to tell apart."""
    return [
        image_map_region(0, z_um=900.0, when="2017-09-08 09:00:00"),
        image_map_region(1, z_um=930.0, when="2017-09-08 09:02:00"),
        image_map_region(2, z_um=960.0, when="2017-09-08 09:04:00"),
        image_map_region(3, x_mm=12.0, position="P2", z_um=960.0,
                         when="2017-09-08 09:10:00"),
        image_map_region(4, name="Cu 2p", ke=554.69, x_mm=12.0, position="P2",
                         z_um=960.0, when="2017-09-08 09:10:00"),
        image_map_region(5, name="Cu 2p", ke=554.69, x_mm=12.0, position="P2",
                         z_um=960.0, when="2017-09-08 09:30:00")]


class TestImagingMaps(unittest.TestCase):
    def payload(self, regions=None, **kw):
        d = doc("k.kal", regions or image_series(),
                instrument={"Instrument": "Kratos (Vision)"})
        return hb.build_payload([d], **kw)

    def test_every_map_is_an_entry_in_acquisition_order(self):
        p = self.payload()
        im = p["imaging"]
        self.assertEqual([m["id"] for m in im], [f"i{k}" for k in range(6)])
        self.assertEqual([m["name"] for m in im],
                         ["Au 4f"] * 4 + ["Cu 2p"] * 2)
        self.assertEqual([m["position"] for m in im], ["P1"] * 3 + ["P2"] * 3)
        self.assertEqual(im[0]["label"], "Au 4f  BE 83.91 eV  Z 900 um  09:00")
        self.assertEqual((im[0]["ke"], im[0]["be"], im[0]["z_um"]),
                         (1402.69, 83.91, 900.0))
        self.assertEqual(im[0]["when"], "2017-09-08T09:00:00")
        self.assertEqual(im[0]["stage"], [10.0, 1.0])
        self.assertEqual((im[0]["nx"], im[0]["ny"], im[0]["n"]), (14, 11, 1))
        self.assertIn("approximate", p["imaging_note"])
        self.assertEqual(p["maps"], [])                 # not SnapMaps
        self.assertEqual(p["samples"], [])              # no spectrum either

    def test_pixels_round_trip_exactly(self):
        regs = image_series()
        p = self.payload(regs)
        for r, m in zip(regs, p["imaging"]):
            raw = np.frombuffer(zlib.decompress(base64.b64decode(m["z"])), "<u2")
            self.assertEqual(m["q"], 1.0)               # integer counts: exact
            self.assertTrue(np.array_equal(
                raw.reshape(11, 14) * m["q"],
                r.extra["cube"].array3d()[:, :, 0]))

    def test_a_page_of_images_only_builds_and_one_with_nothing_does_not(self):
        p = self.payload()
        self.assertEqual(p["samples"], [])
        self.assertIn('id="tab-imaging"', hb.build_html(p))
        with self.assertRaises(hb.ViewerError):
            hb.build_payload([doc("e.kal", [])])

    def test_spectra_and_images_share_a_page(self):
        d = doc("k.kal", [region("C 1s", "S1")] + image_series())
        p = hb.build_payload([d])
        self.assertEqual(len(p["samples"]), 1)
        self.assertEqual(len(p["imaging"]), 6)
        self.assertEqual(p["samples"][0]["regions"][0]["name"], "C 1s")

    def test_no_images_still_gives_the_key_and_no_note(self):
        p = hb.build_payload([doc("a.vms", [region("C 1s", "S1")])])
        self.assertEqual(p["imaging"], [])
        self.assertNotIn("imaging_note", p)

    def test_the_snapmaps_switch_leaves_them_out(self):
        d = doc("k.kal", [region("C 1s", "S1")] + image_series())
        p = hb.build_payload([d], snapmaps=False)
        self.assertEqual(p["imaging"], [])

    def test_a_size_budget_leaves_the_last_maps_out_and_says_so(self):
        regs = image_series()
        cube = regs[0].extra["cube"]
        one = hb.pack_cube(cube, cube.energy, 1, step=1.0)[1]
        old = hb.IMAGING_BUDGET
        self.addCleanup(setattr, hb, "IMAGING_BUDGET", old)
        hb.IMAGING_BUDGET = int(one * 2.5)
        p = self.payload(regs)
        self.assertLess(len(p["imaging"]), 6)
        self.assertGreaterEqual(len(p["imaging"]), 1)
        left = 6 - len(p["imaging"])
        self.assertTrue(any(f"{left} image map(s) were left out" in n
                            for n in p["build_notes"]))

    def test_display_names_are_applied(self):
        import copy as _copy

        def display(r):
            q = _copy.copy(r)
            q.name, q.sample = "Renamed", "Place"
            return q
        p = hb.build_payload([doc("k.kal", image_series())], display)
        self.assertEqual({m["name"] for m in p["imaging"]}, {"Renamed"})
        self.assertEqual({m["sample"] for m in p["imaging"]}, {"Place"})


class TestEncoding(unittest.TestCase):
    def test_round_trip(self):
        payload = {"a": [1, 2, 3], "t": "café ✓", "n": None}
        self.assertEqual(hb.decode_payload(hb.encode_payload(payload)), payload)

    def test_is_gzip_of_json_and_deterministic(self):
        text = hb.encode_payload({"x": list(range(1000))})
        raw = gzip.decompress(base64.b64decode(text))
        self.assertEqual(json.loads(raw), {"x": list(range(1000))})
        self.assertEqual(text, hb.encode_payload({"x": list(range(1000))}))
        self.assertLess(len(text), len(raw))

    def test_base64_alphabet_only(self):
        text = hb.encode_payload({"s": "</script><!--"})
        self.assertRegex(text, r"^[A-Za-z0-9+/=]+$")


class TestPage(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)
        d = doc("a.vms", [region("C 1s", "S1")])
        self.payload = hb.build_payload(
            [d], details={"title": "MoS2 <study> & more"})

    def test_page_is_self_contained(self):
        page = hb.build_html(self.payload)
        self.assertTrue(page.startswith("<!DOCTYPE html>"))
        for token in ("__DATA__", "__CSS__", "__JS__", "__TITLE__"):
            self.assertNotIn(token, page)
        self.assertNotRegex(page, r"https?://")               # no network
        self.assertNotRegex(page, r"<script[^>]*\ssrc=")
        self.assertNotRegex(page, r"<link\b")
        self.assertNotRegex(page, r"@import|url\(")
        self.assertEqual(len(re.findall(r"<script\b", page)), 2)   # data + code

    def test_title_is_escaped(self):
        page = hb.build_html(self.payload)
        self.assertIn("<title>MoS2 &lt;study&gt; &amp; more</title>", page)

    def test_hostile_text_cannot_break_out_of_the_data_element(self):
        d = doc("a.vms", [region("</script><script>alert(1)</script>",
                                "</SCRIPT><img src=x onerror=alert(1)>")])
        page = hb.build_html(hb.build_payload(
            [d], details={"title": "</title><script>alert(2)</script>",
                          "summary": "<img src=x onerror=alert(3)>"},
            methods_text="</script>"))
        self.assertNotIn("alert(1)", page)
        self.assertNotIn("alert(3)", page)
        self.assertEqual(page.count("</script>"), 2)
        self.assertNotIn("<script>alert(2)", page)

    def test_data_is_in_the_page_and_decodes(self):
        page = hb.build_html(self.payload)
        m = re.search(r'<script id="xps-data"[^>]*>([^<]*)</script>', page)
        self.assertEqual(hb.decode_payload(m.group(1)), self.payload)

    def test_write_html_is_atomic_and_reports_size(self):
        out = os.path.join(self.dir, "b.html")
        n = hb.write_html(out, self.payload)
        self.assertEqual(n, os.path.getsize(out))
        self.assertGreater(n, 20000)
        self.assertEqual(sorted(os.listdir(self.dir)), ["b.html"])
        n2 = hb.write_html(out, self.payload)                 # replaced in place
        self.assertEqual(n2, n)
        self.assertEqual(sorted(os.listdir(self.dir)), ["b.html"])

    def test_size_of_a_realistic_data_set_is_modest(self):
        regs = [region("C 1s", f"S{i}", n=200, scale=1 + i / 10,
                       peak=285 + i / 20) for i in range(60)]
        page = hb.build_html(hb.build_payload([doc("a.vms", regs)]))
        raw = sum(len(r.counts) for r in regs) * 8
        # +25_000: the curated RSF reference table (3027 rows, both
        # libraries) is now always embedded so the page's own quantification
        # fallback needs no server round-trip -- ~16 KB gzip-compressed,
        # ~22 KB once base64-encoded into the page -- plus viewer.js's own
        # new RSF-fallback/preferred-line code. +1_000: the rare-element
        # ranking penalty in V.candidates (mirrors xpslines._plausibility).
        # +4_000: the CasaXPS-curves switch and the zoom limit (viewer code);
        # +3_000: CasaXPS's own quantification numbers and the survey total
        # +4_000: the spin-orbit merge and the photon-reach rule in V.candidates
        # +30_000: the Image maps tab (Kratos imaging maps: blur, sharpness,
        # series, canvas drawing and controls) in viewer.js
        # +2_000: colour by CasaXPS INDEX and the merge of INDEX groups
        # +2_500: the fits of a stack (per-trace curves, offset, one legend)
        # +500: the Residual StDev in each fit's header (when the app shows it)
        # +1_000: the camera mosaics (the mosaic follow rule)
        # +3_000: zoom and pan of a camera picture (V.camZoom, V.camPan, wheel and drag)
        # +2_000: the 1 % visible floor on a component and the peak position in the legend
        # +4_000: the Range normalisation (end points, click to move them)
        # +3_000: the plot order (V.orderGroups / V.moveKey, move buttons, drag)
        # +2_000: one line per element (V.siblings, the most-sensitive default)
        # +1_000: the energy term of an Avantage component (V.compTerm)
        # +16_000: repeat groups (V.repCompute / repTable / repCsv, the tab's tables)
        self.assertLess(len(page), 224_000 + raw)     # far below plain JSON

    def test_missing_viewer_file_is_a_clear_error(self):
        old = hb.VIEWER_DIR
        hb.VIEWER_DIR = self.dir
        self.addCleanup(setattr, hb, "VIEWER_DIR", old)
        with self.assertRaises(hb.ViewerError) as cm:
            hb.build_html(self.payload)
        self.assertIn("template.html", str(cm.exception))

    def test_default_name(self):
        self.assertEqual(hb.default_name({"title": "A/B"}),
                         "A_B - data browser.html")
        self.assertEqual(hb.default_name({}), "experiment - data browser.html")


def _node():
    for name in ("node", "node.exe"):
        path = shutil.which(name)
        if path:
            return path
    return None


def _window_case(y, ne=None):
    """A spectrum on every pixel of a tiny map and what snapmap.default_window
    says about it."""
    import snapmap
    ne = len(y)
    energy = [300.0 - 0.25 * i for i in range(ne)]
    cube = snapmap.build(energy, 2, 2, 0.0, 1.0, 0.0, 1.0,
                         [((ix, iy), y) for ix in range(2) for iy in range(2)])
    return {"energy": energy, "y": y, "expect": list(snapmap.default_window(cube))}


@unittest.skipUnless(HAVE_FIT, "numpy / casafit test helpers not available")
class TestFits(unittest.TestCase):
    """CasaXPS fits in the payload: numbers and curves from the desktop side."""

    def payload(self):
        return hb.build_payload([doc("fit.vms", [fitted_region()])])

    def test_fit_block(self):
        reg = self.payload()["samples"][0]["regions"][0]
        self.assertEqual(len(reg["fit"]["rows"]), 1)
        row = reg["fit"]["rows"][0]
        self.assertEqual(row["region"], "Ti 2p")
        self.assertAlmostEqual(row["rsf"], 2.001)
        self.assertIsInstance(row["chi2_red"], float)
        self.assertEqual(len(row["components"]), 2)
        c = row["components"][0]
        self.assertEqual(set(("name", "be", "fwhm", "area", "shape", "state",
                              "gk")) - set(c), set())
        cur = row["curve"]
        n = len(cur["env"])
        self.assertEqual(len(cur["bg"]), n)
        self.assertEqual([len(x) for x in cur["comps"]], [n, n])
        self.assertLessEqual(cur["i0"] + n, len(reg["y"]))
        # envelope = background + components, to the rounding of the curves
        for k in (0, n // 2, n - 1):
            total = cur["bg"][k] + sum(x[k] for x in cur["comps"])
            self.assertAlmostEqual(total, cur["env"][k],
                                   delta=abs(cur["env"][k]) * 1e-4 + 1e-6)

    def groups_payload(self, groups, names=("S", "S - 2", "S - 3")):
        regs = []
        for n in names:
            r = fitted_region()
            r.sample = n
            regs.append(r)
        d = doc("fit.vms", regs)
        key = reportspec.doc_key(d)
        spec = {name: {"kind": kind, "samples": [f"{key}/{s}" for s in ss]}
                for name, (kind, ss) in groups.items()}
        return hb.build_payload([d], repeat_groups=spec)

    def test_repeat_groups_name_the_pages_samples(self):
        p = self.groups_payload({"S": ("locations", ["S", "S - 2", "S - 3"])})
        ids = [s["id"] for s in p["samples"]]
        self.assertEqual(p["repeat_groups"], [
            {"name": "S", "kind": "locations", "members": ids}])

    def test_a_survey_member_keeps_its_suffix_and_unknown_keys_go(self):
        d = doc("fit.vms", [fitted_region()])
        key = reportspec.doc_key(d)
        p = hb.build_payload([d], repeat_groups={
            "G": {"kind": "repeats", "samples": [f"{key}/S", f"{key}/gone",
                                                 f"{key}/S#survey"]}})
        (g,) = p["repeat_groups"]
        self.assertEqual(g["members"], ["s0"])     # the survey key is not here
        self.assertNotIn("repeat_groups", hb.build_payload(
            [d], repeat_groups={"G": {"kind": "repeats",
                                      "samples": ["x/none"]}}))

    def test_no_groups_no_key(self):
        self.assertNotIn("repeat_groups", self.payload())

    def test_the_page_has_the_repeat_group_code(self):
        html = hb.build_html(self.groups_payload(
            {"S": ("locations", ["S", "S - 2"])}))
        self.assertIn("renderRepeatGroups", html)
        self.assertIn("quantification_repeat_groups.csv", html)

    def test_curves_line_up_with_the_data(self):
        reg = self.payload()["samples"][0]["regions"][0]
        cur = reg["fit"]["rows"][0]["curve"]
        y = reg["y"]
        # the strongest point of the envelope is the strongest point of the data
        top_env = cur["i0"] + max(range(len(cur["env"])),
                                  key=lambda k: cur["env"][k])
        top_y = max(range(len(y)), key=lambda k: y[k])
        self.assertLessEqual(abs(top_env - top_y), 2)
        # and the curves are on the data's scale, not per second
        self.assertAlmostEqual(cur["env"][top_env - cur["i0"]], y[top_y],
                               delta=y[top_y] * 0.15)

    def casa(self, **samples):
        import casaquant
        cq = casaquant.CasaQuant(folder="")
        for name, data in samples.items():
            cq.samples[name] = casaquant.SampleQuant(
                survey=[{"element": e, "pct": v}
                        for e, v in data.get("survey", ())],
                regions=[{"name": n, "position": pos, "at_pct": v}
                         for n, pos, v in data.get("regions", ())])
        return cq

    def test_fit_rows_carry_casaxps_own_percentages(self):
        cq = self.casa(S=dict(regions=[("Ti 2p", None, 12.5),
                                       ("Ti 2p", None, 7.5)]))
        p = hb.build_payload([doc("fit.vms", [fitted_region()])],
                             casa_quant=cq)
        row = p["samples"][0]["regions"][0]["fit"]["rows"][0]
        self.assertAlmostEqual(row["casa_pct"], 20.0)
        self.assertTrue(p["casa_numbers"])
        self.assertTrue(any("CasaXPS's own" in n for n in p["build_notes"]))

    def test_a_region_the_file_does_not_list_says_so(self):
        cq = self.casa(S=dict(regions=[("C 1s", None, 50.0)]))
        p = hb.build_payload([doc("fit.vms", [fitted_region()])],
                             casa_quant=cq)
        row = p["samples"][0]["regions"][0]["fit"]["rows"][0]
        self.assertNotIn("casa_pct", row)
        self.assertIn("no CasaXPS quantification", row["casa_why"])

    def test_no_casaxps_rows_means_no_casa_numbers(self):
        p = hb.build_payload([doc("fit.vms", [fitted_region()])])
        self.assertNotIn("casa_numbers", p)
        row = p["samples"][0]["regions"][0]["fit"]["rows"][0]
        self.assertNotIn("casa_pct", row)

    def test_the_survey_rows_come_from_the_survey_file(self):
        sv = fitted_region()
        sv.name = "Survey"
        sv.fit.regions[0].name = "Ti 2p"
        cq = self.casa(S=dict(survey=[("Ti 2p", 33.0)],
                              regions=[("Ti 2p", None, 20.0)]))
        p = hb.build_payload([doc("fit.vms", [fitted_region(), sv])],
                             casa_quant=cq)
        by = {r["name"]: r for r in p["samples"][0]["regions"]}
        self.assertAlmostEqual(by["Ti 2p"]["fit"]["rows"][0]["casa_pct"], 20.0)
        self.assertEqual(by["Survey"]["fit"]["rows"][0]["source"], "survey")
        self.assertAlmostEqual(by["Survey"]["fit"]["rows"][0]["casa_pct"], 33.0)

    def test_regions_not_ticked_in_the_tree_start_unticked(self):
        a, b = fitted_region(), fitted_region()
        b.name = "Ti 2p b"
        p = hb.build_payload([doc("fit.vms", [a, b])],
                             ticked=lambda r: r is a)
        ids = {r["name"]: r["id"] for r in p["samples"][0]["regions"]}
        self.assertEqual(p["quant_include"], {f"{ids['Ti 2p b']}:0": False})

    def test_nothing_ticked_leaves_every_row_to_the_page(self):
        p = hb.build_payload([doc("fit.vms", [fitted_region()])],
                             ticked=lambda r: False)
        self.assertNotIn("quant_include", p)

    def test_regions_without_a_fit_have_no_fit_key(self):
        d = doc("a.vms", [region("C 1s"), fitted_region()])
        regs = hb.build_payload([d])["samples"]
        by = {r["name"]: r for s in regs for r in s["regions"]}
        self.assertNotIn("fit", by["C 1s"])
        self.assertIn("fit", by["Ti 2p"])

    def hand_key(self, docs, region="Ti 2p"):
        """The content key the desktop gives a region (from collect)."""
        import resultspages as rp
        res = rp.collect(docs)
        for s in res.samples:
            for lv in s.levels:
                for i, e in enumerate(lv.entries):
                    if e["row"]["region"] == region:
                        return rp.entry_key(s.key, lv.level, lv.entries, i)
        self.fail("no such region")

    def test_the_users_region_ticks_become_the_pages_own_keys(self):
        d = doc("fit.vms", [fitted_region()])
        self.assertNotIn("quant_include", hb.build_payload([d]))
        key = self.hand_key([d])
        p = hb.build_payload([d], quant_overrides={key: False})
        sid = p["samples"][0]["regions"][0]["id"]
        self.assertEqual(p["quant_include"], {sid + ":0": False})
        p = hb.build_payload([d], quant_overrides={key: True})
        self.assertEqual(p["quant_include"], {sid + ":0": True})
        # and it survives encoding, as the page reads it
        back = hb.decode_payload(hb.encode_payload(p))
        self.assertEqual(back["quant_include"], {sid + ":0": True})

    def test_a_tick_for_nothing_here_is_ignored(self):
        d = doc("fit.vms", [fitted_region()])
        key = self.hand_key([d])
        other = ("elsewhere.vms/S",) + key[1:]
        gone = key[:3] + ("O 1s", 0)
        second = key[:4] + (1,)
        p = hb.build_payload([d], quant_overrides={other: False,
                                                    gone: False,
                                                    second: False})
        self.assertNotIn("quant_include", p)
        self.assertNotIn("quant_include",
                         hb.build_payload([d], quant_overrides={}))

    def test_ticks_follow_the_display_names_and_the_right_spectrum(self):
        a, b = fitted_region(), fitted_region()
        b.sample = "Other"
        d = doc("fit.vms", [a, b])
        import resultspages as rp
        res = rp.collect([d])
        self.assertEqual(len(res.samples), 2)
        s = next(x for x in res.samples if x.label == "Other")
        key = rp.entry_key(s.key, s.levels[0].level, s.levels[0].entries, 0)
        p = hb.build_payload([d], quant_overrides={key: False})
        by = {sm["name"]: sm for sm in p["samples"]}
        sid = by["Other"]["regions"][0]["id"]
        self.assertEqual(p["quant_include"], {sid + ":0": False})

    def test_notes_come_along(self):
        r = fitted_region()
        r.fit.regions[0].background = "E Tougaard"
        fit = hb.build_payload([doc("a.vms", [r])])["samples"][0]["regions"][0]["fit"]
        self.assertTrue(any("not reproduced" in n for n in fit["notes"]))

    def test_size_budget_drops_curves_not_the_table(self):
        old = hb.FIT_BUDGET
        hb.FIT_BUDGET = 10
        try:
            p = hb.build_payload([doc("a.vms", [fitted_region()])])
        finally:
            hb.FIT_BUDGET = old
        row = p["samples"][0]["regions"][0]["fit"]["rows"][0]
        self.assertIsNone(row["curve"])
        self.assertEqual(len(row["components"]), 2)
        self.assertTrue(any("Fit curves were left out" in n
                            for n in p["build_notes"]))

    def test_shift_moves_positions_with_the_axis(self):
        r = fitted_region()
        base = hb.build_payload([doc("a.vms", [r])])
        shifted = hb.build_payload(
            [doc("a.vms", [r])],
            display=lambda x: __import__("dataclasses").replace(
                x, energy=[e + 1.5 for e in x.energy],
                photon_energy=x.photon_energy + 1.5))
        b0 = base["samples"][0]["regions"][0]["fit"]["rows"][0]["components"][0]
        b1 = shifted["samples"][0]["regions"][0]["fit"]["rows"][0]["components"][0]
        self.assertAlmostEqual(b1["be"] - b0["be"], 1.5, places=3)


@unittest.skipUnless(_node(), "Node.js not installed")
class TestJavaScript(unittest.TestCase):
    """viewer.js against numbers computed by the Python side."""

    def map_fixture(self):
        """The SnapMap page maths against snapmap.py on the same map."""
        import snapmap
        cube = map_cube()
        d = doc("a.vgd", [cube_region(cube)], positions={"S1": (10.0, 20.0)})
        entry = hb.build_payload([d])["maps"][0]
        e = cube.energy
        lo, hi = e[22], e[15]
        rect = (-25.0, -15.0, 5.0, 5.0)
        mask = cube.rect_mask(*rect)
        img = cube.image(lo, hi)
        n = cube.nx * cube.ny
        cases = []
        peak = [eighths(20 + 0.5 * c + 60 * 2.718 ** (-((c - 18) / 3.0) ** 2))
                for c in range(60)]
        cases.append(_window_case(peak))
        # the background climbs to the scan edge, higher than the peak
        cases.append(_window_case([eighths(150 - 2.0 * c + 25 * 2.718 ** (-((c - 40) / 3.0) ** 2)
                                           + (0 if c > 8 else 30)) for c in range(60)]))
        cases.append(_window_case([10.0] * 40))                    # nothing there
        cases.append(_window_case([eighths(5 + 0.3 * c) for c in range(30)]))
        return {
            "entry": entry, "energy": list(e), "win": [lo, hi], "rect": list(rect),
            "image": img.ravel().tolist(),
            "image_bg": cube.image(lo, hi, background=True).ravel().tolist(),
            "total_mean": (np.asarray(cube.total()) / n).tolist(),
            "roi_mean": (np.asarray(cube.roi_spectrum(mask))
                         / int(mask.sum())).tolist(),
            "mask": mask.ravel().astype(int).tolist(), "mask_count": int(mask.sum()),
            "window_cases": cases, "range": list(snapmap.colour_range(img)),
            "csv": snapmap.to_csv_grid(cube, img),
            "pixels": [[-25.0, -15.0, [0, 0]], [15.0, 5.0, [4, 2]],
                       [30.0, 0.0, None], [-25.0, 40.0, None], [-21.0, -12.0, [0, 0]]],
            "channels": [[e[3], e[9]],
                         np.flatnonzero(cube.channels(e[3], e[9])).tolist()],
        }

    def imaging_fixture(self):
        """The image-map functions of the page against kratosmap.py on the
        same maps."""
        import kratosmap
        regs = image_series()
        payload = hb.build_payload([doc("k.kal", regs)])
        fr = kratosmap.frames(regs)
        nx, ny = 14, 11
        mask = np.zeros((ny, nx), bool)
        mask[2:7, 3:9] = True
        sel = {}
        for cur in (0, 3, 4):
            for how in ("all", "energy", "position"):
                sel[f"{cur}|{how}"] = [
                    fr.index(f) for f in kratosmap.select(fr, fr[cur], how)]
        axes = {}
        for name, idx in (("z", [0, 1, 2]), ("minutes", [3, 5]),
                          ("frame", [3, 4]), ("all", [0, 1, 2, 3, 4, 5])):
            label, xs = kratosmap.series_axis([fr[i] for i in idx])
            axes[name] = {"idx": idx, "label": label,
                          "x": [float(v) for v in xs]}
        pix = [kratosmap.pixels(f) for f in fr]
        sigmas = (0.0, 0.5, 1.5, 2.25, 4.0)
        return {
            "payload_b64": hb.encode_payload(payload),
            "counts": [p.ravel().tolist() for p in pix],
            "blur": {str(sg): kratosmap.blur(pix[0], sg).ravel().tolist()
                     for sg in sigmas},
            "focus": {str(sg): [kratosmap.focus_metric(p, sg) for p in pix]
                      for sg in (1.5, 0.75)},
            "mask": mask.ravel().astype(int).tolist(),
            "roi_means": kratosmap.roi_means(fr, mask),
            "whole_means": kratosmap.roi_means(fr),
            "select": sel,
            "default": [kratosmap.default_filter(fr, f) for f in fr],
            "axes": axes,
            "csv": kratosmap.snapmap.to_csv_grid(fr[0].cube, pix[0]),
        }

    def element_fixture(self):
        """Candidate lookups as xpslines gives them, for the page's port."""
        import xpslines
        lines = xpslines.load_lines()
        table = hb.element_table(lines)
        cases = []
        for be, win, hv in ((285.0, 2.0, None), (284.4, 1.0, 1486.6),
                            (532.1, 2.0, 1486.6), (455.5, 3.0, 1486.6),
                            (978.0, 4.0, 1486.6), (978.0, 4.0, 1253.6),
                            (150.0, 0.5, None), (72.5, 5.0, 1486.6)):
            for split in (False, True):
                got = xpslines.candidates(be, win, lines, hv, split=split)
                cases.append({"be": be, "win": win, "hv": hv, "split": split,
                              "labels": [xpslines.label_of(e) for _d, e in got],
                              "deltas": [d for d, _e in got]})
        # doublets and the reach of the photon: Ti 2p (both components), Ag 3d
        # and a deep level for Ag Lalpha, a Mg-source peak above its reach
        for be, win, hv in ((454.3, 3.0, 1486.6), (460.2, 3.0, 1486.6),
                            (368.2, 3.0, 2984.2), (374.0, 2.0, 1486.6),
                            (1300.0, 12.0, 1253.6), (1300.0, 12.0, 2984.2),
                            (2300.0, 40.0, 2984.2)):
            for split in (False, True):
                got = xpslines.candidates(be, win, lines, hv, split=split)
                cases.append({"be": be, "win": win, "hv": hv, "split": split,
                              "labels": [xpslines.label_of(e) for _d, e in got],
                              "deltas": [d for d, _e in got]})
        nearby = []
        for be, win, hv, exclude, secondary, auger, split in (
                (15.6, 2.0, 1486.6, "Hf 4f7/2", True, False, True),
                (15.6, 2.0, 1486.6, "Hf 4f7/2", False, True, True),
                (15.6, 2.0, 1486.6, "Hf 4f7/2", True, True, True),
                (15.6, 2.0, 1486.6, "Hf 4f", True, True, False),
                (456.0, 8.0, 1486.6, "Ti 2p", True, True, False),
                (456.0, 8.0, 1486.6, "Ti 2p3/2", True, True, True)):
            got = xpslines.nearby_lines(be, win, lines, hv, exclude,
                                        secondary, auger, split=split)
            nearby.append({"be": be, "win": win, "hv": hv, "split": split,
                           "exclude": exclude, "secondary": secondary,
                           "auger": auger,
                           "labels": [g[1] for g in got],
                           "tiers": [g[2] for g in got],
                           "candidate_be": [g[0] for g in got]})
        return {"table": table, "cases": cases, "nearby": nearby}

    def casaxps_fixture(self):
        """CasaXPS's own exported quantification for a sample (see
        casaquant.py): the payload's `casaxps` block and the expected rows
        of the pure JS row/CSV builders."""
        import casaquant
        cq = casaquant.CasaQuant(folder="")
        cq.samples["A"] = casaquant.SampleQuant(
            survey=[{"element": "O 1s", "pct": 1.82},
                   {"element": "C 1s", "pct": 27.46}],
            regions=[{"name": "C 1s (Ring)", "position": 284.69,
                     "at_pct": 16.84}],
            dparam=[{"name": "C KVV", "fwhm": 13.5}])
        d = doc("a.vms", [region("C 1s", "A")])
        payload = hb.build_payload([d], casa_quant=cq)
        sample_cx = payload["samples"][0]["casaxps"]
        return {
            "payload_b64": hb.encode_payload(payload),
            "sample_casaxps": sample_cx,
            "survey_rows": [["Element", "%Conc"], ["O 1s", 1.82],
                            ["C 1s", 27.46]],
            "regions_rows": [["Name", "Position (eV)", "%At Conc"],
                             ["C 1s (Ring)", 284.69, 16.84]],
            "dparam_rows": [["Name", "FWHM (eV)"], ["C KVV", 13.5]],
        }

    def fit_fixture(self, tmp):
        """A fitted spectrum: the payload, the app's own CSV of it (which
        includes the fit columns) and its fit columns as the app names them."""
        r = fitted_region()
        payload = hb.build_payload([doc("fit.vms", [r])])
        path = os.path.join(tmp, "fit.csv")
        exporters.export_csv([r], path)
        with open(path, newline="", encoding="utf-8-sig") as fh:
            text = fh.read()
        import quant
        from test_quant import profile_groups, sample_groups
        groups = sample_groups()
        pgroups = profile_groups()
        pkeyed = [dict(g, entries=[dict(e, key=f"p{gi}e{ei}")
                                   for ei, e in enumerate(g["entries"])])
                  for gi, g in enumerate(pgroups)]
        prof = {"groups": pkeyed, "exclude": {"p0e2": False}}
        for mode in ("element", "state", "share"):
            prof[mode] = quant.profile(pgroups, mode)
        prof["element_excl"] = quant.profile(
            pgroups, include=[[True, True, False], [True, True], [True]])
        keyed = [dict(g, entries=[dict(e, key=f"g{gi}e{ei}")
                                  for ei, e in enumerate(g["entries"])])
                 for gi, g in enumerate(groups)]
        qx = {"profile": prof, "groups": keyed,
              "plain": quant.csv_rows(groups),
              "excluded": quant.csv_rows(groups, include=[[True, False, True],
                                                          [True]]),
              "excluded_keys": {"g0e1": False},
              "trans": quant.csv_rows(groups, transmission=True)}
        import casafit
        comps = (payload["samples"][0]["regions"][0]["fit"]["rows"][0]
                 ["components"])
        row_region = payload["samples"][0]["regions"][0]["fit"]["rows"][0]["region"]
        states = {}
        for n in (1, 2, 6, 7):
            idx = [c["index"] for c in comps]
            slots = casafit.colour_slots(idx, n)
            out, seen = [], set()
            for c, sl, k in zip(comps, slots, casafit.state_keys(idx)):
                if k not in seen:
                    seen.add(k)
                    out.append({"name": c["state"], "slot": sl})
            states[str(n)] = out
        cases = [{"indexes": ix, "n": n, "slots": casafit.colour_slots(ix, n)}
                 for ix in ([0, 1, 2], [3, -1, -1], [-1, -1, -1, -1],
                            [0, 1, 2, 3, 4, 5, 6], [7, -1, 0, -1],
                            [-1, 5, -1, 5], [])
                 for n in (1, 2, 6, 7)]
        # what casafit.drawn_components makes of the same curves, to be matched
        # by V.drawnCurves (None = NaN, the point is outside the fit region)
        from types import SimpleNamespace
        nan = float("nan")
        merges = []
        for ix, vals in (
                ([0, 0, 1, -1, 0], [[1, 2, nan, 4], [0.5, nan, 3, 1],
                                    [7, 7, 7, 7], [1, 1, 1, 1],
                                    [nan, 1, 2, nan]]),
                ([-1, -1], [[1, 2], [3, 4]]),
                ([2, 2, 2], [[1, 1], [2, 2], [4, 4]]),
                ([3, 1, 3, 1], [[1, 1], [2, 2], [4, 4], [8, 8]])):
            fcs = [casafit.FitComponent(name=f"c{k}", index=i, region="R",
                                        group="G" if i >= 0 else "")
                   for k, i in enumerate(ix)]
            pos = {id(c): k for k, c in enumerate(fcs)}
            cv = SimpleNamespace(region="R", components=list(zip(fcs, vals)))
            ents = casafit.drawn_components(cv, 6, merge=True)
            merges.append({
                "indexes": ix,
                "curves": [[None if x != x else x for x in v] for v in vals],
                "expect": [{"j": pos[id(e["first_comp"])],
                            "members": [pos[id(m)] for m in e["members"]],
                            "values": [None if x != x else x
                                       for x in e["values"]]} for e in ents]})
        return {"quant": qx, "payload_b64": hb.encode_payload(payload), "csv": text,
                "states": [{"gk": c["gk"], "name": c["state"]} for c in comps],
                "slot_cases": cases, "state_slots": states,
                "merge_cases": merges,
                "row_region": row_region}

    def repeat_fixture(self):
        """Repeat groups as the page works them out, against ``repeats.py``
        on the same rows: three samples that repeat one another (one lacks
        a chemical state), a depth profile that must be left out, with and
        without a region unticked, and the tables and the CSV."""
        import csv
        import io
        import quant
        import repeats
        import resultspages as rp
        from test_results import row as qrow

        def make(excluded=None):
            samples, pages = [], []
            plan = [("Film - spot 1", 100.0, [("Ti-C", 60.0), ("Ti-O", 40.0)]),
                    ("Film - spot 2", 130.0, [("Ti-C", 50.0), ("Ti-O", 80.0)]),
                    ("Film - spot 3", 90.0, [("Ti-O", 90.0)])]
            for i, (label, ti, states) in enumerate(plan):
                rows = [qrow("Ti 2p", 2.0, ti, states),
                        qrow("O 1s", 1.0, 100.0 + 5 * i),
                        qrow("C 1s", 0.25, 30.0 + i)]
                s = rp.Sample(f"f/{label}", label)
                lv = rp.Level(None)
                lv.entries = [{"spectrum": r["region"], "row": r}
                              for r in rows]
                keys = [f"s{i}r0:{j}" for j in range(len(rows))]
                lv.include = [not (excluded and keys[j] in excluded)
                              for j in range(len(rows))]
                lv.why = [""] * len(rows)
                lv.res = quant.normalise(rows, lv.include)
                s.levels = [lv]
                samples.append(s)
                pages.append({"sample": label, "sid": f"s{i}",
                              "kind": "regions", "level": None,
                              "entries": [{"key": k, "spectrum": r["region"],
                                           "row": r}
                                          for k, r in zip(keys, rows)]})
            prof = rp.Sample("f/Film - profile", "Film - profile")
            for lvn in range(2):
                r = qrow("Ti 2p", 2.0, 100.0)
                lv = rp.Level(lvn)
                lv.entries = [{"spectrum": "Ti 2p", "row": r}]
                lv.include, lv.why = [True], [""]
                lv.res = quant.normalise([r], [True])
                prof.levels.append(lv)
                pages.append({"sample": "Film - profile", "sid": "s3",
                              "kind": "regions", "level": lvn,
                              "entries": [{"key": f"s3r{lvn}:0",
                                           "spectrum": "Ti 2p", "row": r}]})
            samples.append(prof)
            return samples, pages

        def expect(excluded):
            samples, pages = make(excluded)
            spec = {"Film": {"kind": "repeats",
                             "samples": ["f/Film - spot 1", "f/Film - spot 2",
                                         "f/Film - spot 3",
                                         "f/Film - profile"]}}
            (g,) = repeats.compute(samples, spec)
            text = io.StringIO(newline="")
            csv.writer(text, lineterminator="\r\n").writerows(
                repeats.csv_rows([g]))
            return {
                "pages": pages, "excluded": sorted(excluded or ()),
                "members": g.members, "notes": g.notes,
                "rows": [{"region": r.region, "state": r.state,
                          "mean": r.mean, "sd": r.sd, "n": r.n, "of": r.of,
                          "values": [list(v) for v in r.values]}
                         for r in g.rows],
                "table6": [repeats.table(g, 6)[0],
                           [[k, c, p] for k, c, p in repeats.table(g, 6)[1]]],
                "table2": [repeats.table(g, 2)[0],
                           [[k, c, p] for k, c, p in repeats.table(g, 2)[1]]],
                "csv": text.getvalue()}

        specs = [{"name": "Film", "kind": "repeats",
                  "members": ["s0", "s1", "s2", "s3"]}]
        labels = [["ATH PR035 - Spot sequence - 13 Sep 2026 03:34",
                   "ATH PR035 - Spot sequence - location 1 - 13 Sep 2026 03:54",
                   "ATH PR035 - Spot sequence - location 2 - 13 Sep 2026 04:17"],
                  ["A", "B"], ["Same"], ["S x", "S"]]
        return {"specs": specs, "plain": expect(None),
                "ticked": expect({"s1r0:1"}),
                "stats": [list(repeats.stats(v)) for v in
                          ([10.921, 10.251, 10.525], [5.0], [1.0, 3.0], [])],
                "labels": [[ls, repeats.short_labels(ls)] for ls in labels]}

    def iss_fixture(self):
        """An ion scattering spectrum as the page receives it, and what the
        desktop's own ``viewdata`` makes of the same region on each axis."""
        import viewdata
        n = 351
        r = Region("ISS Survey", 0, 0, technique="ISS", sample="s",
                   energy=[300.0 + 2.0 * i for i in range(n)],
                   counts=[float(1 + (i * 7) % 11) for i in range(n)],
                   energy_label="Kinetic Energy", decodable=True)
        r.extra["iss"] = {"ion": "He+", "e0": 1000.0, "e0_cal": 966.313,
                          "theta": 123.028}
        payload = hb.build_payload([doc("dir/iss.avg", [r])],
                                   details={"title": "T"})
        shown = copy.copy(r)
        shown.extra = dict(r.extra, iss_e0=966.313)
        ratio = viewdata.energy_axis(shown, viewdata.RATIO)
        return {"payload_b64": hb.encode_payload(payload),
                "e0": 966.313, "x": list(r.energy), "ratio": ratio.x,
                "marker_ke": 933.0, "marker_ratio": 933.0 / 966.313,
                "read_v": 0.9, "read_ke": round(0.9 * 966.313, 1)}

    def test_an_iss_spectrum_carries_its_beam_energy(self):
        r = Region("ISS Survey", 0, 0, technique="ISS", sample="s",
                   energy=[300.0, 302.0], counts=[1.0, 2.0],
                   energy_label="Kinetic Energy", decodable=True)
        r.extra["iss"] = {"ion": "He+", "e0": 1000.0, "e0_cal": 966.313,
                          "theta": 123.028}
        reg = hb.build_payload([doc("dir/i.avg", [r])],
                               details={"title": "T"}
                               )["samples"][0]["regions"][0]
        self.assertEqual(reg["iss"], {"e0": 966.313, "ion": "He+",
                                      "theta": 123.028})
        # nothing recorded, nothing saved: the page is told it is unknown
        r2 = Region("ISS", 0, 0, technique="ISS", sample="s",
                    energy=[300.0, 302.0], counts=[1.0, 2.0],
                    energy_label="Kinetic Energy", decodable=True)
        reg2 = hb.build_payload([doc("dir/j.kal", [r2])],
                                details={"title": "T"}
                                )["samples"][0]["regions"][0]
        self.assertIsNone(reg2["iss"]["e0"])
        # an XPS spectrum has no ISS block, and the page has the control
        x = hb.build_payload([doc("dir/x.vms", [region()])],
                             details={"title": "T"}
                             )["samples"][0]["regions"][0]
        self.assertNotIn("iss", x)
        self.assertIn('id="issaxis"', hb.build_html(hb.build_payload(
            [doc("dir/x.vms", [region()])], details={"title": "T"})))

    def test_pure_half_agrees_with_python(self):
        regs = [region("C 1s", "A", n=61), region("O 1s", "A", n=41, lo=525,
                                                 hi=540, peak=532),
                region("C 1s", "B", n=61, scale=2.5)]
        d = doc("dir/a.vms", regs)
        payload = hb.build_payload([d], details={"title": "T"})
        norm = []
        for ys in ([1.0, 5.0, 3.0], [-2.0, 4.0, 0.5, 8.0], [0.0, 0.0]):
            r = Region(name="x", index=0, offset=0, counts=ys)
            norm.append({"y": ys, "max": plots.norm_factor(r, "Max = 1"),
                         "area": plots.norm_factor(r, "Area = 1")})
        range_norm = []
        for xs, ys, rng in (
                ([300.0, 299.0, 298.0, 297.0, 296.0, 295.0, 294.0],
                 [10.0, 11.0, 30.0, 80.0, 40.0, 14.0, 12.0], None),
                ([290.0, 291.0, 292.0, 293.0, 294.0],
                 [50.0, 20.0, 9.0, 7.0, 6.0], None),
                ([300.0, 299.0, 298.0, 297.0, 296.0, 295.0, 294.0],
                 [10.0, 11.0, 30.0, 80.0, 40.0, 14.0, 12.0], (298.5, 294.5)),
                ([300.0, 299.0, 298.0, 297.0], [5.0, 5.0, 5.0, 5.0], None),
                ([300.0, 299.0, 298.0, 297.0],
                 [5.0, 6.0, 7.0, 9.0], (320.0, 100.0))):
            r = Region(name="x", index=0, offset=0, energy=xs, counts=ys)
            off, div = plots.norm_affine(r, "Range", rng=rng)
            range_norm.append({"x": xs, "y": ys,
                               "rng": list(rng) if rng else None,
                               "off": off, "div": div})
        ramps = [{"colour": "#0072B2", "n": n, "bg": "#FFFFFF",
                  "expect": themes.ramp("#0072B2", n, "#FFFFFF")}
                 for n in (2, 3, 8, 30)]
        first = payload["samples"][0]["regions"][0]
        # what the app itself would write for the same spectra
        chosen = [regs[0], regs[1]]
        with tempfile.TemporaryDirectory() as tmp:
            csv_path = os.path.join(tmp, "e.csv")
            exporters.export_csv(chosen, csv_path)
            with open(csv_path, newline="", encoding="utf-8-sig") as fh:
                csv_text = fh.read()
            fx = {
                "payload_b64": hb.encode_payload(payload),
                "n_samples": 2, "n_spectra": 3,
                "first_len": len(regs[0].energy), "first_x0": regs[0].energy[0],
                "first_x_last": regs[0].energy[-1],
                "first_y3": first["y"][3], "first_file": "a.vms",
                "norm": norm, "range_norm": range_norm, "ramps": ramps, "csv": csv_text,
                "csv_ids": [payload["samples"][0]["regions"][0]["id"],
                            payload["samples"][0]["regions"][1]["id"]],
            }
            if HAVE_NP:
                fx["map"] = self.map_fixture()
            if HAVE_NP:
                fx["imaging"] = self.imaging_fixture()
            fx["figure_titles"] = [
                {"number": n, "name": name, "sep": sep,
                 "want": reportspec.figure_title(n, name, sep)}
                for n, name, sep in (
                    (1, "Figure 1b", " – "), (2, "  figure 3 ", ": "),
                    (2, "Fig. 2a", " – "), (3, "Fe 2p fits", " – "),
                    (3, "Fe 2p fits", ": "), (2, "Figures of merit", " – "),
                    (4, "", " – "), (4, "   ", " – "))]
            fx["iss"] = self.iss_fixture()
            fx["repeats"] = self.repeat_fixture()
            fx["elements"] = self.element_fixture()
            fx["casaxps"] = self.casaxps_fixture()
            if HAVE_FIT:
                fx["fit"] = self.fit_fixture(tmp)
            zip_out = os.path.join(tmp, "bundle.zip")
            fx["zip_out"] = zip_out
            fx_path = os.path.join(tmp, "fx.json")
            with open(fx_path, "w", encoding="utf-8") as fh:
                json.dump(fx, fh)
            res = subprocess.run(
                [_node(), os.path.join(ROOT, "tests", "viewer_test.js"),
                 fx_path], capture_output=True, text=True, timeout=60)
            self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
            self.assertIn("ok ", res.stdout)
            self.check_zip(zip_out, regs, tmp)

    def check_zip(self, path, regs, tmp):
        import zipfile
        with zipfile.ZipFile(path) as z:
            self.assertIsNone(z.testzip())                 # every CRC matches
            self.assertEqual(z.namelist(),
                             ["README.txt", "csv/A/C 1s.csv", "csv/A/O 1s.csv",
                              "csv/B/C 1s.csv", "ünï/tëst.txt"])
            self.assertEqual(z.read("ünï/tëst.txt").decode("utf-8"), "héllo")
            self.assertEqual(z.getinfo("README.txt").date_time,
                             (2026, 1, 2, 3, 4, 6))
            self.assertIn("a.vms", z.read("README.txt").decode("utf-8"))
            got = z.read("csv/A/C 1s.csv").decode("utf-8-sig")
        want_path = os.path.join(tmp, "one.csv")
        exporters.export_csv([regs[0]], want_path)
        with open(want_path, newline="", encoding="utf-8-sig") as fh:
            want = fh.read()
        self.assertEqual(got.splitlines()[0], want.splitlines()[0])
        self.assertEqual(len(got.splitlines()), len(want.splitlines()))


class TestFromWorkbook(unittest.TestCase):
    """A page made from the results stored in a saved workbook, without
    loading any instrument file."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.data = os.path.join(self.tmp.name, "a.vms")
        with open(self.data, "wb") as fh:
            fh.write(b"instrument data")

    def book(self, with_results=True):
        import workbook as wbk
        d = doc("a.vms", [region("C 1s", "A"), region("O 1s", "A", lo=525,
                                                     hi=540, peak=532)])
        payload = hb.build_payload([d], details={"title": "Stored"},
                                   methods_text="How.")
        payload["files"][0]["id"] = "f1"
        wb = wbk.Workbook(files=[wbk.FileEntry("f1", "a.vms", self.data)],
                          cache=payload if with_results else None)
        path = os.path.join(self.tmp.name, "w.xpscontainer")
        wbk.save(path, wb)
        return path, payload

    def test_page_from_stored_results(self):
        path, payload = self.book()
        out = os.path.join(self.tmp.name, "page.html")
        size = hb.write_html_from_workbook(path, out)
        with open(out, encoding="utf-8") as fh:
            text = fh.read()
        self.assertEqual(size, len(text.encode("utf-8")))
        blob = re.search(r'<script id="xps-data"[^>]*>(.*?)</script>', text,
                         re.S).group(1)
        got = hb.decode_payload(blob)
        self.assertEqual(got["samples"], payload["samples"])
        self.assertEqual(got["methods"], "How.")
        self.assertNotIn("cache_version", got)
        self.assertNotIn("source_files", got)
        self.assertTrue(any("stored in the workbook" in n
                            for n in got["build_notes"]))
        self.assertIn("Stored", text)                       # the title

    def test_no_stored_results_says_why(self):
        path, _p = self.book(with_results=False)
        with self.assertRaises(hb.ViewerError) as cm:
            hb.write_html_from_workbook(path, os.path.join(self.tmp.name, "x.html"))
        self.assertIn("no stored results", str(cm.exception))
        self.assertIn("save it again", str(cm.exception))
        self.assertFalse(os.path.exists(os.path.join(self.tmp.name, "x.html")))

    def test_not_a_workbook(self):
        junk = os.path.join(self.tmp.name, "j.xpscontainer")
        with open(junk, "wb") as fh:
            fh.write(b"nope")
        with self.assertRaises(hb.ViewerError):
            hb.write_html_from_workbook(junk, os.path.join(self.tmp.name, "y.html"))


if __name__ == "__main__":
    unittest.main()
