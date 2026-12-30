"""Quantification from CasaXPS fits: region rows, atomic percent, chemical
states, and (when the sample file is present) the numbers of a real fit.

Run:  python -m unittest discover tests
"""

import copy
import os
import sys
import types
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))

import casafit  # noqa: E402
import imfp  # noqa: E402
import quant  # noqa: E402
import readers  # noqa: E402
import resultspages  # noqa: E402
from readers import Region  # noqa: E402

try:
    import numpy as np
    HAVE_NP = True
except Exception:
    HAVE_NP = False

if HAVE_NP:
    from test_casafit import CASA, model_data

REAL = os.environ.get("XPS_QUANT_FILE", os.path.join(
    os.path.expanduser("~"), "Downloads", "For GK",
    "vanadium fitting example (1).vms"))


def linear_region(scans=25, dwell=0.27, hv=1486.71):
    """A synthetic fitted region (flat background under two components)."""
    lines = [l.replace("(*Shirley*)", "(*Linear*)") for l in CASA]
    fit = casafit.parse(lines)
    be, counts = model_data(fit, hv, dwell, scans, n=481, lo_be=440.0,
                            hi_be=475.0)
    r = Region(name="Ti 2p", index=0, offset=0, energy=be, counts=counts,
               decodable=True, sample="S", photon_energy=hv, dwell=dwell,
               pass_energy=20.0, step=0.1, count_units="counts",
               source="a.vms")
    r.extra["n_scans"] = scans
    r.fit = fit
    return r


@unittest.skipUnless(HAVE_NP, "numpy not installed")
class TestFitRows(unittest.TestCase):
    def test_one_row_with_its_numbers(self):
        r = linear_region()
        rows = quant.fit_rows(r)
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["region"], "Ti 2p")
        self.assertEqual(row["background"], "Linear")
        self.assertAlmostEqual(row["rsf"], 2.001)
        self.assertEqual(row["basis"], "data")
        stored = sum(c["area"] for c in row["components"])
        self.assertAlmostEqual(row["area"] / stored, 1.0, delta=0.03)
        self.assertEqual(len(row["components"]), 2)
        self.assertIsNone(row["area_t"])            # no transmission function

    def test_area_does_not_depend_on_scans(self):
        # counts scale with dwell x scans; the area is per second
        a = quant.fit_rows(linear_region(scans=10))[0]["area"]
        b = quant.fit_rows(linear_region(scans=40))[0]["area"]
        self.assertAlmostEqual(a, b, delta=abs(a) * 1e-6)

    def test_component_positions_are_in_the_drawn_frame(self):
        r = linear_region()
        row = quant.fit_rows(r)[0]
        c = row["components"][0]
        # the fit's own binding energy for it: 1486.71 - (1028.1128 + shift)
        fit = r.fit
        self.assertAlmostEqual(
            c["be"], r.photon_energy - (fit.components[0].pos_ke
                                        + fit.shift_of_comps()), 9)
        j = int(np.argmax(np.asarray(r.counts)))
        self.assertAlmostEqual(c["be"], r.energy[j], delta=0.4)

    def test_region_limits_are_binding_energies(self):
        row = quant.fit_rows(linear_region())[0]
        self.assertLess(row["be_lo"], row["be_hi"])
        self.assertTrue(440.0 < row["be_lo"] and row["be_hi"] < 475.0)

    def test_overlapping_regions_of_one_name_count_once(self):
        r = linear_region()
        wide = copy.copy(r.fit.regions[0])
        wide.start_ke -= 3.0
        wide.end_ke += 3.0
        r.fit.regions.append(wide)
        rows = quant.fit_rows(r)
        self.assertEqual(len(rows), 1)

    def test_transmission_is_divided_out_when_present(self):
        r = linear_region()
        ke = r.kinetic_energy
        r.tf_ke = [min(ke) - 10, max(ke) + 10]
        r.tf_values = [2.0, 2.0]
        row = quant.fit_rows(r)[0]
        self.assertAlmostEqual(row["area_t"], row["area"] / 2.0,
                               delta=row["area"] * 1e-6)

    def test_source_is_survey_or_high_res(self):
        r = linear_region()                          # "Ti 2p", a narrow scan
        self.assertEqual(quant.fit_rows(r)[0]["source"], quant.SOURCE_HIGH_RES)
        r.name = "Survey"                             # named regardless of span
        self.assertEqual(quant.fit_rows(r)[0]["source"], quant.SOURCE_SURVEY)

    def test_no_fit_no_rows(self):
        r = linear_region()
        r.fit = None
        self.assertEqual(quant.fit_rows(r), [])
        r = linear_region()
        r.photon_energy = None
        self.assertEqual(quant.fit_rows(r), [])

    def test_unreproduced_background_falls_back_to_components(self):
        r = linear_region()
        r.fit.regions[0].background = "E Tougaard"   # not reproduced
        row = quant.fit_rows(r)[0]
        self.assertEqual(row["basis"], "components")
        self.assertAlmostEqual(
            row["area"], sum(c["area"] for c in row["components"]))
        self.assertFalse(row["background_known"])


@unittest.skipUnless(HAVE_NP, "numpy not installed")
class TestCurvesAndStates(unittest.TestCase):
    def test_curves_start_at_the_regions_first_point(self):
        r = linear_region()
        row = quant.fit_rows(r, curves=True)[0]
        cur = row["curves"]
        n = len(cur["env"])
        self.assertEqual([len(c) for c in cur["comps"]], [n, n])
        self.assertLess(cur["i0"] + n, len(r.counts) + 1)
        self.assertNotIn("curves", quant.fit_rows(r)[0])
        # counts, not per second: the envelope reaches the data's scale
        top = max(range(n), key=lambda k: cur["env"][k])
        self.assertAlmostEqual(cur["env"][top], r.counts[cur["i0"] + top],
                               delta=r.counts[cur["i0"] + top] * 0.1)

    def test_component_state_names(self):
        row = quant.fit_rows(linear_region())[0]
        c0, c1 = row["components"]
        self.assertEqual(c0["gk"], "n" + c0["name"])       # INDEX -1: stands alone
        self.assertEqual(c0["state"], c0["name"])
        self.assertEqual(c1["gk"], "i3")                   # INDEX 3, group "Ti(IV)"
        self.assertEqual(c1["state"], "Ti(IV)")

    def test_a_group_tag_that_is_only_the_region_label_is_not_a_name(self):
        c = {"name": "V 2p3/2 V(0)", "group": "V 2p", "index": 2}
        self.assertEqual(quant.state_of(c, "V 2p"), ("i2", "V 2p3/2 V(0)"))
        self.assertEqual(quant.state_of(dict(c, group="Metal"), "V 2p"),
                         ("i2", "Metal"))


class TestNormalise(unittest.TestCase):
    def rows(self):
        return [{"area": 100.0, "area_t": 50.0, "rsf": 1.0},
                {"area": 300.0, "area_t": 300.0, "rsf": 3.0},
                {"area": 40.0, "area_t": None, "rsf": 0.0},
                {"area": None, "rsf": 2.0},
                {"area": 200.0, "rsf": 2.0}]

    def test_atomic_percent(self):
        out = quant.normalise(self.rows())
        # area / RSF: 100, 100, (no RSF), (no area), 100  ->  a third each
        self.assertAlmostEqual(out[0]["at_pct"], 100 / 3)
        self.assertAlmostEqual(sum(x["at_pct"] for x in out
                                   if x["at_pct"] is not None), 100.0)
        self.assertEqual(out[2]["why"], "no RSF")
        self.assertEqual(out[3]["why"], "no area")
        self.assertIsNone(out[2]["at_pct"])

    def test_include_leaves_rows_out(self):
        out = quant.normalise(self.rows(), include=[True, False, True, True,
                                                    True])
        self.assertEqual(out[1]["why"], "not included")
        self.assertAlmostEqual(out[0]["at_pct"], 50.0)
        self.assertAlmostEqual(out[4]["at_pct"], 50.0)

    def test_transmission_switch(self):
        out = quant.normalise(self.rows(), transmission=True)
        # 50/1, 300/3, and the last row has no area_t so its area is used
        self.assertAlmostEqual(out[0]["corrected"], 50.0)
        self.assertAlmostEqual(out[4]["corrected"], 100.0)

    def test_nothing_usable(self):
        out = quant.normalise([{"area": 5.0, "rsf": 0.0}])
        self.assertIsNone(out[0]["at_pct"])
        self.assertEqual(quant.normalise([]), [])


class TestRsfFallback(unittest.TestCase):
    """The region-vs-component RSF bugfix (a KherveFitting .kfit region can
    have no RSF of its own while its components each carry a real,
    individually cross-referenced one -- Al2O3.kfit's real Al 2p shape,
    components rsf 0.37/0.19) and the opt-in Scofield/Kratos reference-table
    fallback tier."""

    RSF_TABLE = [
        {"library": "scofield", "anode": "Al", "line": "Pt 4f", "rsf": 15.45},
        {"library": "scofield", "anode": "Mg", "line": "Pt 4f", "rsf": 15.86},
        {"library": "kratos_f1s", "anode": "Al", "line": "Pt 4f", "rsf": 5.58},
    ]

    def test_component_rsf_is_used_when_the_region_has_none(self):
        # Al2O3.kfit's real Al 2p shape: region rsf 0.0, components 0.37/0.19
        row = {"area": 999.0, "rsf": 0.0, "components": [
            {"area": 111265.21, "rsf": 0.37},
            {"area": 54535.04, "rsf": 0.19}]}
        out = quant.normalise([row])
        expect = 111265.21 / 0.37 + 54535.04 / 0.19
        self.assertAlmostEqual(out[0]["corrected"], expect)
        self.assertEqual(out[0]["rsf_source"], "component")
        self.assertEqual(out[0]["at_pct"], 100.0)

    def test_a_kinetic_energy_term_divides_each_component(self):
        # Avantage: Area (N) = Area (P) / (SF x KE^ECSF), ECSF 0.6 (ALTHERMO1)
        row = {"area": 999.0, "rsf": 0.0, "components": [
            {"area": 10954.67, "rsf": 1.0, "ke": 1201.745, "ecsf": 0.6},
            {"area": 943.5, "rsf": 1.0, "ke": 1195.459, "ecsf": 0.6}]}
        out = quant.normalise([row])
        expect = 10954.67 / 1201.745 ** 0.6 + 943.5 / 1195.459 ** 0.6
        self.assertAlmostEqual(out[0]["corrected"], expect)
        self.assertAlmostEqual(quant.comp_term(row["components"][0]), 155.49,
                               places=2)
        # no exponent (CasaXPS, KherveFitting) or no energy: the plain ratio
        self.assertAlmostEqual(quant.comp_term({"area": 6.0, "rsf": 2.0,
                                                "ke": 1000.0}), 3.0)
        self.assertAlmostEqual(quant.comp_term({"area": 6.0, "rsf": 2.0,
                                                "ecsf": 0.6}), 3.0)

    def test_the_transmission_at_the_peak_is_divided_out(self):
        c = {"area": 900.0, "rsf": 2.0, "tx": 100.0}
        self.assertAlmostEqual(quant.comp_term(c), 900.0 / (2.0 * 100.0))
        self.assertAlmostEqual(
            quant.comp_term(dict(c, ke=1200.0, mfp="tpp2m")),
            quant.comp_term(dict(c, tx=None, ke=1200.0, mfp="tpp2m")) / 100.0)

    def test_the_tpp2m_term_divides_by_the_mean_free_path(self):
        import imfp
        c = {"area": 900.0, "rsf": 2.0, "ke": 1200.0, "mfp": "tpp2m"}
        self.assertAlmostEqual(
            quant.comp_term(c),
            900.0 / (2.0 * 1118.0 ** 0.6 * imfp.imfp_nm(1200.0)
                     / imfp.imfp_nm(1118.0)))
        # at the reference energy the term is KE^0.6 itself
        self.assertAlmostEqual(imfp.avantage_energy_term(1118.0),
                               1118.0 ** 0.6)
        # a peak outside TPP-2M's range gets the plain ratio, never a guess
        c2 = {"area": 900.0, "rsf": 2.0, "ke": 3000.0, "mfp": "tpp2m"}
        self.assertAlmostEqual(quant.comp_term(c2), 450.0)

    def test_components_with_no_rsf_are_skipped_not_zero_filled(self):
        row = {"area": 10.0, "rsf": 0.0, "components": [
            {"area": 5.0, "rsf": 2.0}, {"area": 3.0, "rsf": 0.0}]}
        out = quant.normalise([row])
        self.assertAlmostEqual(out[0]["corrected"], 2.5)
        self.assertEqual(out[0]["rsf_source"], "component")

    def test_no_usable_component_rsf_falls_through_to_no_rsf(self):
        row = {"area": 10.0, "rsf": 0.0, "components": [
            {"area": 5.0, "rsf": 0.0}]}
        out = quant.normalise([row])
        self.assertEqual(out[0]["why"], "no RSF")
        self.assertIsNone(out[0]["rsf_source"])

    def test_table_fallback_is_off_by_default(self):
        row = {"area": 10.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "components": []}
        out = quant.normalise([row])
        self.assertEqual(out[0]["why"], "no RSF")

    def test_table_fallback_when_requested(self):
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE)
        self.assertAlmostEqual(out[0]["corrected"], 100.0 / 15.45)
        self.assertEqual(out[0]["rsf_source"], "scofield")
        self.assertEqual(out[0]["rsf_anode"], "Al")
        self.assertEqual(out[0]["rsf_value"], 15.45)

    def test_table_fallback_picks_the_right_library_and_anode(self):
        mg_row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
                 "photon_energy": 1253.6, "components": []}
        out = quant.normalise([mg_row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield")
        self.assertEqual(out[0]["rsf_anode"], "Mg")
        self.assertAlmostEqual(out[0]["corrected"], 100.0 / 15.86)
        al_row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
                 "photon_energy": 1486.6, "components": []}
        out = quant.normalise([al_row], rsf_table=self.RSF_TABLE,
                              rsf_library="kratos_f1s")
        self.assertEqual(out[0]["rsf_source"], "kratos_f1s")

    def test_component_rsf_beats_table_fallback(self):
        # a component-level fix always wins over the opt-in table, since
        # it is the file's own data, not a substitute
        row = {"area": 10.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6,
              "components": [{"area": 5.0, "rsf": 2.0}]}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE)
        self.assertEqual(out[0]["rsf_source"], "component")

    def test_table_with_no_match_falls_through_to_no_rsf(self):
        row = {"area": 10.0, "rsf": 0.0, "region": "Zz 9z",
              "photon_energy": 1486.6, "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE)
        self.assertEqual(out[0]["why"], "no RSF")

    def test_scofield_tpp2m_multiplies_by_the_imfp_in_range(self):
        # be_lo/be_hi give a region midpoint KE of 1486.6 - 75 = 1411.6 eV,
        # well inside TPP-2M's 50-2000 eV validity range
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "be_lo": 70.0, "be_hi": 80.0,
              "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_tpp2m")
        lam = imfp.imfp_nm(1486.6 - 75.0)
        self.assertIsNotNone(lam)
        rel = lam / imfp.imfp_nm(1486.6 - 285.0)
        self.assertEqual(out[0]["rsf_source"], "scofield_tpp2m")
        self.assertAlmostEqual(out[0]["imfp_nm"], lam)
        self.assertAlmostEqual(out[0]["rsf_value"], 15.45 * rel)
        self.assertAlmostEqual(out[0]["corrected"], 100.0 / (15.45 * rel))
        self.assertIsNone(out[0]["ke_power_factor"])

    def test_scofield_tpp2m_casa_uses_casaxps_matrix_without_a_limit(self):
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "be_lo": 70.0, "be_hi": 80.0,
              "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_tpp2m_casa")
        lam = imfp.casa_imfp_nm(1486.6 - 75.0)
        self.assertEqual(out[0]["rsf_source"], "scofield_tpp2m_casa")
        self.assertAlmostEqual(out[0]["imfp_nm"], lam)
        self.assertAlmostEqual(
            out[0]["rsf_value"],
            15.45 * lam / imfp.casa_imfp_nm(1486.6 - 285.0))
        # KE 45.6 eV: the average-matrix tier refuses, CasaXPS's has no floor
        low = dict(row, be_lo=1436.0, be_hi=1446.0)
        out = quant.normalise([low], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_tpp2m_casa")
        self.assertIsNotNone(out[0]["imfp_nm"])

    def test_scofield_tpp2m_falls_back_to_plain_scofield_out_of_range(self):
        # midpoint KE = 1486.6 - 1441 = 45.6 eV, below TPP-2M's 50 eV floor
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "be_lo": 1440.0, "be_hi": 1442.0,
              "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_tpp2m")
        self.assertEqual(out[0]["rsf_source"], "scofield")
        self.assertIsNone(out[0]["imfp_nm"])
        self.assertAlmostEqual(out[0]["rsf_value"], 15.45)
        self.assertAlmostEqual(out[0]["corrected"], 100.0 / 15.45)

    def test_scofield_tpp2m_falls_back_when_be_lo_hi_are_missing(self):
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_tpp2m")
        self.assertEqual(out[0]["rsf_source"], "scofield")
        self.assertIsNone(out[0]["imfp_nm"])

    def test_scofield_ke06_multiplies_by_the_power_law(self):
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "be_lo": 70.0, "be_hi": 80.0,
              "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="scofield_ke06")
        factor = imfp.ke_power_factor(1486.6 - 75.0)
        self.assertEqual(out[0]["rsf_source"], "scofield_ke06")
        self.assertAlmostEqual(out[0]["ke_power_factor"], factor)
        self.assertAlmostEqual(
            out[0]["rsf_value"],
            15.45 * factor / imfp.ke_power_factor(1486.6 - 285.0))
        self.assertIsNone(out[0]["imfp_nm"])

    def test_kratos_f1s_is_never_imfp_corrected(self):
        # the empirical Wagner-style library must never get an IMFP factor
        # multiplied on top, even when be_lo/be_hi would allow one
        row = {"area": 100.0, "rsf": 0.0, "region": "Pt 4f",
              "photon_energy": 1486.6, "be_lo": 70.0, "be_hi": 80.0,
              "components": []}
        out = quant.normalise([row], rsf_table=self.RSF_TABLE,
                              rsf_library="kratos_f1s")
        self.assertEqual(out[0]["rsf_source"], "kratos_f1s")
        self.assertAlmostEqual(out[0]["rsf_value"], 5.58)
        self.assertIsNone(out[0]["imfp_nm"])
        self.assertIsNone(out[0]["ke_power_factor"])

    def test_csv_rsf_source_column(self):
        groups = [{"sample": "S", "level": None, "entries": [
            {"spectrum": "Pt 4f", "row": {
                "region": "Pt 4f", "background": "Shirley", "rsf": 0.0,
                "area": 100.0, "area_t": None, "basis": "data",
                "photon_energy": 1486.6, "components": []}}]}]
        rows = quant.csv_rows(groups, rsf_table=self.RSF_TABLE)
        r = [row for row in rows[1:] if row[3] == "Pt 4f"][0]
        self.assertIn("Scofield", r[-1])
        self.assertIn("Al", r[-1])


class TestEnergyTermIsRelativeToC1s(unittest.TestCase):
    """A recorded factor carries no energy term, so a term applied to any
    other factor must be 1 at C 1s (285 eV), or the two are on different
    scales (KE^0.6 is about 70, a mean free path a few nm)."""

    HV = 1486.6
    TABLE = [{"library": "scofield", "anode": "Al", "line": "C 1s",
              "rsf": 1.0},
             {"library": "scofield", "anode": "Al", "line": "Pt 4f",
              "rsf": 15.45}]
    TERMS = {"scofield_ke06": imfp.ke_power_factor,
             "scofield_tpp2m": imfp.imfp_nm,
             "scofield_tpp2m_casa": imfp.casa_imfp_nm}

    def recorded(self, area=100.0, rsf=1.0):
        return {"region": "C 1s", "area": area, "rsf": rsf,
                "photon_energy": self.HV, "be_lo": 280.0, "be_hi": 290.0,
                "components": []}

    def library(self, region, be, area=100.0):
        return {"region": region, "area": area, "rsf": 0.0,
                "photon_energy": self.HV, "be_lo": be - 5.0,
                "be_hi": be + 5.0, "components": []}

    def test_a_library_line_at_c1s_weighs_as_a_recorded_one(self):
        for lib in self.TERMS:
            with self.subTest(lib):
                out = quant.normalise(
                    [self.recorded(), self.library("C 1s", 285.0)],
                    rsf_table=self.TABLE, rsf_library=lib)
                self.assertEqual(out[1]["rsf_source"], lib)
                self.assertAlmostEqual(out[1]["rsf_value"], 1.0)
                self.assertAlmostEqual(out[0]["at_pct"], 50.0)

    def test_another_line_takes_the_ratio_of_the_terms(self):
        for lib, term in self.TERMS.items():
            with self.subTest(lib):
                out = quant.normalise(
                    [self.recorded(), self.library("Pt 4f", 75.0, 1000.0)],
                    rsf_table=self.TABLE, rsf_library=lib)
                rel = term(self.HV - 75.0) / term(self.HV - 285.0)
                self.assertAlmostEqual(out[1]["term"], rel)
                self.assertAlmostEqual(out[1]["rsf_value"], 15.45 * rel)
                pt = 1000.0 / (15.45 * rel)
                self.assertAlmostEqual(out[1]["at_pct"],
                                       100.0 * pt / (100.0 + pt))

    def test_a_component_with_its_own_term_weighs_as_a_recorded_one(self):
        for own in ({"ecsf": 0.6}, {"mfp": "tpp2m"}):
            with self.subTest(own):
                comp = dict({"area": 100.0, "rsf": 1.0,
                             "ke": self.HV - 285.0}, **own)
                row = dict(self.recorded(rsf=0.0), region="Si 2p",
                           components=[comp])
                out = quant.normalise([self.recorded(), row])
                self.assertEqual(out[1]["rsf_source"], "component")
                self.assertAlmostEqual(out[0]["at_pct"], 50.0)

    def test_a_peak_outside_tpp2m_weighs_like_its_neighbour(self):
        # 30 eV is below TPP-2M's range, so that peak has no term: beside
        # an absolute one it counted some seventy times too much
        comps = [{"name": "a", "area": 100.0, "rsf": 1.0, "mfp": "tpp2m",
                  "ke": self.HV - 285.0},
                 {"name": "b", "area": 100.0, "rsf": 1.0, "mfp": "tpp2m",
                  "ke": 30.0}]
        row = dict(self.recorded(rsf=0.0), components=comps)
        self.assertEqual([round(s["at_pct"], 6)
                          for s in quant.states(row, 100.0)], [50.0, 50.0])

    def test_recorded_factors_are_left_as_they_are(self):
        rows = [self.recorded(100.0, 0.278),
                dict(self.recorded(300.0, 0.78), region="O 1s")]
        for lib in self.TERMS:
            out = quant.normalise(rows, rsf_table=self.TABLE,
                                  rsf_library=lib)
            self.assertAlmostEqual(out[0]["corrected"], 100.0 / 0.278)
            self.assertAlmostEqual(out[1]["corrected"], 300.0 / 0.78)


class TestAreaNOfAvantage(unittest.TestCase):
    """Where every region of a level has its own energy term, the column is
    Avantage's Area (N) (the absolute term, as its Peak Table prints it);
    the percentages are those of the relative terms."""

    HV = 1486.69

    def row(self, region, area, be, rsf=1.0, hv=None, term=None):
        hv = hv or self.HV
        term = {"mfp": "tpp2m"} if term is None else term
        comp = dict({"name": region, "area": area, "rsf": rsf,
                     "ke": hv - be}, **term)
        return {"region": region, "area": area, "rsf": 0.0,
                "photon_energy": hv, "components": [comp]}

    def absolute(self, row):
        return sum(quant.comp_term(c) for c in row["components"])

    def check_relative(self, rows, out):
        rel = [sum(quant.comp_term(c, r["photon_energy"])
                   for c in r["components"]) for r in rows]
        for x, v in zip(out, rel):
            self.assertAlmostEqual(x["corrected"], v)
            self.assertAlmostEqual(x["at_pct"], 100.0 * v / sum(rel))
            self.assertFalse(x["area_n"])

    def test_a_level_of_avantage_terms_shows_area_n(self):
        for term in ({"mfp": "tpp2m"}, {"ecsf": 0.6}):
            with self.subTest(term):
                rows = [self.row("C 1s", 100.0, 285.0, term=term),
                        self.row("Pt 4f", 900.0, 72.0, 15.45, term=term)]
                out = quant.normalise(rows)
                rel = [sum(quant.comp_term(c, self.HV)
                           for c in r["components"]) for r in rows]
                for r, x, v in zip(rows, out, rel):
                    self.assertTrue(x["area_n"])
                    self.assertAlmostEqual(x["corrected"], self.absolute(r))
                    self.assertAlmostEqual(x["at_pct"], 100.0 * v / sum(rel))

    def test_a_region_left_out_does_not_count(self):
        rows = [self.row("C 1s", 100.0, 285.0),
                {"region": "O 1s", "area": 5.0, "rsf": 0.0,
                 "photon_energy": self.HV, "components": []}]
        out = quant.normalise(rows)
        self.assertTrue(out[0]["area_n"])
        self.assertAlmostEqual(out[0]["corrected"], self.absolute(rows[0]))

    def test_beside_a_recorded_factor_the_column_stays_relative(self):
        rows = [self.row("C 1s", 100.0, 285.0),
                dict(self.row("O 1s", 300.0, 532.0), rsf=2.93,
                     components=[])]
        out = quant.normalise(rows)
        self.assertEqual([x["area_n"] for x in out], [False, False])
        self.assertAlmostEqual(out[1]["corrected"], 300.0 / 2.93)

    def test_two_photon_energies_stay_relative(self):
        # Al and Mg: the absolute values are not in proportion to the at %
        rows = [self.row("C 1s", 100.0, 285.0),
                self.row("O 1s", 300.0, 532.0, hv=1253.6)]
        self.check_relative(rows, quant.normalise(rows))

    def test_components_without_a_term_are_not_area_n(self):
        rows = [self.row("C 1s", 100.0, 285.0, term={}),
                self.row("O 1s", 300.0, 532.0, 2.93, term={})]
        self.check_relative(rows, quant.normalise(rows))

    def test_a_peak_the_term_cannot_be_computed_for_stays_relative(self):
        # 30 eV is below TPP-2M's range
        rows = [self.row("C 1s", 100.0, 285.0),
                self.row("X 1s", 100.0, self.HV - 30.0)]
        self.check_relative(rows, quant.normalise(rows))

    def test_the_table_and_the_csv_say_area_n(self):
        rows = [self.row("C 1s", 100.0, 285.0)]
        groups = [{"sample": "s", "level": None,
                   "entries": [{"spectrum": "C 1s", "row": rows[0]}]}]
        cells = quant.csv_rows(groups)[1]
        self.assertEqual(cells[-1], "components' own RSF, Area (N)")
        self.assertEqual(cells[7], f"{self.absolute(rows[0]):.6g}")
        level = types.SimpleNamespace(
            entries=[{"row": rows[0]}], res=quant.normalise(rows))
        self.assertIn("Area (N)", resultspages.composition_header(level))
        self.assertNotIn("Area / RSF",
                         resultspages.composition_header(level))


class TestStates(unittest.TestCase):
    def test_states_share_out_by_area_over_rsf_and_energy_term(self):
        # a region quantified from its components' RSFs: the shares are those
        # of Avantage's Area (N) (a PET C 1s: 55.13 / 22.06 / 18.05 / 4.76 %)
        comps = [("C1s phenyl", 10954.67, 1201.745), ("C1s C-O", 4379.85,
                                                       1200.199),
                 ("C1s C=O", 3578.5, 1197.795), ("p-p* plasmon", 943.5,
                                                 1195.459)]
        row = {"region": "C 1s", "rsf": 0.0, "components": [
            {"name": n, "group": "", "index": -1, "area": a, "rsf": 1.0,
             "ke": ke, "ecsf": 0.6} for n, a, ke in comps]}
        st = quant.states(row, 100.0)
        self.assertEqual([round(s["at_pct"], 2) for s in st],
                         [55.13, 22.06, 18.05, 4.76])

    def test_a_region_with_its_own_rsf_shares_out_by_area(self):
        row = {"region": "C 1s", "rsf": 0.3, "components": [
            {"name": "A", "group": "", "index": -1, "area": 30.0,
             "rsf": 0.3, "ke": 1000.0, "ecsf": 0.6},
            {"name": "B", "group": "", "index": -1, "area": 10.0,
             "rsf": 0.3, "ke": 800.0, "ecsf": 0.6}]}
        self.assertAlmostEqual(quant.states(row, 100.0)[0]["at_pct"], 75.0)

    def test_index_groups_and_standalone_components(self):
        row = {"components": [
            {"name": "A 3/2", "group": "Metal", "index": 1, "area": 60.0},
            {"name": "A 1/2", "group": "Metal", "index": 1, "area": 30.0},
            {"name": "Oxide", "group": "", "index": -1, "area": 10.0}]}
        st = quant.states(row, 40.0)
        self.assertEqual([s["name"] for s in st], ["Metal", "Oxide"])
        self.assertAlmostEqual(st[0]["frac"], 0.9)
        self.assertAlmostEqual(st[0]["at_pct"], 36.0)
        self.assertAlmostEqual(sum(s["at_pct"] for s in st), 40.0)

    def test_index_minus_one_components_are_not_merged(self):
        row = {"components": [
            {"name": "C-C", "index": -1, "area": 3.0},
            {"name": "C-O", "index": -1, "area": 1.0}]}
        self.assertEqual([s["name"] for s in quant.states(row)],
                         ["C-C", "C-O"])

    def test_negative_or_no_area(self):
        self.assertEqual(quant.states({"components": []}), [])
        self.assertEqual(quant.states({"components": [
            {"name": "x", "index": -1, "area": -2.0}]}), [])
        self.assertIsNone(quant.states({"components": [
            {"name": "x", "index": -1, "area": 2.0}]})[0]["at_pct"])


def sample_groups():
    """Two depth levels of one sample, hand-made rows: fixture for the CSV
    (the HTML browser writes the same table in JavaScript)."""
    def comp(name, area, idx=-1, group=""):
        c = {"name": name, "group": group, "index": idx, "area": area}
        c["gk"], c["state"] = quant.state_of(c, "C 1s")
        return c
    a = {"region": "C 1s", "background": "Shirley", "rsf": 0.278, "area": 348.5,
         "area_t": 300.25, "basis": "data", "components": [
             comp("C-C", 235.0), comp("C-O", 58.0, 2, "Ether"),
             comp("C=O", 52.0, 2, "Ether")]}
    b = {"region": "O 1s", "background": "Shirley", "rsf": 0.78, "area": 512.0,
         "area_t": 450.0, "basis": "data", "components": []}
    c = {"region": "N 1s", "background": "Linear", "rsf": 0.0, "area": 12.0,
         "area_t": None, "basis": "components", "components": []}
    return [{"sample": "S, 1", "level": 1, "entries": [
                {"spectrum": "C 1s", "row": a}, {"spectrum": "O 1s", "row": b},
                {"spectrum": "N 1s", "row": c}]},
            {"sample": "S, 1", "level": 2, "entries": [
                {"spectrum": "C 1s", "row": dict(a, area=200.0, area_t=None)}]}]


def profile_groups():
    """Three depth levels of one sample: carbon falls, oxygen rises, oxygen is
    missing at the last level and the surface carbon region appears twice."""
    def comp(name, area, idx=-1, group=""):
        c = {"name": name, "group": group, "index": idx, "area": area}
        c["gk"], c["state"] = quant.state_of(c, "C 1s")
        return c

    def row(region, rsf, area, comps=()):
        return {"region": region, "background": "Shirley", "rsf": rsf,
                "area": area, "area_t": None, "basis": "data",
                "components": list(comps)}
    def carbon(a, share=0.7):
        return row("C 1s", 0.278, a, [comp("C-C", a * share),
                                      comp("C-O", a * (1 - share), 2, "Ether")])
    return [
        {"level": 0, "entries": [{"spectrum": "C 1s", "row": carbon(300.0)},
                                 {"spectrum": "survey", "row": carbon(10.0)},
                                 {"spectrum": "O 1s",
                                  "row": row("O 1s", 0.78, 200.0)}]},
        {"level": 1, "entries": [{"spectrum": "C 1s", "row": carbon(150.0, 0.5)},
                                 {"spectrum": "O 1s",
                                  "row": row("O 1s", 0.78, 400.0)}]},
        {"level": 2, "entries": [{"spectrum": "C 1s", "row": carbon(50.0)}]}]


class TestProfile(unittest.TestCase):
    def test_element_profile(self):
        p = quant.profile(profile_groups())
        self.assertEqual(p["levels"], [0, 1, 2])
        self.assertEqual([s["name"] for s in p["series"]], ["C 1s", "O 1s"])
        c, o = (s["values"] for s in p["series"])
        # level 0: the second C 1s (10) is shown once but, like the Quantification
        # tab, still counts in the total until it is unticked
        tot = 300 / .278 + 10 / .278 + 200 / .78
        self.assertAlmostEqual(c[0], 100 * (300 / .278) / tot)
        self.assertAlmostEqual(c[0] + o[0], 100 * (1 - (10 / .278) / tot))
        self.assertAlmostEqual(c[1] + o[1], 100.0)
        self.assertAlmostEqual(c[2], 100.0)
        self.assertIsNone(o[2])

    def test_states_and_share(self):
        st = quant.profile(profile_groups(), "state")
        names = [s["name"] for s in st["series"]]
        self.assertEqual(names, ["C 1s: C-C", "C 1s: Ether"])
        by = {s["name"]: s["values"] for s in st["series"]}
        # the states of a region add up to the region's atomic percent
        el = quant.profile(profile_groups())["series"][0]["values"]
        for i in range(3):
            self.assertAlmostEqual(sum(v[i] for v in by.values()), el[i])
        sh = {s["name"]: s["values"]
              for s in quant.profile(profile_groups(), "share")["series"]}
        self.assertAlmostEqual(sh["C 1s: C-C"][0], 70.0)
        self.assertAlmostEqual(sh["C 1s: C-C"][1], 50.0)
        self.assertAlmostEqual(sh["C 1s: C-C"][0] + sh["C 1s: Ether"][0], 100.0)

    def test_include_leaves_a_region_out(self):
        p = quant.profile(profile_groups(),
                          include=[[True, True, False], [True, True], [True]])
        c, o = (s["values"] for s in p["series"])
        self.assertEqual(o[0], None)
        self.assertAlmostEqual(c[0], 100 * 300 / 310)

    def test_nothing_to_show(self):
        self.assertEqual(quant.profile([]), {"levels": [], "series": []})
        p = quant.profile([{"level": 3, "entries": [
            {"spectrum": "x", "row": {"region": "x", "rsf": 0, "area": 1,
                                      "components": []}}]}])
        self.assertEqual(p, {"levels": [3], "series": []})


class TestCsvRows(unittest.TestCase):
    def test_header_regions_and_states(self):
        rows = quant.csv_rows(sample_groups())
        self.assertEqual(tuple(rows[0]), quant.CSV_HEADER)
        # level 1: C 1s, its 2 states, O 1s, N 1s (no RSF); level 2: C 1s + 2
        self.assertEqual([r[3] for r in rows[1:]].count("C 1s"), 6)
        c = rows[1]
        self.assertEqual(c[:5], ["S, 1", "1", "C 1s", "C 1s", "Shirley"])
        self.assertEqual(c[5], "0.278")
        total = 348.5 / 0.278 + 512.0 / 0.78
        self.assertAlmostEqual(float(c[8]), 100 * 348.5 / 0.278 / total,
                               places=3)
        states = rows[2:4]
        self.assertEqual([r[9] for r in states], ["C-C", "Ether"])
        self.assertAlmostEqual(sum(float(r[10]) for r in states),
                               float(c[8]), places=3)
        n = [r for r in rows if r[3] == "N 1s"][0]
        self.assertEqual((n[8], n[11]), ("", "no RSF"))

    def test_levels_are_normalised_separately(self):
        rows = quant.csv_rows(sample_groups())
        level2 = [r for r in rows[1:] if r[1] == "2" and r[9] == ""]
        self.assertEqual(float(level2[0][8]), 100.0)

    def test_include_and_transmission(self):
        rows = quant.csv_rows(sample_groups(),
                              include=[[True, False, True], [True]])
        o = [r for r in rows if r[3] == "O 1s"][0]
        self.assertEqual((o[8], o[11]), ("", "not included"))
        c = [r for r in rows if r[3] == "C 1s"][0]
        self.assertEqual(float(c[8]), 100.0)
        t = quant.csv_rows(sample_groups(), transmission=True)
        c = [r for r in t if r[3] == "C 1s"][0]
        self.assertEqual(c[6], "300.25")                  # area / T is shown
        self.assertAlmostEqual(float(c[7]), 300.25 / 0.278, delta=0.01)

    def test_source_column(self):
        groups = [{"sample": "S", "level": None, "entries": [
            {"spectrum": "Survey", "row": dict(
                region="Cl 2p", background="Linear", rsf=1.0, area=10.0,
                area_t=None, basis="data", source=quant.SOURCE_SURVEY,
                components=[])},
            {"spectrum": "C 1s", "row": dict(
                region="C 1s", background="Shirley", rsf=0.278, area=100.0,
                area_t=None, basis="data", source=quant.SOURCE_HIGH_RES,
                components=[])}]}]
        rows = quant.csv_rows(groups)
        self.assertEqual(rows[0][-2], "Source")
        self.assertEqual(rows[0][-1], "RSF Source")
        by_region = {r[3]: r for r in rows[1:]}
        self.assertEqual(by_region["Cl 2p"][-2], "survey")
        self.assertEqual(by_region["C 1s"][-2], "high-res")
        self.assertEqual(by_region["Cl 2p"][-1], "")   # both rows have their
        self.assertEqual(by_region["C 1s"][-1], "")    # own real RSF


@unittest.skipUnless(HAVE_NP and os.path.isfile(REAL),
                     "vanadium sample file not present")
class TestRealVanadium(unittest.TestCase):
    """Numbers of a real CasaXPS fit (96 and 25 scans, two overlapping C 1s
    regions). Region area = data - Shirley, per second; RSFs as in the file."""

    @classmethod
    def setUpClass(cls):
        cls.doc = readers.load_file(REAL)
        cls.rows = {r.name: quant.fit_rows(r) for r in cls.doc.regions}

    def test_regions_and_rsf(self):
        v = self.rows["V 2p"]
        self.assertEqual(len(v), 1)
        self.assertAlmostEqual(v[0]["rsf"], 2.116)
        self.assertEqual(v[0]["background"], "Shirley")
        self.assertEqual(len(v[0]["components"]), 13)
        self.assertEqual(self.rows["Survey"], [])

    def test_overlapping_c1s_regions_count_once(self):
        c = self.rows["C 1s"]
        self.assertEqual(len(c), 1)
        self.assertAlmostEqual(c[0]["rsf"], 0.278)

    def test_areas_are_per_second_not_per_sweep_sum(self):
        v = self.rows["V 2p"][0]
        stored = sum(c["area"] for c in v["components"])
        self.assertAlmostEqual(stored, 6930.4, delta=1.0)
        self.assertAlmostEqual(v["area"], 7259.7, delta=5.0)
        self.assertAlmostEqual(v["area"] / stored, 1.0, delta=0.08)
        c = self.rows["C 1s"][0]
        self.assertAlmostEqual(c["area"], 347.9, delta=2.0)

    def test_atomic_percent_from_area_over_rsf(self):
        rows = self.rows["V 2p"] + self.rows["C 1s"]
        out = quant.normalise(rows)
        v = 7259.7 / 2.116
        c = 347.9 / 0.278
        self.assertAlmostEqual(out[0]["at_pct"], 100 * v / (v + c), delta=0.2)
        self.assertAlmostEqual(out[0]["at_pct"] + out[1]["at_pct"], 100.0)


if __name__ == "__main__":
    unittest.main()
