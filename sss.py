"""A *Surface Science Spectra* submission (Tk-free): number the chosen
spectra, fill a copy of the journal's Word template, append them to a copy of
its Excel figure workbook and write the two-column data files it asks for.

The templates are the journal's and are never part of this repository: the
user points at their own copies, which are only read.

**Nothing is guessed.** A field is filled only from what the files and the
annotations record; every other field keeps the template's own prompt, so it
is visibly still to be written. The callers hand over display copies of the
regions (names and binding-energy shift applied), the metadata dicts of
``region_metadata`` and the untouched originals (the data files are raw).

Numbering: specimens get the letters A, B, C ... in the order they first
appear (the journal's placeholder accession numbers), figures 1, 2, 3 ... in
the chosen order, and a spectrum's ID (which the journal wants to be its data
file's name) is ``<letter><figure>_<region>``, e.g. ``A02_C1s``.
"""

from __future__ import annotations

import copy
import io
import math
import os
import posixpath
import re
import zipfile
from dataclasses import dataclass, field
from xml.sax.saxutils import escape

import casafit
import quant
import resultspages
import timing

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
W14 = "http://schemas.microsoft.com/office/word/2010/wordml"

#: figure image size (in) as placed in the Word file, and drawn
SURVEY_SIZE = (7.0, 5.7)
HIRES_SIZE = (5.65, 4.85)
SURVEY_WIDTH_IN = 7.0
HIRES_WIDTH_IN = 5.2            # the template's picture cell is 5.4 in wide


class SssError(Exception):
    """The submission could not be written (message is user-facing)."""


@dataclass
class Item:
    """One chosen spectrum."""
    region: object                 # the display copy: what is plotted
    raw: object                    # the reader's region: what was measured
    md: dict                       # region_metadata of the raw region
    doc: str                       # which file it came from
    publish: bool = True
    labels: list = field(default_factory=list)  # [(energy, text, kinetic)]
    settings: dict = field(default_factory=dict)  # the NeXus instrument settings
    # set by ``number``
    letter: str = ""
    figure: int = 0
    spectrum_id: str = ""

    @property
    def specimen(self):
        return (self.doc, self.raw.sample)

    @property
    def is_survey(self):
        return bool(self.raw.is_survey)


# -- numbering ----------------------------------------------------------------
def letter(n: int) -> str:
    """0 -> "A", 25 -> "Z", 26 -> "AA" ..."""
    out = ""
    n += 1
    while n:
        n, r = divmod(n - 1, 26)
        out = chr(65 + r) + out
    return out


def _stem(text):
    s = re.sub(r"[^A-Za-z0-9._+-]+", "", str(text or "").replace("/", "-"))
    return s.strip(".")[:40] or "spectrum"


def number(items):
    """Assign letters, figure numbers and spectrum IDs for this order."""
    letters = {}
    for k, it in enumerate(items, 1):
        if it.specimen not in letters:
            letters[it.specimen] = letter(len(letters))
        it.letter = letters[it.specimen]
        it.figure = k
        it.spectrum_id = f"{it.letter}{k:02d}_{_stem(it.region.name)}"
    return items


def default_order(items):
    """By specimen (as first met), surveys before high-resolution spectra,
    otherwise as given."""
    first = {}
    for k, it in enumerate(items):
        first.setdefault(it.specimen, k)
    return sorted(items, key=lambda it: (first[it.specimen],
                                         not it.is_survey))


# -- what the files say -------------------------------------------------------
def intensity(r):
    """``(values, unit label)``: counts per second when the file says how
    long each point was counted, else the values as they are."""
    unit = (r.count_units or "").strip()
    low = "".join(unit.split()).lower()
    if low in ("c/s", "cps", "counts/s", "counts/sec", "count/s"):
        return r.counts, "Counts/s"
    if low == "counts":
        dwell, scans = r.dwell_and_scans()
        if dwell:
            t = float(dwell) * scans
            return [c / t for c in r.counts], "Counts/s"
        return r.counts, "Counts"
    return r.counts, (f"{r.count_label} ({unit})" if unit else r.count_label)


def _binding(r):
    return (r.energy_label or "").lower().startswith("binding")


#: an Auger spectrum by its name ("C KLL", "Cu LMM"): the journal wants it
#: on kinetic energy
_AUGER = re.compile(r"KLL|KLV|KVV|LMM|LMV|LVV|MNN|MNV|MVV|NOO|NVV|auger", re.I)


def kinetic_hv(it):
    """The measured photon energy, for an Auger spectrum that the file holds
    in binding energy; None for any other."""
    r = it.region
    auger = _AUGER.search(r.name or "") or _AUGER.search(it.raw.name or "")
    if not (auger and _binding(r) and r.photon_energy):
        return None
    # the display copy moves its photon energy with the shift
    return r.photon_energy - float(getattr(r, "shift_applied", 0.0) or 0.0)


def binding_shown(it):
    """Whether the spectrum is written on a binding-energy axis."""
    return _binding(it.region) and kinetic_hv(it) is None


def x_values(it):
    """The energies as plotted."""
    hv = kinetic_hv(it)
    e = it.region.energy
    return list(e) if hv is None else [hv - v for v in e]


def axis_label(it):
    r = it.region
    corrected = shift_value(it) != 0
    if kinetic_hv(it) is not None:
        return ("Corrected kinetic energy (eV)" if corrected
                else "Kinetic energy (eV)")
    if _binding(r):
        return ("Corrected binding energy (eV)" if corrected
                else "Binding energy (eV)")
    return f"{r.energy_label} ({r.energy_units})"


def shift_value(it):
    v = float(getattr(it.region, "shift_applied", 0.0) or 0.0)
    # less than the two decimals stated is no correction
    return v if abs(v) >= 0.005 else 0.0


def _signed(v):
    return "0" if abs(v) < 0.005 else f"{v:+.2f}"


def shift_text(it):
    """The journal's "Recommended Energy Scale Shift" and "Voltage Shift": added
    to the measured binding energy to give the plotted one."""
    return _signed(shift_value(it))


def source_choice(anode, instrument=""):
    """The template's "Excitation Source" entry for the file's anode name, ""
    when the name does not settle it (an Al anode that is not said to be
    monochromated or not)."""
    a = (anode or "").strip()
    low = a.lower()
    non = "non-mono" in low or "non mono" in low
    mono = "mono" in low and not non
    made = (instrument or "").lower()
    # these instruments have a monochromated Al source only
    if (("k-alpha" in made or "nexsa" in made)
            and (not low or low.startswith("al"))):
        return "Al Kα monochromatic"
    if low.startswith("al"):
        return ("Al Kα monochromatic" if mono else
                "Al Kα" if non else "")
    if low.startswith("mg"):
        return "" if mono else "Mg Kα"
    if low.startswith("ag"):
        return "Ag Lα monochromatic"
    if low.startswith("cr") and mono:
        return "Cr Kα monochromatic"
    if low.startswith("ga") and mono:
        return "Ga Kα monochromatic"
    if low in ("he i", "he ii"):
        return "He II" if low.endswith("ii") else "He I"
    return ""


def mode_choice(text):
    t = text or ""
    if "(CAE)" in t or "analyser energy" in t.lower():
        return "constant pass energy"
    if "(CRR)" in t or "retard ratio" in t.lower():
        return "constant retard ratio"
    return ""


def technique_choice(r):
    t = (r.technique or "").strip().upper()
    return t if t in ("XPS", "UPS", "AES", "REELS") else ""


def elapsed_seconds(r, others):
    """Run time of one spectrum: only from a start and finish that no other
    spectrum of the file shares (a shared window is a whole group's)."""
    t0, t1 = r.extra.get("t_start"), r.extra.get("t_end")
    a, b = timing.parse_ts(t0), timing.parse_ts(t1)
    if not a or not b or b < a:
        return None
    for o in others:
        if o is not r and o.extra.get("t_start") == t0 \
                and o.extra.get("t_end") == t1:
            return None
    return (b - a).total_seconds()


def _num(text):
    m = re.search(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", str(text or ""))
    return float(m.group(0)) if m else None


def _beam(md):
    nums = re.findall(r"\d+(?:\.\d+)?", str(md.get("X-ray spot (µm)", "")))
    if not nums:
        return "", ""
    return nums[0], nums[1] if len(nums) > 1 else nums[0]


def distinct(values):
    return list(dict.fromkeys(str(v) for v in values if v not in (None, "")))


def joined(values):
    return "; ".join(distinct(values))


def _analyzer_type(it):
    s = str((it.settings or {}).get("dispersion_scheme", ""))
    if "hemispherical" in s:
        return "spherical sector"
    return "cylindrical mirror" if s == "cylindrical mirror" else ""


def _detector(it):
    s = it.settings or {}
    if s.get("detector_type") == "DLD":
        return "2D-DLD"
    return "Channeltron" if s.get("amplifier_type") == "channeltron" else ""


def _resolution(it):
    v = (it.settings or {}).get("energy_resolution_ev")
    return f"{v:g}" if v else ""


def _source_energy(it):
    hv = it.raw.photon_energy
    return f"{hv:.1f}" if hv else ""


def _power(it):
    return str(it.md.get("Source power (W)", "") or "").strip()


def _pass_energy(it):
    return f"{it.raw.pass_energy:g}" if it.raw.pass_energy else ""


def _scans(it):
    n = it.raw.extra.get("n_scans")
    return str(int(n)) if n else ""


def _accumulation(it):
    s = timing.net_seconds(it.raw)
    return "" if s is None else f"{s:g}"


def comment_text(it):
    """What the plotted data are."""
    v = shift_value(it)
    if binding_shown(it) or (v and _binding(it.region)):
        out = (f"Binding energy scale corrected by {v:+.2f} eV." if v
               else "Binding energy scale as measured.")
    else:
        out = "Energy scale as measured."
    if it.raw.fit is not None and it.raw.fit.components:
        out += " The fit shown is the one recorded in the data file."
    return out


# -- quantification -----------------------------------------------------------
_LEVEL = re.compile(r"^[A-Z][a-z]?\s?\d[spdf](?:\d/\d)?$")


def _quantified(items):
    """``[(item, row, at %, rsf)]`` for every fitted region of the chosen
    spectra, with the atomic percent the app's own report would give over
    this choice (surveys and high-resolution regions separately)."""
    by_specimen = {}
    for it in items:
        if it.region.fit is None:
            continue
        for row in quant.fit_rows(it.region):
            by_specimen.setdefault((it.specimen, it.is_survey), []).append(
                (it, row))
    out = []
    for pairs in by_specimen.values():
        levels = {}
        for it, row in pairs:
            levels.setdefault(it.raw.etch_level, []).append((it, row))
        for lv, group in levels.items():
            level = resultspages.Level(lv)
            level.entries = [{"spectrum": it.region.name, "row": row}
                             for it, row in group]
            sample = resultspages.Sample("sss", "sss", levels=[level])
            resultspages.settle_sample(sample)
            for (it, row), res in zip(group, level.res):
                out.append((it, row, res))
    return sorted(out, key=lambda t: t[0].figure)


def peak_rows(items):
    """The Spectral Features Table: one row per fitted component (or per
    region, when a region was defined without components)."""
    out = []
    for it, row, res in _quantified(items):
        at = res.get("at_pct")
        comps = row.get("components") or []
        rsf = res.get("rsf_value") or row.get("rsf")
        base = {"id": it.spectrum_id, "transition": row["region"]}
        if not comps:
            out.append(dict(base, energy="", fwhm="",
                            area=_g(row.get("area")), rsf=_g(rsf),
                            at_pct="" if at is None else f"{at:.1f}",
                            assignment=""))
            continue
        share = {}
        weights = [quant.comp_term(c, row.get("photon_energy"))
                   for c in comps]
        own = row.get("rsf")
        if (own and own > 0) or any(w is None for w in weights):
            weights = [max(0.0, c.get("area") or 0.0) for c in comps]
        total = sum(weights)
        for c, w in zip(comps, weights):
            share[id(c)] = w / total if total > 0 else 0.0
        hv = kinetic_hv(it)
        for c in comps:
            be = c.get("be")
            if be is not None and hv is not None:
                be = hv - be
            name = c.get("name") or ""
            state = c.get("state") or name
            out.append(dict(
                base,
                transition=name if _LEVEL.match(name) else row["region"],
                energy="" if be is None else f"{be:.1f}",
                fwhm=f"{c['fwhm']:.2f}" if c.get("fwhm") else "",
                area=_g(c.get("area")),
                rsf=_g(c.get("rsf") or rsf),
                at_pct="" if at is None else f"{at * share[id(c)]:.1f}",
                assignment="" if state == row["region"] else state))
    return out


def _g(v):
    return "" if not v else f"{v:.6g}" if v < 1e6 else f"{v:.0f}"


def fit_text(items):
    """``(peak shape and background, quantitation)`` from the recorded fits;
    "" for what no fit records."""
    rows = _quantified(items)
    if not rows:
        return "", ""
    backgrounds = distinct(r.get("background") for _i, r, _x in rows)
    shapes = distinct(c.get("shape") for _i, r, _x in rows
                      for c in r.get("components") or [])
    parts = []
    if backgrounds:
        parts.append(f"Background: {', '.join(backgrounds)}.")
    if shapes:
        parts.append(f"Line shapes: {', '.join(shapes)} (CasaXPS notation).")
    method = ""
    if any(x.get("at_pct") is not None for _i, _r, x in rows):
        method = ("Atomic concentrations from the background-subtracted peak "
                  "areas divided by the sensitivity factors recorded with "
                  "the fits, normalised over the spectra listed.")
    return " ".join(parts), method


# -- figures ------------------------------------------------------------------
def y_range(it, fits=True):
    """``(low, high, raised)`` of the intensity axis. The axis starts at zero
    unless the spectrum never comes down to half its own height (no structure
    to speak of): then it is closed up round the data, so that it can be
    seen."""
    y = intensity(it.region)[0]
    low, top = min(y), max(y)
    raised = low > 0.5 * top and top > low
    if raised and fits and it.region.fit is not None \
            and it.region.photon_energy:
        # components stand on the background, so there has to be one
        raised = all(cv.background is not None or not cv.components
                     for cv in _curves(it.region))
    if raised:
        span = top - low
        return low - 0.25 * span, top + 0.35 * span, True
    base = min(0.0, low)
    return base, top + 0.12 * (top - base), False


def _component(cv, values, raised):
    """A component as it is drawn: the peak alone, or on the background."""
    if raised and cv.background is not None:
        return [v + b for v, b in zip(values, cv.background)]
    return values


def figure_png(it, size=None, dpi=300, fits=True):
    """The spectrum drawn to the journal's figure rules, as PNG bytes."""
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import AutoMinorLocator, FuncFormatter, MaxNLocator

    size = size or (SURVEY_SIZE if it.is_survey else HIRES_SIZE)
    r = it.region
    y, unit = intensity(r)
    scale = y[0] / r.counts[0] if unit == "Counts/s" and r.counts[0] else 1.0
    with matplotlib.rc_context({
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "mathtext.default": "regular"}):
        fig = Figure(figsize=size, dpi=dpi)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.13, 0.13, 0.82, 0.83))
        x = x_values(it)
        ax.plot(x, y, color="black", linewidth=0.5)
        low, high, raised = y_range(it, fits)
        if fits and r.fit is not None and r.photon_energy:
            _draw_fit(ax, r, x, scale, raised)
        ax.set_ylim(low, high)
        lo, hi = min(x), max(x)
        ax.set_xlim((hi, lo) if binding_shown(it) else (lo, hi))
        hv = kinetic_hv(it)
        for pos, text, kinetic in it.labels:
            if kinetic and _binding(r) and r.photon_energy:
                pos = r.photon_energy - pos
            if hv is not None:
                pos = hv - pos
            if not lo <= pos <= hi:
                continue
            k = min(range(len(x)), key=lambda i: abs(x[i] - pos))
            ax.annotate(text, (pos, y[k]), xytext=(0, 4),
                        textcoords="offset points", ha="center",
                        va="bottom", fontsize=11)
        ax.text(0.03, 0.96, it.letter, transform=ax.transAxes, ha="left",
                va="top", fontsize=16, fontweight="bold")
        # no more than three figures on the intensity axis
        peak = max(abs(v) for v in ax.get_ylim()) or 1.0
        power = _figures_power(peak)
        ax.yaxis.set_major_formatter(FuncFormatter(
            lambda v, _p: f"{v / 10 ** power:g}"))
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(7))
            axis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(which="both", direction="in", width=0.3, labelsize=11)
        ax.tick_params(which="major", length=4)
        ax.tick_params(which="minor", length=2)
        for spine in ax.spines.values():
            spine.set_linewidth(0.5)
        ax.set_xlabel(axis_label(it), fontsize=14)
        ax.set_ylabel(unit, fontsize=14)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
    return buf.getvalue()


def _curves(r):
    return casafit.curves(r.fit, r.energy, r.counts, r.photon_energy,
                          *r.dwell_and_scans())


_FIT_COLOURS = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
                "#56B4E9")


def _draw_fit(ax, r, x, scale, raised=False):
    for cv in _curves(r):
        if cv.background is not None:
            ax.plot(x, [v * scale for v in cv.background],
                    color="#666666", linewidth=0.5, linestyle="--")
        for k, (_comp, vals) in enumerate(cv.components):
            ax.plot(x,
                    [v * scale for v in _component(cv, vals, raised)],
                    color=_FIT_COLOURS[k % len(_FIT_COLOURS)], linewidth=0.6)
        if cv.envelope is not None:
            ax.plot(x, [v * scale for v in cv.envelope],
                    color="#C00000", linewidth=0.5)


# -- data files ---------------------------------------------------------------
def write_data_files(folder, items):
    """One tab-delimited two-column file of the **measured** data per
    spectrum, named by its ID (the journal's rule)."""
    os.makedirs(folder, exist_ok=True)
    out = []
    for it in items:
        r = it.raw
        y, unit = intensity(r)
        # an Auger spectrum: the measured kinetic energies
        hv = None if kinetic_hv(it) is None else r.photon_energy
        label = ("Kinetic Energy" if hv else
                 "Binding Energy" if _binding(r) else r.energy_label)
        head = f"{label} ({r.energy_units})"
        path = os.path.join(folder, it.spectrum_id + ".txt")
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(f"{head}\t{unit}\r\n")
            for e, v in zip(r.energy, y):
                if hv:
                    e = hv - e
                fh.write(f"{e:.6f}".rstrip("0").rstrip(".") + f"\t{v:.10g}\r\n")
        out.append(path)
    return out


# -- the Word template --------------------------------------------------------
def _q(tag):
    ns, _, name = tag.rpartition(":")
    return f"{{{W14 if ns == 'w14' else W}}}{name}"


def _text(el):
    return "".join(t.text or "" for t in el.iter(_q("t")))


def _norm(alias):
    return (alias or "").strip().rstrip(".").strip().lower()


def _alias(sdt):
    a = sdt.find(f"{_q('sdtPr')}/{_q('alias')}")
    return _norm(a.get(_q("val")) if a is not None else "")


def _sdts(scope, alias):
    want = _norm(alias)
    els = scope if isinstance(scope, list) else [scope]
    return [s for el in els for s in el.iter(_q("sdt")) if _alias(s) == want]


def _element(parent, tag, **attrs):
    el = parent.makeelement(_q(tag), {})
    for k, v in attrs.items():
        el.set(_q(k), v)
    return el


def _make_run(parent, text, rpr=None):
    run = _element(parent, "r")
    if rpr is not None:
        rpr = copy.deepcopy(rpr)
        style = rpr.find(_q("rStyle"))
        if style is not None and "laceholder" in style.get(_q("val"), ""):
            rpr.remove(style)
        run.append(rpr)
    t = _element(run, "t")
    t.text = text
    t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    run.append(t)
    return run


def _fill_sdt(sdt, text):
    content = sdt.find(_q("sdtContent"))
    pr = sdt.find(_q("sdtPr"))
    before = _text(content).rstrip()
    if before.count(")") > before.count("("):   # the box holds a bracket the
        text += ")"                             # words around it opened
    first = content.find(f".//{_q('r')}")
    rpr = None if first is None else first.find(_q("rPr"))
    paras = content.findall(_q("p"))
    if paras:                       # a control that wraps whole paragraphs
        holder = paras[0]
        for child in list(holder):
            if child.tag != _q("pPr"):
                holder.remove(child)
        for p in paras[1:]:
            content.remove(p)
    else:
        holder = content
        for child in list(holder):
            holder.remove(child)
    holder.append(_make_run(holder, text, rpr))
    flag = pr.find(_q("showingPlcHdr"))
    if flag is not None:
        pr.remove(flag)


def set_field(scope, alias, value, nth=None):
    """Write ``value`` into every control of that name in ``scope`` (``nth``:
    only that one). An empty value leaves the template's prompt."""
    if value in (None, ""):
        return
    found = _sdts(scope, alias)
    if nth is not None:
        found = found[nth:nth + 1]
    for s in found:
        _fill_sdt(s, str(value))


def set_labelled(scope, label, value):
    """A control with no name, found by the words before it."""
    if value in (None, ""):
        return
    for el in scope:
        for p in el.iter(_q("p")):
            if _text(p).strip().startswith(label):
                found = list(p.iter(_q("sdt")))
                named = [s for s in found if not _alias(s)
                         and label.rstrip(":") not in _text(s)]
                if named:
                    _fill_sdt(named[-1], str(value))
                return


def _check(sdt, on):
    box = sdt.find(f"{_q('sdtPr')}/{_q('w14:checkbox')}/{_q('w14:checked')}")
    if box is None:
        return
    box.set(_q("w14:val"), "1" if on else "0")
    for t in sdt.find(_q("sdtContent")).iter(_q("t")):
        t.text = "☒" if on else "☐"


def _set_publish(table, publish):
    boxes = [s for s in table.iter(_q("sdt"))
             if s.find(f"{_q('sdtPr')}/{_q('w14:checkbox')}") is not None]
    if len(boxes) >= 2:
        _check(boxes[0], publish)
        _check(boxes[1], not publish)


def _cells(row):
    return list(row.iter(_q("tc")))


def _set_cell(cell, text):
    """Replace a table cell's content, keeping its paragraph and text style."""
    first_p = cell.find(f".//{_q('p')}")
    ppr = None if first_p is None else first_p.find(_q("pPr"))
    run = None if first_p is None else first_p.find(f".//{_q('r')}")
    rpr = None if run is None else run.find(_q("rPr"))
    for child in list(cell):
        if child.tag != _q("tcPr"):
            cell.remove(child)
    p = _element(cell, "p")
    if ppr is not None:
        p.append(copy.deepcopy(ppr))
    if text:
        p.append(_make_run(p, str(text), rpr))
    cell.append(p)


def _fill_rows(table, rows, header_rows=2):
    """Write ``rows`` (lists of cell texts) under the header, adding copies of
    the last template row or dropping the unused "…" ones. With no rows the
    table stays as it came."""
    if not rows:
        return
    trs = table.findall(_q("tr"))
    body = trs[header_rows:]
    if not body:
        raise SssError("A table of the template has no row to fill.")
    model = body[-1]
    while len(body) < len(rows):
        extra = copy.deepcopy(model)
        body[-1].addnext(extra)
        body.append(extra)
    for extra in body[len(rows):]:
        table.remove(extra)
    for tr, values in zip(body, rows):
        for cell, value in zip(_cells(tr), values):
            _set_cell(cell, value)


def _tables(body, title):
    return [t for t in body.findall(_q("tbl")) if title in _text(t)]


def _one(body, title):
    found = _tables(body, title)
    if not found:
        raise SssError(f"This does not look like the Surface Science Spectra "
                       f"XPS template: there is no \"{title}\" table.")
    return found[0]


def _widen_first_column(table, by):
    """Move ``by`` twips from the last column to the first, so that a long
    spectrum ID stays on one line."""
    def shift(el, amount):
        el.set(_q("w"), str(int(el.get(_q("w"))) + amount))

    grid = table.findall(f"{_q('tblGrid')}/{_q('gridCol')}")
    shift(grid[0], by)
    shift(grid[-1], -by)
    for row in table.findall(_q("tr")):
        widths = [w for w in row.iter(_q("tcW"))]
        if len(widths) > 1:
            shift(widths[0], by)
            shift(widths[-1], -by)


def _page_break(parent):
    p = _element(parent, "p")
    r = _element(p, "r")
    r.append(_element(r, "br", type="page"))
    p.append(r)
    return p


def _drop_ids(el):
    for pr in el.iter(_q("sdtPr")):
        i = pr.find(_q("id"))
        if i is not None:
            pr.remove(i)


def _sputter(items):
    """The ion-gun fields, from the sputter settings of depth profiles."""
    def num(md, key):
        return _num(md.get(key))
    species = joined(i.md.get("Sputter ion") for i in items)
    energy = joined(i.md.get("Sputter energy (eV)") for i in items)
    currents, rx, ry = [], [], []
    scale = {"pa": 1e-9, "na": 1e-6, "ua": 1e-3, "µa": 1e-3, "μa": 1e-3,
             "ma": 1.0, "a": 1e3}
    for i in items:
        text = str(i.md.get("Sputter current", "")).split()
        if len(text) == 2 and text[1].lower() in scale:
            currents.append(f"{float(text[0]) * scale[text[1].lower()]:g}")
        nums = re.findall(r"\d+(?:\.\d+)?", str(i.md.get("Raster (mm)", "")))
        if len(nums) >= 2:
            rx.append(f"{float(nums[0]) * 1000:g}")
            ry.append(f"{float(nums[1]) * 1000:g}")
    return species, energy, joined(currents), joined(rx), joined(ry)


def _common_fields(body, scope, items):
    """Instrument description and the parameters common to all spectra."""
    every = joined
    set_field(scope, "Instrument Manufacturer and Model",
              every(i.md.get("Instrument") for i in items))
    set_field(scope, "Analyzer Type", every(map(_analyzer_type, items)))
    set_field(scope, "Detector", every(map(_detector, items)))
    set_field(scope, "Analyzer Mode", every(
        mode_choice(i.md.get("Analyser mode")) for i in items))
    set_field(scope, "Excitation Source", every(
        source_choice(i.md.get("Anode"), i.md.get("Instrument")) for i in items))
    set_field(scope, "Source Energy", every(map(_source_energy, items)))
    power = every(map(_power, items))
    set_field(scope, "Source Strength Value", power)
    if power:
        set_field(scope, "Source strength unit", "W")
    set_field(scope, "Source Beam Size X Value",
              every(_beam(i.md)[0] for i in items))
    set_field(scope, "Source Beam Size Y Value",
              every(_beam(i.md)[1] for i in items))
    set_field(scope, "Source to Analyzer Angle", every(
        i.md.get("Source–analyser angle (°)") for i in items))
    species, energy, current, rx, ry = _sputter(items)
    set_field(scope, "Sputtering Species", species)
    set_field(scope, "Ion Beam Energy", energy)
    set_field(scope, "Ion Beam Current", current)
    if current:
        set_field(scope, "Current units", "mA")
    set_field(scope, "Ion Beam Raster Size X Value", rx)
    set_field(scope, "Ion Beam Raster Size Y Value", ry)


def _specimen_sections(body, items):
    """Repeat the Specimen Description once per specimen."""
    kids = list(body)
    start = next((k for k, el in enumerate(kids) if el.tag == _q("p")
                  and _text(el).strip().startswith("SPECIMEN DESCRIPTION")),
                 None)
    end = next((k for k, el in enumerate(kids)
                if "INSTRUMENT DESCRIPTION" in _text(el)), None)
    if start is None or end is None or end <= start:
        raise SssError("This does not look like the Surface Science Spectra "
                       "XPS template: the Specimen Description section was "
                       "not found.")
    block = kids[start:end]
    groups = {}
    for it in items:
        groups.setdefault(it.specimen, []).append(it)
    anchor = kids[end]
    made = []
    for group in groups.values():
        clone = [copy.deepcopy(el) for el in block]
        for el in clone:
            _drop_ids(el)
            anchor.addprevious(el)
        first = group[0]
        set_field(clone, "Accession Number", first.letter)
        set_field(clone, "Specimen", first.region.sample)
        neutral = joined(i.md.get("Charge neutraliser") for i in group)
        if neutral:
            set_field(clone, "Charge control Conditions and Procedures",
                      f"Charge neutraliser: {neutral}.")
        made += clone
    for el in block:
        body.remove(el)
    return made


def _drop_other_technique_note(table):
    """The template's "For LEIPS/BIS, ..." hint beside Comments is an
    instruction, not part of an XPS caption."""
    for t in table.iter(_q("t")):
        if t.text and "For LEIPS/BIS" in t.text:
            t.text = t.text[:t.text.index("For LEIPS/BIS")]


def _figure_fields(table, it, others):
    """The caption controls of one survey or high-resolution page."""
    set_field(table, "Accession Number", it.letter)
    set_field(table, "Specimen", it.region.sample)
    set_field(table, "Technique", technique_choice(it.raw))
    set_field(table, "Spectral Region", it.region.name)
    set_field(table, "Instrument Manufacturer and Model",
              it.md.get("Instrument"))
    set_field(table, "Instrument", it.md.get("Instrument"))
    set_field(table, "Excitation Source", source_choice(it.md.get("Anode"),
                                                     it.md.get("Instrument")))
    set_field(table, "Source Energy", _source_energy(it))
    if _power(it):
        set_field(table, "Source Strength Value", _power(it))
        set_field(table, "Source Strength Unit", "W")
    x, y = _beam(it.md)
    set_field(table, "Source Size", x, nth=0)
    set_field(table, "Source Size", y, nth=1)
    set_field(table, "Analyzer Type", _analyzer_type(it))
    if _pass_energy(it):
        set_field(table, "Analyzer Constant Value", _pass_energy(it))
        set_field(table, "Analyzer Constant", "Pass Energy")
        set_field(table, "Analyzer Constant Unit", "eV")
    if _resolution(it):
        set_field(table, "Instrument Resolution", _resolution(it))
        set_field(table, "Instrument Resolution Unit", "eV")
    set_field(table, "Total Signal Accumulation Time", _accumulation(it))
    took = elapsed_seconds(it.raw, others)
    set_field(table, "Total Elapsed Time",
              "" if took is None else f"{took:g}")
    set_field(table, "Number of Scans", _scans(it))
    set_field(table, "Comments", comment_text(it))
    _drop_other_technique_note(table)
    _set_publish(table, it.publish)


def _figure_pages(doc, body, items, fits, others_of):
    from docx.shared import Inches
    from docx.text.paragraph import Paragraph
    survey = _one(body, "Insert survey here")
    hires = _one(body, "Insert high-resolution spectrum here")
    kids = list(body)
    a, b = sorted((kids.index(survey), kids.index(hires)))
    anchor = kids[a]
    # the template's empty lines above the first figure push it off its page
    for el in reversed(kids[:a]):
        if el.tag != _q("p") or "".join(el.itertext()).strip() or any(
                el.find(".//" + _q(t)) is not None
                for t in ("br", "sectPr", "drawing")):
            break
        body.remove(el)
    for n, it in enumerate(items):
        table = copy.deepcopy(survey if it.is_survey else hires)
        _drop_ids(table)
        if n:
            anchor.addprevious(_page_break(body))
        anchor.addprevious(table)
        _figure_fields(table, it, others_of(it))
        cell = _cells(table.find(_q("tr")))[0]
        _set_cell(cell, "")
        first = cell.find(_q("p"))
        width = SURVEY_WIDTH_IN if it.is_survey else HIRES_WIDTH_IN
        para = Paragraph(first, doc._body)
        para.add_run().add_picture(io.BytesIO(figure_png(it, fits=fits)),
                                   width=Inches(width))
    for el in kids[a:b + 1]:
        body.remove(el)


def fill_word(template, out, items, statement="", fits=True,
              all_regions=None):
    """A filled copy of the Word template. ``items`` must have been
    ``number``-ed. ``statement`` is the app's calibration statement, used only
    when a chosen spectrum was shifted. ``all_regions`` (every loaded region,
    for judging whether a run window belongs to one spectrum) defaults to the
    chosen ones."""
    try:
        from docx import Document
    except ImportError as exc:
        raise SssError("Filling the Word template needs the python-docx "
                       "package.") from exc
    if not items:
        raise SssError("No spectra were chosen.")
    _not_the_template(template, out)
    try:
        doc = Document(template)
    except Exception as exc:
        raise SssError(f"Could not read the Word template: {exc}") from exc
    body = doc.element.body
    front = _one(body, "Accession#")
    features = _one(body, "SPECTRAL FEATURES TABLE")
    guide = _one(body, "GUIDE TO FIGURES")

    letters = ", ".join(distinct(i.letter for i in items))
    set_field(front, "Accession Number", letters)
    set_field(front, "Technique",
              joined(technique_choice(i.raw) for i in items)
              if len(distinct(technique_choice(i.raw) for i in items)) == 1
              else "")
    set_field(front, "Specimen", joined(i.region.sample for i in items))
    set_field(front, "Instrument Manufacturer and Model",
              joined(i.md.get("Instrument") for i in items))
    set_field(front, "Published Spectra",
              str(sum(1 for i in items if i.publish)))

    specimen = _specimen_sections(body, items)
    common = [el for el in body
              if el.tag != _q("tbl") and el not in specimen]
    _common_fields(body, common, items)
    shifts = {}
    for i in items:
        shifts.setdefault(i.letter, []).append(shift_text(i))
    shifted = any(v != "0" for vs in shifts.values() for v in vs)
    if shifted:
        text = statement.strip() or " ".join(
            f"Binding energies of specimen {k} were shifted by "
            f"{', '.join(distinct(v for v in vs if v != '0'))} eV."
            for k, vs in shifts.items() if any(v != "0" for v in vs))
        per = {k: ", ".join(distinct(vs)) for k, vs in shifts.items()}
        amount = (next(iter(per.values()))
                  if len(set(per.values())) == 1
                  else "; ".join(f"{k}: {v}" for k, v in per.items()))
    else:
        text, amount = "None", "0"
    set_labelled(common, "Energy Scale Correction:", text)
    set_field(common, "Recommended Energy Scale Shift", amount)
    shapes, method = fit_text(items)
    set_field(common, "Peak Shape and Background Method", shapes)
    set_field(common, "Quantitation Method", method)

    rows = peak_rows(items)
    _fill_rows(features, [[r["id"], r["transition"], r["energy"], r["fwhm"],
                           r["area"], r["rsf"], r["at_pct"], r["assignment"]]
                          for r in rows])
    if rows:
        set_field(features, "Choose an item", "(eV x cts/s)")
        if max(len(r["id"]) for r in rows) > 8:
            _widen_first_column(features, 260)
    _fill_rows(guide, [[i.spectrum_id,
                        "Survey" if i.is_survey else i.region.name,
                        shift_text(i), "1", "0", ""]
                       for i in items])

    everything = all_regions or [i.raw for i in items]
    by_doc = {}
    for i in items:
        by_doc.setdefault(i.doc, []).append(i.raw)
    _figure_pages(doc, body, items, fits,
                  lambda it: (everything if all_regions else by_doc[it.doc]))
    doc.save(out)


def _not_the_template(template, out):
    if os.path.abspath(template).lower() == os.path.abspath(out).lower():
        raise SssError("Choose a new file name: the template itself is never "
                       "written to.")


# -- the Excel workbook -------------------------------------------------------
NS_S = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_R = ("http://schemas.openxmlformats.org/officeDocument/2006/relationships")
NS_P = "http://schemas.openxmlformats.org/package/2006/relationships"
NS_CT = "http://schemas.openxmlformats.org/package/2006/content-types"
NS_C = "http://schemas.openxmlformats.org/drawingml/2006/chart"
NS_A = "http://schemas.openxmlformats.org/drawingml/2006/main"
_CT = "application/vnd.openxmlformats-officedocument."
CT_SHEET = _CT + "spreadsheetml.worksheet+xml"
CT_DRAWING = _CT + "drawing+xml"
CT_CHART = _CT + "drawingml.chart+xml"


def _etree():
    from lxml import etree
    return etree


class _Package:
    """An xlsx as a dict of its members."""

    def __init__(self, path):
        with zipfile.ZipFile(path) as z:
            self.files = {i.filename: z.read(i.filename)
                          for i in z.infolist()}

    def xml(self, name):
        return _etree().fromstring(self.files[name])

    def put(self, name, root):
        self.files[name] = _etree().tostring(
            root, xml_declaration=True, encoding="UTF-8", standalone=True)

    def rels(self, part):
        """``{id: (type, target member)}`` of a part's relationships."""
        name = self.rels_name(part)
        if name not in self.files:
            return {}
        out = {}
        for r in self.xml(name):
            if r.get("TargetMode") == "External":
                continue
            target = r.get("Target")
            target = (target.lstrip("/") if target.startswith("/")
                      else posixpath.normpath(posixpath.join(
                          posixpath.dirname(part), target)))
            out[r.get("Id")] = (r.get("Type"), target)
        return out

    @staticmethod
    def rels_name(part):
        return posixpath.join(posixpath.dirname(part), "_rels",
                              posixpath.basename(part) + ".rels")

    def write_rels(self, part, rels):
        root = _etree().Element(f"{{{NS_P}}}Relationships", nsmap={None: NS_P})
        for rid, (kind, target) in rels.items():
            _etree().SubElement(root, f"{{{NS_P}}}Relationship", Id=rid,
                                Type=kind, Target="/" + target)
        self.put(self.rels_name(part), root)

    def free_name(self, pattern):
        n = 1
        while pattern.format(n) in self.files:
            n += 1
        return pattern.format(n)

    def save(self, path):
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            for name, data in self.files.items():
                z.writestr(name, data)


def _col(k):
    return letter(k)


def _sheet_name(it, used):
    base = re.sub(r"[\[\]:*?/\\']", " ", f"{it.figure} {it.region.name}")
    name = " ".join(base.split())[:31]
    k = 2
    while name.lower() in used:
        name = f"{base[:27]} {k}"
        k += 1
    used.add(name.lower())
    return name


def _columns(it, fits):
    """``[(header, values)]``: the plotted data, then the fit's curves."""
    r = it.region
    y, unit = intensity(r)
    scale = y[0] / r.counts[0] if unit == "Counts/s" and r.counts[0] else 1.0
    cols = [(axis_label(it), x_values(it)), (unit, list(y))]
    if fits and r.fit is not None and r.photon_energy:
        raised = y_range(it, fits)[2]
        cvs = _curves(r)
        for cv in cvs:
            tag = f" [{cv.region}]" if len(cvs) > 1 else ""
            parts = [("Background", cv.background)]
            parts += [(c.name, _component(cv, v, raised))
                      for c, v in cv.components]
            parts += [("Envelope", cv.envelope)]
            for name, vals in parts:
                if vals is not None:
                    cols.append((name + tag, [v * scale for v in vals]))
    return cols


def _cell_xml(ref, value, style=""):
    s = f' s="{style}"' if style else ""
    if isinstance(value, str):
        return (f'<c r="{ref}"{s} t="inlineStr"><is><t>{escape(value)}</t>'
                f"</is></c>")
    if value is None or value != value:
        return ""
    return f'<c r="{ref}"><v>{float(value):.10g}</v></c>'


def _sheet_xml(template_root, cols, drawing_rid, head_style):
    """A new worksheet laid out like the template one, holding ``cols``."""
    etree = _etree()
    n = len(cols[0][1])
    rows = [''.join(_cell_xml(f"{_col(k)}1", h, head_style)
                    for k, (h, _v) in enumerate(cols))]
    rows += [''.join(_cell_xml(f"{_col(k)}{i + 2}", v[i])
                     for k, (_h, v) in enumerate(cols)) for i in range(n)]
    data = "".join(f'<row r="{i}">{c}</row>' for i, c in enumerate(rows, 1))
    widths = "".join(f'<col min="{k + 1}" max="{k + 1}" width="18" '
                     f'customWidth="1"/>' for k in range(len(cols)))
    root = etree.fromstring(
        f'<worksheet xmlns="{NS_S}" xmlns:r="{NS_R}">'
        f'<dimension ref="A1:{_col(len(cols) - 1)}{n + 1}"/>'
        f'<sheetViews><sheetView workbookViewId="0"/></sheetViews>'
        f'<sheetFormatPr defaultRowHeight="15"/><cols>{widths}</cols>'
        f"<sheetData>{data}</sheetData></worksheet>")
    margins = template_root.find(f"{{{NS_S}}}pageMargins")
    if margins is not None:
        root.append(copy.deepcopy(margins))
    etree.SubElement(root, f"{{{NS_S}}}drawing").set(f"{{{NS_R}}}id",
                                                     drawing_rid)
    return root


def _c(tag):
    return f"{{{NS_C}}}{tag}"


def _sub(parent, tag, **attrs):
    el = _etree().SubElement(parent, tag)
    for k, v in attrs.items():
        el.set(k, v)
    return el


def _cache(values):
    cache = _etree().Element(_c("numCache"))
    _sub(cache, _c("formatCode")).text = "General"
    _sub(cache, _c("ptCount"), val=str(len(values)))
    for i, v in enumerate(values):
        if v is None or v != v:
            continue
        _sub(_sub(cache, _c("pt"), idx=str(i)), _c("v")).text = f"{v:.10g}"
    return cache


def _set_ref(holder, sheet, col, values):
    """Point an xVal / yVal at a column of the new sheet."""
    for child in list(holder):
        holder.remove(child)
    ref = _sub(holder, _c("numRef"))
    _sub(ref, _c("f")).text = (f"'{sheet}'!${col}$2:${col}$"
                               f"{len(values) + 1}")
    ref.append(_cache(values))


def _line(ser, colour, dashed=False, width="6350"):
    sppr = ser.find(_c("spPr"))
    if sppr is None:
        sppr = _etree().Element(_c("spPr"))
        at = ser.find(_c("marker"))
        if at is None:
            at = ser.find(_c("xVal"))
        at.addprevious(sppr)
    for child in list(sppr):
        sppr.remove(child)
    ln = _sub(sppr, f"{{{NS_A}}}ln", w=width)
    _sub(_sub(ln, f"{{{NS_A}}}solidFill"), f"{{{NS_A}}}srgbClr", val=colour)
    if dashed:
        _sub(ln, f"{{{NS_A}}}prstDash", val="dash")


def _rich(text, size, bold=False):
    etree = _etree()
    rich = etree.Element(_c("rich"))
    _sub(rich, f"{{{NS_A}}}bodyPr")
    p = _sub(rich, f"{{{NS_A}}}p")
    run = _sub(p, f"{{{NS_A}}}r")
    rpr = _sub(run, f"{{{NS_A}}}rPr", lang="en-GB", sz=str(size),
               b="1" if bold else "0")
    _sub(rpr, f"{{{NS_A}}}latin", typeface="Arial")
    _sub(run, f"{{{NS_A}}}t").text = text
    return rich


def _set_axis(ax, lo=None, hi=None, reverse=False, title=None):
    scaling = ax.find(_c("scaling"))
    for tag in ("max", "min", "orientation"):
        old = scaling.find(_c(tag))
        if old is not None:
            scaling.remove(old)
    _sub(scaling, _c("orientation"), val="maxMin" if reverse else "minMax")
    if hi is not None:
        _sub(scaling, _c("max"), val=f"{hi:g}")
    if lo is not None:
        _sub(scaling, _c("min"), val=f"{lo:g}")
    for tag in ("majorUnit", "minorUnit", "dispUnits"):
        for old in ax.findall(_c(tag)):
            ax.remove(old)
    if title is not None:
        t = ax.find(f"{_c('title')}/{_c('tx')}")
        if t is not None:
            texts = list(t.iter(f"{{{NS_A}}}t"))
            if texts:
                texts[0].text = title
                for extra in texts[1:]:
                    extra.text = ""


def _round_axis(x):
    """Round (low, high, step) around the energies, about six ticks."""
    lo, hi = min(x), max(x)
    want = (hi - lo) / 10.0 or 1.0
    ten = 10.0 ** math.floor(math.log10(want))
    step = max(1.0, next(m * ten for m in (1, 2, 5, 10) if m * ten >= want))
    if -step / 10.0 <= lo < 0:  # a survey's few points past zero
        lo = 0.0
    return (math.floor(lo / step) * step, math.ceil(hi / step) * step, step)


def _figures_power(peak):
    """Power of ten to divide by for no more than three figures."""
    return max(0, int(math.floor(math.log10(peak or 1.0))) - 2)


def _chart(root, sheet, cols, it, fits=True):
    """Turn a copy of the template's chart into the chart of ``cols``."""
    plot = root.find(f"{_c('chart')}/{_c('plotArea')}")
    scatter = plot.find(_c("scatterChart"))
    series = scatter.findall(_c("ser")) if scatter is not None else []
    if not series:
        raise SssError("The Excel template's chart is not an XY scatter.")
    model = series[0]
    for extra in series[1:]:
        scatter.remove(extra)
    x = cols[0][1]
    last = model
    made = []
    for k, (name, values) in enumerate(cols[1:]):
        ser = model if k == 0 else copy.deepcopy(model)
        if k:
            last.addnext(ser)
            ext = ser.find(_c("extLst"))
            if ext is not None:
                ser.remove(ext)
            _line(ser, "666666" if name.startswith("Background") else
                  "C00000" if name.startswith("Envelope") else
                  _FIT_COLOURS[(k - 1) % len(_FIT_COLOURS)].lstrip("#"),
                  dashed=name.startswith("Background"))
        ser.find(_c("idx")).set("val", str(k))
        ser.find(_c("order")).set("val", str(k))
        old = ser.find(_c("tx"))
        if old is not None:
            ser.remove(old)
        _set_ref(ser.find(_c("xVal")), sheet, "A", x)
        _set_ref(ser.find(_c("yVal")), sheet, _col(k + 1), values)
        last = ser
        made.append(ser)
    axes = plot.findall(_c("valAx"))
    if len(axes) >= 2:
        lo, hi, step = _round_axis(x)
        _set_axis(axes[0], lo, hi, reverse=binding_shown(it),
                  title=axis_label(it))
        _sub(axes[0], _c("majorUnit"), val=f"{step:g}")
        low, high, raised = y_range(it, fits)
        if raised:
            low, high, step = _round_axis([low, high])
            _set_axis(axes[1], low, high, title=cols[1][0])
            _sub(axes[1], _c("majorUnit"), val=f"{step:g}")
        else:
            _set_axis(axes[1], title=cols[1][0])
        power = _figures_power(max(abs(v) for v in cols[1][1]))
        if power:           # no label: the journal gives these no units
            _sub(_sub(axes[1], _c("dispUnits")), _c("custUnit"),
                 val=str(10 ** power))
    chart = root.find(_c("chart"))
    old = chart.find(_c("title"))
    if old is not None:
        chart.remove(old)
    title = _etree().Element(_c("title"))
    _sub(title, _c("tx")).append(_rich(it.letter, 1600, bold=True))
    layout = _sub(_sub(title, _c("layout")), _c("manualLayout"))
    _sub(layout, _c("xMode"), val="edge")
    _sub(layout, _c("yMode"), val="edge")
    _sub(layout, _c("x"), val="0.17")
    _sub(layout, _c("y"), val="0.05")
    _sub(title, _c("overlay"), val="1")
    chart.insert(0, title)
    deleted = chart.find(_c("autoTitleDeleted"))
    if deleted is not None:
        deleted.set("val", "0")


def fill_excel(template, out, items, fits=True):
    """A copy of the figure workbook with one sheet and chart per spectrum
    after the template's own (the Cu example stays). ``items`` must have been
    ``number``-ed."""
    if not items:
        raise SssError("No spectra were chosen.")
    _not_the_template(template, out)
    try:
        pkg = _Package(template)
        book = pkg.xml("xl/workbook.xml")
    except (OSError, KeyError, zipfile.BadZipFile) as exc:
        raise SssError(f"Could not read the Excel template: {exc}") from exc
    book_rels = pkg.rels("xl/workbook.xml")
    sheets = book.find(f"{{{NS_S}}}sheets")
    by_name = {s.get("name"): book_rels[s.get(f"{{{NS_R}}}id")][1]
               for s in sheets}
    models = {}
    for key, name in ((True, "Survey"), (False, "HighResolution")):
        part = by_name.get(name)
        if part is None:
            raise SssError(f"The Excel template has no \"{name}\" sheet.")
        drawing = next((t for kind, t in pkg.rels(part).values()
                        if kind.endswith("/drawing")), None)
        chart = drawing and next(
            (t for kind, t in pkg.rels(drawing).values()
             if kind.endswith("/chart")), None)
        if not chart:
            raise SssError(f"The \"{name}\" sheet of the Excel template has "
                           "no chart.")
        head = pkg.xml(part).find(
            f"{{{NS_S}}}sheetData/{{{NS_S}}}row/{{{NS_S}}}c")
        models[key] = (part, drawing, chart,
                       head.get("s", "") if head is not None else "")

    types = pkg.xml("[Content_Types].xml")

    def declare(part, kind):
        _sub(types, f"{{{NS_CT}}}Override", PartName="/" + part,
             ContentType=kind)

    used = {s.get("name").lower() for s in sheets}
    sheet_id = max(int(s.get("sheetId")) for s in sheets)
    wb_rels = dict(book_rels)
    n_rel = 0
    for it in items:
        part, drawing, chart, head = models[it.is_survey]
        name = _sheet_name(it, used)
        cols = _columns(it, fits)

        new_chart = pkg.free_name("xl/charts/chart{}.xml")
        root = pkg.xml(chart)
        _chart(root, name, cols, it, fits)
        pkg.put(new_chart, root)
        declare(new_chart, CT_CHART)
        extra = {}
        for rid, (kind, target) in pkg.rels(chart).items():
            if target not in pkg.files:
                continue
            stem, ext = posixpath.splitext(target)
            twin = pkg.free_name(stem.rstrip("0123456789") + "{}" + ext)
            pkg.files[twin] = pkg.files[target]
            override = types.find(f"{{{NS_CT}}}Override[@PartName='/{target}']")
            if override is not None:
                declare(twin, override.get("ContentType"))
            extra[rid] = (kind, twin)
        if extra:
            pkg.write_rels(new_chart, extra)

        new_drawing = pkg.free_name("xl/drawings/drawing{}.xml")
        pkg.files[new_drawing] = pkg.files[drawing]
        declare(new_drawing, CT_DRAWING)
        pkg.write_rels(new_drawing, {
            rid: (kind, new_chart if kind.endswith("/chart") else target)
            for rid, (kind, target) in pkg.rels(drawing).items()})

        new_sheet = pkg.free_name("xl/worksheets/sheet{}.xml")
        pkg.put(new_sheet, _sheet_xml(pkg.xml(part), cols, "rId1", head))
        declare(new_sheet, CT_SHEET)
        pkg.write_rels(new_sheet, {"rId1": (NS_R + "/drawing", new_drawing)})

        sheet_id += 1
        n_rel += 1
        while f"rIdS{n_rel}" in wb_rels:
            n_rel += 1
        rid = f"rIdS{n_rel}"
        wb_rels[rid] = (NS_R + "/worksheet", new_sheet)
        el = _sub(sheets, f"{{{NS_S}}}sheet", name=name,
                  sheetId=str(sheet_id))
        el.set(f"{{{NS_R}}}id", rid)

    pkg.write_rels("xl/workbook.xml", wb_rels)
    pkg.put("xl/workbook.xml", book)
    pkg.put("[Content_Types].xml", types)
    pkg.save(out)
