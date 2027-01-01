"""The offline HTML data browser: one self-contained ``.html`` file that opens
in any modern browser with no server, no network and no libraries.

The page (``viewer/``: template, CSS and JavaScript) is inlined together with
the data. The data are one JSON document, gzip-compressed and base64-encoded
(the page decodes it with the browser's ``DecompressionStream``):

* every sample and spectrum (energy as start/step/count when the grid is
  regular, intensity to seven significant digits, per-spectrum metadata, notes
  and peak markers),
* the saved figures as pre-rendered PNGs with their captions,
* the methods text, the calibration statement and the workbook details,
* the holder photo with the analysis positions already placed on it,
* the sample-view camera pictures (shrunk to JPEG) with the analysis points and
  SnapMap outlines that fall in each already placed, and
* every SnapMap as its pixels (16-bit counts in steps of 1/8, deflated) so the
  page can redraw the map for any energy window and area, and
* every Kratos imaging map (a single-energy image, see ``kratosmap``) as its
  pixels (16-bit counts in steps of 1: they are integers, so exact), in the
  page's own "Image maps" tab.

Display names and binding-energy shifts are applied (``display``), exactly as
in the app's own exports. No Tk and no matplotlib here.
"""

from __future__ import annotations

import base64
import datetime
import gzip
import html
import io
import json
import os
import re
import zlib

import annotations as an
import appinfo
import casamatch
import casaquant
import holder
import kratosmap
import quant
import readers.base as rbase
import reportspec
import resultspages
import rsf as rsf_lib
import snapshot
import themes
import viewdata
import xpslines

FORMAT_VERSION = 1
VIEWER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "viewer")
DETAIL_KEYS = ("title", "customer", "reference", "operator", "date",
               "summary")
MAX_PHOTO_BYTES = 6 * 1024 * 1024        # a bigger photo is left out
CAMERA_MAX_PX = 800                      # longest side of an embedded camera picture
MOSAIC_MAX_PX = 1600                     # longest side of an embedded mosaic
CAMERA_QUALITY = 78                     # JPEG quality
CAMERA_BUDGET = 40 * 1024 * 1024         # pictures beyond this are left out
MAP_STEP = 0.125                         # counts per step of a stored map value
MAP_BUDGET = 40 * 1024 * 1024            # compressed SnapMap bytes; see pack_maps
IMAGING_BUDGET = 40 * 1024 * 1024        # compressed imaging-map bytes; see _imaging_entries
FIT_DIGITS = 6                          # significant figures of a fit curve
FIT_BUDGET = 600_000                     # curve values in all; see _fit_block


class ViewerError(Exception):
    """The browser could not be built (message is user-facing)."""


# -- numbers ------------------------------------------------------------------
def round_sig(v, digits=7):
    """``v`` to ``digits`` significant figures (as a float; 0 stays 0)."""
    if v == 0 or v != v or v in (float("inf"), float("-inf")):
        return v if v == v else None
    return float(f"{v:.{digits - 1}e}")


def pack_axis(xs):
    """An energy axis as ``{"x0", "dx", "n"}`` when it is a regular grid (the
    usual case; saves most of the size), else the list rounded to 1e-4 eV."""
    n = len(xs)
    if n >= 3:
        dx = (xs[-1] - xs[0]) / (n - 1)
        tol = max(abs(dx), 1e-12) * 1e-6
        if dx and all(abs(xs[i] - (xs[0] + dx * i)) <= tol for i in range(n)):
            return {"x0": round(xs[0], 6), "dx": float(f"{dx:.9g}"), "n": n}
    return [round(x, 4) for x in xs]


def pack_counts(ys):
    return [round_sig(y) for y in ys]


# -- images -----------------------------------------------------------------------
def jpeg_size(data):
    """``(width, height)`` of a JPEG from its header, or None."""
    if data[:2] != b"\xff\xd8":
        return None
    i, n = 2, len(data)
    while i + 9 < n:
        if data[i] != 0xFF:
            i += 1
            continue
        marker = data[i + 1]
        if marker in (0xD8, 0x01) or 0xD0 <= marker <= 0xD7:
            i += 2
            continue
        if marker == 0xFF:
            i += 1
            continue
        length = int.from_bytes(data[i + 2:i + 4], "big")
        if 0xC0 <= marker <= 0xCF and marker not in (0xC4, 0xC8, 0xCC):
            h = int.from_bytes(data[i + 5:i + 7], "big")
            w = int.from_bytes(data[i + 7:i + 9], "big")
            return (w, h) if w and h else None
        i += 2 + max(length, 2)
    return None


def data_uri(mime, data):
    return f"data:{mime};base64," + base64.b64encode(data).decode("ascii")


def _holder_views(docs, calib, label_of):
    """One entry per file that has a usable holder photo: the photo, its size
    and, with a calibration, the pixel position of every sample."""
    out = []
    for p in docs:
        for blob in getattr(p, "images", []) or []:
            if blob.fmt != "jpeg" or blob.calib:      # camera pictures: not a holder
                continue                              # photo, and slow to decode
            jpeg = p.extract_jpeg(blob)
            size = jpeg_size(jpeg) if jpeg else None
            if not jpeg or not size or len(jpeg) > MAX_PHOTO_BYTES:
                continue
            w, h = size
            points = {}
            if calib:
                pts = holder.marker_points(p.sample_positions(), w, h, calib)
                points = {label_of(p, s): [round(x, 1), round(y, 1)]
                          for s, (x, y) in pts.items()}
            out.append({"file": os.path.basename(p.path or ""),
                        "photo": data_uri("image/jpeg", jpeg), "w": w, "h": h,
                        "points": points})
            break                                    # one photo per file
    return out


# -- camera pictures --------------------------------------------------------------
def shrink_picture(data, max_px=CAMERA_MAX_PX, quality=CAMERA_QUALITY):
    """``(jpeg bytes, width, height)`` of an image, no side longer than
    ``max_px``; needs Pillow."""
    from PIL import Image
    im = Image.open(io.BytesIO(data)).convert("RGB")
    k = min(1.0, max_px / max(im.size))
    if k < 1.0:
        im = im.resize((max(1, round(im.width * k)),
                        max(1, round(im.height * k))), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, "JPEG", quality=quality, optimize=True)
    return buf.getvalue(), im.width, im.height


def _camera_views(docs, label_of, notes):
    """One entry per calibrated camera picture: the shrunk JPEG, the analysis
    points inside it and the outline of each SnapMap taken on it (all in the
    shrunk picture's pixels). Returns ``(views, {id(blob): view id})``."""
    views, ids = [], {}
    try:
        import PIL  # noqa: F401
    except ImportError:
        if any(snapshot.has_calibration(b.calib) for p in docs
               for b in p.images):
            notes.append("Camera pictures were left out: Pillow is not "
                         "installed.")
        return views, ids
    used, left_out = 0, 0
    for fi, p in enumerate(docs):
        positions = {label_of(p, k): xy
                     for k, xy in p.sample_positions().items()}
        sites = {}                                # one map per site
        for r in p.regions:
            if r.extra.get("cube") is not None:
                sites.setdefault(label_of(p, r.sample), r.extra["cube"])
        for blob in p.images:
            if not snapshot.has_calibration(blob.calib):
                continue
            png = p.extract_jpeg(blob)
            if not png:
                continue
            try:
                jpeg, w, h = shrink_picture(png)
            except Exception:                           # noqa: BLE001
                left_out += 1
                continue
            if used + len(jpeg) > CAMERA_BUDGET:
                left_out += 1
                continue
            used += len(jpeg)
            cal = blob.calib
            k = w / cal["width"]
            found, boxes = snapshot.view_of(cal, positions, sites)
            pts = {n: [round(c * k, 1), round(r * k, 1)]
                   for n, (c, r) in found.items()}
            outlines = [{"sample": n, "rect": [round(v * k, 1) for v in box]}
                        for n, box in boxes.items()]
            fov = snapshot.field_of_view_mm(cal)
            view = {"id": f"c{len(views)}", "name": blob.name,
                    "sample": label_of(p, blob.sample) if blob.sample else "",
                    "file": fi, "w": w, "h": h,
                    "img": data_uri("image/jpeg", jpeg),
                    "fov": [round(fov[0], 3), round(fov[1], 3)],
                    "stage": [round(cal["x_mm"], 4), round(cal["y_mm"], 4)],
                    "points": pts, "maps": outlines,
                    "bar_px": round(1000.0 / cal["um_per_px_x"] * k, 2)}
            views.append(view)
            ids[id(blob)] = view["id"]
    if left_out:
        notes.append(f"{left_out} camera picture(s) were left out (size limit "
                     f"or unreadable).")
    used = _mosaic_views(docs, label_of, views, used, notes)
    return views, ids


def _mosaic_views(docs, label_of, views, used, notes):
    """Append one view per set of overlapping camera pictures, stitched (see
    ``mosaic.py``); same shape as a picture's view plus ``mosaic`` and
    ``desc``. A set that cannot be stitched, or does not fit the size budget,
    is left out with a note. Returns the bytes used so far."""
    import imagepages
    skipped = 0
    latest = imagepages.mosaic_sets(docs, label_of)
    # where a position was photographed more than once, a second mosaic with
    # the earlier (before-analysis) pictures; only for sets that differ
    earlier = [e for e, l in zip(imagepages.mosaic_sets(
        docs, label_of, keep="earliest"), latest)
        if [q.name for q in e.cluster] != [q.name for q in l.cluster]]
    for before, ms in [(False, x) for x in latest] + [(True, x)
                                                      for x in earlier]:
        try:
            m, pic = imagepages.mosaic_picture(ms.cluster, ms.positions,
                                               ms.sites)
            from PIL import Image
            im = Image.fromarray(m.array)
            k = min(1.0, MOSAIC_MAX_PX / max(im.size))
            if k < 1.0:
                im = im.resize((max(1, round(im.width * k)),
                                max(1, round(im.height * k))), Image.LANCZOS)
            buf = io.BytesIO()
            im.save(buf, "JPEG", quality=CAMERA_QUALITY, optimize=True)
            jpeg = buf.getvalue()
        except Exception:                               # noqa: BLE001
            skipped += 1
            continue
        if used + len(jpeg) > CAMERA_BUDGET:
            skipped += 1
            continue
        used += len(jpeg)
        cal = m.calib
        s = im.width / cal["width"]
        fov = snapshot.field_of_view_mm(cal)
        n = sum(1 for v in views if v.get("mosaic")) + 1
        views.append({
            "id": f"m{n - 1}",
            "name": f"Mosaic {n}: "
                    + (imagepages.sample_span([q.sample for q in ms.cluster])
                       or f"{len(ms.cluster)} pictures")
                    + (" \u2013 before analysis" if before else ""),
            "sample": "", "file": docs.index(ms.parser), "w": im.width,
            "h": im.height, "img": data_uri("image/jpeg", jpeg),
            "fov": [round(fov[0], 3), round(fov[1], 3)],
            "stage": [round(cal["x_mm"], 4), round(cal["y_mm"], 4)],
            "points": {nm: [round(c * s, 1), round(r * s, 1)]
                       for nm, (c, r) in pic.points.items()},
            "maps": [{"sample": nm, "rect": [round(v * s, 1) for v in box]}
                     for nm, box in pic.outlines.items()],
            "bar_px": round(1000.0 / cal["um_per_px_x"] * s, 2),
            "mosaic": True, "n": len(ms.cluster), "before": before,
            "desc": " ".join([m.description()] + m.notes)})
    if skipped:
        notes.append(f"{skipped} camera mosaic(s) were left out (size limit "
                     "or could not be stitched).")
    return used


# -- SnapMaps ---------------------------------------------------------------------
def pack_cube(cube, energy, rebin=1, step=MAP_STEP):
    """A SnapMap's pixels for the page: counts as 16-bit steps of ``step`` (or
    coarser when the map is very bright), deflated. ``rebin`` sums that many
    neighbouring energy channels. Returns ``(entry, compressed bytes)``;
    needs numpy."""
    import numpy as np
    a = cube.array3d().astype(np.float64)
    e = np.asarray(energy, dtype=float)
    if rebin > 1:
        n = a.shape[2] // rebin * rebin
        a = a[:, :, :n].reshape(cube.ny, cube.nx, n // rebin,
                                rebin).sum(axis=3)
        e = e[:n].reshape(-1, rebin).mean(axis=1)
    q = max(step, float(a.max()) / 65535.0)
    z = zlib.compress(
        np.clip(np.rint(a / q), 0, 65535).astype("<u2").tobytes(), 6)
    return ({"nx": cube.nx, "ny": cube.ny, "x0": cube.x0, "dx": cube.dx,
             "y0": cube.y0, "dy": cube.dy, "n": int(a.shape[2]),
             "e": pack_axis(list(e)), "q": q,
             "z": base64.b64encode(z).decode("ascii")}, len(z))


def pack_maps(items, budget=MAP_BUDGET):
    """Pack ``items`` (``[(cube, energy)]``) within ``budget`` compressed bytes:
    at full energy resolution if that fits, else summing 2, then 4 channels,
    else leaving out the last maps. Returns ``(entries, rebin, n_left_out)``
    with ``entries`` aligned to the maps kept (a prefix of ``items``)."""
    for rebin in (1, 2, 4):
        packed = [pack_cube(c, e, rebin) for c, e in items]
        if sum(n for _e, n in packed) <= budget:
            return [e for e, _n in packed], rebin, 0
    kept, total = [], 0
    for entry, n in packed:
        if total + n > budget:
            break
        kept.append(entry)
        total += n
    return kept, 4, len(items) - len(kept)


def _map_entries(src, cam_ids, label_of, notes):
    """The page's SnapMap list; also sets ``reg["map"]`` on each map's
    spectrum so the tree can offer to open it."""
    if not src:
        return []
    try:
        import numpy  # noqa: F401
    except ImportError:
        notes.append("SnapMaps were left out: numpy is not installed.")
        return []
    packed, rebin, dropped = pack_maps(
        [(r.extra["cube"], d.energy) for _p, r, d, _reg in src],
        budget=MAP_BUDGET)
    if rebin > 1:
        notes.append(f"SnapMaps are stored with {rebin} energy channels summed "
                     f"into one (size limit).")
    if dropped:
        notes.append(f"{dropped} SnapMap(s) were left out (size limit).")
    out = []
    for (p, r, d, reg), entry in zip(src, packed):
        cube = r.extra["cube"]
        mid = f"m{len(out)}"
        entry.update(id=mid, region=reg["id"], sample=label_of(p, r.sample),
                     name=d.name, stage=None, cam=None)
        if cube.stage_x_mm is not None:
            entry["stage"] = [round(cube.stage_x_mm, 4),
                              round(cube.stage_y_mm, 4)]
            near = snapshot.nearest_image(
                [b for b in p.images if id(b) in cam_ids],
                cube.stage_x_mm, cube.stage_y_mm)
            if near is not None:
                cal = near.calib
                cx, cy = snapshot.stage_to_pixel(cal, cube.stage_x_mm,
                                                 cube.stage_y_mm)
                ux, uy = cal["um_per_px_x"], cal["um_per_px_y"]
                # the picture's edges in the map's own micrometres
                entry["cam"] = {"id": cam_ids[id(near)], "ext": [
                    round(v, 2) for v in (-cx * ux, (cal["width"] - cx) * ux,
                                          (cal["height"] - cy) * uy,
                                          -cy * uy)]}
        reg["map"] = mid
        out.append(entry)
    return out


# -- Kratos imaging maps ------------------------------------------------------------
def is_image_map(r) -> bool:
    """A region that is one single-energy image (a Kratos stigmatic map):
    a one-channel cube and no spectrum of its own."""
    cube = r.extra.get("cube")
    return cube is not None and cube.n_energy == 1 and not r.decodable


def _imaging_entries(src, notes, budget=None):
    """The page's image-map list. ``src`` is ``[(parser, shown region, file
    number)]`` of the maps in acquisition order per file. Counts are integers,
    so 16-bit steps of 1 keep them exact (a brighter map gets the coarser step
    ``pack_cube`` picks); maps beyond ``budget`` compressed bytes are left out
    and the notes say so."""
    if not src:
        return []
    budget = IMAGING_BUDGET if budget is None else budget
    try:
        import numpy  # noqa: F401
    except ImportError:
        notes.append("Image maps were left out: numpy is not installed.")
        return []
    out, total, dropped = [], 0, 0
    for p, r, fi in src:
        cube = r.extra["cube"]
        entry, n = pack_cube(cube, cube.energy, 1, step=1.0)
        if total + n > budget:
            dropped += 1
            continue
        total += n
        x = r.extra
        frame = kratosmap.Frame(
            r, cube, x.get("map_ke"),
            round(r.photon_energy - x["map_ke"], 4)
            if r.photon_energy and x.get("map_ke") is not None else None,
            x.get("stage_z_um"), kratosmap._when(r.date),
            x.get("position_name", ""))
        entry.update(
            id=f"i{len(out)}", name=r.name, sample=r.sample, file=fi,
            label=kratosmap.describe(frame), ke=x.get("map_ke"), be=frame.be,
            z_um=x.get("stage_z_um"),
            when=frame.when.isoformat() if frame.when else "",
            position=x.get("position_name", ""),
            stage=([round(cube.stage_x_mm, 4), round(cube.stage_y_mm, 4)]
                   if cube.stage_x_mm is not None else None),
            dwell=r.dwell, meta=_meta(p.region_metadata(r)))
        out.append(entry)
    if dropped:
        notes.append(f"{dropped} image map(s) were left out (size limit).")
    return out


# -- CasaXPS fits ------------------------------------------------------------------
def fit_notes(rows):
    """The caveats of a fit, as the app's plots state them."""
    out = []
    if any(r["approximate"] for r in rows):
        out.append("some line shapes (LA, LF, DS, A(), TLA, Voigt, Avantage, "
                   "a tail on GL / SGL, or one this program does not know) are "
                   "reconstructed, not drawn by the program that made the fit")
    out.extend(n for r in rows for n in r.get("shape_notes", ()))
    unknown = sorted({r["background"] for r in rows
                      if not r["background_known"]})
    if unknown:
        out.append(", ".join(unknown) + " background not reproduced, "
                   "components only")
    if not all(r["scale_known"] for r in rows):
        out.append("dwell time unknown, curves in counts/s")
    return out


def _round_curve(values):
    return None if values is None else [
        None if v is None else round_sig(v, FIT_DIGITS) for v in values]


def _fit_block(d, budget):
    """The CasaXPS fit of a (display) region for the page, or None: for every
    fit region its numbers (``quant.fit_rows``: RSF, area, limits, components
    with their positions) and the curves that draw it (background, envelope,
    components from the region's first point on, so ``y - env`` is the
    residual). ``budget`` is a one-item list counting the curve values left;
    curves that would not fit are left out and the table stays.

    ``rows`` is the reconstruction from the stored parameters. When a CasaXPS
    CSV import matched any fit region of ``d``, ``csv_rows`` is the same fit
    drawn and quantified from CasaXPS's own exported curves and the page
    switches between the two (``rows`` stays for a viewer that never looks)."""
    rows = quant.fit_rows(d, curves=True)
    if not rows:
        return None
    out, dropped = _page_rows(rows, budget)
    block = {"rows": out, "notes": fit_notes(rows), "dropped": dropped}
    if any(fr.csv_curves is not None for fr in d.fit.regions):
        alt = quant.fit_rows(d, curves=True, prefer_csv=True)
        # the page indexes a row by position (ticks, the fit box), so the two
        # lists must describe the same regions in the same order
        if [a["region"] for a in alt] == [a["region"] for a in rows]:
            alt_out, alt_dropped = _page_rows(alt, budget)
            block["csv_rows"] = alt_out
            block["csv_notes"] = fit_notes(alt)
            block["dropped"] = dropped or alt_dropped
    return block


def _page_rows(rows, budget):
    """``rows`` of ``quant.fit_rows(curves=True)`` as the page holds them
    (curves rounded and counted against ``budget``) and whether any curves
    had to be left out."""
    out, dropped = [], False
    for row in rows:
        cur = row.pop("curves", None)
        if cur:
            n = sum(len(c) for c in [cur["bg"], cur["env"]] + cur["comps"]
                    if c)
            if n > budget[0]:
                cur, dropped = None, True
            else:
                budget[0] -= n
                cur = {"i0": cur["i0"], "bg": _round_curve(cur["bg"]),
                       "env": _round_curve(cur["env"]),
                       "comps": [_round_curve(c) for c in cur["comps"]]}
        row["curve"] = cur
        for k in ("area", "area_t", "be_lo", "be_hi", "rms", "chi2_red",
                  "residual_sd", "photon_energy"):
            if row.get(k) is not None:
                row[k] = round_sig(row[k], 7)
        for c in row["components"]:
            c["be"] = round(c["be"], 4)
            for k in ("area_p", "ke", "tx"):
                if c.get(k) is not None:
                    c[k] = round_sig(c[k], 7)
        out.append(row)
    return out, dropped


def _tag_casa(entry, cq, label, notes):
    """Tag the fit rows of one page sample with CasaXPS's own percentages
    (``casamatch``): the survey rows from the survey file, every other row
    from the regions file. Both row sets of a region (``rows`` and
    ``csv_rows``) get the same tags. Returns True when any row was tagged;
    ``notes`` collects what the matching has to say."""
    hi, sv, tied = [], [], []
    for reg in entry["regions"]:
        fit = reg.get("fit")
        if not fit:
            continue
        for i, row in enumerate(fit["rows"]):
            alt = fit.get("csv_rows")
            tied.append((row, alt[i] if alt else None))
            (sv if row.get("source") == "survey" else hi).append(
                {"spectrum": reg["name"], "row": row})
    notes.extend(casamatch.tag_regions(hi, cq.regions, label))
    notes.extend(casamatch.tag_survey(sv, cq.survey))
    tagged = False
    for row, alt in tied:
        for k in ("casa_pct", "casa_rows", "casa_why"):
            if alt is not None and k in row:
                alt[k] = row[k]
        tagged = tagged or "casa_pct" in row or "casa_why" in row
    return tagged


# -- element identification ----------------------------------------------------------
def element_table(lines):
    """The line table for the page's candidate lookup (what ``xpslines`` uses):
    ``lines`` as ``[element, line, be, ke, rank]`` (one of be / ke is null;
    Auger lines give a kinetic energy), the elements that win close calls, and
    the defaults."""
    return {"lines": [[e["el"], e["line"], e.get("be"), e.get("ke"),
                       e.get("rank", 1)] for e in lines],
            "common": sorted(xpslines.COMMON),
            "bonus": xpslines.COMMON_BONUS,
            "rare": xpslines.RARE_SECONDARY_PENALTY,
            "reach": xpslines.REACH_MARGIN,
            "hv": xpslines.DEFAULT_HV}


def rsf_table(entries):
    """The RSF reference table for the page's own quantification fallback
    (what ``rsf.py``'s ``rsf_of``/``anode_for`` use): entries as ``[library,
    anode, line, rsf]`` -- the same shape ``element_table`` gives the line
    table in, so the page never needs its own copy of the curated numbers."""
    return [[e["library"], e["anode"], e["line"], e["rsf"]] for e in entries]


def auto_labels(d, lines):
    """Automatic element labels for a survey (a binding-energy spectrum wider
    than ``readers.base.SURVEY_SPAN``), as ``xpslines.auto_label`` gives them
    on the spectrum as shown; [] for anything else."""
    if (not lines or not d.photon_energy or not viewdata.is_binding(d)
            or not rbase.is_survey_span(d.energy)):
        return []
    found = xpslines.auto_label(d.energy, d.counts, lines, hv=d.photon_energy)
    return [{"be": round(be, 2), "label": label} for be, label in found]


# -- the payload --------------------------------------------------------------------
# A path from its root to the end of its name.  A folder's name may hold spaces:
# words are taken as one folder only when the path's own separator follows them
# (stopping at the first space left the rest of the path in the page).  A file
# name ends at a space.
_FOLDER = r"[^\\/:\"'<>|*?\s]+(?: +[^\\/:\"'<>|*?\s]+)*"
_PATH = re.compile(
    r"(?<![\w:/.])(?:"
    r"(?:[A-Za-z]:\\|\\\\[^\s\\/]+\\)(?:" + _FOLDER + r"\\)*"
    r"|(?:[A-Za-z]:/|/(?:Users|home|mnt|media|Volumes|tmp|var)/)"
    r"(?:" + _FOLDER + r"/)*"
    r")[^\s\"'<>|*?]*")


def scrub_paths(text):
    """``text`` with every absolute file path (``C:\\lab\\run\\a.vms``, a network
    share, ``/home/x/a.vms``) cut down to its file or folder name: a page that
    is sent to a customer must not tell them where the data lived."""
    def base(m):
        parts = re.split(r"[\\/]+", m.group(0).rstrip("\\/"))
        return parts[-1] if parts and parts[-1] else ""
    return _PATH.sub(base, text)


def _meta(md):
    """Non-empty metadata values as strings, order kept; paths cut to names."""
    return {k: scrub_paths(str(v)) for k, v in md.items()
            if str(v or "").strip()}


def build_payload(docs, display=None, details=None, methods_text="",
                  calibration="", figures=(), calib=None, generated=None,
                  cameras=True, snapmaps=True, lines=None, casa_quant=None,
                  rsf_entries=None, prefer_csv=True, quant_overrides=None,
                  ticked=None, fit_stats=None, panel_order=None,
                  repeat_groups=None):
    """The data of the browser as a JSON-able dict.

    ``figures`` is ``[{"name", "caption", "pages": [png bytes]}]``; ``calib``
    the holder calibration (or None). ``display(region)`` gives a region as
    exported (renamed, shifted). ``cameras`` / ``snapmaps`` switch the camera
    pictures and the SnapMap pixels off; anything left out or thinned to fit
    the size limits is said in ``build_notes``. ``lines`` is the element-line
    table (default: ``xpslines.load_lines()``); it feeds the page's peak
    identification and the automatic labels of surveys. ``casa_quant`` (a
    ``casaquant.CasaQuant``) gives a sample it names its own
    ``"casaxps"`` block (CasaXPS's own exported quantification -- see
    ``casaquant.py``); the page's Quantification tab shows that instead of
    the fit-derived breakdown for that sample, but the sample's regions and
    any embedded fit (curve overlay, CSV) are unaffected. ``rsf_entries``
    (default: ``rsf.load_rsf()``) is the RSF reference table the page's own
    quantification fallback offers (off by default, the same "nothing is
    guessed" stance ``quant.py`` takes on the desktop). A fit region with a
    complete CasaXPS CSV match (``casacsv.py``) carries both sets of rows, the
    reconstruction and one drawn and quantified from CasaXPS's own exported
    curves, and the page has a tick box between them (``fit_csv``, present only
    when some region has both); ``prefer_csv`` is whether that box starts
    ticked, and ``build_notes`` says how many regions have the exported curves.
    ``quant_overrides`` is the user's own choice of which fitted regions
    count, ``{resultspages.entry_key: bool}`` (the Quantification tab's
    ticks): the page starts its Quantification and Depth profile tabs with
    those rows ticked or unticked (``quant_include``, keyed by the page's
    own ``<spectrum id>:<fit row>``) instead of its defaults; the user can
    still change them there. A key naming no region here is ignored.
    ``ticked`` (a region predicate, the desktop tree's ticks) starts the
    Quantification tab with the fit rows of regions that are not ticked
    unticked (when anything is ticked at all), so the page counts what the
    report counts. A sample the CasaXPS quantification files name
    (``casa_quant``) has each fit row tagged with CasaXPS's own percentage
    (``casa_pct``, or ``casa_why`` when the file has none for that region: see
    ``casamatch``) and the page, which keeps a survey scan and the
    high-resolution regions as two totals, shares those out over the rows
    ticked there; ``casa_numbers`` in the payload is True when any row has one
    and the page offers "CasaXPS's own numbers" to turn them off."""
    details = details or {}
    element_lines = xpslines.load_lines() if lines is None else lines
    rsf_entries = rsf_lib.load_rsf() if rsf_entries is None else rsf_entries
    samples, files, notes = [], [], []
    map_src = []                     # (parser, region, shown region, its dict)
    image_src = []                   # (parser, shown image-map region, file number)
    n_regions = 0
    fit_budget, fit_dropped, fit_csv = [FIT_BUDGET], 0, 0
    hand, seen_keys = [], {}      # [(page region dict, fit row, tick)]
    sample_ref = {}      # resultspages.Sample.key -> page sample dict (repeat groups)
    label_map = {}                       # (id(parser), original sample) -> label
    casa_names = set(casa_quant.samples) if casa_quant else set()
    cq_of, casa_notes, casa_tagged = {}, [], []
    any_ticked = ticked is not None and any(
        ticked(r) for p in docs for r in p.regions)
    for fi, p in enumerate(docs):
        ann = getattr(p, "annotations", None)
        fid = getattr(p, "file_id", "")
        files.append({"name": os.path.basename(p.path or ""),
                      "format": p.format_name})
        order, by_sample = [], {}
        for pos, r in enumerate(p.regions):
            if snapmaps and is_image_map(r):
                image_src.append((p, display(r) if display else r, fi))
                continue
            if not (r.decodable and r.counts and r.energy):
                continue
            d = display(r) if display else r
            entry = by_sample.get(r.sample)
            if entry is None:
                note = ""
                if ann is not None:
                    note = ann.sample_notes.get(an.sample_key(fid, r.sample),
                                                "")
                entry = by_sample[r.sample] = {
                    "name": d.sample, "file": fi, "note": note,
                    "regions": []}
                order.append(r.sample)
                label_map[(id(p), r.sample)] = d.sample
                if casa_names:
                    label = (d.sample or r.sample
                            or os.path.basename((p.path or "").rstrip("\\/"))
                            or "sample")
                    cq = casa_quant.samples.get(
                        casaquant.strip_sample_prefix(label))
                    if cq is not None:
                        cq_of[id(entry)] = (cq, label)
                        entry["casaxps"] = {
                            "survey": list(cq.survey),
                            "regions": list(cq.regions),
                            "dparam": list(cq.dparam)}
            rnote, marks = "", []
            if ann is not None:
                rnote = ann.region_notes.get(
                    an.region_key(fid, r.sample, r.name), "")
                shift = ann.shift_for(fid, r.sample, r.name,
                                      r.calibration_shift)
                marks = [{"be": round(m["be"] + (0.0 if m.get("kin") else shift),
                                      3),
                          "label": str(m.get("label", "")),
                          **({"kin": True} if m.get("kin") else {}),
                          **({"src": "casa"} if m.get("src") == "casa"
                             else {})}
                         for m in ann.markers_for(fid, r.sample, r.name)]
            reg = {
                "name": d.name, "e": pack_axis(list(d.energy)),
                "y": pack_counts(list(d.counts)),
                "binding": bool(viewdata.is_binding(d)),
                "elabel": d.energy_label, "eunits": d.energy_units,
                "ylabel": d.count_label, "yunits": d.count_units,
                "hv": d.photon_energy,
                "level": d.etch_level, "etch": d.etch_time,
                "meta": _meta(p.region_metadata(r)), "note": rnote,
                "markers": marks,
            }
            if d.extra.get("tilt") is not None:     # an angle-resolved series
                reg["tilt"] = d.extra["tilt"]
            if d.is_iss:       # the page's ISS axis (kinetic, or the ratio E/E0)
                rec = d.extra.get("iss") or {}
                saved = ann.iss_for(fid) if ann is not None else {}
                e0 = (saved.get("e0") or d.extra.get("iss_e0")
                      or rec.get("e0_cal") or rec.get("e0"))
                reg["iss"] = {"e0": e0 or None,
                              "ion": saved.get("ion") or rec.get("ion"),
                              "theta": saved.get("theta") or rec.get("theta")}
            auto = auto_labels(d, element_lines)
            if auto:
                reg["auto"] = auto
            fit = (_fit_block(d, fit_budget)
                   if getattr(d, "fit", None) else None)
            if fit:
                reg["fit"] = fit
                sample_ref.setdefault(
                    f"{reportspec.doc_key(p)}/{r.sample}"
                    + ("#survey" if r.is_survey else ""), entry)
                if quant_overrides or any_ticked:
                    skey = (f"{reportspec.doc_key(p)}/{r.sample}"
                            + ("#survey" if r.is_survey else ""))
                    for ri, frow in enumerate(fit["rows"]):
                        base = (skey, d.etch_level, d.name, frow["region"])
                        occ = seen_keys[base] = seen_keys.get(base, -1) + 1
                        tick = (quant_overrides or {}).get(base + (occ,))
                        if tick is None and any_ticked and not ticked(r):
                            tick = False
                        if tick is not None:
                            hand.append((reg, ri, bool(tick)))
                fit_dropped += bool(fit.pop("dropped"))
                if "csv_rows" in fit:
                    fit_csv += sum(1 for fr in d.fit.regions
                                   if fr.csv_curves is not None)
            entry["regions"].append(reg)
            if snapmaps and r.extra.get("cube") is not None:
                map_src.append((p, r, d, reg))
            n_regions += 1
        for k in order:
            tied = cq_of.get(id(by_sample[k]))
            if tied is not None and _tag_casa(by_sample[k], *tied, casa_notes):
                casa_tagged.append(by_sample[k])
        samples += [by_sample[k] for k in order]
    if not n_regions and not image_src:
        raise ViewerError("There are no spectra or image maps with data to put "
                          "in the browser.")
    if fit_csv:
        notes.append(
            f"{fit_csv} fit region(s) have CasaXPS's own exported curves "
            "(CSV import). "
            + ("They are drawn and quantified from those curves; tick "
               "\"CasaXPS exported curves\" off to use the reconstruction "
               "from the stored parameters instead. "
               if prefer_csv else
               "They are drawn from the reconstruction of the stored "
               "parameters; tick \"CasaXPS exported curves\" to use the "
               "exported ones instead. ")
            + "Any other fit is always reconstructed.")
    if fit_dropped:
        notes.append(f"Fit curves were left out of {fit_dropped} "
                     f"spectr{'um' if fit_dropped == 1 else 'a'} to keep the "
                     "file small; their fit tables are still there.")
    casaxps_samples = [s.get("name") or "" for s in samples
                      if "casaxps" in s and s not in casa_tagged]
    if casaxps_samples:
        notes.append(
            "Quantification for "
            + (casaxps_samples[0] if len(casaxps_samples) == 1
               else f"{len(casaxps_samples)} samples")
            + " is CasaXPS's own exported result (Quant_survey.txt / "
              "Quant_regions.txt / Quant_Dparam.txt), not recomputed from "
              "an embedded fit.")
    if casa_tagged:
        names = [s.get("name") or "" for s in casa_tagged]
        notes.append(
            "Atomic percent for "
            + (names[0] if len(names) == 1 else f"{len(names)} samples")
            + " is CasaXPS's own (Quant_regions.txt for the high-resolution "
              "regions, Quant_survey.txt for the survey), shared out over the "
              "regions ticked in the Quantification tab; the survey and the "
              "regions are separate totals. Tick \"CasaXPS's own numbers\" "
              "off to recompute them from the fits.")
        notes.extend(dict.fromkeys(casa_notes))
    for i, s in enumerate(samples):
        s["id"] = f"s{i}"
        for j, r in enumerate(s["regions"]):
            r["id"] = f"s{i}r{j}"
    quant_include = {f"{reg['id']}:{ri}": tick for reg, ri, tick in hand}
    page_groups = []
    for name, g in (repeat_groups or {}).items():
        members = [sample_ref[k]["id"] + ("#survey" if k.endswith("#survey")
                                          else "")
                   for k in g.get("samples", []) if k in sample_ref]
        if members:
            page_groups.append({"name": name, "kind": g.get("kind"),
                                "members": members})

    figs = []
    for f in figures:
        pages = [data_uri("image/png", b) for b in f.get("pages", []) if b]
        if pages:
            figs.append({"name": f.get("name", ""),
                         "caption": f.get("caption", ""), "pages": pages})
    calib = holder.sanitise(calib) if calib else None
    label_of = lambda p, s: label_map.get((id(p), s), s)       # noqa: E731
    holders = _holder_views(docs, calib, label_of)
    cams, cam_ids = (_camera_views(docs, label_of, notes) if cameras
                     else ([], {}))
    maps = _map_entries(map_src, cam_ids, label_of, notes)
    imaging = _imaging_entries(image_src, notes)
    light, dark = themes.PALETTES["Light"], themes.PALETTES["Dark"]
    return {
        "v": FORMAT_VERSION,
        "generated": (generated or datetime.datetime.now()
                      ).replace(microsecond=0).isoformat(),
        "tool": appinfo.NAME,
        "details": {k: str(details.get(k, "") or "") for k in DETAIL_KEYS},
        "methods": methods_text or "", "calibration": calibration or "",
        "files": files, "samples": samples, "figures": figs,
        "holders": holders, "cameras": cams, "maps": maps,
        "imaging": imaging,
        **({"imaging_note": kratosmap.SCALE_NOTE} if imaging else {}),
        "elements": element_table(element_lines),
        "rsf": rsf_table(rsf_entries),
        "build_notes": notes,
        "palette": {"light": list(light["cycle"]), "dark": list(dark["cycle"]),
                    "bg": {"light": light["plot_bg"], "dark": dark["plot_bg"]}},
        **({"quant_include": quant_include} if quant_include else {}),
        **({"repeat_groups": page_groups} if page_groups else {}),
        **({"fit_csv": {"default": bool(prefer_csv)}} if fit_csv else {}),
        # the app's choice of fit-quality figures (RMS, chi2, Residual StDev)
        # at export; absent = the first two, as before the choice existed
        **({"fit_stats": list(fit_stats)}
           if fit_stats is not None and tuple(fit_stats) != ("rms", "chi2")
           else {}),
        **({"casa_numbers": True} if casa_tagged else {}),
        # the app's panel order as element names (the page groups by name)
        **({"panel_order": list(panel_order)} if panel_order else {}),
    }


# -- encoding and the page ---------------------------------------------------------------
def encode_payload(payload) -> str:
    """gzip + base64 of the JSON (what the page decodes)."""
    raw = json.dumps(payload, ensure_ascii=False,
                     separators=(",", ":")).encode("utf-8")
    return base64.b64encode(gzip.compress(raw, 9, mtime=0)).decode("ascii")


def decode_payload(text) -> dict:
    """Inverse of ``encode_payload`` (used by the tests)."""
    return json.loads(gzip.decompress(base64.b64decode(text)).decode("utf-8"))


def _read(name):
    path = os.path.join(VIEWER_DIR, name)
    try:
        with open(path, encoding="utf-8") as fh:
            return fh.read()
    except OSError:
        raise ViewerError(f"The viewer file {name} is missing "
                          f"(expected in {VIEWER_DIR}).")


def _script_safe(js):
    """JavaScript that cannot close the surrounding <script> element."""
    return js.replace("</script", "<\\/script")


def build_html(payload) -> str:
    """The complete page as text."""
    title = (payload.get("details", {}).get("title") or "").strip() \
        or "Experiment data browser"
    page = _read("template.html")
    for key, value in (("__TITLE__", html.escape(title)),
                       ("/*__CSS__*/", _read("viewer.css")),
                       ("/*__JS__*/", _script_safe(_read("viewer.js"))),
                       ("__DATA__", encode_payload(payload))):
        if key not in page:
            raise ViewerError(f"viewer/template.html lacks {key}.")
        page = page.replace(key, value, 1)
    return page


def write_html(path, payload) -> int:
    """Write the browser to ``path`` (atomically). Returns its size in bytes."""
    text = build_html(payload)
    data = text.encode("utf-8")
    folder = os.path.dirname(os.path.abspath(path))
    tmp = os.path.join(folder, f".{os.path.basename(path)}.tmp")
    try:
        with open(tmp, "wb") as fh:
            fh.write(data)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    return len(data)


def write_html_from_workbook(book_path, html_path) -> int:
    """Write the data browser of a saved workbook from the results stored in it
    (``workbook.read_cache``), without loading any instrument file. The saved
    figures, holder photo, camera pictures and SnapMaps are not part of those
    results, so the page lacks them (it says so). Raises ``ViewerError`` with
    the reason when the workbook has no usable stored results. Returns the
    size written."""
    import workbook
    payload, why = workbook.read_cache(book_path)
    if payload is None:
        raise ViewerError(f"{os.path.basename(book_path)}: {why}. Open it in "
                          "the app and save it again to store them.")
    if not isinstance(payload.get("samples"), list) or not payload["samples"]:
        raise ViewerError(f"{os.path.basename(book_path)}: the stored results "
                          "hold no spectra.")
    page = {k: v for k, v in payload.items()
            if k not in ("cache_version", "source_files")}
    page["build_notes"] = list(page.get("build_notes") or []) + [
        "This page was made from the results stored in the workbook. Saved "
        "figures, the holder photo, camera pictures and SnapMaps are not "
        "included."]
    return write_html(html_path, page)


def default_name(details) -> str:
    stem = re.sub(r"[^\w.\- ]+", "_",
                  (details or {}).get("title") or "experiment").strip()
    return (stem or "experiment") + " - data browser.html"
