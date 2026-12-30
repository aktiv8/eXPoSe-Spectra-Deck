'use strict';
/* eXPoSe SpectraDeck - offline data browser.
   No libraries, no network. The first half is pure logic (decoding, axes,
   ticks, normalising, grouping, CSV) and is unit-tested under Node; the
   second half builds the page and only runs where there is a document. */
(function (G) {
  var V = {};

  /* ------------------------------------------------------------ decoding */
  V.b64ToBytes = function (b64) {
    var s = atob(b64.replace(/\s+/g, '')), a = new Uint8Array(s.length);
    for (var i = 0; i < s.length; i++) a[i] = s.charCodeAt(i);
    return a;
  };
  V.decode = function (b64) {
    if (typeof DecompressionStream === 'undefined') {
      return Promise.reject(new Error('This browser has no DecompressionStream'));
    }
    var stream = new Blob([V.b64ToBytes(b64)]).stream()
      .pipeThrough(new DecompressionStream('gzip'));
    return new Response(stream).text().then(JSON.parse);
  };
  /* an energy axis is stored as {x0, dx, n} when regular, else as a list */
  V.axisValues = function (e) {
    if (Array.isArray(e)) return e;
    var out = new Array(e.n);
    for (var i = 0; i < e.n; i++) out[i] = e.x0 + e.dx * i;
    return out;
  };

  /* --------------------------------------------------------------- maths */
  V.niceFloor = function (x) {              /* down to 1, 2 or 5 x 10^n */
    if (!(x > 0) || !isFinite(x)) return 1;
    var e = Math.floor(Math.log10(x)), m = x / Math.pow(10, e);
    return (m >= 5 ? 5 : m >= 2 ? 2 : 1) * Math.pow(10, e);
  };
  V.niceStep = function (range, target) {   /* a round step, ~target ticks */
    var raw = range / Math.max(1, target), mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var m = raw / mag;
    return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * mag;
  };
  V.niceTicks = function (lo, hi, target) {
    if (!(hi > lo) || !isFinite(lo) || !isFinite(hi)) return [];
    var step = V.niceStep(hi - lo, target || 6), out = [];
    for (var k = Math.ceil(lo / step - 1e-9); k * step <= hi + step * 1e-9; k++) {
      out.push(+(k * step).toPrecision(12));
    }
    return out;
  };
  V.decimals = function (step) {
    if (!(step > 0)) return 0;
    return Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9)));
  };
  V.fmtY = function (v) {
    var a = Math.abs(v);
    if (a === 0) return '0';
    if (a >= 1e5 || a < 1e-2) return v.toExponential(1).replace('e+', 'e');
    if (a >= 100) return String(Math.round(v));
    return String(+v.toPrecision(3));
  };
  V.normFactor = function (y, mode) {
    var i, m, s;
    if (mode === 'max') {
      m = -Infinity;
      for (i = 0; i < y.length; i++) if (y[i] > m) m = y[i];
      return m ? m : 1;
    }
    if (mode === 'area') {
      s = 0;
      for (i = 0; i < y.length; i++) s += Math.abs(y[i]);
      s /= y.length;
      return s ? s : 1;
    }
    return 1;
  };
  /* "Range" normalisation (mirrors plots.range_ends / plots.norm_affine): the intensities at the
     two end points, at the energies rng = [a, b] (clamped to the data) or, with none chosen, the
     mean of the 3 outermost points at each end; the lower of the two is 0, the higher 1 */
  V.RANGE_AVG = 3;
  V.rangeEnds = function (x, y, rng) {
    var n = x.length;
    if (!n || !y.length) return null;
    if (rng) {
      var at = function (v) {
        var r = V.interp(x, y, v), lo = 0, hi = 0, i;
        if (r !== null) return r;
        for (i = 1; i < n; i++) { if (x[i] < x[lo]) lo = i; if (x[i] > x[hi]) hi = i; }
        return y[v < x[lo] ? lo : hi];
      };
      return [at(rng[0]), at(rng[1])];
    }
    var order = x.map(function (_v, i) { return i; }).sort(function (a, b) { return x[a] - x[b]; });
    var k = Math.min(V.RANGE_AVG, Math.max(1, Math.floor(n / 2)));
    var mean = function (idx) { return idx.reduce(function (s, i) { return s + y[i]; }, 0) / idx.length; };
    return [mean(order.slice(0, k)), mean(order.slice(n - k))];
  };
  /* {off, div}: a normalised value is (y - off) / div */
  V.normAffine = function (x, y, mode, rng) {
    if (mode === 'range') {
      var e = V.rangeEnds(x, y, rng);
      if (e && isFinite(e[0]) && isFinite(e[1])) {
        var lo = Math.min(e[0], e[1]), hi = Math.max(e[0], e[1]);
        if (hi > lo) return { off: lo, div: hi - lo };
      }
      return { off: 0, div: 1 };
    }
    return { off: 0, div: V.normFactor(y, mode) };
  };
  /* nudge label positions apart (order kept); positions are pixels, y down */
  V.dodge = function (ys, gap) {
    var order = ys.map(function (_v, i) { return i; })
      .sort(function (a, b) { return ys[a] - ys[b]; });
    var out = ys.slice();
    for (var k = 1; k < order.length; k++) {
      var a = order[k - 1], b = order[k];
      if (out[b] - out[a] < gap) out[b] = out[a] + gap;
    }
    return out;
  };
  V.interp = function (xs, ys, x) {        /* linear, either direction */
    var n = xs.length;
    if (!n) return null;
    var asc = xs[n - 1] >= xs[0], lo = 0, hi = n - 1;
    if ((asc && (x < xs[0] || x > xs[n - 1])) || (!asc && (x > xs[0] || x < xs[n - 1]))) return null;
    while (hi - lo > 1) {
      var mid = (lo + hi) >> 1;
      if ((xs[mid] <= x) === asc) lo = mid; else hi = mid;
    }
    var d = xs[hi] - xs[lo];
    return d === 0 ? ys[lo] : ys[lo] + (ys[hi] - ys[lo]) * (x - xs[lo]) / d;
  };

  /* -------------------------------------------------------------- colour */
  V.hexToRgb = function (h) {
    h = h.replace('#', '');
    return [0, 2, 4].map(function (i) { return parseInt(h.substr(i, 2), 16); });
  };
  V.rgbToHex = function (c) {
    return '#' + c.map(function (v) {
      v = Math.max(0, Math.min(255, Math.round(v)));
      return (v < 16 ? '0' : '') + v.toString(16);
    }).join('').toUpperCase();
  };
  V.mix = function (a, b, t) {
    var ra = V.hexToRgb(a), rb = V.hexToRgb(b);
    return V.rgbToHex(ra.map(function (x, i) { return x + (rb[i] - x) * t; }));
  };
  V.ramp = function (colour, n, background) {   /* one hue fading out */
    if (n <= 1) return [colour];
    var top = Math.min(0.62, 0.10 * (n - 1)), out = [];
    for (var i = 0; i < n; i++) out.push(V.mix(colour, background, top * i / (n - 1)));
    return out;
  };
  /* colours of one panel from each trace's slot: categorical, or a ramp of
     one hue when every trace shares a slot (the levels of a depth profile) */
  V.stackColours = function (slots, cycle, background) {
    var same = slots.length > 1 && slots.every(function (s) { return s === slots[0]; });
    if (same) return V.ramp(cycle[slots[0] % cycle.length], slots.length, background);
    return slots.map(function (s) { return cycle[s % cycle.length]; });
  };

  /* --------------------------------------------------------------- axes */
  /* panel grid: the number of columns ('auto' = as many as fit) and the shape of a panel (height / width,
     the same choices as the desktop's Shape box; 'auto' = the page's own heights) */
  V.PANEL_SHAPES = { auto: null, p23: 1.5, p34: 4 / 3, square: 1, l43: 0.75 };
  V.gridColumns = function (cols) {
    var n = parseInt(cols, 10);
    return n >= 1 && n <= 4 ? 'repeat(' + n + ', minmax(0, 1fr))' : '';
  };

  /* iss: 'kinetic' (the default) or 'ratio'. An ion scattering spectrum (reg.iss) is drawn as
     E / E0, scattered over beam energy, ascending, when asked and its beam energy is known;
     without it the kinetic axis is kept and ok is false. Every other spectrum is not affected. */
  V.energyAxis = function (reg, x, scale, iss) {
    var label = reg.elabel || 'Binding Energy', low = label.toLowerCase();
    var native = { x: x, invert: !!reg.binding, ok: true, units: reg.eunits || 'eV',
                   label: low.charAt(0).toUpperCase() + low.slice(1) };
    if (iss === 'ratio' && reg.iss && !reg.binding) {
      var e0 = reg.iss.e0;
      if (!e0) { native.ok = false; return native; }
      return { x: x.map(function (v) { return v / e0; }), invert: false, ok: true,
               units: 'E/E₀', label: 'Energy ratio', ratio: true, e0: e0 };
    }
    if (scale !== 'Kinetic') return native;
    if (reg.binding && reg.hv) {
      return { x: x.map(function (v) { return reg.hv - v; }), invert: false, ok: true,
               units: 'eV', label: 'Kinetic energy' };
    }
    if (!reg.binding) { native.invert = false; return native; }   /* native KE */
    native.ok = false;                                            /* no photon energy */
    return native;
  };
  /* where a peak marker sits on an axis from V.energyAxis. A kinetic marker (ion scattering)
     is a kinetic energy: on a ratio axis at KE / E0; markers stored as binding energies
     have no place on it */
  V.markerX = function (m, ax) {
    var fromHv = m.hv ? m.hv - m.be : null;
    if (ax.ratio) return m.kin ? m.be / ax.e0 : null;
    return m.kin ? (ax.invert ? fromHv : m.be) : (ax.invert ? m.be : fromHv);
  };
  /* the pieces of the read-out under the pointer at axis value v (ax from V.energyAxis, reg the
     first spectrum of the panel) */
  V.readoutParts = function (v, ax, reg) {
    if (ax.ratio) return ['E/E₀ ' + v.toFixed(4), 'KE ' + (v * ax.e0).toFixed(1) + ' eV'];
    var be = null, ke = null, parts = [];
    if (ax.label === 'Kinetic energy') { ke = v; be = reg.hv ? reg.hv - v : null; }
    else { be = v; ke = reg.hv && reg.binding ? reg.hv - v : null; }
    if (be !== null && reg.binding) parts.push('BE ' + be.toFixed(2) + ' eV');
    else if (ax.label !== 'Kinetic energy') parts.push(ax.label + ' ' + v.toFixed(2) + ' eV');
    if (ke !== null) parts.push('KE ' + ke.toFixed(2) + ' eV');
    return parts;
  };
  /* a zoom window kept inside the data span [dlo, dhi]: one as wide as the span (or wider)
     is the full view (null); otherwise it keeps its width and slides back in. A window
     that is not a number, or lies wholly outside the span (a zoom made on another axis),
     is dropped too */
  V.clampView = function (lo, hi, dlo, dhi) {
    if (!(isFinite(lo) && isFinite(hi) && hi > lo)) return null;
    var span = dhi - dlo, w = hi - lo;
    if (w >= span || hi <= dlo || lo >= dhi) return null;
    if (lo < dlo) return [dlo, dlo + w];
    if (hi > dhi) return [dhi - w, dhi];
    return [lo, hi];
  };
  /* zooming a camera picture of W x H pixels: a view is null (the whole picture) or
     {x: [lo, hi], y: [lo, hi]} in picture pixels. camZoom closes in by the factor f (< 1)
     about the picture point (cx, cy), or out (> 1), up to CAM_MAX_ZOOM times; camPan moves
     the window by (dx, dy). Both keep it inside the picture (V.clampView) and give null for
     the whole picture */
  V.CAM_MAX_ZOOM = 12;
  V.camFit = function (x, y, W, H) {
    var a = V.clampView(x[0], x[1], 0, W), b = V.clampView(y[0], y[1], 0, H);
    return a || b ? { x: a || [0, W], y: b || [0, H] } : null;
  };
  V.camZoom = function (view, W, H, f, cx, cy) {
    var x = view ? view.x : [0, W], y = view ? view.y : [0, H];
    var nx = [cx - (cx - x[0]) * f, cx + (x[1] - cx) * f], ny = [cy - (cy - y[0]) * f, cy + (y[1] - cy) * f];
    if (nx[1] - nx[0] < W / V.CAM_MAX_ZOOM) return view || null;
    return V.camFit(nx, ny, W, H);
  };
  V.camPan = function (view, W, H, dx, dy) {
    if (!view) return null;
    dx = Math.max(-view.x[0], Math.min(W - view.x[1], dx)); dy = Math.max(-view.y[0], Math.min(H - view.y[1], dy));
    return V.camFit([view.x[0] + dx, view.x[1] + dx], [view.y[0] + dy, view.y[1] + dy], W, H);
  };
  V.normName = function (n) { return String(n || '').replace(/\s+/g, ' ').trim().toLowerCase(); };
  /* spectra with the same element name share a panel; first appearance order */
  V.groupSpectra = function (specs) {
    var groups = [], by = {};
    specs.forEach(function (s) {
      var k = V.normName(s.name);
      if (!by[k]) { by[k] = { key: k, name: s.name, items: [] }; groups.push(by[k]); }
      by[k].items.push(s);
    });
    return groups;
  };
  /* panels in the user's order: keys in `order` first, the rest as they were (panelview.order_groups) */
  V.orderGroups = function (groups, order) {
    var rank = {}, n = 0;
    (order || []).forEach(function (k) { if (!(k in rank)) rank[k] = n++; });
    return groups.map(function (g, i) { return [g, i]; }).sort(function (a, b) {
      var ra = a[0].key in rank ? rank[a[0].key] : n, rb = b[0].key in rank ? rank[b[0].key] : n;
      return ra - rb || a[1] - b[1];
    }).map(function (p) { return p[0]; });
  };
  /* the shown keys with `key` moved first / earlier / later / last, or onto `target` (panelview.moved / moved_to) */
  V.moveKey = function (keys, key, how, target) {
    keys = keys.slice();
    var i = keys.indexOf(key);
    if (i < 0) return keys;
    keys.splice(i, 1);
    var j = how === 'first' ? 0 : how === 'earlier' ? Math.max(0, i - 1) : how === 'later' ? i + 1 :
      how === 'last' ? keys.length : keys.indexOf(target);
    if (j < 0) { keys.splice(i, 0, key); return keys; }
    keys.splice(Math.min(j, keys.length), 0, key);
    return keys;
  };
  V.traceLabel = function (s, multiFile) {
    var base;
    if (s.reg.level !== null && s.reg.level !== undefined) {
      base = 'L' + s.reg.level + (s.reg.etch !== null && s.reg.etch !== undefined ? ' (' + +s.reg.etch.toPrecision(6) + ' s)' : '');
    } else {
      base = s.sample.name || (multiFile ? s.fileName.replace(/\.[^.]*$/, '') : s.name);
    }
    return base.length <= 24 ? base : base.slice(0, 22) + '…';
  };

  /* ------------------------------------------------------------------ CSV */
  V.csvField = function (v) {
    var t = String(v);
    return /[",\r\n]/.test(t) ? '"' + t.replace(/"/g, '""') + '"' : t;
  };
  /* wide format: an energy and an intensity column per spectrum, as the
     desktop app's own CSV export */
  V.buildCsv = function (specs) {
    var cols = [], maxlen = 0;
    specs.forEach(function (s) {
      var pre = s.sample.name ? s.sample.name + ' ' : '';
      var tag = s.reg.level !== null && s.reg.level !== undefined ? ' L' + s.reg.level : '';
      cols.push([pre + s.name + tag + ' ' + (s.reg.elabel || 'Binding Energy') + ' (' + (s.reg.eunits || 'eV') + ')', s.x]);
      cols.push([pre + s.name + tag + ' ' + s.reg.ylabel + ' (' + s.reg.yunits + ')', s.y]);
      V.fitCsvColumns(s, pre).forEach(function (c) { cols.push(c); });
      maxlen = Math.max(maxlen, s.y.length);
    });
    var lines = [cols.map(function (c) { return V.csvField(c[0]); }).join(',')];
    for (var i = 0; i < maxlen; i++) {
      lines.push(cols.map(function (c) {
        var v = c[1][i];
        return i < c[1].length && v !== null && v !== undefined && v === v ? String(v) : '';
      }).join(','));
    }
    return lines.join('\r\n') + '\r\n';
  };

  /* ------------------------------------------------------------ CasaXPS fits */
  /* A fit arrives as rows (one per fit region: RSF, area, limits, components)
     and, per row, curves from the region's first point on (`i0`): background,
     envelope and one curve per component, in the spectrum's own counts. The
     numbers were worked out by the desktop app; the page only draws them. */
  V.FIT_LAYERS = ['components', 'envelope', 'background', 'residual', 'merge', 'stack'];
  V.FIT_STACK_MAX = 8;       /* fitted traces drawn on one stacked panel (the desktop's Fit stack cap) */
  V.curveFull = function (cur, curve, n) {      /* a curve on every point, null outside */
    if (!cur || !curve) return null;
    var out = new Array(n);
    for (var i = 0; i < n; i++) out[i] = null;
    for (var k = 0; k < curve.length && cur.i0 + k < n; k++) out[cur.i0 + k] = curve[k];
    return out;
  };
  /* A fit region that a CasaXPS CSV export matched carries two row sets: `rows` (the
     reconstruction from the stored parameters) and `csv_rows` (CasaXPS's own curves, with
     the area / RMS / chi-square worked out from them). V.fitSource.csv picks the set
     everywhere on the page, so the plots, tables, quantification and CSVs agree. */
  V.fitSource = { csv: false };
  V.fitRows = function (reg) {
    if (!reg || !reg.fit) return [];
    return V.fitSource.csv && reg.fit.csv_rows ? reg.fit.csv_rows : reg.fit.rows;
  };
  V.fitNotes = function (reg) {
    if (!reg || !reg.fit) return [];
    return (V.fitSource.csv && reg.fit.csv_rows ? reg.fit.csv_notes : reg.fit.notes) || [];
  };
  /* the states of the fits of several spectra, for ONE legend: one entry per
     swatch (palette slot) and name, so a component of the same colour and
     name in another trace is not listed again (mirrors the desktop's stack
     legend in plots.draw_stack) */
  V.fitStatesOf = function (regs, n) {
    var out = [], seen = {};
    regs.forEach(function (reg) {
      V.fitStates(reg, n).forEach(function (x) {
        var k = x.slot + '|' + x.name;
        if (!(k in seen)) { seen[k] = true; out.push(x); }
      });
    });
    return out;
  };
  /* the heading of a saved figure (mirrors reportspec.figure_title): a name
     that already is a figure label ("Figure 1b", "Fig. 2") is the user's own
     numbering and stands as typed, any other name follows the figure's place,
     no name gives "Figure N" */
  V.figureTitle = function (number, name, sep) {
    name = String(name == null ? '' : name).trim();
    if (!name) return 'Figure ' + number;
    if (/^fig(?:ure)?\.?\s*\d/i.test(name)) return name;
    return 'Figure ' + number + (sep === undefined ? ' – ' : sep) + name;
  };
  /* palette slot of each component of ONE fit region from its CasaXPS INDEX
     numbers, in order (mirrors casafit.colour_slots; stateless, so INDEX n is
     the same colour in every region and panel): INDEX >= 0 takes index % n,
     the k-th ungrouped component the k-th slot no INDEX group uses. */
  V.fitSlots = function (indexes, n) {
    var used = {}, free = [], out = [], k = 0, s;
    if (n < 1) return indexes.map(function () { return 0; });
    indexes.forEach(function (i) { if (i !== null && i !== undefined && i >= 0) used[i % n] = true; });
    for (s = 0; s < n; s++) if (!used[s]) free.push(s);
    if (!free.length) for (s = 0; s < n; s++) free.push(s);
    indexes.forEach(function (i) {
      if (i !== null && i !== undefined && i >= 0) out.push(i % n);
      else { out.push(free[k % free.length]); k++; }
    });
    return out;
  };
  /* the chemical states of a spectrum's fit in first-appearance order (what
     the app's legend shows), for a fit palette of n colours: components
     sharing an INDEX >= 0 are one state (per fit region); an ungrouped one is
     its own, whatever its name -- mirroring plots.draw_fit. Colour (slot) is
     the INDEX; turning it into a colour is the page's job. */
  V.stateKey = function (row, j) {
    var c = row.components[j];
    return String(row.region || '').toLowerCase() + '|' + (c.index !== null && c.index !== undefined && c.index >= 0 ? 'i' + c.index : 'c' + j);
  };
  V.fitStates = function (reg, n) {
    var out = [], seen = {};
    V.fitRows(reg).forEach(function (row) {
      var slots = V.fitSlots(row.components.map(function (c) { return c.index; }), n);
      row.components.forEach(function (c, j) {
        var key = V.stateKey(row, j);
        if (!(key in seen)) { seen[key] = out.length; out.push({ key: key, name: c.state, slot: slots[j] }); }
      });
    });
    return out;
  };
  /* a component's own drawn fill and line stop where it has fallen below this share of its
     own peak height (mirrors plots._COMPONENT_VISIBLE_FLOOR; the envelope is not touched) */
  V.COMPONENT_FLOOR = 0.01;
  V.clipFloor = function (values) {
    var peak = 0;
    values.forEach(function (v) { if (v !== null && v !== undefined && Math.abs(v) > peak) peak = Math.abs(v); });
    var floor = V.COMPONENT_FLOOR * peak;
    return values.map(function (v) { return v === null || v === undefined || Math.abs(v) < floor ? null : v; });
  };
  /* the x value where a component peaks (the first of equal maxima), null when it has no value */
  V.peakAt = function (xs, values) {
    var best = -1, bv = -1;
    values.forEach(function (v, i) { if (v !== null && v !== undefined && Math.abs(v) > bv) { bv = Math.abs(v); best = i; } });
    return best < 0 ? null : xs[best];
  };
  /* the legend text of each state (mirrors plots._fit_legend): states that share a name get
     the energy where each peaks, so the swatches can be matched to the curves; `peaks` is
     {state key: x} */
  V.legendLabels = function (states, peaks) {
    var count = {};
    states.forEach(function (s) { count[s.name] = (count[s.name] || 0) + 1; });
    return states.map(function (s) {
      var p = peaks ? peaks[s.key] : null;
      if (count[s.name] > 1 && p !== null && p !== undefined) return s.name.slice(0, 16) + ' (' + p.toFixed(1) + ')';
      return s.name.length > 22 ? s.name.slice(0, 21) + '\u2026' : s.name;
    });
  };
  /* what to draw for the components of one fit row: one entry per component
     or, with merge, one per CasaXPS INDEX group (INDEX >= 0), the members'
     curves summed into one outline (mirrors casafit.drawn_components; display
     only, the table and the exports keep every component). `comps` are the
     per-component curves (null: nothing to draw), `hidden(j)` says whether the
     user unticked component j (a hidden member is left out of the sum).
     Returns [{j: first member, members: [j...], values}] in order. */
  V.drawnCurves = function (components, comps, merge, hidden) {
    var out = [], at = {};
    comps.forEach(function (cv, j) {
      if (!cv || (hidden && hidden(j))) return;
      var c = components[j], ix = c ? c.index : null;
      var grouped = merge && ix !== null && ix !== undefined && ix >= 0;
      if (grouped && (ix in at)) {
        var e = out[at[ix]];
        e.members.push(j);
        e.values = e.values.map(function (a, k) { var b = cv[k]; return a === null ? b : b === null ? a : a + b; });
        return;
      }
      if (grouped) at[ix] = out.length;
      out.push({ j: j, members: [j], values: cv.slice() });
    });
    return out;
  };
  V.residual = function (y, env) {              /* data - envelope, null where there is no envelope */
    return y.map(function (v, i) { return env && env[i] !== null && env[i] !== undefined ? v - env[i] : null; });
  };
  /* ------------------------------------------------------- quantification */
  /* Atomic percent from CasaXPS's own areas and RSFs; mirrors quant.py (the
     tests compare both on the same rows). Rows of one sample (and one depth
     level) are normalised together. */
  V.QUANT_HEADER = ['Sample', 'Level', 'Spectrum', 'Region', 'Background', 'RSF', 'Area (counts/s.eV)',
                    'Area / RSF', 'at %', 'State', 'State at %', 'Note', 'Source', 'RSF Source'];
  /* The standard "workhorse" line for an element with a real, commonly-fitted
     choice between more than one core level (hand-copied from
     resultspages.py's own _PREFERRED_LINE -- see that module for why Pd/Ag
     are deliberately not here). */
  V.PREFERRED_LINE = { Pt: '4f', Au: '4f', Ir: '4f', Os: '4f', Re: '4f', W: '4f',
                       Ta: '4f', Hf: '4f', Hg: '4f', Tl: '4f', Pb: '4f', Bi: '4f' };
  /* JS port of resultspages.element_of: the element of a core-level name
     ("Ti 2p" -> "Ti"), else ''. */
  var ELEMENT_OF_RE = /^([A-Z][a-z]?)\s*\d+\s*[spdf]/;
  V.elementOf = function (region) {
    var m = ELEMENT_OF_RE.exec(String(region || '').trim());
    return m ? m[1] : '';
  };
  /* JS port of rsf.py's anode_for/rsf_of: AL_HV/MG_HV match rsf.py exactly. */
  V.AL_HV = 1486.6; V.MG_HV = 1253.6; V.LOW_HV = 1200; V.HIGH_HV = 1600;
  V.anodeFor = function (hv) {
    /* null outside LOW_HV..HIGH_HV: the table is Mg and Al only (HAXPES etc.) */
    if (hv && (hv < V.LOW_HV || hv > V.HIGH_HV)) return null;
    if (hv && Math.abs(hv - V.MG_HV) < Math.abs(hv - V.AL_HV)) return 'Mg';
    return 'Al';
  };
  V.rsfOf = function (line, table, library, hv) {
    var anode = V.anodeFor(hv);
    if (anode === null) return null;
    for (var i = 0; i < table.length; i++) {
      var e = table[i];
      if (e[0] === library && e[1] === anode && e[2] === line) return e[3];
    }
    return null;
  };
  /* JS port of imfp.py's imfp_nm/ke_power_factor (see that module's own
     docstring for the full provenance/caveats: a correctly-cited TPP-2M
     equation with fixed "average matrix" constants, never proven in
     KherveFitting's own quantification; KE^0.6 is Thermo Avantage's own
     convention, referenced not derived, in KherveFitting's source). Only
     ever multiplied onto the "scofield" table, never "kratos_f1s" or a
     file's own recorded RSF -- see V.quantNormalise. */
  var IMFP_N_V = 4.684, IMFP_RHO = 6.767, IMFP_MOLAR_MASS = 137.51, IMFP_E_GAP = 0;
  var IMFP_MIN_KE = 50, IMFP_MAX_KE = 2000, KE_POWER_EXPONENT = 0.6;
  V.imfpNm = function (ke) {
    if (!ke || ke < IMFP_MIN_KE || ke > IMFP_MAX_KE) return null;
    var eP = 28.8 * Math.sqrt(IMFP_N_V * IMFP_RHO / IMFP_MOLAR_MASS);
    var u = IMFP_N_V * IMFP_RHO / IMFP_MOLAR_MASS;
    var beta = -0.10 + 0.944 / Math.sqrt(eP * eP + IMFP_E_GAP * IMFP_E_GAP) + 0.069 * Math.pow(IMFP_RHO, 0.1);
    var gamma = 0.191 * Math.pow(IMFP_RHO, -0.5);
    var c = 1.97 - 0.91 * u, d = 53.4 - 20.8 * u;
    var imfpAngstrom = ke / (eP * eP * (beta * Math.log(gamma * ke) - c / ke + d / (ke * ke)));
    return imfpAngstrom / 10.0;
  };
  /* CasaXPS's own TPP2M escape-depth type (CasaXPS.exe, Ghidra 0x1403cc280):
     a fixed diamond-like matrix, no energy limits; mirrors imfp.casa_imfp_nm */
  V.imfpNmCasa = function (ke) {
    if (!ke || ke <= 0) return null;
    var u = 4.0 * 3.513 / 12.01, ep2 = 829.4 * u;
    var beta = -0.10 + 0.944 / Math.sqrt(ep2 + 5.4 * 5.4) + 0.069 * Math.pow(3.513, 0.1);
    var gamma = 0.191 * Math.pow(3.513, -0.5);
    var den = ep2 * (beta * Math.log(gamma * ke) - (1.97 - 0.91 * u) / ke + (53.4 - 20.8 * u) / (ke * ke));
    return den > 0 ? ke / den / 10.0 : null;
  };
  V.kePowerFactor = function (ke) {
    if (!ke || ke <= 0) return null;
    return Math.pow(ke, KE_POWER_EXPONENT);
  };
  /* Suggested defaults for one quantGroups() group's entries: a non-
     preferred line of an element whose preferred line is also (still)
     included gets `false` -- a *default* the user can still re-tick, unlike
     resultspages.py's own hard exclusion for the static report. `include`
     is only consulted to see which entries currently still count (so an
     already-excluded entry isn't treated as "the surviving line"); applying
     the result is the caller's job (renderFitQuant seeds q.include[key]
     only where the key is not already present, so a user's own explicit
     tick is never overridden). */
  V.preferredDefaults = function (entries, include, rsfTable, rsfLibrary) {
    var byElement = {}, idx = {};
    entries.forEach(function (e, i) {
      idx[e.key] = i;
      if (include[e.key] === false) return;
      var el = V.elementOf(e.row.region);
      if (el) { (byElement[el] = byElement[el] || {})[e.row.region] = e.key; }
    });
    /* sensitivities from the same RSF tiers as quantNormalise (resultspages._prefer_lines) */
    var trial = null;
    var seed = {};
    Object.keys(byElement).forEach(function (el) {
      var orbital = V.PREFERRED_LINE[el], regions = byElement[el];
      if (Object.keys(regions).length < 2) return;
      var winner = orbital ? el + ' ' + orbital : '';
      if (!(winner in regions)) {
        /* an element counts from one line only: the most sensitive one (a line without an RSF is out already) */
        if (!trial) {
          trial = V.quantNormalise(entries.map(function (e) { return e.row; }),
            entries.map(function (e) { return include[e.key] !== false; }), false, rsfTable, rsfLibrary);
        }
        var sens = {}, names = [];
        Object.keys(regions).forEach(function (name) {
          var i = idx[regions[name]], c = trial[i].corrected, a = entries[i].row.area;
          if (c && a && a > 0) { sens[name] = a / c; names.push(name); }
        });
        if (names.length < 2) return;
        names.sort();
        winner = names.reduce(function (best, n) { return sens[n] > sens[best] ? n : best; }, names[0]);
        regions = names.reduce(function (o, n) { o[n] = regions[n]; return o; }, {});
      }
      Object.keys(regions).forEach(function (name) {
        if (name !== winner) seed[regions[name]] = false;
      });
    });
    return seed;
  };
  /* the other lines of an entry's element (a different region name): ticking one line replaces the rest */
  V.siblings = function (entries, key) {
    var me = null;
    entries.forEach(function (e) { if (e.key === key) me = e; });
    if (!me) return [];
    var el = V.elementOf(me.row.region);
    if (!el) return [];
    return entries.filter(function (e) {
      return e.key !== key && V.elementOf(e.row.region) === el && e.row.region !== me.row.region;
    }).map(function (e) { return e.key; });
  };
  /* start a Quantification tick map from the app's own choice (payload.quant_include,
     {entry key: bool}); only booleans are taken. Seeded before the tab is first drawn,
     and preferredDefaults only fills keys that are absent, so it never overrides these */
  V.seedInclude = function (include, seed) {
    Object.keys(seed || {}).forEach(function (k) {
      if (typeof seed[k] === 'boolean') include[k] = seed[k];
    });
    return include;
  };
  /* the fit rows of these spectra grouped by sample and level, in order of appearance;
     an entry's key is stable, so a page can remember which rows are ticked */
  V.quantGroups = function (specs) {
    var groups = [], by = {};
    specs.forEach(function (s) {
      V.fitRows(s.reg).forEach(function (row, ri) {
        /* a survey scan is its own total, never pooled with the high-resolution regions */
        var lv = s.reg.level === undefined ? null : s.reg.level, sv = row.source === 'survey',
            k = s.sample.id + (sv ? '#survey' : '') + '|' + lv;
        if (!by[k]) {
          by[k] = { sample: (s.sample.name || '') + (sv ? ' (survey)' : ''), sid: s.sample.id + (sv ? '#survey' : ''),
                    kind: sv ? 'survey' : 'regions', level: lv, etch: s.reg.etch, entries: [] };
          groups.push(by[k]);
        }
        by[k].entries.push({ key: s.id + ':' + ri, spectrum: s.name, row: row, spec: s });
      });
    });
    return groups;
  };
  /* CasaXPS's own percentages (casa_pct / casa_why on a fit row, see casamatch.py) are used
     where the page carries them; V.quantSource.casa false recomputes everything from the fits */
  V.quantSource = { casa: true };
  V.rowHasCasa = function (row) {
    return V.quantSource.casa && (!!row.casa_why || (row.casa_pct !== undefined && row.casa_pct !== null));
  };
  /* Tiered exactly like quant.normalise: a row's own recorded RSF first;
     then each component's own RSF summed (area_i/rsf_i -- a KherveFitting
     fit can carry a different one per component, unlike CasaXPS's one RSF
     per whole region); then, only when rsfTable is given (off by default,
     the same "nothing is guessed" stance as the desktop), a reference-table
     lookup by the row's own region name and photon energy. */
  /* "scofield_tpp2m"/"scofield_ke06" are not real libraries in rsfTable --
     they reuse the "scofield" rows verbatim, then multiply by a kinetic-
     energy-dependent factor (see V.imfpNm/V.kePowerFactor above). */
  var IMFP_LIBRARIES = { scofield_tpp2m: 'scofield', scofield_tpp2m_casa: 'scofield', scofield_ke06: 'scofield' };
  /* every kinetic-energy term is relative to its value at C 1s, so that it shares a scale with a recorded
     factor, which has none (quant.MFP_REF_BE); null when it cannot be computed at either energy */
  V.MFP_REF_BE = 285.0;
  function relativeTerm(factor, ke, hv) {
    var refKe = (hv || 0) - V.MFP_REF_BE;
    var f = factor(ke), ref = refKe > 0 ? factor(refKe) : null;
    return f && ref ? f / ref : null;
  }
  /* mirrors quant.comp_term: area / (RSF x KE^ECSF), or / (RSF x TPP-2M path) for mfp 'tpp2m', of one component (Avantage's Area (N); area_p,
     the source's own area, wins over the drawn shape's area; no exponent = the plain ratio). With the
     photon energy the term is relative to C 1s, without it absolute */
  V.AVANTAGE_REF_KE = 1118.0;      /* imfp.AVANTAGE_REF_KE */
  /* the energy term a component carries of its own, as a function of kinetic energy (quant._term_factor) */
  function termFactor(c) {
    if (c.mfp === 'tpp2m') {                 /* ALTHERMO1: the TPP-2M mean free path (null outside its range) */
      return function (ke) {
        var lam = V.imfpNm(ke), ref = V.imfpNm(V.AVANTAGE_REF_KE);
        return lam && ref ? Math.pow(V.AVANTAGE_REF_KE, 0.6) * lam / ref : null;
      };
    }
    var e = c.ecsf || 0;
    return e && c.ke > 0 ? function (ke) { return Math.pow(ke, e); } : null;
  }
  /* Avantage's Area (N) of one region, or null unless every counted component has its own term (quant._area_n) */
  function areaN(comps) {
    var total = 0;
    for (var i = 0; i < comps.length; i++) {
      var v = V.compTerm(comps[i]);
      if (v === null) continue;
      var f = termFactor(comps[i]);
      if (!(f && f(comps[i].ke))) return null;
      total += v;
    }
    return total || null;
  }
  V.compTerm = function (c, hv) {
    if (!(c.rsf && c.rsf > 0)) return null;
    var area = c.area_p !== undefined && c.area_p !== null ? c.area_p : c.area;
    if (area === null || area === undefined) return null;
    if (c.tx > 0) area = area / c.tx;        /* Avantage's TXFN, divided out as well */
    var factor = termFactor(c);
    if (!factor) return area / c.rsf;
    var term = hv === null || hv === undefined ? factor(c.ke) : relativeTerm(factor, c.ke, hv);
    return term ? area / (c.rsf * term) : area / c.rsf;
  };
  V.quantNormalise = function (rows, include, transmission, rsfTable, rsfLibrary) {
    var absolute = [];
    var out = rows.map(function (row, i) {
      var area = transmission && row.area_t !== null && row.area_t !== undefined ? row.area_t : row.area;
      var res = { corrected: null, at: null, why: '', rsfSource: null, rsfAnode: null, rsfValue: null,
                 imfpNm: null, kePowerFactor: null, term: null, areaN: false };
      if (include && include[i] === false) { res.why = 'not included'; return res; }
      if (V.quantSource.casa && row.casa_why) { res.why = row.casa_why; return res; }   /* no CasaXPS number: never mixed */
      if (V.quantSource.casa && row.casa_pct !== undefined && row.casa_pct !== null) {
        if (row.casa_pct > 0) res.corrected = row.casa_pct; else res.why = 'no area';
        return res;
      }
      if (row.rsf && row.rsf > 0) {
        if (area === null || area === undefined || !(area > 0)) res.why = 'no area';
        else res.corrected = area / row.rsf;
        return res;
      }
      var compTotal = (row.components || []).reduce(function (a, c) {
        var t = V.compTerm(c, row.photon_energy);
        return a + (t === null ? 0 : t);
      }, 0);
      if (compTotal > 0) {
        res.corrected = compTotal; res.rsfSource = 'component'; absolute[i] = areaN(row.components);
        return res;
      }
      if (rsfTable && rsfTable.length) {
        var library = rsfLibrary || 'scofield';
        var baseLibrary = IMFP_LIBRARIES[library] || library;
        var value = V.rsfOf(row.region, rsfTable, baseLibrary, row.photon_energy);
        if (!value) res.why = 'no RSF';
        else if (area === null || area === undefined || !(area > 0)) res.why = 'no area';
        else {
          var source = baseLibrary;
          if (IMFP_LIBRARIES[library]) {
            var ke = (row.photon_energy !== null && row.photon_energy !== undefined
                     && row.be_lo !== null && row.be_lo !== undefined
                     && row.be_hi !== null && row.be_hi !== undefined)
              ? row.photon_energy - (row.be_lo + row.be_hi) / 2 : null;
            var factor = library === 'scofield_tpp2m' ? V.imfpNm
              : library === 'scofield_tpp2m_casa' ? V.imfpNmCasa : V.kePowerFactor;
            var term = relativeTerm(factor, ke, row.photon_energy);
            if (term) {
              value = value * term;
              source = library;
              res.term = term;
              if (library === 'scofield_tpp2m' || library === 'scofield_tpp2m_casa') res.imfpNm = factor(ke);
              else res.kePowerFactor = factor(ke);
            }
          }
          res.corrected = area / value; res.rsfSource = source;
          res.rsfAnode = V.anodeFor(row.photon_energy); res.rsfValue = value;
        }
        return res;
      }
      res.why = 'no RSF';
      return res;
    });
    var total = out.reduce(function (a, x) { return a + (x.corrected === null ? 0 : x.corrected); }, 0);
    out.forEach(function (x) { if (x.corrected !== null && total > 0) x.at = 100 * x.corrected / total; });
    showAreaN(out, absolute);
    return out;
  };
  V.RSF_LIBRARY_SHORT = { scofield: 'Scofield', kratos_f1s: 'Kratos F1s',
                          scofield_tpp2m: 'Scofield×TPP-2M', scofield_tpp2m_casa: 'Scofield×TPP-2M (CasaXPS)', scofield_ke06: 'Scofield×KE^0.6' };
  /* quant._show_area_n: Area (N) in the column when every counted region has one in proportion to the
     values the percentages came from; the percentages are already set */
  function showAreaN(out, absolute) {
    var ratios = [];
    for (var i = 0; i < out.length; i++) {
      if (out[i].corrected === null) continue;
      if (!absolute[i]) return;
      ratios.push(absolute[i] / out[i].corrected);
    }
    if (!ratios.every(function (r) { return Math.abs(r - ratios[0]) <= 1e-3 * ratios[0]; })) return;
    out.forEach(function (x, i) { if (x.corrected !== null) { x.corrected = absolute[i]; x.areaN = true; } });
  }
  function rsfSourceText(x) {
    if (!x.rsfSource) return '';
    if (x.rsfSource === 'component') return "components' own RSF" + (x.areaN ? ', Area (N)' : '');
    var label = V.RSF_LIBRARY_SHORT[x.rsfSource] || x.rsfSource;
    return label + ', ' + x.rsfAnode + ' Kα (' + sig6(x.rsfValue) + ')';
  }
  /* the chemical states of one row: each one's share of the positive component area */
  V.quantStates = function (row, at) {
    var groups = [], by = {}, comps = row.components || [];
    /* a region quantified from its components' own RSFs shares out by area / (RSF x energy term), as quant.states */
    var hv = row.photon_energy;
    var weighted = !(row.rsf && row.rsf > 0) && comps.length > 0 &&
      comps.every(function (c) { return V.compTerm(c, hv) !== null; });
    comps.forEach(function (c) {
      var g = by[c.gk];
      if (!g) { g = by[c.gk] = { name: c.state, area: 0 }; groups.push(g); }
      g.area += Math.max(0, weighted ? V.compTerm(c, hv) : (c.area || 0));
    });
    var tot = groups.reduce(function (a, g) { return a + g.area; }, 0);
    if (!(tot > 0)) return [];
    return groups.map(function (g) {
      return { name: g.name, frac: g.area / tot, at: at === null || at === undefined ? null : at * g.area / tot };
    });
  };
  function sig6(v) { return v === null || v === undefined || v !== v ? '' : String(+v.toPrecision(6)); }
  /* the table as rows of cells, one per region and one per chemical state under it;
     `inc` maps an entry's key to false when it is unticked */
  V.quantTable = function (groups, inc, transmission, rsfTable, rsfLibrary) {
    var rows = [V.QUANT_HEADER.slice()];
    groups.forEach(function (g) {
      var res = V.quantNormalise(g.entries.map(function (e) { return e.row; }),
        g.entries.map(function (e) { return !(inc && inc[e.key] === false); }), transmission,
        rsfTable, rsfLibrary);
      var lv = g.level === null || g.level === undefined ? '' : String(g.level);
      g.entries.forEach(function (e, i) {
        var row = e.row, x = res[i];
        var area = transmission && row.area_t !== null && row.area_t !== undefined ? row.area_t : row.area;
        rows.push([g.sample, lv, e.spectrum, row.region, row.background || '', sig6(row.rsf), sig6(area),
                   sig6(x.corrected), sig6(x.at), '', '', x.why, row.source || '', rsfSourceText(x)]);
        if (x.at !== null) {
          V.quantStates(row, x.at).forEach(function (st) {
            rows.push([g.sample, lv, e.spectrum, row.region, '', '', '', '', '', st.name, sig6(st.at), '', '', '']);
          });
        }
      });
    });
    return rows;
  };
  V.quantCsv = function (groups, inc, transmission, rsfTable, rsfLibrary) {
    return V.quantTable(groups, inc, transmission, rsfTable, rsfLibrary).map(function (r) {
      return r.map(V.csvField).join(',');
    }).join('\r\n') + '\r\n';
  };

  /* ------------------------------------------------------- repeat groups */
  /* mirrors repeats.py: the mean, sample sd (n - 1) and n of the atomic percent of each
     region and chemical state over samples that repeat one another. A group is the app's
     statement (payload.repeat_groups: {name, kind, members: [page sample ids]}); the values are
     each member's own composition as this page counts it, so the ticks apply. */
  V.REPEAT_KINDS = { locations: 'different locations on the sample',
                     repeats: 'repeat measurements of one spot',
                     samples: 'separate pieces of one material' };
  V.REPEAT_HEADER = ['Group', 'Kind', 'Region', 'State', 'at % mean', 'at % sd (n-1)', 'n', 'Individual values'];
  V.REPEAT_MAX_MEMBERS = 6;
  V.repStats = function (values) {
    var v = values.filter(function (x) { return x !== null && x !== undefined && isFinite(x); });
    var n = v.length;
    if (!n) return { mean: null, sd: null, n: 0 };
    var mean = v.reduce(function (a, b) { return a + b; }, 0) / n;
    if (n < 2) return { mean: mean, sd: null, n: n };
    var ss = v.reduce(function (a, b) { return a + (b - mean) * (b - mean); }, 0);
    return { mean: mean, sd: Math.sqrt(ss / (n - 1)), n: n };
  };
  /* column heads for the members: each label without the words every label has
     (repeats.short_labels) */
  V.repShortLabels = function (labels, limit) {
    limit = limit || 26;
    var words = labels.map(function (l) { return l.split(/\s+/).filter(function (w) { return w !== ''; }); });
    var common = {};
    if (words.length) words[0].forEach(function (w) { common[w] = true; });
    words.slice(1).forEach(function (ws) {
      var has = {}; ws.forEach(function (w) { has[w] = true; });
      Object.keys(common).forEach(function (w) { if (!has[w]) delete common[w]; });
    });
    return labels.map(function (lab, i) {
      var ws = words[i];
      var kept = ws.filter(function (w) { return !common[w]; });
      var t = labels.length > 1 ? kept.join(' ').replace(/^[ \-–—,]+|[ \-–—,]+$/g, '') : lab;
      if (!t) t = ws.length ? ws[ws.length - 1] : lab;
      return t.length <= limit ? t : t.slice(0, limit - 1) + '…';
    });
  };
  /* [[region, state, at %], ...] of one one-level sample in table order: each region that
     counts, then its states (repeats.member_values) */
  V.repMemberValues = function (g, include, transmission, rsfTable, rsfLibrary) {
    var res = V.quantNormalise(g.entries.map(function (e) { return e.row; }),
      g.entries.map(function (e) { return !(include && include[e.key] === false); }), transmission, rsfTable, rsfLibrary);
    var out = [], seen = {};
    g.entries.forEach(function (e, i) {
      var x = res[i], name = e.row.region;
      if (x.at === null || x.at === undefined || seen[name]) return;
      seen[name] = true;
      out.push([name, '', x.at]);
      V.quantStates(e.row, x.at).forEach(function (st) { out.push([name, st.name, st.at]); });
    });
    return out;
  };
  /* the groups of `specs` ([{name, kind, members}]) over the page's quantGroups(); a group
     is {name, kind, kindText, members: [labels], rows: [{region, state, mean, sd, n, of,
     values: [[label, at %]]}], notes} (repeats.compute) */
  V.repCompute = function (all, specs, include, transmission, rsfTable, rsfLibrary) {
    return (specs || []).map(function (sp) {
      var grp = { name: sp.name, kind: V.REPEAT_KINDS[sp.kind] ? sp.kind : 'locations', members: [], rows: [], notes: [] };
      grp.kindText = V.REPEAT_KINDS[grp.kind];
      var cols = [];
      (sp.members || []).forEach(function (sid) {
        var gs = all.filter(function (g) { return g.sid === sid; });
        if (!gs.length) { grp.notes.push('A sample of this group is not among the quantified samples.'); return; }
        if (gs.length > 1) { grp.notes.push(gs[0].sample + ': a depth profile is not a repeat; left out.'); return; }
        var vals = V.repMemberValues(gs[0], include, transmission, rsfTable, rsfLibrary);
        if (vals.length) { cols.push([gs[0].sample, vals]); grp.members.push(gs[0].sample); }
        else grp.notes.push(gs[0].sample + ': nothing quantified; left out.');
      });
      var order = [], per = {};
      cols.forEach(function (c) {
        c[1].forEach(function (v) {
          var k = v[0] + '\u0000' + v[1];
          if (!per[k]) { per[k] = { region: v[0], state: v[1], values: [] }; order.push(k); }
          per[k].values.push([c[0], v[2]]);
        });
      });
      var names = {};
      order.forEach(function (k) {
        var p = per[k];
        if (p.state) { names[p.region] = names[p.region] || {}; names[p.region][p.state] = true; }
      });
      /* a region with one state in every member says it already: no rows */
      order.filter(function (k) { return !per[k].state || Object.keys(names[per[k].region]).length > 1; }).forEach(function (k) {
        var p = per[k], st = V.repStats(p.values.map(function (v) { return v[1]; }));
        grp.rows.push({ region: p.region, state: p.state, mean: st.mean, sd: st.sd, n: st.n, of: cols.length, values: p.values });
      });
      if (cols.length > 0 && cols.length < 2) grp.notes.push('Only one member: there is no spread to report.');
      return grp;
    });
  };
  /* the groups a report shows: two or more members and something to say */
  V.repShown = function (groups) {
    return groups.filter(function (g) { return g.members.length >= 2 && g.rows.length; });
  };
  /* (header, rows) of one group for display (repeats.table): a column per member up to
     maxMembers, none beyond; each row is {kind, cells, partial} */
  V.repTable = function (group, maxMembers) {
    var heads = V.repShortLabels(group.members), wide = group.members.length <= maxMembers;
    var header = ['Region', 'State', 'Mean at %', 'SD (n-1)', 'n'].concat(wide ? heads : []);
    var rows = group.rows.map(function (r) {
      var by = {};
      r.values.forEach(function (v) { by[v[0]] = v[1]; });
      var cells = [(r.state ? '    ' : '') + r.region, r.state, r.mean.toFixed(2), r.sd === null ? '–' : r.sd.toFixed(2), String(r.n)];
      if (wide) group.members.forEach(function (m) { cells.push(by[m] !== undefined ? by[m].toFixed(2) : '–'); });
      return { kind: r.state ? 'state' : 'region', cells: cells, partial: r.n < r.of };
    });
    return { header: header, rows: rows };
  };
  /* XPSView's repeat-group CSV (repeats.csv_rows) */
  V.repCsv = function (groups) {
    var rows = [V.REPEAT_HEADER.slice()];
    groups.forEach(function (g) {
      g.rows.forEach(function (r) {
        rows.push([g.name, g.kindText, r.region, r.state, r.mean === null ? '' : r.mean.toFixed(3),
                   r.sd === null ? '' : r.sd.toFixed(3), String(r.n),
                   r.values.map(function (v) { return v[0] + '=' + v[1].toFixed(3); }).join('; ')]);
      });
    });
    return rows.map(function (r) { return r.map(V.csvField).join(','); }).join('\r\n') + '\r\n';
  };

  /* CasaXPS's own exported quantification (Quant_survey.txt etc., see
     casaquant.py): a sample it names carries its own `casaxps` block,
     preferred over the fit-derived table above for that sample. The three
     tables are independent flat lists, not nested one inside another (a
     real Quant_regions.txt can list components with no matching element in
     the same folder's Quant_survey.txt) -- shown exactly as CasaXPS wrote
     them, nothing recomputed. */
  V.casaxpsSurveyRows = function (cq) {
    return [['Element', '%Conc']].concat((cq.survey || []).map(function (r) {
      return [r.element, r.pct === null || r.pct === undefined ? '' : r.pct];
    }));
  };
  V.casaxpsRegionsRows = function (cq) {
    return [['Name', 'Position (eV)', '%At Conc']].concat((cq.regions || []).map(function (r) {
      return [r.name, r.position === null || r.position === undefined ? '' : r.position,
              r.at_pct === null || r.at_pct === undefined ? '' : r.at_pct];
    }));
  };
  V.casaxpsDparamRows = function (cq) {
    return [['Name', 'FWHM (eV)']].concat((cq.dparam || []).map(function (r) {
      return [r.name, r.fwhm === null || r.fwhm === undefined ? '' : r.fwhm];
    }));
  };
  V.casaxpsCsv = function (rows) {
    return rows.map(function (r) { return r.map(V.csvField).join(','); }).join('\r\n') + '\r\n';
  };

  /* ------------------------------------------------- element identification */
  /* mirrors xpslines.py: `el` is the payload's element table ({lines: [element, line,
     be, ke, rank], common, bonus, hv}); an Auger line has a kinetic energy, so its
     binding energy follows the photon energy */
  V.lineBe = function (line, hv, defaultHv) {
    return line[2] !== null && line[2] !== undefined ? line[2] : (hv || defaultHv) - line[3];
  };
  V.lineLabel = function (line) { return line[0] + ' ' + line[1]; };
  /* a spin-orbit component (2p3/2, 3d5/2, 4f7/2) splits into its orbital and j;
     anything else (1s, 3p, an Auger line) is its own base */
  V.splitLine = function (line) {
    var m = /^(\d[spdf])(\d\/2)$/.exec(line || '');
    return m ? [m[1], m[2]] : [line, ''];
  };
  /* "Ti 2p3/2" and "Ti 2p" both mean the doublet "Ti 2p" (xpslines.base_label) */
  V.baseLabel = function (label) {
    var s = String(label), k = s.lastIndexOf(' ');
    return k < 0 ? s : s.slice(0, k) + ' ' + V.splitLine(s.slice(k + 1))[0];
  };
  /* a photoelectron line the photon energy cannot excite is not offered
     (xpslines.reachable); Auger lines follow hv through their kinetic energy */
  V.reachable = function (line, hv, el) {
    if (line[2] === null || line[2] === undefined) return true;
    return line[2] < (hv || el.hv) - (el.reach === undefined ? 5 : el.reach);
  };
  /* the lines within `win` eV of a binding energy, most plausible first: nearest, a
     secondary line (rank > 1) needs to be about 0.8 eV closer per rank step, common
     elements get a head start and a rare element's secondary line pays el.rare. Unless
     `split`, the two components of a spin-orbit pair are one candidate named by the
     pair ("Ti 2p"): the nearest component gives the distance, the pair ranks as its
     stronger component (mirrors xpslines.candidates / _merge_doublets) */
  V.candidates = function (be, win, el, hv, split) {
    var found = [], best = {};
    el.lines.forEach(function (line) {
      if (line[2] === null || line[2] === undefined) return;
      var k = line[0] + '|' + V.splitLine(line[1])[0], r = line[4] === null || line[4] === undefined ? 1 : line[4];
      best[k] = best[k] === undefined ? r : Math.min(best[k], r);
    });
    el.lines.forEach(function (line, i) {
      if (!V.reachable(line, hv, el)) return;
      var lb = V.lineBe(line, hv, el.hv), d = lb - be;
      if (Math.abs(d) > win) return;
      found.push({ d: d, be: lb, line: line, label: V.lineLabel(line), i: i,
                   rank: line[4] === null || line[4] === undefined ? 1 : line[4] });
    });
    var out = found;
    if (!split) {
      var nearest = {};
      found.forEach(function (x, n) {
        if (x.line[2] === null || x.line[2] === undefined) return;
        var k = x.line[0] + '|' + V.splitLine(x.line[1])[0];
        if (nearest[k] === undefined || Math.abs(x.d) < Math.abs(found[nearest[k]].d)) nearest[k] = n;
      });
      out = [];
      found.forEach(function (x, n) {
        if (x.line[2] !== null && x.line[2] !== undefined) {
          var base = V.splitLine(x.line[1])[0], k = x.line[0] + '|' + base;
          if (nearest[k] !== n) return;
          x.rank = best[k];
          if (base !== x.line[1]) { x.component = x.line[1]; x.label = x.line[0] + ' ' + base; }
        }
        out.push(x);
      });
    }
    out.forEach(function (x) {
      var isCommon = el.common.indexOf(x.line[0]) >= 0;
      var key = Math.abs(x.d) + 0.8 * (x.rank - 1);
      if (isCommon && x.rank === 1) key -= el.bonus;
      else if (!isCommon && x.rank > 1) key += el.rare || 0;
      x.key = key;
    });
    out.sort(function (a, b) { return a.key - b.key || a.i - b.i; });
    return out;
  };
  /* other candidate lines near `be` besides the primary match `exclude`
     (its label; a spin-orbit pair counts as one): mirrors xpslines.nearby_lines
     exactly. Up to `maxExtra` other photoelectron lines (nearest first) when
     `secondary` is set, and every Auger line in the window when `auger` is set. */
  V.nearbyLines = function (be, win, el, hv, exclude, secondary, auger, maxExtra, split) {
    maxExtra = maxExtra === undefined ? 2 : maxExtra;
    var skip = exclude ? V.baseLabel(exclude) : null;
    var extraSecondary = [], extraAuger = [];
    V.candidates(be, win, el, hv, split).forEach(function (c) {
      if (skip !== null && V.baseLabel(c.label) === skip) return;
      var isAuger = c.line[2] === null || c.line[2] === undefined;
      if (isAuger) {
        if (auger) extraAuger.push({ be: c.be, label: c.label, tier: 'auger' });
      } else if (secondary) {
        extraSecondary.push({ be: c.be, label: c.label, tier: 'secondary' });
      }
    });
    return extraSecondary.slice(0, maxExtra).concat(extraAuger);
  };

  /* ------------------------------------------------------------ ZIP download */
  /* a small store-only ZIP writer (no compression, UTF-8 names), so the page can hand
     over everything at once without a library; tests read the result back with
     Python's zipfile */
  var crcTable = null;
  V.crc32 = function (bytes) {
    if (!crcTable) {
      crcTable = new Uint32Array(256);
      for (var n = 0; n < 256; n++) {
        var c = n;
        for (var k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1;
        crcTable[n] = c >>> 0;
      }
    }
    var crc = 0xFFFFFFFF;
    for (var i = 0; i < bytes.length; i++) crc = crcTable[(crc ^ bytes[i]) & 0xFF] ^ (crc >>> 8);
    return (crc ^ 0xFFFFFFFF) >>> 0;
  };
  V.utf8 = function (s) { return new TextEncoder().encode(s); };
  /* files: [{name, data: string | Uint8Array}] -> Uint8Array of the archive */
  V.zip = function (files, when) {
    var d = when instanceof Date && !isNaN(when) ? when : new Date(2000, 0, 1);
    var dosTime = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1);
    var dosDate = (Math.max(0, d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate();
    var parts = [], central = [], offset = 0;
    var u16 = function (v) { return [v & 255, (v >>> 8) & 255]; };
    var u32 = function (v) { return [v & 255, (v >>> 8) & 255, (v >>> 16) & 255, (v >>> 24) & 255]; };
    files.forEach(function (f) {
      var name = V.utf8(f.name), data = typeof f.data === 'string' ? V.utf8(f.data) : f.data, crc = V.crc32(data);
      var common = [].concat(u16(20), u16(0x0800), u16(0), u16(dosTime), u16(dosDate), u32(crc), u32(data.length), u32(data.length), u16(name.length), u16(0));
      parts.push(new Uint8Array([0x50, 0x4B, 3, 4].concat(common)), name, data);
      central.push(new Uint8Array([0x50, 0x4B, 1, 2].concat(u16(20), common, u16(0), u16(0), u16(0), u32(0), u32(offset))), name);
      offset += 30 + name.length + data.length;
    });
    var cdSize = central.reduce(function (a, p) { return a + p.length; }, 0);
    var end = new Uint8Array([0x50, 0x4B, 5, 6].concat(u16(0), u16(0), u16(files.length), u16(files.length), u32(cdSize), u32(offset), u16(0)));
    var all = parts.concat(central, [end]), total = all.reduce(function (a, p) { return a + p.length; }, 0);
    var out = new Uint8Array(total), at = 0;
    all.forEach(function (p) { out.set(p, at); at += p.length; });
    return out;
  };
  /* a name safe as a file or folder name on any system */
  V.safeName = function (s) {
    var t = String(s === null || s === undefined ? '' : s).replace(/[^\w.\-() +,]+/g, '_').replace(/\s+/g, ' ').replace(/^[.\s]+|[.\s]+$/g, '');
    return (t.slice(0, 80) || 'unnamed');
  };
  /* everything the page can hand over as files, ready for V.zip: a README, the text
     notes, one CSV per spectrum name of each sample (all its depth levels side by side)
     and the quantification table when there are fits */
  V.bundleFiles = function (data, specs, opts) {
    opts = opts || {};
    var files = [], used = {};
    var uniq = function (path) {
      var base = path.replace(/\.csv$/, ''), n = 1, p = path;
      while (used[p.toLowerCase()]) { n++; p = base + ' (' + n + ').csv'; }
      used[p.toLowerCase()] = true;
      return p;
    };
    var csvs = [], by = {}, order = [];
    specs.forEach(function (s) {
      var k = s.sample.index + '|' + V.normName(s.name);
      if (!by[k]) { by[k] = { sample: s.sample, name: s.name, items: [] }; order.push(k); }
      by[k].items.push(s);
    });
    order.forEach(function (k) {
      var g = by[k];
      csvs.push({ name: uniq('csv/' + V.safeName(g.sample.name || 'sample') + '/' + V.safeName(g.name) + '.csv'),
                  data: '﻿' + V.buildCsv(g.items) });
    });
    var groups = V.quantGroups(specs);
    if (groups.length) files.push({ name: 'quantification.csv', data: '﻿' + V.quantCsv(groups, null, false) });
    var repGroups = V.repShown(V.repCompute(groups, data.repeat_groups, opts.include, opts.transmission,
                                            opts.rsfTable, opts.rsfLibrary));
    if (repGroups.length) files.push({ name: 'quantification_repeat_groups.csv', data: '﻿' + V.repCsv(repGroups) });
    var casaxpsFiles = [];
    (data.samples || []).forEach(function (sm) {
      if (!sm.casaxps) return;
      var base = V.safeName(sm.name || 'sample');
      [['survey', V.casaxpsSurveyRows(sm.casaxps)],
       ['regions', V.casaxpsRegionsRows(sm.casaxps)],
       ['dparam', V.casaxpsDparamRows(sm.casaxps)]].forEach(function (t) {
        if (t[1].length > 1) {
          casaxpsFiles.push({ name: 'casaxps/' + base + '_' + t[0] + '.csv',
                             data: '﻿' + V.casaxpsCsv(t[1]) });
        }
      });
    });
    files = files.concat(casaxpsFiles);
    if ((data.methods || '').trim()) files.push({ name: 'methods.txt', data: data.methods.trim() + '\n' });
    if ((data.calibration || '').trim()) files.push({ name: 'calibration.txt', data: data.calibration.trim() + '\n' });
    var d = data.details || {};
    if ((d.summary || '').trim()) files.push({ name: 'summary.txt', data: d.summary.trim() + '\n' });
    files.unshift({ name: 'README.txt', data: V.readme(data, specs, csvs.length, groups.length > 0,
                                                        casaxpsFiles.length > 0,
                                                        files.map(function (f) { return f.name; })) });
    return files.concat(csvs);
  };
  V.readme = function (data, specs, nCsv, hasQuant, hasCasaxps, others) {
    var d = data.details || {}, L = [];
    L.push(d.title || 'Experiment data');
    L.push([d.customer, d.reference, d.operator, d.date].filter(Boolean).join('  ·  '));
    L.push('Made with ' + data.tool + ' on ' + String(data.generated).replace('T', ' ') + '.');
    L.push('');
    L.push('What is in this folder');
    L.push('  csv/                 ' + nCsv + ' CSV file' + (nCsv === 1 ? '' : 's') + ': one per sample and spectrum name, energy and intensity');
    L.push('                       columns for every spectrum (every depth level side by side), plus the');
    L.push('                       fitted curves where a CasaXPS fit was read. The units are in each header.');
    if (hasQuant) L.push('  quantification.csv   atomic % from the fitted regions (area / RSF, CasaXPS numbers), per sample and level.');
    if (others.indexOf('quantification_repeat_groups.csv') >= 0) L.push('  quantification_repeat_groups.csv   mean, standard deviation (n - 1) and n of the atomic % over each repeat group.');
    if (hasCasaxps) L.push('  casaxps/              CasaXPS\'s own exported quantification for the samples it covers (Quant_survey.txt etc.), not recomputed.');
    if (others.indexOf('methods.txt') >= 0) L.push('  methods.txt          the experimental methods text.');
    if (others.indexOf('calibration.txt') >= 0) L.push('  calibration.txt      how the binding-energy axis was calibrated.');
    if (others.indexOf('summary.txt') >= 0) L.push('  summary.txt          the summary written for this experiment.');
    L.push('');
    L.push(specs.length + ' spectra from ' + data.samples.length + ' sample' + (data.samples.length === 1 ? '' : 's') + ', from these source files:');
    (data.files || []).forEach(function (f) { L.push('  ' + f.name + (f.format ? ' (' + f.format + ')' : '')); });
    L.push('');
    L.push('Energies are as shown in the data browser (binding-energy corrections applied where the file or the analyst gave one).');
    if (data.fit_csv) {
      L.push(V.fitSource.csv
        ? 'Fits with a CasaXPS CSV export are drawn, tabulated and quantified from CasaXPS\'s own exported curves.'
        : 'Fits are drawn, tabulated and quantified from the reconstruction of their stored parameters (CasaXPS\'s own exported curves were switched off).');
    }
    return L.join('\n') + '\n';
  };

  /* ---------------------------------------------------------- depth profiles */
  /* mirrors quant.profile: one group per depth level of a sample (from quantGroups,
     in depth order); each level is normalised on its own. mode: 'element' (at % of
     each region), 'state' (at % of each chemical state) or 'share' (a state's % of its
     own region). Values are null where a region is missing, unticked or has no RSF. */
  V.profile = function (groups, mode, inc, transmission) {
    var series = {}, order = [];
    groups.forEach(function (g, gi) {
      var res = V.quantNormalise(g.entries.map(function (e) { return e.row; }),
        g.entries.map(function (e) { return !(inc && inc[e.key] === false); }), transmission), seen = {};
      g.entries.forEach(function (e, i) {
        var x = res[i];
        if (x.at === null) return;
        var items = mode === 'element' ? [[e.row.region, x.at]] :
          V.quantStates(e.row, x.at).map(function (st) { return [e.row.region + ': ' + st.name, mode === 'state' ? st.at : 100 * st.frac]; });
        items.forEach(function (it) {
          if (seen[it[0]]) return;
          seen[it[0]] = true;
          if (!series[it[0]]) { series[it[0]] = groups.map(function () { return null; }); order.push(it[0]); }
          series[it[0]][gi] = it[1];
        });
      });
    });
    return { levels: groups.map(function (g) { return g.level; }),
             series: order.map(function (n) { return { name: n, values: series[n] }; }) };
  };
  /* where a depth level sits: its number, etch time and, when the sputter settings are
     known, depth and ion fluence (the desktop app writes those into the metadata) */
  V.levelInfo = function (reg) {
    var num = function (k) {
      var v = reg.meta && reg.meta[k] !== undefined ? parseFloat(reg.meta[k]) : NaN;
      return isFinite(v) ? v : null;
    };
    return { level: reg.level, etch: reg.etch === undefined ? null : reg.etch,
             tilt: reg.tilt === undefined ? null : reg.tilt,
             depth: num('Depth (nm)'), fluence: num('Fluence (ions/cm²)') };
  };
  /* the sample tilt of an angle-resolved series, as a suffix for a level label */
  V.tiltTag = function (tilt) {
    return tilt === null || tilt === undefined ? '' : ' (' + +Number(tilt).toPrecision(6) + '°)';
  };
  /* the horizontal axes a set of levels can support, best first */
  V.profileAxes = function (infos) {
    var out = [], distinct = function (a) {
      return a.every(function (v) { return v !== null && v !== undefined; }) && a.some(function (v) { return v !== a[0]; });
    };
    [['depth', 'Depth (nm)'], ['etch', 'Etch time (s)'], ['fluence', 'Ion fluence (ions/cm²)'], ['level', 'Level']].forEach(function (a) {
      var vals = infos.map(function (i) { return i[a[0]]; });
      if (distinct(vals)) out.push({ id: a[0], label: a[1], values: vals });
    });
    return out;
  };
  /* the peak maximum of each spectrum at each level (needs no fit); `specs` are one
     sample's spectra with levels */
  V.peakMaxSeries = function (specs) {
    var levels = [], series = {}, order = [];
    specs.forEach(function (s) { if (levels.indexOf(s.reg.level) < 0) levels.push(s.reg.level); });
    levels.sort(function (a, b) { return a - b; });
    specs.forEach(function (s) {
      var k = s.name;
      if (!series[k]) { series[k] = levels.map(function () { return null; }); order.push(k); }
      var i = levels.indexOf(s.reg.level);
      if (series[k][i] === null) series[k][i] = Math.max.apply(null, s.y);
    });
    return { levels: levels, series: order.map(function (n) { return { name: n, values: series[n] }; }) };
  };
  /* the profile as rows of cells: level, whichever of etch time / depth / fluence the
     levels have, then a column per series */
  V.profileTable = function (prof, infos) {
    var cols = [['Level', 'level'], ['Etch time (s)', 'etch'], ['Depth (nm)', 'depth'], ['Ion fluence (ions/cm²)', 'fluence']]
      .filter(function (c) { return infos.some(function (i) { return i[c[1]] !== null && i[c[1]] !== undefined; }); });
    var rows = [cols.map(function (c) { return c[0]; }).concat(prof.series.map(function (s) { return s.name; }))];
    prof.levels.forEach(function (lv, i) {
      rows.push(cols.map(function (c) { return sig6(infos[i][c[1]]); }).concat(prof.series.map(function (s) { return sig6(s.values[i]); })));
    });
    return rows;
  };

  /* CSV columns of a spectrum's fit, named as the app's export names them */
  V.fitCsvColumns = function (s, pre) {
    var rows = V.fitRows(s.reg).filter(function (r) { return r.curve; }), cols = [], n = s.y.length;
    rows.forEach(function (row) {
      var tag = (pre || '') + s.name + ' fit' + (rows.length > 1 ? ' [' + row.region + ']' : '');
      var cur = row.curve;
      if (cur.bg) cols.push([tag + ': background', V.curveFull(cur, cur.bg, n)]);
      row.components.forEach(function (c, j) {
        if (cur.comps[j]) cols.push([tag + ': ' + c.name, V.curveFull(cur, cur.comps[j], n)]);
      });
      if (cur.env) cols.push([tag + ': envelope', V.curveFull(cur, cur.env, n)]);
    });
    return cols;
  };

  /* ------------------------------------------------------------- metadata */
  /* what is the same for every row, and the columns that differ */
  V.summariseMeta = function (rows, skip) {
    skip = skip || [];
    var keys = [];
    rows.forEach(function (r) {
      Object.keys(r).forEach(function (k) { if (keys.indexOf(k) < 0 && skip.indexOf(k) < 0) keys.push(k); });
    });
    var common = [], varying = [];
    keys.forEach(function (k) {
      var vals = rows.map(function (r) { return r[k] === undefined ? '' : r[k]; });
      var first = vals[0], same = vals.every(function (v) { return v === first; });
      if (same && first !== '') common.push([k, first]); else if (!same) varying.push(k);
    });
    return { common: common, varying: varying };
  };
  V.paragraphs = function (text) {
    return String(text || '').replace(/\r\n/g, '\n').split(/\n\s*\n/)
      .map(function (p) { return p.replace(/^\n+|\n+$/g, ''); })
      .filter(function (p) { return p.trim() !== ''; });
  };

  /* --------------------------------------------------------- data prepare */
  V.prepare = function (data) {
    var specs = [], samples = data.samples;
    samples.forEach(function (s, si) {
      s.index = si;
      s.regions.forEach(function (r) {
        specs.push({ id: r.id, sample: s, reg: r, name: r.name, x: V.axisValues(r.e), y: r.y,
                     fileName: (data.files[s.file] || {}).name || '' });
      });
    });
    return specs;
  };

  /* ------------------------------------------------------------- SnapMaps */
  /* A map arrives as 16-bit steps of m.q counts, [row][column][channel],
     deflated. The functions below mirror snapmap.py so the page can redraw a
     map for any energy window and area; tests compare them with Python. */
  V.decodeMap = function (m) {
    if (typeof DecompressionStream === 'undefined') {
      return Promise.reject(new Error('This browser has no DecompressionStream'));
    }
    var stream = new Blob([V.b64ToBytes(m.z)]).stream()
      .pipeThrough(new DecompressionStream('deflate'));
    return new Response(stream).arrayBuffer().then(function (buf) {
      var data = new Uint16Array(buf);
      if (data.length !== m.nx * m.ny * m.n) throw new Error('the map data has the wrong size');
      return data;
    });
  };
  V.mapChannels = function (energy, lo, hi) {
    var a = Math.min(lo, hi), b = Math.max(lo, hi), idx = [];
    for (var i = 0; i < energy.length; i++) if (energy[i] >= a && energy[i] <= b) idx.push(i);
    return idx;
  };
  /* counts summed over an energy window, one value per pixel; `background`
     takes a straight line through the ends of the window off first */
  V.mapImage = function (m, data, energy, lo, hi, background) {
    var np = m.nx * m.ny, out = new Float64Array(np), idx = V.mapChannels(energy, lo, hi), n = idx.length;
    if (!n) return out;
    var k = Math.max(1, Math.floor(n / 8)), bg = !!background && n >= 4, p, j, base, s, a, b, t;
    for (p = 0; p < np; p++) {
      base = p * m.n; s = 0;
      if (bg) {
        a = 0; b = 0;
        for (j = 0; j < k; j++) { a += data[base + idx[j]]; b += data[base + idx[n - 1 - j]]; }
        a = a * m.q / k; b = b * m.q / k;
        for (j = 0; j < n; j++) s += data[base + idx[j]] * m.q - (a + (b - a) * (j / (n - 1)));
      } else {
        for (j = 0; j < n; j++) s += data[base + idx[j]];
        s *= m.q;
      }
      out[p] = s;
    }
    return out;
  };
  /* boolean mask (1 = in) of the pixels whose centres lie in a rectangle (µm) */
  V.rectMask = function (m, xa, ya, xb, yb) {
    var mask = new Uint8Array(m.nx * m.ny), n = 0, ix, iy, x, y;
    var x0 = Math.min(xa, xb), x1 = Math.max(xa, xb), y0 = Math.min(ya, yb), y1 = Math.max(ya, yb);
    for (iy = 0; iy < m.ny; iy++) {
      y = m.y0 + iy * m.dy;
      if (y < y0 || y > y1) continue;
      for (ix = 0; ix < m.nx; ix++) {
        x = m.x0 + ix * m.dx;
        if (x >= x0 && x <= x1) { mask[iy * m.nx + ix] = 1; n++; }
      }
    }
    return { mask: mask, count: n };
  };
  V.pixelAt = function (m, x, y) {
    var ix = m.dx ? Math.round((x - m.x0) / m.dx) : -1, iy = m.dy ? Math.round((y - m.y0) / m.dy) : -1;
    return ix >= 0 && ix < m.nx && iy >= 0 && iy < m.ny ? [ix, iy] : null;
  };
  /* counts per pixel at every channel, over a mask (or the whole map) */
  V.meanSpectrum = function (m, data, mask) {
    var out = new Float64Array(m.n), np = m.nx * m.ny, cnt = 0, p, c, base;
    for (p = 0; p < np; p++) {
      if (mask && !mask[p]) continue;
      cnt++; base = p * m.n;
      for (c = 0; c < m.n; c++) out[c] += data[base + c];
    }
    for (c = 0; c < m.n; c++) out[c] = cnt ? out[c] * m.q / cnt : 0;
    return out;
  };
  /* the window round the strongest peak (see snapmap.default_window) */
  V.defaultWindow = function (energy, y, fraction, minWidth) {
    fraction = fraction === undefined ? 0.3 : fraction;
    minWidth = minWidth === undefined ? 2.0 : minWidth;
    var n = y.length, i, lo = Infinity, hi = -Infinity;
    for (i = 0; i < n; i++) { if (energy[i] < lo) lo = energy[i]; if (energy[i] > hi) hi = energy[i]; }
    if (n < 10) return [lo, hi];
    var ys = new Array(n), res = new Array(n), score = new Array(n);
    for (i = 0; i < n; i++) ys[i] = (y[Math.max(0, i - 1)] + y[i] + y[Math.min(n - 1, i + 1)]) / 3;
    var k = Math.max(2, Math.floor(n / 20)), a0 = 0, b0 = 0;
    for (i = 0; i < k; i++) { a0 += ys[i]; b0 += ys[n - 1 - i]; }
    a0 /= k; b0 /= k;
    for (i = 0; i < n; i++) {
      var x = -1 + 2 * i / (n - 1);
      res[i] = ys[i] - (a0 + (b0 - a0) * (i / (n - 1)));
      score[i] = res[i] * Math.exp(-Math.pow(x / 0.6, 2));
    }
    var tenth = Math.floor(n / 10), best = -1;
    for (i = 0; i < n; i++) {
      if (i < tenth || i >= n - tenth) score[i] = -Infinity;
      if (best < 0 || score[i] > score[best]) best = i;
    }
    if (!(res[best] > 0)) return [lo, hi];
    var thr = fraction * res[best], a = best, b = best;
    while (a > 0 && res[a - 1] >= thr) a--;
    while (b < n - 1 && res[b + 1] >= thr) b++;
    a = Math.max(0, a - 1); b = Math.min(n - 1, b + 1);
    var step = Math.abs(energy[n - 1] - energy[0]) / (n - 1), want = step > 0 ? Math.round(minWidth / step) : 0;
    while (b - a < want && (a > 0 || b < n - 1)) { a = Math.max(0, a - 1); b = Math.min(n - 1, b + 1); }
    return [Math.min(energy[a], energy[b]), Math.max(energy[a], energy[b])];
  };
  /* colour range of an image: 1st and 99th percentile (linear, as numpy) */
  V.percentile = function (sorted, p) {
    var pos = (sorted.length - 1) * p / 100, lo = Math.floor(pos), hi = Math.ceil(pos);
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
  };
  V.colourRange = function (img, low, high) {
    var a = [], i;
    for (i = 0; i < img.length; i++) if (isFinite(img[i])) a.push(img[i]);
    if (!a.length) return [0, 1];
    a.sort(function (x, y) { return x - y; });
    var lo = V.percentile(a, low === undefined ? 1 : low), hi = V.percentile(a, high === undefined ? 99 : high);
    if (hi <= lo) { lo = a[0]; hi = a[a.length - 1]; }
    if (hi <= lo) hi = lo + 1;
    return [lo, hi];
  };
  /* colour scales as anchor colours (close to matplotlib's, not identical) */
  V.SCALES = {
    Viridis: ['#440154', '#482878', '#3E4A89', '#31688E', '#26828E', '#1F9E89', '#35B779', '#6DCD59', '#B4DE2C', '#FDE725'],
    Magma: ['#000004', '#180F3E', '#451077', '#721F81', '#9F2F7F', '#CD4071', '#F1605D', '#FD9567', '#FEC98D', '#FCFDBF'],
    Cividis: ['#00204D', '#00336F', '#39486B', '#575C6C', '#707173', '#8A8779', '#A69D75', '#C4B56C', '#E4CF5B', '#FFEA46'],
    Greys: ['#0A0A0A', '#FFFFFF']
  };
  V.scaleColour = function (name, t) {      /* t in [0, 1] -> [r, g, b] */
    var st = V.SCALES[name] || V.SCALES.Viridis;
    t = Math.max(0, Math.min(1, t)) * (st.length - 1);
    var i = Math.min(st.length - 2, Math.floor(t)), f = t - i;
    var a = V.hexToRgb(st[i]), b = V.hexToRgb(st[i + 1]);
    return [0, 1, 2].map(function (k) { return a[k] + (b[k] - a[k]) * f; });
  };
  /* the map values as CSV: a header row of X (µm), then one row per Y (µm) */
  V.mapCsv = function (m, img) {
    var head = ['Y/X (um)'], rows, ix, iy;
    for (ix = 0; ix < m.nx; ix++) head.push(String(+(m.x0 + ix * m.dx).toPrecision(6)));
    rows = [head.join(',')];
    for (iy = 0; iy < m.ny; iy++) {
      var r = [String(+(m.y0 + iy * m.dy).toPrecision(6))];
      for (ix = 0; ix < m.nx; ix++) r.push(String(+img[iy * m.nx + ix].toPrecision(7)));
      rows.push(r.join(','));
    }
    return rows.join('\r\n') + '\r\n';
  };

  /* --------------------------------------------------- Kratos imaging maps */
  /* A Kratos imaging map is one single-energy image (a one-channel map, see
     kratosmap.py). These mirror kratosmap.py so the page can blur, compare and
     list the images; tests compare them with Python on the same maps. The
     pixels decode with V.decodeMap and rectMask / pixelAt / colourRange /
     mapCsv above work on them unchanged. */
  V.imageCounts = function (m, data) {           /* counts as recorded, one per pixel */
    var out = new Float64Array(m.nx * m.ny), i;
    for (i = 0; i < out.length; i++) out[i] = data[i] * m.q;
    return out;
  };
  function roundHalfEven(x) {                    /* Python's round(), so the kernel is the same */
    var f = Math.floor(x), d = x - f;
    if (d < 0.5) return f;
    if (d > 0.5) return f + 1;
    return f % 2 === 0 ? f : f + 1;
  }
  function reflect(i, n) {                       /* numpy.pad(mode='reflect') index */
    if (n === 1) return 0;
    var period = 2 * (n - 1);
    i = ((i % period) + period) % period;
    return i < n ? i : period - i;
  }
  /* Gaussian blur by sigma pixels (separable, edges mirrored); the image
     itself when sigma is not positive (kratosmap.blur) */
  V.imageBlur = function (img, nx, ny, sigma) {
    if (!sigma || sigma <= 0) return Float64Array.from(img);
    var r = Math.max(1, roundHalfEven(3 * sigma)), k = new Float64Array(2 * r + 1), sum = 0, j, x, y;
    for (j = -r; j <= r; j++) { k[j + r] = Math.exp(-0.5 * Math.pow(j / sigma, 2)); sum += k[j + r]; }
    for (j = 0; j < k.length; j++) k[j] /= sum;
    var tmp = new Float64Array(nx * ny), out = new Float64Array(nx * ny), acc;
    for (y = 0; y < ny; y++) {                   /* along rows (x) */
      for (x = 0; x < nx; x++) {
        acc = 0;
        for (j = -r; j <= r; j++) acc += k[j + r] * img[y * nx + reflect(x + j, nx)];
        tmp[y * nx + x] = acc;
      }
    }
    for (y = 0; y < ny; y++) {                   /* along columns (y) */
      for (x = 0; x < nx; x++) {
        acc = 0;
        for (j = -r; j <= r; j++) acc += k[j + r] * tmp[reflect(y + j, ny) * nx + x];
        out[y * nx + x] = acc;
      }
    }
    return out;
  };
  /* how sharp an image is: mean squared gradient of the blurred image over the
     mean squared, so brightness alone does not move it (kratosmap.focus_metric) */
  V.imageFocus = function (img, nx, ny, sigma) {
    var b = V.imageBlur(img, nx, ny, sigma === undefined ? 1.5 : sigma), n = nx * ny, m = 0, i, x, y;
    for (i = 0; i < n; i++) m += b[i];
    m /= n;
    if (!(m > 0)) return 0;
    var acc = 0, gx, gy;
    for (y = 0; y < ny; y++) {
      for (x = 0; x < nx; x++) {
        gx = nx < 2 ? 0 : x === 0 ? b[y * nx + 1] - b[y * nx] : x === nx - 1 ? b[y * nx + x] - b[y * nx + x - 1]
          : (b[y * nx + x + 1] - b[y * nx + x - 1]) / 2;
        gy = ny < 2 ? 0 : y === 0 ? b[nx + x] - b[x] : y === ny - 1 ? b[y * nx + x] - b[(y - 1) * nx + x]
          : (b[(y + 1) * nx + x] - b[(y - 1) * nx + x]) / 2;
        acc += gx * gx + gy * gy;
      }
    }
    return acc / n / (m * m);
  };
  /* mean counts per pixel of each frame's counts over a 0/1 mask (the whole
     image when null); NaN for a mask of another size or an empty one */
  V.imageRoiMeans = function (countsList, mask) {
    return countsList.map(function (a) {
      var i, s = 0, n = 0;
      if (mask) {
        if (mask.length !== a.length) return NaN;
        for (i = 0; i < a.length; i++) if (mask[i]) { s += a[i]; n++; }
        return n ? s / n : NaN;
      }
      for (i = 0; i < a.length; i++) s += a[i];
      return a.length ? s / a.length : NaN;
    });
  };
  /* the frames to step through: all, those at the current frame's energy, or
     at its stage position (X and Y within 1 µm); never an empty list */
  V.imageSelect = function (frames, cur, how) {
    var out = frames;
    if (how === 'energy' && cur.ke !== null && cur.ke !== undefined) {
      out = frames.filter(function (f) { return f.ke === cur.ke; });
    } else if (how === 'position' && cur.stage) {
      out = frames.filter(function (f) {
        return f.stage && Math.abs(f.stage[0] - cur.stage[0]) < 1e-3 && Math.abs(f.stage[1] - cur.stage[1]) < 1e-3;
      });
    }
    return out.length ? out.slice() : frames.slice();
  };
  /* which frames to open on: the same position when the stage height varies by
     more than 1 µm among them (a focus series), else the same energy, else all */
  V.imageDefaultFilter = function (frames, cur) {
    var here = V.imageSelect(frames, cur, 'position');
    var zs = here.map(function (f) { return f.z_um; }).filter(function (z) { return z !== null && z !== undefined; });
    if (here.length > 1 && zs.length && Math.max.apply(null, zs) - Math.min.apply(null, zs) > 1.0) return 'position';
    return V.imageSelect(frames, cur, 'energy').length > 1 ? 'energy' : 'all';
  };
  function isoSeconds(t) {                       /* 'YYYY-MM-DDTHH:MM:SS' -> seconds (no time zone) */
    var m = /^(\d{4})-(\d{2})-(\d{2})[T ](\d{2}):(\d{2}):(\d{2})/.exec(t || '');
    return m ? Date.UTC(+m[1], +m[2] - 1, +m[3], +m[4], +m[5], +m[6]) / 1000 : null;
  }
  /* what to plot a measure against: the stage height when it varies by more
     than 1 µm, else minutes from the first frame, else the frame number */
  V.imageSeriesAxis = function (frames) {
    var zs = frames.map(function (f) { return f.z_um; });
    if (zs.every(function (z) { return z !== null && z !== undefined; }) &&
        Math.max.apply(null, zs) - Math.min.apply(null, zs) > 1.0) return ['Stage Z (um)', zs.map(Number)];
    var ts = frames.map(function (f) { return isoSeconds(f.when); });
    if (ts.every(function (t) { return t !== null; }) && ts[ts.length - 1] !== ts[0]) {
      return ['Minutes from first', ts.map(function (t) { return (t - ts[0]) / 60; })];
    }
    return ['Frame', frames.map(function (f, i) { return i + 1; })];
  };
  /* the table of the frames shown (counts as recorded) */
  V.imageTableCsv = function (frames, means, sharps) {
    var head = ['frame', 'map', 'position', 'binding_energy_eV', 'kinetic_energy_eV', 'stage_z_um', 'time', 'dwell_s',
                'mean_counts_per_pixel', 'sharpness'], rows = [head.join(',')];
    var num = function (v) { return v === null || v === undefined || v !== v ? '' : String(+(+v).toPrecision(9)); };
    frames.forEach(function (f, i) {
      rows.push([i + 1, V.csvField(f.name), V.csvField(f.position || ''), num(f.be), num(f.ke), num(f.z_um),
                 (f.when || '').replace('T', ' '), num(f.dwell), num(means[i]), num(sharps[i])].join(','));
    });
    return rows.join('\r\n') + '\r\n';
  };

  G.XPSViewer = V;
  if (typeof module !== 'undefined' && module.exports) module.exports = V;
  if (typeof document === 'undefined') return;

  /* ============================================================ the page */
  var S = { data: null, order: [], specs: [], byId: {}, ticked: new Set(), selected: null, mode: 'stack',
            cols: 'auto', shape: 'auto',
            norm: 'none', offset: 0.6, scale: 'Binding', iss: 'kinetic', levelOn: false, levelIdx: 0, levels: [],
            panels: new Map(), theme: 'auto', printing: false, nodes: [], holderIdx: 0,
            holderHot: null, tab: 'plot', filter: '', camIdx: 0, camView: {}, mapById: {}, camById: {},
            fit: { components: true, envelope: true, background: true, residual: false, merge: false, stack: false, hidden: {} },
            q: { include: {}, seeded: {}, transmission: false, level: {}, rsfLibrary: '' },
            d: { sample: null, mode: 'element', axis: null, last: null },
            ident: { on: false, win: 2, auto: false, secondary: false, auger: false, split: false,
                    clicked: null, extra: {} },
            M: { id: null, data: null, energy: null, total: null, win: null, mask: null, count: 0,
                 scale: 'Viridis', bg: false, overlay: false, alpha: 0.65, loading: false, drag: null },
            I: { id: null, filter: 'all', scale: 'Viridis', common: false, sigma: 0, plot: 'mean', mask: null, roi: null,
                 count: 0, drag: null, counts: {}, sharp: {}, loading: false },
            imgById: {} };
  var $ = function (id) { return document.getElementById(id); };

  function h(tag, attrs) {
    var e = document.createElement(tag);
    if (attrs) Object.keys(attrs).forEach(function (k) {
      if (k === 'text') e.textContent = attrs[k];
      else if (k === 'class') e.className = attrs[k];
      else if (k.slice(0, 2) === 'on') e.addEventListener(k.slice(2), attrs[k]);
      else e.setAttribute(k, attrs[k]);
    });
    for (var i = 2; i < arguments.length; i++) {
      var c = arguments[i];
      if (c === null || c === undefined) continue;
      e.appendChild(typeof c === 'string' ? document.createTextNode(c) : c);
    }
    return e;
  }
  function clear(e) { while (e.firstChild) e.removeChild(e.firstChild); return e; }

  /* ---------------------------------------------------------------- theme */
  function isDark() {
    if (S.printing) return false;
    if (S.theme === 'dark') return true;
    if (S.theme === 'light') return false;
    return !!(G.matchMedia && G.matchMedia('(prefers-color-scheme: dark)').matches);
  }
  function applyTheme() {
    document.documentElement.setAttribute('data-eff', isDark() ? 'dark' : 'light');
    requestRender();
    redrawTab();
  }
  function colours() {
    var cs = G.getComputedStyle(document.documentElement);
    var g = function (n) { return cs.getPropertyValue(n).trim(); };
    return { bg: g('--plot-bg'), fg: g('--plot-fg'), muted: g('--plot-muted'), grid: g('--plot-grid'),
             accent: g('--accent'), auger: cycle()[1] };
  }
  function cycle() { return S.data.palette[isDark() ? 'dark' : 'light']; }

  /* ----------------------------------------------------------------- tree */
  function slotOf(spec) {
    return S.data.files.length > 1 ? spec.sample.file : spec.sample.index;
  }
  function buildTree() {
    var root = clear($('tree')), ul = h('ul', { role: 'group' });
    root.appendChild(ul);
    S.nodes = [];
    var many = S.data.samples.length > 3;
    S.data.samples.forEach(function (s) {
      var byName = {}, order = [];
      s.regions.forEach(function (r) {
        var k = V.normName(r.name);
        if (!byName[k]) { byName[k] = []; order.push(k); }
        byName[k].push(r);
      });
      var kids = [];
      order.forEach(function (k) {
        var rs = byName[k], profile = rs.length > 1 && rs.every(function (r) { return r.level !== null && r.level !== undefined; });
        if (profile) {
          var leaves = rs.map(function (r) {
            return leafNode(r.id, 'Level ' + r.level + (r.etch !== null && r.etch !== undefined ? ' (' + +r.etch.toPrecision(6) + ' s)' : '') + V.tiltTag(r.tilt), s.name + ' ' + rs[0].name);
          });
          kids.push(groupNode(rs[0].name + ' · ' + rs.length + ' levels', leaves, false));
        } else {
          rs.forEach(function (r) { kids.push(leafNode(r.id, r.name, s.name)); });
        }
      });
      var node = groupNode(s.name || '(unnamed)', kids, many, s);
      ul.appendChild(node.li);
    });
    refreshChecks();
  }
  function leafIds(node) {
    return node.leaf ? [node.leaf] : node.kids.reduce(function (a, k) { return a.concat(leafIds(k)); }, []);
  }
  function leafNode(id, label, group) {
    var chk = h('input', { type: 'checkbox', 'aria-label': 'Plot ' + label });
    var spec = S.byId[id];
    var lbl = h('span', { class: 'lbl', tabindex: '0', role: 'treeitem', text: label,
                          title: (group ? group + ' – ' : '') + label });
    var sw = h('span', { class: 'swatch' });
    var row = h('div', { class: 'row' }, h('button', { class: 'tw leaf', tabindex: '-1', 'aria-hidden': 'true', text: '▸' }), chk, sw, lbl);
    if (spec && spec.reg.map) {                 /* a SnapMap: offer its pixels */
      var mb = h('button', { type: 'button', class: 'mapbtn', text: 'map', title: 'Open the SnapMap (where the signal comes from)' });
      mb.addEventListener('click', function () { showTab('maps'); openMap(spec.reg.map); });
      row.appendChild(mb);
    }
    var li = h('li', null, row);
    var node = { li: li, chk: chk, lbl: lbl, sw: sw, leaf: id, kids: [], label: label, spec: spec, group: group };
    chk.addEventListener('change', function () { setTicked([id], chk.checked); });
    var pick = function () { select({ kind: 'region', id: id }); };
    lbl.addEventListener('click', pick);
    lbl.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(); } });
    S.nodes.push(node);
    return node;
  }
  function groupNode(label, kids, collapsed, sample) {
    var chk = h('input', { type: 'checkbox', 'aria-label': 'Plot every spectrum of ' + label });
    var tw = h('button', { class: 'tw', type: 'button', 'aria-label': 'Expand or collapse ' + label, text: '▾' });
    var lbl = h('span', { class: 'lbl', tabindex: '0', role: 'treeitem', text: label, title: label });
    var cnt = h('span', { class: 'cnt' });
    var ul = h('ul', { role: 'group' });
    kids.forEach(function (k) { ul.appendChild(k.li); });
    var li = h('li', null, h('div', { class: 'row' }, tw, chk, lbl, cnt), ul);
    var node = { li: li, chk: chk, lbl: lbl, cnt: cnt, tw: tw, kids: kids, label: label, sample: sample };
    var setOpen = function (open) {
      li.classList.toggle('collapsed', !open);
      tw.textContent = open ? '▾' : '▸';
    };
    node.setOpen = setOpen;
    setOpen(!collapsed);
    tw.addEventListener('click', function () { setOpen(li.classList.contains('collapsed')); });
    chk.addEventListener('change', function () { setTicked(leafIds(node), chk.checked); });
    var pick = function () {
      if (sample) select({ kind: 'sample', id: sample.id });
      else setOpen(li.classList.contains('collapsed'));
    };
    lbl.addEventListener('click', pick);
    lbl.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(); } });
    S.nodes.push(node);
    return node;
  }
  function refreshChecks() {
    S.nodes.forEach(function (n) {
      if (n.leaf) { n.chk.checked = S.ticked.has(n.leaf); return; }
      var ids = leafIds(n), k = ids.filter(function (i) { return S.ticked.has(i); }).length;
      n.chk.checked = k === ids.length && k > 0;
      n.chk.indeterminate = k > 0 && k < ids.length;
      n.cnt.textContent = k ? k + '/' + ids.length : String(ids.length);
    });
    $('tickcount').textContent = S.ticked.size + ' of ' + S.specs.length + ' spectra ticked';
  }
  function refreshSwatches() {
    var cols = traceColourMap();
    S.nodes.forEach(function (n) {
      if (!n.leaf) return;
      var c = S.ticked.has(n.leaf) ? cols[n.leaf] : null;
      n.sw.style.background = c || 'transparent';
      n.sw.style.border = c ? 'none' : '1px solid var(--border)';
    });
  }
  function refreshSelection() {
    S.nodes.forEach(function (n) {
      var on = false;
      if (S.selected) {
        if (S.selected.kind === 'region') on = n.leaf === S.selected.id;
        else on = !!(n.sample && n.sample.id === S.selected.id);
      }
      n.lbl.parentNode.classList.toggle('selected', on);
    });
  }
  function setTicked(ids, on) {
    ids.forEach(function (i) { if (on) S.ticked.add(i); else S.ticked.delete(i); });
    refreshChecks();
    requestRender();
    redrawTab();
  }
  function tickOnly(ids) {
    S.ticked = new Set(ids);
    refreshChecks();
    requestRender();
  }
  function applyFilter() {
    var q = S.filter.trim().toLowerCase();
    function vis(node, forced) {
      var self = !q || (node.label + ' ' + (node.group || '')).toLowerCase().indexOf(q) >= 0;
      var any = false;
      node.kids.forEach(function (k) { if (vis(k, forced || (self && !!q))) any = true; });
      var show = !q || self || any || forced;
      node.li.classList.toggle('hidden', !show);
      if (q && node.setOpen && any) node.setOpen(true);
      return show && (self || any || forced);
    }
    S.nodes.filter(function (n) { return n.sample; }).forEach(function (n) { vis(n, false); });
  }

  function select(sel) {
    S.selected = sel;
    followSelection(sel);
    refreshSelection();
    renderMeta();
    requestRender();
    redrawTab();
  }

  /* -------------------------------------------------------- plot: models */
  function visibleSpecs() {
    var list = S.specs.filter(function (s) { return S.ticked.has(s.id); });
    var lv = [];
    list.forEach(function (s) {
      var l = s.reg.level;
      if (l !== null && l !== undefined && lv.indexOf(l) < 0) lv.push(l);
    });
    lv.sort(function (a, b) { return a - b; });
    S.levels = lv;
    if (S.levelIdx > lv.length - 1) S.levelIdx = Math.max(0, lv.length - 1);
    if (S.levelOn && lv.length > 1) {
      var want = lv[S.levelIdx];
      list = list.filter(function (s) { var l = s.reg.level; return l === null || l === undefined || l === want; });
    }
    return list;
  }
  function traceColourMap() {
    var out = {}, cyc = cycle(), bg = S.data.palette.bg[isDark() ? 'dark' : 'light'];
    V.groupSpectra(S.specs.filter(function (s) { return S.ticked.has(s.id); })).forEach(function (g) {
      var cols = V.stackColours(g.items.map(slotOf), cyc, bg);
      g.items.forEach(function (s, i) { out[s.id] = cols[i]; });
    });
    return out;
  }
  function isSelected(spec) {
    if (!S.selected) return false;
    return S.selected.kind === 'region' ? S.selected.id === spec.id : S.selected.id === spec.sample.id;
  }

  /* ----------------------------------------------------------- plot: draw */
  var reqJob = 0;
  function requestRender() {
    if (reqJob) return;
    reqJob = G.requestAnimationFrame(function () { reqJob = 0; render(); });
  }
  function render() {
    if (S.tab !== 'plot' && !S.printing) return;
    var specs = visibleSpecs(), groups = V.orderGroups(V.groupSpectra(specs), S.order);
    var host = $('panels'), keep = {};
    groups.forEach(function (g) { keep[g.key] = true; });
    S.panels.forEach(function (p, k) { if (!keep[k]) { host.removeChild(p.wrap); S.panels.delete(k); } });
    groups.forEach(function (g, i) {
      var p = S.panels.get(g.key);
      if (!p) p = makePanel(g.key);
      p.group = g;
      if (host.children[i] !== p.wrap) host.insertBefore(p.wrap, host.children[i] || null);
    });
    host.classList.toggle('one', groups.length === 1 && S.cols === 'auto');
    host.style.gridTemplateColumns = V.gridColumns(S.cols);
    if (V.PANEL_SHAPES[S.shape]) host.setAttribute('data-shape', S.shape); else host.removeAttribute('data-shape');
    $('empty').hidden = groups.length > 0;
    $('offsetField').style.display = S.mode === 'stack' ? '' : 'none';
    var bar = $('levelbar'), many = S.levels.length > 1;
    bar.hidden = !many;
    if (!many && playJob) togglePlay(false);
    if (many) {
      $('level').max = String(S.levels.length - 1);
      $('level').value = String(S.levelIdx);
      $('level').disabled = !S.levelOn;
      var l = S.levels[S.levelIdx], any = specs.filter(function (s) { return s.reg.level === l; })[0];
      var depth = any && any.reg.meta && any.reg.meta['Depth (nm)'] ? ', ' + any.reg.meta['Depth (nm)'] + ' nm' : '';
      $('levelText').textContent = S.levelOn ? 'Level ' + l + (any && any.reg.etch !== null && any.reg.etch !== undefined ? ' (' + +any.reg.etch.toPrecision(6) + ' s' + depth + ')' : V.tiltTag(any && any.reg.tilt)) + '  ·  ' + (S.levelIdx + 1) + ' of ' + S.levels.length : S.levels.length + ' levels shown';
    }
    var notes = [];
    if (S.scale === 'Kinetic' && specs.some(function (s) { return s.reg.binding && !s.reg.hv; })) {
      notes.push('no photon energy for some spectra: shown as binding energy');
    }
    if (S.iss === 'ratio' && specs.some(function (s) { return s.reg.iss && !s.reg.iss.e0; })) {
      notes.push('beam energy unknown for some ion scattering spectra: shown as kinetic energy');
    }
    var anyFit = false;
    S.panels.forEach(function (p) {
      var s = singleFit(p.group);
      if (s) {
        anyFit = true;
        V.fitNotes(s.reg).forEach(function (t) { notes.push('fit: ' + t); });
      } else if (stackFitted(p.group)) {
        anyFit = true;                       /* the "Fits on stacks" box lives in the fit bar */
        if (S.fit.stack && !stackFitItems(p.group)) {
          notes.push('fits on stacks are drawn for up to ' + V.FIT_STACK_MAX + ' spectra');
        }
        p.group.items.filter(function (it) { return stackFitItems(p.group) && hasFit(it); }).forEach(function (it) {
          V.fitNotes(it.reg).forEach(function (t) { if (notes.indexOf('fit: ' + t) < 0) notes.push('fit: ' + t); });
        });
      }
    });
    $('fitbar').hidden = !anyFit;
    $('autoField').hidden = !specs.some(function (s) { return (s.reg.auto || []).length > 0; });
    $('nearbyField').hidden = !specs.some(function (s) { return (s.reg.markers || []).length > 0; });
    $('notes').textContent = notes.join('; ');
    refreshSwatches();
    var cols = colours(), cmap = traceColourMap();
    S.panels.forEach(function (p) { drawPanel(p, cols, cmap); updateFitBox(p); });
  }

  /* ------------------------------------------------------------ plot: fits */
  /* a fit is drawn (and tabulated) on a panel that shows one spectrum */
  function singleFit(g) {
    return g && g.items.length === 1 && V.fitRows(g.items[0].reg).length ? g.items[0] : null;
  }
  /* a stacked panel draws each trace's own fit when "Fits on stacks" is ticked
     (up to V.FIT_STACK_MAX traces, like the desktop's Fit stack); the table and
     the residual stay with a panel that shows one spectrum */
  function hasFit(s) { return V.fitRows(s.reg).length > 0; }
  function stackFitted(g) {
    return !!g && S.mode === 'stack' && g.items.length > 1 && g.items.some(hasFit);
  }
  function stackFitItems(g) {
    return S.fit.stack && stackFitted(g) && g.items.length <= V.FIT_STACK_MAX ? g.items : null;
  }
  function fitColours() {
    var c = cycle();
    return c.length > 1 ? c.slice(1) : c;
  }
  /* the colour of each component of a fit row: its CasaXPS INDEX slot in the
     page's fit palette, so INDEX n is the same colour on every panel (mirrors
     plots.draw_fit, which takes the same slots from casafit.colour_slots) */
  function rowColours(row) {
    var cols = fitColours();
    return V.fitSlots(row.components.map(function (c) { return c.index; }), cols.length)
      .map(function (s) { return cols[s % cols.length]; });
  }
  /* the fit's curves on every point of the spectrum, scaled like the data */
  /* f = {off, div} (V.normAffine): background and envelope are (v - off) / div, a component
     (peak only) v / div */
  function fitCurves(s, f) {
    var n = s.y.length,
        sc = function (a) { return a ? a.map(function (v) { return v === null ? null : (v - f.off) / f.div; }) : null; },
        scc = function (a) { return a ? a.map(function (v) { return v === null ? null : v / f.div; }) : null; };
    return V.fitRows(s.reg).map(function (row, ri) {
      var cur = row.curve;
      if (!cur) return { row: row, ri: ri, bg: null, env: null, comps: [], res: null };
      var env = sc(V.curveFull(cur, cur.env, n));
      return { row: row, ri: ri, bg: sc(V.curveFull(cur, cur.bg, n)), env: env,
               comps: cur.comps.map(function (c) { return scc(V.curveFull(cur, c, n)); }),
               res: env ? V.residual(s.y.map(function (v) { return (v - f.off) / f.div; }), env) : null };
    });
  }
  function fmtN(v, d) { return v === null || v === undefined || v !== v ? '' : v.toFixed(d); }
  function updateFitBox(p) {
    var s = singleFit(p.group);
    if (!s) { if (p.fitbox) { p.wrap.removeChild(p.fitbox); p.fitbox = null; } return; }
    if (!p.fitbox) { p.fitbox = h('div', { class: 'fitbox' }); p.wrap.appendChild(p.fitbox); }
    var box = clear(p.fitbox), kin = S.scale === 'Kinetic' && s.reg.hv;
    var rows = V.fitRows(s.reg), shown = 0;
    rows.forEach(function (row, ri) {
      if (shown >= 8) return;
      shown++;
      var head = [row.region, row.background + ' background'];
      if (row.rsf) head.push('RSF ' + +row.rsf.toPrecision(4));
      if (row.area !== null && row.area !== undefined) head.push('area ' + Math.round(row.area).toLocaleString('en-US') + ' counts/s·eV' + (row.basis === 'components' ? ' (sum of components)' : ''));
      var stats = S.data.fit_stats || ['rms', 'chi2'];
      if (stats.indexOf('rms') >= 0 && row.rms !== null && row.rms !== undefined) head.push('fit rms ' + (row.rms * 100).toFixed(1) + ' % of the range');
      if (stats.indexOf('chi2') >= 0 && row.chi2_red !== null && row.chi2_red !== undefined) head.push('reduced χ² ' + row.chi2_red.toFixed(2));
      if (stats.indexOf('sd') >= 0 && row.residual_sd !== null && row.residual_sd !== undefined) head.push('Residual StDev ' + row.residual_sd.toFixed(2));
      box.appendChild(h('div', { class: 'fit-head', text: head.join('  ·  ') }));
      if (!row.components.length) return;
      var tot = row.components.reduce(function (a, c) { return a + Math.max(0, c.area || 0); }, 0);
      var tb = h('tbody'), rcol = rowColours(row);
      row.components.forEach(function (c, j) {
        var key = ri + ':' + j, off = !!S.fit.hidden[key];
        var cb = h('input', { type: 'checkbox', 'aria-label': 'Show ' + c.name });
        cb.checked = !off;
        var tr = h('tr', { class: off ? 'off' : '' },
          h('td', null, cb),
          h('td', null, h('span', { class: 'sw', style: 'background:' + (rcol[j] || '#888') })),
          h('td', { text: c.name }),
          h('td', { class: 'num', text: fmtN(kin ? s.reg.hv - c.be : c.be, 2) }),
          h('td', { class: 'num', text: fmtN(c.fwhm, 2) }),
          h('td', { class: 'num', text: fmtN(c.area, 1) }),
          h('td', { class: 'num', text: tot > 0 ? fmtN(100 * Math.max(0, c.area || 0) / tot, 1) : '' }),
          h('td', { text: c.shape }),
          h('td', { text: c.state !== c.name ? c.state : '' }));
        cb.addEventListener('change', function () {
          S.fit.hidden[key] = !cb.checked;
          tr.className = cb.checked ? '' : 'off';
          redraw(p);
        });
        tb.appendChild(tr);
      });
      var th = h('tr', null, h('th'), h('th'), h('th', { text: 'Component' }),
        h('th', { class: 'num', text: (kin ? 'KE' : 'BE') + ' (eV)' }), h('th', { class: 'num', text: 'FWHM (eV)' }),
        h('th', { class: 'num', text: 'Area (counts/s·eV)' }), h('th', { class: 'num', text: 'Area %' }),
        h('th', { text: 'Shape' }), h('th', { text: 'State' }));
      box.appendChild(h('div', { class: 'scroll' }, h('table', { class: 'grid' }, h('thead', null, th), tb)));
    });
    if (rows.length > shown) box.appendChild(h('div', { class: 'fit-head', text: '… and ' + (rows.length - shown) + ' more fit regions' }));
  }
  /* the "Range" end points of a panel are kept in the spectra's own energies (binding for XPS):
     a click at axis value v moves the nearer end there (the data's own ends until one is chosen) */
  function nativeEnergy(p, v) {
    var ax = p.lay.ax, reg = p.items[0].reg;
    if (ax.ratio) return v * ax.e0;
    if (ax.label === 'Kinetic energy' && reg.binding && reg.hv) return reg.hv - v;
    return v;
  }
  function axisEnergy(p, nat) {
    return V.energyAxis(p.items[0].reg, [nat], S.scale, S.iss).x[0];
  }
  function moveRange(p, v) {
    var x = nativeEnergy(p, v), a, b;
    if (p.range) { a = p.range[0]; b = p.range[1]; }
    else {
      a = Infinity; b = -Infinity;
      p.items.forEach(function (s) { s.x.forEach(function (e) { if (e < a) a = e; if (e > b) b = e; }); });
    }
    p.range = Math.abs(x - a) <= Math.abs(x - b) ? [x, b] : [a, x];
  }
  function movePanel(key, how, target) {
    var shown = [];
    $('panels').childNodes.forEach(function (n) { S.panels.forEach(function (p, k) { if (p.wrap === n) shown.push(k); }); });
    S.order = V.moveKey(shown, key, how, target);
    requestRender();
  }
  function makePanel(key) {
    var canvas = h('canvas', { 'aria-label': 'Spectrum plot', role: 'img' });
    var readout = h('div', { class: 'readout', 'aria-live': 'off' });
    var png = h('button', { type: 'button', class: 'pngbtn', title: 'Save this plot as a PNG image', text: 'PNG' });
    var up = h('button', { type: 'button', class: 'pngbtn movebtn', title: 'Move this plot earlier (or drag it by this button onto another plot)', text: '◀', draggable: 'true' });
    var down = h('button', { type: 'button', class: 'pngbtn movebtn', title: 'Move this plot later', text: '▶' });
    var wrap = h('div', { class: 'panel' }, canvas, h('div', { class: 'panel-foot' }, readout, up, down, png));
    var p = { key: key, wrap: wrap, canvas: canvas, readout: readout, zoom: null, hover: null,
              drag: null, lay: null, group: null, job: 0 };
    S.panels.set(key, p);
    png.addEventListener('click', function () { savePanelPng(p); });
    up.addEventListener('click', function () { movePanel(key, 'earlier'); });
    down.addEventListener('click', function () { movePanel(key, 'later'); });
    up.addEventListener('dragstart', function (e) { e.dataTransfer.setData('text/plain', key); e.dataTransfer.effectAllowed = 'move'; });
    wrap.addEventListener('dragover', function (e) { e.preventDefault(); });
    wrap.addEventListener('drop', function (e) {
      var from = e.dataTransfer.getData('text/plain');
      if (from && from !== key) { e.preventDefault(); movePanel(from, 'onto', key); }
    });
    canvas.addEventListener('mousemove', function (e) { onMove(p, e); });
    canvas.addEventListener('mouseleave', function () { p.hover = null; p.readout.textContent = ''; redraw(p); });
    canvas.addEventListener('mousedown', function (e) {
      if (e.button !== 0 || !p.lay) return;
      var x = px(p, e);
      if (x >= p.lay.l && x <= p.lay.l + p.lay.w) p.drag = { a: x, b: x };
    });
    G.addEventListener('mouseup', function () {
      if (!p.drag) return;
      var d = p.drag; p.drag = null;
      if (Math.abs(d.b - d.a) > 6 && p.lay) {
        var v1 = p.lay.toX(d.a), v2 = p.lay.toX(d.b);
        p.zoom = V.clampView(Math.min(v1, v2), Math.max(v1, v2), p.lay.dlo, p.lay.dhi);
      } else if (S.ident.on && p.lay) identifyAt(p, d.a);
      else if (S.norm === 'range' && p.lay) moveRange(p, p.lay.toX(d.a));
      redraw(p);
    });
    canvas.addEventListener('dblclick', function () { p.zoom = null; if (S.norm === 'range') p.range = null; redraw(p); });
    canvas.addEventListener('wheel', function (e) {
      if (!p.lay) return;
      e.preventDefault();
      var x = px(p, e), c = p.lay.toX(x), f = e.deltaY < 0 ? 0.8 : 1.25;
      var lo = p.lay.lo, hi = p.lay.hi;
      p.zoom = V.clampView(c - (c - lo) * f, c + (hi - c) * f, p.lay.dlo, p.lay.dhi);
      redraw(p);
    }, { passive: false });
    return p;
  }
  /* a plot as an image: drawn again off screen in light colours at twice the size, whatever
     the theme on screen, so it can go straight into a report */
  function saveBlob(name, blob) {
    var a = h('a', { href: URL.createObjectURL(blob), download: name });
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 2000);
  }
  function savePanelPng(P) {
    if (!P.group || !P.canvas.clientWidth || !P.canvas.clientHeight) return;
    var keep = S.printing, host = h('div', { style: 'position:fixed;left:-99999px;top:0;width:' + P.canvas.clientWidth + 'px;height:' + P.canvas.clientHeight + 'px' });
    var cv = h('canvas', { style: 'width:100%;height:100%' });
    host.appendChild(cv); document.body.appendChild(host);
    S.printing = true;
    try {
      drawPanel({ key: P.key, canvas: cv, group: P.group, zoom: P.zoom, range: P.range, hover: null, drag: null, lay: null, dpr: 2 },
        { bg: '#FFFFFF', fg: '#222222', muted: '#56636E', grid: '#E3E8EC', accent: '#0F6B8C' }, traceColourMap());
    } finally { S.printing = keep; }
    var it = P.group.items[0], name = V.safeName(P.group.name + (P.group.items.length === 1 && it.sample.name ? ' ' + it.sample.name : '')) + '.png';
    cv.toBlob(function (blob) { document.body.removeChild(host); if (blob) saveBlob(name, blob); }, 'image/png');
  }
  function downloadEverything() {
    var files = V.bundleFiles(S.data, S.specs, { include: S.q.include, transmission: S.q.transmission,
      rsfTable: S.q.rsfLibrary ? (S.data.rsf || []) : null, rsfLibrary: S.q.rsfLibrary }), when = new Date(S.data.generated);
    var bytes = V.zip(files, when);
    var title = V.safeName((S.data.details && S.data.details.title) || 'experiment');
    saveBlob(title + '.zip', new Blob([bytes], { type: 'application/zip' }));
    $('notes').textContent = 'Saved ' + files.length + ' files in ' + title + '.zip.';
  }
  /* depth levels: step, play, and the arrow keys */
  var playJob = 0;
  function stepLevel(d, wrap) {
    var n = S.levels.length;
    if (n < 2) return;
    if (!S.levelOn) { S.levelOn = true; $('levelOn').checked = true; }
    S.levelIdx = wrap ? (S.levelIdx + d + n) % n : Math.max(0, Math.min(n - 1, S.levelIdx + d));
    requestRender();
  }
  function togglePlay(force) {
    var on = force === undefined ? !playJob : force;
    if (playJob) { G.clearInterval(playJob); playJob = 0; }
    if (on && S.levels.length > 1) playJob = G.setInterval(function () { stepLevel(1, true); }, 450);
    $('levPlay').setAttribute('aria-pressed', playJob ? 'true' : 'false');
    $('levPlay').textContent = playJob ? 'Pause' : 'Play';
  }
  function px(p, e) { return e.clientX - p.canvas.getBoundingClientRect().left; }
  function py(p, e) { return e.clientY - p.canvas.getBoundingClientRect().top; }
  function redraw(p) {
    if (p.job) return;
    p.job = G.requestAnimationFrame(function () {
      p.job = 0;
      drawPanel(p, colours(), traceColourMap());
    });
  }

  function drawPanel(P, C, cmap) {
    var g = P.group, cv = P.canvas;
    if (!g) return;
    var W = cv.clientWidth, H = cv.clientHeight;
    if (!W || !H) return;
    var dpr = P.dpr || G.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) {
      cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    }
    var ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
    var font = function (px_, w) { return (w || '') + ' ' + px_ + 'px system-ui, "Segoe UI", Helvetica, Arial, sans-serif'; };

    var items = g.items, n = items.length;
    var axes = items.map(function (s) { return V.energyAxis(s.reg, s.x, S.scale, S.iss); });
    var ax0 = axes[0];
    var affs = items.map(function (s) { return V.normAffine(s.x, s.y, S.norm, P.range); });
    var ys = items.map(function (s, i) {
      return s.y.map(function (v) { return (v - affs[i].off) / affs[i].div; });
    });
    var stacked = S.mode === 'stack' && n > 1;
    var spans = ys.map(function (v) { return Math.max.apply(null, v) - Math.min.apply(null, v); });
    var step = stacked ? S.offset * (Math.max.apply(null, spans) || 1) : 0;
    var yoff = ys.map(function (v, i) { return v.map(function (y) { return y + i * step; }); });

    var fit = singleFit(g) ? fitCurves(items[0], affs[0]) : null;
    var sfits = !fit && stackFitItems(g) ? items.map(function (s, i) {
      return hasFit(s) ? fitCurves(s, affs[i]) : null;
    }) : null;
    /* the states are drawn in the palette's other colours, so the data keep the first one */
    var dataCol = sfits ? cycle()[0] : null;
    var xlo = Infinity, xhi = -Infinity;
    axes.forEach(function (a) { a.x.forEach(function (v) { if (v < xlo) xlo = v; if (v > xhi) xhi = v; }); });
    var pad = (xhi - xlo) * 0.02 || 1;
    var dlo = xlo - pad, dhi = xhi + pad;
    P.zoom = P.zoom ? V.clampView(P.zoom[0], P.zoom[1], dlo, dhi) : null;
    var lo = P.zoom ? P.zoom[0] : dlo, hi = P.zoom ? P.zoom[1] : dhi;

    var ylo = Infinity, yhi = -Infinity;
    yoff.forEach(function (v, i) {
      var xs = axes[i].x;
      for (var k = 0; k < v.length; k++) {
        if (xs[k] < lo || xs[k] > hi) continue;
        if (v[k] < ylo) ylo = v[k]; if (v[k] > yhi) yhi = v[k];
      }
    });
    if (!isFinite(ylo)) { ylo = 0; yhi = 1; }
    /* the residual (data - envelope) gets a band of its own under the spectrum, at true scale */
    var resBase = null, rr = 0;
    if (fit && S.fit.residual) {
      fit.forEach(function (fr) {
        if (!fr.res) return;
        for (var k = 0; k < fr.res.length; k++) {
          if (fr.res[k] === null || axes[0].x[k] < lo || axes[0].x[k] > hi) continue;
          rr = Math.max(rr, Math.abs(fr.res[k]));
        }
      });
      if (rr > 0) { resBase = ylo - rr * 1.6; ylo = resBase - rr * 1.3; }
    }
    var yp = (yhi - ylo) * 0.06 || 1;
    ylo -= yp; yhi += yp;

    /* end labels sit in a gutter to the right of a stack */
    var labels = items.map(function (s) { return V.traceLabel(s, S.data.files.length > 1); });
    var gutter = 14;
    if (stacked) {
      ctx.font = font(11);
      gutter = Math.min(150, Math.max.apply(null, labels.map(function (t) { return ctx.measureText(t).width; })) + 16);
    }
    var lay = { l: stacked ? 46 : 62, t: 30, w: 0, h: 0, lo: lo, hi: hi, dlo: dlo, dhi: dhi };
    lay.w = Math.max(50, W - lay.l - gutter);
    lay.h = Math.max(50, H - lay.t - 44);
    var invert = ax0.invert;
    var X = function (v) { return lay.l + (invert ? (hi - v) : (v - lo)) / (hi - lo) * lay.w; };
    var Y = function (v) { return lay.t + (1 - (v - ylo) / (yhi - ylo)) * lay.h; };
    lay.toX = function (pxv) { var f = (pxv - lay.l) / lay.w; return invert ? hi - f * (hi - lo) : lo + f * (hi - lo); };
    lay.X = X; lay.Y = Y; lay.ax = ax0;
    P.lay = lay; P.axes = axes; P.yoff = yoff; P.ys = ys; P.items = items; P.stacked = stacked;

    /* titles */
    ctx.textBaseline = 'alphabetic';
    ctx.fillStyle = C.fg; ctx.font = font(14, 'bold'); ctx.textAlign = 'left';
    ctx.fillText(g.name, lay.l, 20);
    var sub = n === 1 ? items[0].sample.name : n + ' spectra';
    ctx.fillStyle = C.muted; ctx.font = font(11); ctx.textAlign = 'right';
    ctx.fillText(sub, lay.l + lay.w, 20);

    /* x axis: line, ticks, labels */
    ctx.strokeStyle = C.muted; ctx.fillStyle = C.muted; ctx.lineWidth = 1;
    var by = lay.t + lay.h;
    ctx.beginPath(); ctx.moveTo(lay.l, by + 0.5); ctx.lineTo(lay.l + lay.w, by + 0.5); ctx.stroke();
    var xt = V.niceTicks(lo, hi, Math.max(3, Math.round(lay.w / 80))), xstep = xt.length > 1 ? xt[1] - xt[0] : 1;
    ctx.font = font(11); ctx.textAlign = 'center';
    xt.forEach(function (t) {
      var x = Math.round(X(t)) + 0.5;
      ctx.strokeStyle = C.grid; ctx.beginPath(); ctx.moveTo(x, lay.t); ctx.lineTo(x, by); ctx.stroke();
      ctx.strokeStyle = C.muted; ctx.beginPath(); ctx.moveTo(x, by); ctx.lineTo(x, by + 4); ctx.stroke();
      ctx.fillText(t.toFixed(V.decimals(xstep)), x, by + 17);
    });
    ctx.fillStyle = C.fg; ctx.font = font(12); ctx.textAlign = 'center';
    ctx.fillText(ax0.label + ' (' + ax0.units + ')', lay.l + lay.w / 2, by + 36);

    /* y axis: ticks for one spectrum or an overlay, a scale bar for a stack */
    ctx.strokeStyle = C.muted; ctx.fillStyle = C.muted;
    if (!stacked) {
      ctx.beginPath(); ctx.moveTo(lay.l + 0.5, lay.t); ctx.lineTo(lay.l + 0.5, by); ctx.stroke();
      ctx.font = font(11); ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      V.niceTicks(ylo, yhi, Math.max(3, Math.round(lay.h / 50))).forEach(function (t) {
        var y = Math.round(Y(t)) + 0.5;
        ctx.strokeStyle = C.grid; ctx.beginPath(); ctx.moveTo(lay.l, y); ctx.lineTo(lay.l + lay.w, y); ctx.stroke();
        ctx.strokeStyle = C.muted; ctx.beginPath(); ctx.moveTo(lay.l - 4, y); ctx.lineTo(lay.l, y); ctx.stroke();
        ctx.fillText(V.fmtY(t), lay.l - 7, y);
      });
      ctx.save(); ctx.translate(13, lay.t + lay.h / 2); ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = C.fg; ctx.font = font(12); ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
      var r0 = items[0].reg;
      ctx.fillText(S.norm === 'none' ? r0.ylabel + (r0.yunits ? ' (' + r0.yunits + ')' : '') : r0.ylabel + ' (normalised)', 0, 0);
      ctx.restore();
    } else {
      var bar = V.niceFloor((yhi - ylo) * 0.22), y0 = ylo + (yhi - ylo) * 0.06;
      ctx.lineWidth = 2;
      ctx.beginPath(); ctx.moveTo(lay.l - 8, Y(y0)); ctx.lineTo(lay.l - 8, Y(y0 + bar)); ctx.stroke();
      ctx.lineWidth = 1;
      ctx.save(); ctx.translate(lay.l - 14, (Y(y0) + Y(y0 + bar)) / 2); ctx.rotate(-Math.PI / 2);
      ctx.font = font(11); ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
      var u = S.norm === 'none' ? ' ' + (items[0].reg.yunits || '') : '';
      ctx.fillText((bar >= 1 ? Math.round(bar).toLocaleString('en-US') : String(bar)) + u, 0, 0);
      ctx.restore();
    }
    ctx.textBaseline = 'alphabetic';

    /* peak markers: the labels of every spectrum of the panel, the automatic survey
       labels when asked for, and the ones picked in this session */
    ctx.save();
    ctx.beginPath(); ctx.rect(lay.l, lay.t, lay.w, lay.h); ctx.clip();
    var drawnLabels = [];
    /* the user's own labels first, then the app's, then the automatic ones: a label that
       would sit on top of one already drawn keeps its line but not its text */
    panelMarks(g).map(function (m) {
      m.v = V.markerX(m, ax0);
      return m;
    }).filter(function (m) { return m.v !== null && m.v >= lo && m.v <= hi; })
      .sort(function (a, b) { return (b.mine - a.mine) || (a.auto - b.auto); }).forEach(function (m) {
      var x = X(m.v);
      var colour = m.tier === 'secondary' ? C.accent : m.tier === 'auger' ? C.auger
        : (m.mine ? C.accent : C.muted);
      ctx.strokeStyle = colour; ctx.globalAlpha = m.auto ? 0.6 : 1; ctx.setLineDash([2, 3]); ctx.beginPath();
      ctx.moveTo(x, lay.t); ctx.lineTo(x, by); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
      if (drawnLabels.some(function (o) { return Math.abs(o - x) < 11; })) return;
      drawnLabels.push(x);
      ctx.save(); ctx.translate(x, lay.t + 4); ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = colour; ctx.font = font(10); ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      ctx.fillText(m.label, 0, 0); ctx.restore();
    });

    /* the fit: background, components on top of it, envelope, residual */
    var fitPeaks = {};
    if (fit) drawFit(ctx, C, lay, X, Y, axes[0].x, fit, items[0], resBase, rr, font, { peaks: fitPeaks });
    if (sfits) {
      sfits.forEach(function (f, i) {
        if (f) drawFit(ctx, C, lay, X, Y, axes[i].x, f, items[i], null, 0, font, { yadd: i * step, stack: true, peaks: fitPeaks });
      });
    }

    /* traces */
    var endpts = [];
    items.forEach(function (s, i) {
      var xs = axes[i].x, v = yoff[i], sel = isSelected(s);
      ctx.strokeStyle = dataCol || cmap[s.id] || C.fg;
      ctx.lineWidth = sel ? 2.3 : (n > 12 ? 1 : 1.4);
      ctx.lineJoin = 'round';
      ctx.beginPath();
      for (var k = 0; k < xs.length; k++) {
        var x = X(xs[k]), y = Y(v[k]);
        if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.stroke();
      /* the right-hand end of the trace, for its label */
      var j = 0;
      for (var q = 1; q < xs.length; q++) if ((invert ? xs[q] < xs[j] : xs[q] > xs[j])) j = q;
      var a = Math.max(0, j - 2), b = Math.min(v.length, j + 3), sum = 0;
      for (q = a; q < b; q++) sum += v[q];
      endpts.push(Y(sum / (b - a)));
    });
    ctx.restore();
    if (fit && S.fit.components) fitLegend(ctx, C, lay, [items[0]], font, fitPeaks);
    else if (sfits && S.fit.components) fitLegend(ctx, C, lay, items.filter(function (s, i) { return sfits[i]; }), font, fitPeaks);

    /* trace labels: at the end of each trace of a stack, a legend otherwise */
    ctx.font = font(11); ctx.textBaseline = 'middle';
    if (stacked) {
      var every = Math.max(1, Math.ceil(n / 12)), sel = [], ids = [];
      items.forEach(function (s, i) { if (i % every === 0) { sel.push(endpts[i]); ids.push(i); } });
      var pos = V.dodge(sel, 14);
      ctx.textAlign = 'left';
      ids.forEach(function (i, k) {
        ctx.fillStyle = dataCol || cmap[items[i].id] || C.fg;
        ctx.fillText(labels[i], lay.l + lay.w + 6, Math.min(by - 4, Math.max(lay.t + 4, pos[k])));
      });
    } else if (n > 1) {
      var lx = lay.l + lay.w - 8, ly = lay.t + 10;
      ctx.textAlign = 'right';
      items.slice(0, 12).forEach(function (s, i) {
        ctx.fillStyle = cmap[s.id] || C.fg;
        ctx.fillText(labels[i], lx - 16, ly + i * 15);
        ctx.fillRect(lx - 12, ly + i * 15 - 1, 12, 2.5);
      });
    }
    ctx.textBaseline = 'alphabetic';

    /* the chosen end points of a "Range" normalisation */
    if (S.norm === 'range' && P.range) {
      ctx.strokeStyle = C.accent; ctx.lineWidth = 1; ctx.setLineDash([2, 3]);
      P.range.forEach(function (e) {
        var xe = axisEnergy(P, e);
        if (xe < Math.min(lo, hi) || xe > Math.max(lo, hi)) return;
        ctx.beginPath(); ctx.moveTo(Math.round(X(xe)) + 0.5, lay.t); ctx.lineTo(Math.round(X(xe)) + 0.5, by); ctx.stroke();
      });
      ctx.setLineDash([]);
    }

    /* crosshair and zoom rectangle */
    if (P.hover !== null && P.hover >= lay.l && P.hover <= lay.l + lay.w) {
      ctx.strokeStyle = C.accent; ctx.setLineDash([4, 3]); ctx.beginPath();
      ctx.moveTo(P.hover + 0.5, lay.t); ctx.lineTo(P.hover + 0.5, by); ctx.stroke(); ctx.setLineDash([]);
    }
    if (P.drag) {
      ctx.fillStyle = C.accent; ctx.globalAlpha = 0.15;
      ctx.fillRect(Math.min(P.drag.a, P.drag.b), lay.t, Math.abs(P.drag.b - P.drag.a), lay.h);
      ctx.globalAlpha = 1;
    }
  }

  /* every marker to draw on a panel, each with its own spectrum's photon energy;
     the same label at (almost) the same energy on several spectra is drawn once */
  function panelMarks(g) {
    var out = [], seen = {};
    var mark = function (be, label, kin, hv, auto, mine, tier) {
      var k = label + '|' + Math.round(be * 2) + '|' + (kin ? 'k' : 'b');
      if (seen[k]) return;
      seen[k] = true;
      out.push({ be: be, label: label, kin: !!kin, hv: hv, auto: auto, mine: mine, tier: tier || null });
    };
    g.items.forEach(function (s) {
      var lists = [[s.reg.markers || [], false, false], [S.ident.auto ? (s.reg.auto || []) : [], true, false],
                   [S.ident.extra[s.id] || [], false, true]];
      lists.forEach(function (l) {
        l[0].forEach(function (m) { mark(m.be, m.label, m.kin, s.reg.hv, l[1], l[2]); });
      });
      /* other candidate lines near each of this spectrum's own committed
         markers, when the Secondary/Auger toggles ask for them */
      if (S.ident.secondary || S.ident.auger) {
        (s.reg.markers || []).forEach(function (m) {
          if (m.kin || m.src) return;
          V.nearbyLines(m.be, S.ident.win, S.data.elements, s.reg.hv, m.label,
                        S.ident.secondary, S.ident.auger, 2, S.ident.split).forEach(function (x) {
            mark(x.be, x.label, false, s.reg.hv, false, false, x.tier);
          });
        });
      }
    });
    return out;
  }
  /* click a peak in identify mode: list the element lines near it */
  function identifyAt(P, xpx) {
    if (P.lay.ax.ratio) { S.ident.clicked = null; renderIdBox(); return; }   /* the line tables are binding energies */
    var v = P.lay.toX(xpx), item = P.items[0], hv = item.reg.hv;
    var be = P.lay.ax.label === 'Kinetic energy' ? (hv ? hv - v : null) : v;
    S.ident.clicked = be === null ? null : { be: be, item: item, hv: hv };
    renderIdBox();
  }
  function renderIdBox() {
    var box = clear($('idbox')), I = S.ident;
    box.hidden = !I.on;
    if (!I.on) return;
    var win = h('input', { type: 'number', min: '0.1', step: '0.5', value: String(I.win), 'aria-label': 'Window in eV', class: 'idwin' });
    win.addEventListener('change', function () { var v = parseFloat(win.value); I.win = v > 0 ? v : 2; renderIdBox(); });
    var sp = h('input', { type: 'checkbox', 'aria-label': 'Show spin-orbit components' });
    sp.checked = !!I.split;
    sp.addEventListener('change', function () { I.split = sp.checked; renderIdBox(); requestRender(); });
    box.appendChild(h('div', { class: 'controls' }, h('strong', { text: 'Identify peaks' }),
      h('label', { class: 'field' }, 'Window ± ', win, ' eV'),
      h('label', { class: 'field', title: 'Name a doublet by its components (2p3/2, 2p1/2) instead of once (2p)' }, sp, ' Spin-orbit components')));
    if (!I.clicked) {
      box.appendChild(h('p', { class: 'muted small', text: 'Click a peak on a plot to see which element lines lie near it. Line positions are approximate (chemical shifts of a few eV are normal).' }));
    } else {
      var c = V.candidates(I.clicked.be, I.win, S.data.elements, I.clicked.hv, I.split);
      box.appendChild(h('p', { class: 'small', text: 'Peak at ' + I.clicked.be.toFixed(2) + ' eV: ' + (c.length ? c.length + ' candidate line' + (c.length > 1 ? 's' : '') + ' within ± ' + I.win + ' eV (best first). Click one to label the peak.' : 'no line within ± ' + I.win + ' eV.') }));
      var row = h('div', { class: 'chips' });
      c.slice(0, 12).forEach(function (x) {
        var b = h('button', { type: 'button', class: 'chip', title: x.label + ' at ' + x.be.toFixed(1) + ' eV (' + (x.d >= 0 ? '+' : '') + x.d.toFixed(1) + ' eV from the peak)', text: x.label + '  ' + x.be.toFixed(1) + ' (' + (x.d >= 0 ? '+' : '') + x.d.toFixed(1) + ')' });
        b.addEventListener('click', function () {
          var id = I.clicked.item.id;
          (I.extra[id] = I.extra[id] || []).push({ be: I.clicked.be, label: x.label });
          renderIdBox(); requestRender();
        });
        row.appendChild(b);
      });
      box.appendChild(row);
    }
    var n = Object.keys(I.extra).reduce(function (a, k) { return a + I.extra[k].length; }, 0);
    if (n) {
      var clr = h('button', { type: 'button', text: 'Clear my ' + n + ' label' + (n > 1 ? 's' : '') });
      clr.addEventListener('click', function () { I.extra = {}; renderIdBox(); requestRender(); });
      box.appendChild(h('p', { class: 'small' }, clr, ' Labels picked here last for this session only; the app\'s own labels are kept in the workbook.'));
    }
  }

  /* a polyline through the points that have a value; a gap starts a new stroke */
  function strokeCurve(ctx, xs, ys, X, Y) {
    var pen = false;
    ctx.beginPath();
    for (var k = 0; k < xs.length; k++) {
      if (ys[k] === null || ys[k] === undefined) { pen = false; continue; }
      if (pen) ctx.lineTo(X(xs[k]), Y(ys[k])); else { ctx.moveTo(X(xs[k]), Y(ys[k])); pen = true; }
    }
    ctx.stroke();
  }
  /* the area between two curves over each run of points where both exist */
  function fillBetween(ctx, xs, top, lo, X, Y) {
    var k = 0, n = xs.length;
    while (k < n) {
      while (k < n && (top[k] === null || lo[k] === null)) k++;
      var a = k;
      while (k < n && top[k] !== null && lo[k] !== null) k++;
      if (k - a < 2) continue;
      ctx.beginPath();
      for (var i = a; i < k; i++) { if (i === a) ctx.moveTo(X(xs[i]), Y(top[i])); else ctx.lineTo(X(xs[i]), Y(top[i])); }
      for (i = k - 1; i >= a; i--) ctx.lineTo(X(xs[i]), Y(lo[i]));
      ctx.closePath(); ctx.fill();
    }
  }
  function drawFit(ctx, C, lay, X, Y, xs, fit, s, resBase, rr, font, opt) {
    /* opt.yadd: the trace's offset in a stack (added to every curve);
       opt.stack: the per-component ticks belong to the one-spectrum table */
    var yadd = opt && opt.yadd || 0, Yd = Y, peaks = opt && opt.peaks;
    if (yadd) Y = function (v) { return Yd(v + yadd); };
    ctx.lineJoin = 'round';
    fit.forEach(function (fr) {
      var rcol = rowColours(fr.row);
      var zero = xs.map(function () { return 0; });
      if (S.fit.background && fr.bg) {
        ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.setLineDash([5, 3]);
        strokeCurve(ctx, xs, fr.bg, X, Y); ctx.setLineDash([]);
      }
      if (S.fit.components) {
        V.drawnCurves(fr.row.components, fr.comps, S.fit.merge, function (j) { return !(opt && opt.stack) && S.fit.hidden[fr.ri + ':' + j]; }).forEach(function (e) {
          var cv = e.values, col = rcol[e.j] || '#888888';
          var key = V.stateKey(fr.row, e.j);
          if (peaks && !(key in peaks)) peaks[key] = V.peakAt(xs, cv);
          var lo = fr.bg || zero, shown = V.clipFloor(cv);
          var top = shown.map(function (v, k) { return v === null || lo[k] === null ? null : lo[k] + v; });
          ctx.fillStyle = col; ctx.globalAlpha = 0.35; fillBetween(ctx, xs, top, lo, X, Y); ctx.globalAlpha = 1;
          ctx.strokeStyle = col; ctx.lineWidth = 1; strokeCurve(ctx, xs, top, X, Y);
        });
      }
      if (S.fit.envelope && fr.env) {
        ctx.strokeStyle = C.fg; ctx.lineWidth = 1.4; strokeCurve(ctx, xs, fr.env, X, Y);
      }
      if (resBase !== null && fr.res) {
        var res = fr.res.map(function (v) { return v === null ? null : resBase + v; });
        ctx.strokeStyle = C.muted; ctx.lineWidth = 0.6; ctx.setLineDash([2, 3]);
        ctx.beginPath(); ctx.moveTo(lay.l, Y(resBase)); ctx.lineTo(lay.l + lay.w, Y(resBase)); ctx.stroke(); ctx.setLineDash([]);
        ctx.strokeStyle = C.muted; ctx.lineWidth = 1; strokeCurve(ctx, xs, res, X, Y);
        ctx.fillStyle = C.muted; ctx.font = font(10); ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
        ctx.fillText('Residual (data − envelope)', lay.l + 6, Y(resBase + rr) - 4);
      }
    });
    ctx.lineWidth = 1;
  }
  /* the states of the fit, top left of the plot; a long list is left to the table */
  function fitLegend(ctx, C, lay, list, font, peaks) {
    var cols = fitColours(), st = V.fitStatesOf(list.map(function (s) { return s.reg; }), cols.length);
    if (!st.length || st.length > 6) return;
    var labels = V.legendLabels(st, peaks);
    ctx.font = font(11); ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    st.forEach(function (x, i) {
      var y = lay.t + 12 + i * 15;
      ctx.fillStyle = cols[x.slot % cols.length]; ctx.globalAlpha = 0.5; ctx.fillRect(lay.l + 8, y - 5, 10, 10); ctx.globalAlpha = 1;
      ctx.fillStyle = C.fg;
      ctx.fillText(labels[i], lay.l + 24, y);
    });
    ctx.textBaseline = 'alphabetic';
  }

  function onMove(P, e) {
    var lay = P.lay;
    if (!lay) return;
    var x = px(P, e), y = py(P, e);
    if (P.drag) P.drag.b = Math.max(lay.l, Math.min(lay.l + lay.w, x));
    if (x < lay.l || x > lay.l + lay.w || y < lay.t || y > lay.t + lay.h) {
      P.hover = null; P.readout.textContent = ''; redraw(P); return;
    }
    P.hover = x;
    var v = lay.toX(x), r0 = P.items[0].reg, a0 = lay.ax;
    var parts = V.readoutParts(v, a0, r0);
    var best = null, bd = Infinity;
    P.items.forEach(function (s, i) {
      var yv = V.interp(P.axes[i].x, P.yoff[i], v);
      if (yv === null) return;
      var d = Math.abs(lay.Y(yv) - y);
      if (d < bd) { bd = d; best = { s: s, i: i, raw: V.interp(P.axes[i].x, s.y, v) }; }
    });
    if (best) {
      parts.push((P.items.length > 1 ? V.traceLabel(best.s, S.data.files.length > 1) + ': ' : '') +
        V.fmtY(best.raw) + (best.s.reg.yunits ? ' ' + best.s.reg.yunits : ''));
    }
    P.readout.textContent = parts.join('   ·   ');
    redraw(P);
  }

  /* ---------------------------------------------------------------- tabs */
  var TABS = [['plot', 'Spectra'], ['quant', 'Quantification'], ['depth', 'Depth profile'], ['figures', 'Figures'], ['meta', 'Metadata'],
              ['notes', 'Notes'], ['methods', 'Methods'], ['holder', 'Holder'],
              ['cameras', 'Camera images'], ['maps', 'SnapMaps'], ['imaging', 'Image maps']];
  function availableTabs() {
    var d = S.data;
    return TABS.filter(function (t) {
      if (t[0] === 'figures') return d.figures.length > 0;
      if (t[0] === 'quant') return V.quantGroups(S.specs).length > 0 ||
        d.samples.some(function (sm) { return !!sm.casaxps; });
      if (t[0] === 'depth') return profileSamples().length > 0;
      if (t[0] === 'holder') return d.holders.length > 0;
      if (t[0] === 'cameras') return (d.cameras || []).length > 0;
      if (t[0] === 'maps') return (d.maps || []).length > 0;
      if (t[0] === 'imaging') return (d.imaging || []).length > 0;
      if (t[0] === 'methods') return !!d.methods.trim();
      return true;
    });
  }
  function buildTabs() {
    var nav = clear($('tabs'));
    availableTabs().forEach(function (t) {
      var b = h('button', { type: 'button', class: 'tab-btn', role: 'tab', id: 'tabbtn-' + t[0], text: t[1] });
      b.addEventListener('click', function () { showTab(t[0]); });
      nav.appendChild(b);
    });
  }
  function showTab(name) {
    S.tab = name;
    TABS.forEach(function (t) {
      var sec = $('tab-' + t[0]), btn = $('tabbtn-' + t[0]);
      if (sec) sec.hidden = t[0] !== name;
      if (btn) btn.setAttribute('aria-selected', t[0] === name ? 'true' : 'false');
    });
    if (name === 'plot') requestRender();
    redrawTab();
    if (name === 'meta') renderMeta();
    if (name === 'depth') renderDepth();
    if (name === 'quant') renderQuant();
  }
  function redrawTab() {
    if (S.tab === 'depth') drawDepth();
    else if (S.tab === 'holder') drawHolder();
    else if (S.tab === 'cameras') drawCamera();
    else if (S.tab === 'maps') { if (S.M.id) drawMapView(); else if ((S.data.maps || []).length) openMap(S.data.maps[0].id); }
    else if (S.tab === 'imaging') { if (S.I.id) drawImaging(); else if ((S.data.imaging || []).length) openImage(S.data.imaging[0].id, true); }
  }

  /* ------------------------------------------------------- quantification tab */
  /* A sample with its own CasaXPS-exported quantification (`sm.casaxps`,
     see casaquant.py) is preferred over its fit-derived breakdown, so it is
     left out of the fit-derived table below and rendered separately. */
  function renderQuant() {
    var box = clear($('tab-quant'));
    var casaxpsSamples = S.data.samples.filter(function (sm) { return !!sm.casaxps; });
    var all = V.quantGroups(S.specs);
    if (!all.length && !casaxpsSamples.length) return;
    var q = S.q, withFit = {};
    all.forEach(function (g) { withFit[g.sid.split('#')[0]] = true; });
    if (all.length) renderFitQuant(box, all, q);
    casaxpsSamples.forEach(function (sm) { renderCasaxpsQuant(box, sm, !!withFit[sm.id]); });
  }
  function renderFitQuant(box, all, q) {
    var hasT = all.some(function (g) { return g.entries.some(function (e) { return e.row.area_t !== null && e.row.area_t !== undefined; }); });
    var rsfTable = q.rsfLibrary ? (S.data.rsf || []) : null;
    var casaOn = !!S.data.casa_numbers && V.quantSource.casa;
    box.appendChild(h('p', { class: 'muted small', text: casaOn
      ? 'Atomic % are CasaXPS\'s own (Quant_regions.txt for the high-resolution regions, Quant_survey.txt for the survey scan), shared out ' +
        'over the ticked regions of the same sample. The survey and the regions are separate totals. A region the files have no row for is left out and says so.'
      : 'Atomic % = (region area ÷ RSF) as a share of the ticked regions of the same sample. Areas and RSFs are ' +
        'CasaXPS\'s own, read from the fitted VAMAS file; nothing here is refitted. A region without an RSF is left out and says so. ' +
        'A survey scan is its own total, never pooled with the high-resolution regions.' }));
    var ccb = null;
    if (S.data.casa_numbers) {
      ccb = h('input', { type: 'checkbox', id: 'q-casa' });
      ccb.checked = V.quantSource.casa;
      ccb.addEventListener('change', function () {
        V.quantSource.casa = ccb.checked;
        /* the page's own default ticks (a non-standard line unticked) belong to the recomputed numbers only */
        Object.keys(q.seeded).forEach(function (k) { delete q.include[k]; });
        q.seeded = {};
        renderQuant(); renderDepth();
      });
    }
    var tcb = h('input', { type: 'checkbox', id: 'q-trans' });
    tcb.checked = q.transmission && hasT; tcb.disabled = !hasT;
    tcb.addEventListener('change', function () { q.transmission = tcb.checked; renderQuant(); });
    var rsel = h('select', { 'aria-label': 'RSF fallback for regions with no recorded sensitivity factor' });
    [['', 'Off'], ['scofield', 'Scofield'], ['scofield_tpp2m', 'Scofield + TPP-2M'], ['scofield_tpp2m_casa', 'Scofield + TPP-2M (CasaXPS)'],
     ['scofield_ke06', 'Scofield × KE^0.6'], ['kratos_f1s', 'Kratos Axis F1s']].forEach(function (opt) {
      var o = h('option', { value: opt[0], text: opt[1] });
      if (opt[0] === q.rsfLibrary) o.selected = true;
      rsel.appendChild(o);
    });
    rsel.addEventListener('change', function () { q.rsfLibrary = rsel.value; renderQuant(); });
    var dl = h('button', { type: 'button', text: 'Download quantification.csv' });
    dl.addEventListener('click', function () { saveText('quantification.csv', V.quantCsv(all, q.include, q.transmission && hasT, rsfTable, q.rsfLibrary)); });
    box.appendChild(h('div', { class: 'controls' },
      ccb ? h('label', { class: 'field', title: 'Use the percentages CasaXPS exported (Quant_regions.txt / Quant_survey.txt); untick to recompute them from the fits' }, ccb, ' CasaXPS\'s own numbers') : null,
      h('label', { class: 'field', title: hasT ? 'Divide the spectrometer transmission function out of each region area' : 'These files carry no transmission function' }, tcb, ' Divide out the transmission function'),
      h('label', { class: 'field', title: 'A region with no recorded RSF gets one from this reference library instead — marked as a substitute, never shown as though it were the file’s own' }, 'RSF fallback ', rsel),
      dl));
    var bySample = [], seen = {};
    all.forEach(function (g) { if (!seen[g.sid]) { seen[g.sid] = []; bySample.push(seen[g.sid]); } seen[g.sid].push(g); });
    bySample.forEach(function (gs) {
      var sid = gs[0].sid, cur = q.level[sid];
      var g = gs.filter(function (x) { return String(x.level) === String(cur); })[0] || gs[0];
      /* with CasaXPS's own numbers the ticks are the user's choice (CasaXPS counted Pt 4d and Pt 4f both) */
      var gCasa = g.entries.some(function (e) { return V.rowHasCasa(e.row); });
      var seed = gCasa ? {} : V.preferredDefaults(g.entries, q.include, rsfTable, q.rsfLibrary);
      Object.keys(seed).forEach(function (key) { if (!(key in q.include)) { q.include[key] = seed[key]; q.seeded[key] = true; } });
      box.appendChild(h('h2', { text: g.sample || '(unnamed)' }));
      if (gs.length > 1) {
        var sel = h('select', { 'aria-label': 'Depth level' });
        gs.forEach(function (x) {
          var o = h('option', { value: String(x.level), text: 'Level ' + x.level + (x.etch !== null && x.etch !== undefined ? ' (' + +x.etch.toPrecision(6) + ' s)' : '') + V.tiltTag(x.tilt) });
          if (x === g) o.selected = true;
          sel.appendChild(o);
        });
        sel.addEventListener('change', function () { q.level[sid] = sel.value; renderQuant(); });
        box.appendChild(h('div', { class: 'controls' }, h('label', { class: 'field' }, 'Depth level ', sel)));
      }
      var res = V.quantNormalise(g.entries.map(function (e) { return e.row; }),
        g.entries.map(function (e) { return q.include[e.key] !== false; }), q.transmission && hasT,
        rsfTable, q.rsfLibrary);
      var tb = h('tbody');
      g.entries.forEach(function (e, i) {
        var row = e.row, x = res[i], off = q.include[e.key] === false;
        var cb = h('input', { type: 'checkbox', 'aria-label': 'Include ' + row.region });
        cb.checked = !off;
        cb.addEventListener('change', function () {
          q.include[e.key] = cb.checked; delete q.seeded[e.key];
          /* an element counts from one line: ticking one replaces the element's other lines */
          if (cb.checked) V.siblings(g.entries, e.key).forEach(function (k) { q.include[k] = false; delete q.seeded[k]; });
          renderQuant();
        });
        var area = q.transmission && hasT && row.area_t !== null && row.area_t !== undefined ? row.area_t : row.area;
        var name = row.region + (e.spectrum !== row.region ? '  (' + e.spectrum + ')' : '');
        var rsfCell = x.rsfSource && x.rsfSource !== 'component'
          ? sig6(x.rsfValue) + ' (' + (V.RSF_LIBRARY_SHORT[x.rsfSource] || x.rsfSource) + ', ' + x.rsfAnode + ' Kα)'
          : (row.rsf ? String(+row.rsf.toPrecision(4)) : '');
        tb.appendChild(h('tr', { class: off ? 'off' : '' },
          h('td', null, cb), h('td', { text: name }), h('td', { text: row.background }),
          h('td', { class: 'num', text: rsfCell }),
          h('td', { class: 'num', text: area === null || area === undefined ? '' : Math.round(area).toLocaleString('en-US') + (row.basis === 'components' ? ' *' : '') }),
          h('td', { class: 'num', text: x.corrected === null ? '' : (V.rowHasCasa(row) ? x.corrected.toFixed(2) : x.areaN ? String(+x.corrected.toPrecision(4)) : Math.round(x.corrected).toLocaleString('en-US')) }),
          h('td', { class: 'num', text: x.at === null ? (x.why && x.why !== 'not included' ? x.why : '') : x.at.toFixed(1) })));
        if (x.at !== null) {
          V.quantStates(row, x.at).forEach(function (st) {
            tb.appendChild(h('tr', { class: 'state' }, h('td'), h('td', { text: '↳ ' + st.name }), h('td'), h('td'),
              h('td', { class: 'num', text: (100 * st.frac).toFixed(0) + ' % of region' }), h('td'), h('td', { class: 'num', text: st.at.toFixed(1) })));
          });
        }
      });
      var head = h('tr', null, h('th'), h('th', { text: 'Region' }), h('th', { text: 'Background' }), h('th', { class: 'num', text: 'RSF' }),
        h('th', { class: 'num', text: 'Area (counts/s·eV)' }), h('th', { class: 'num', text: gCasa ? 'CasaXPS %At' : res.some(function (x) { return x.areaN; }) ? 'Area (N)' : 'Area ÷ RSF' }), h('th', { class: 'num', text: 'at %' }));
      box.appendChild(h('div', { class: 'scroll' }, h('table', { class: 'grid quant' }, h('thead', null, head), tb)));
      if (g.entries.some(function (e) { return e.row.basis === 'components'; })) {
        box.appendChild(h('p', { class: 'muted small', text: '* the sum of the fitted components, because the background of that region is not reproduced here.' }));
      }
      var reg = g.entries.length > 1 && g.entries.some(function (e) { return e.row.region === g.entries[0].row.region && e !== g.entries[0]; });
      if (reg) box.appendChild(h('p', { class: 'muted small', text: 'The same region appears more than once (for example from a survey and from its own scan): untick one to avoid counting it twice.' }));
      if (Object.keys(seed).length) {
        box.appendChild(h('p', { class: 'muted small', text: 'A non-standard line of the same element (e.g. a 4d region where 4f is also fitted) is unticked by default — the standard line for quantification; re-tick it if you want both counted.' }));
      }
      if (g.kind === 'survey') {
        box.appendChild(h('p', { class: 'muted small', text: 'The survey scan is quantified on its own; it is never added to the high-resolution total.' }));
      }
      if (!q.rsfLibrary && res.some(function (x) { return x.why === 'no RSF'; })) {
        box.appendChild(h('p', { class: 'muted small', text: 'A region here has no recorded sensitivity factor and is left out of the total — try the RSF fallback dropdown above.' }));
      }
    });
    renderRepeatGroups(box, all, q, hasT, rsfTable);
  }
  /* the repeat groups the app saved (payload.repeat_groups), worked out from the ticks above */
  function renderRepeatGroups(box, all, q, hasT, rsfTable) {
    var groups = V.repShown(V.repCompute(all, S.data.repeat_groups, q.include, q.transmission && hasT, rsfTable, q.rsfLibrary));
    if (!groups.length) return;
    box.appendChild(h('h2', { text: 'Repeat groups' }));
    var dl = h('button', { type: 'button', text: 'Download quantification_repeat_groups.csv' });
    dl.addEventListener('click', function () { saveText('quantification_repeat_groups.csv', V.repCsv(groups)); });
    box.appendChild(h('p', { class: 'muted small', text: 'The mean and standard deviation (n − 1) of the atomic % over the samples of each group, ' +
      'each from that sample\'s own composition above, with the regions ticked there. n is the number of samples in which the region or ' +
      'state was found; a mean over one sample has no standard deviation.' }));
    box.appendChild(h('div', { class: 'controls' }, dl));
    groups.forEach(function (g) {
      box.appendChild(h('h3', { text: g.name + ': ' + g.kindText + ', ' + g.members.length + ' samples' }));
      var t = V.repTable(g, V.REPEAT_MAX_MEMBERS);
      var head = h('tr');
      t.header.forEach(function (c, i) { head.appendChild(h('th', { class: i >= 2 ? 'num' : '', text: c })); });
      var tb = h('tbody');
      t.rows.forEach(function (r) {
        var tr = h('tr', { class: (r.kind === 'state' ? 'state ' : '') + (r.partial ? 'partial' : '') });
        r.cells.forEach(function (c, i) { tr.appendChild(h('td', { class: i >= 2 ? 'num' : '', text: i === 0 ? c.replace(/^ +/, r.kind === 'state' ? '↳ ' : '') : c })); });
        tb.appendChild(tr);
      });
      box.appendChild(h('div', { class: 'scroll' }, h('table', { class: 'grid quant' }, h('thead', null, head), tb)));
      if (g.members.length > V.REPEAT_MAX_MEMBERS) {
        box.appendChild(h('p', { class: 'muted small', text: 'The values of the individual samples are in the CSV.' }));
      }
      g.notes.forEach(function (n) { box.appendChild(h('p', { class: 'muted small', text: n })); });
    });
  }
  function fmtPct(v) { return v === null || v === undefined ? '' : v.toFixed(2); }
  function fmtNum(v) { return v === null || v === undefined ? '' : String(+v.toPrecision(6)); }
  /* `csvRows` is [header, ...rows] (a V.casaxps*Rows() result); `dispRows`
     the same rows formatted for on-screen display. */
  function casaxpsTable(box, title, csvRows, dispRows, csvName) {
    if (csvRows.length <= 1) return;
    var header = csvRows[0];
    box.appendChild(h('h3', { text: title }));
    var head = h('tr');
    header.forEach(function (c, i) { head.appendChild(h('th', { class: i > 0 ? 'num' : '', text: c })); });
    var tb = h('tbody');
    dispRows.forEach(function (r) {
      var tr = h('tr');
      r.forEach(function (c, i) { tr.appendChild(h('td', { class: i > 0 ? 'num' : '', text: c })); });
      tb.appendChild(tr);
    });
    box.appendChild(h('div', { class: 'scroll' }, h('table', { class: 'grid quant' }, h('thead', null, head), tb)));
    var dl = h('button', { type: 'button', text: 'Download ' + csvName });
    dl.addEventListener('click', function () { saveText(csvName, V.casaxpsCsv(csvRows)); });
    box.appendChild(h('div', { class: 'controls' }, dl));
  }
  /* one sample's CasaXPS-exported quantification (`sm.casaxps`): three
     independent flat tables, shown exactly as CasaXPS wrote them -- no fit,
     no recomputed atomic percent (see casaquant.py for why they are not
     nested one inside another). */
  function renderCasaxpsQuant(box, sm, hasFit) {
    var cq = sm.casaxps, base = V.safeName(sm.name || 'sample');
    box.appendChild(h('h2', { text: (sm.name || '(unnamed)') + (hasFit ? ' — CasaXPS tables as exported' : '') }));
    box.appendChild(h('p', { class: 'muted small', text: hasFit
      ? 'The tables CasaXPS exported for this sample (Quant_survey.txt / Quant_regions.txt / Quant_Dparam.txt), as written. ' +
        'The percentages above are drawn from them for the regions ticked there.'
      : 'Quantification for this sample is CasaXPS\'s own exported result ' +
        '(Quant_survey.txt / Quant_regions.txt / Quant_Dparam.txt), not recomputed from an embedded fit.' }));
    casaxpsTable(box, 'Survey (% concentration)', V.casaxpsSurveyRows(cq),
      (cq.survey || []).map(function (r) { return [r.element, fmtPct(r.pct)]; }),
      base + '_survey.csv');
    casaxpsTable(box, 'Regions (% atomic concentration)', V.casaxpsRegionsRows(cq),
      (cq.regions || []).map(function (r) { return [r.name, fmtNum(r.position), fmtPct(r.at_pct)]; }),
      base + '_regions.csv');
    casaxpsTable(box, 'D parameter', V.casaxpsDparamRows(cq),
      (cq.dparam || []).map(function (r) { return [r.name, fmtNum(r.fwhm)]; }),
      base + '_dparam.csv');
  }

  /* ---------------------------------------------------- depth profile tab */
  var DEPTH_MODES = [['element', 'Composition (at %)'], ['state', 'Chemical states (at %)'],
                     ['share', 'State share of its element (%)'], ['peak', 'Peak maximum']];
  /* the samples that have a depth profile: at least two distinct levels */
  function profileSamples() {
    var out = [];
    S.data.samples.forEach(function (sm) {
      var lv = [];
      sm.regions.forEach(function (r) { if (r.level !== null && r.level !== undefined && lv.indexOf(r.level) < 0) lv.push(r.level); });
      if (lv.length > 1) out.push(sm);
    });
    return out;
  }
  function profileOf(sm, mode) {
    var specs = S.specs.filter(function (s) { return s.sample === sm && s.reg.level !== null && s.reg.level !== undefined; });
    var infoAt = {};
    specs.forEach(function (s) { if (!infoAt[s.reg.level]) infoAt[s.reg.level] = V.levelInfo(s.reg); });
    var prof;
    if (mode === 'peak') prof = V.peakMaxSeries(specs);
    else {
      var gs = V.quantGroups(specs).filter(function (g) { return g.level !== null; }).sort(function (a, b) { return a.level - b.level; });
      prof = V.profile(gs, mode, S.q.include, S.q.transmission);
    }
    return { prof: prof, infos: prof.levels.map(function (l) { return infoAt[l]; }), specs: specs };
  }
  function renderDepth() {
    var box = clear($('tab-depth')), sms = profileSamples();
    if (!sms.length) return;
    var d = S.d;
    if (sms.indexOf(d.sample) < 0) d.sample = sms[0];
    var hasFit = V.quantGroups(S.specs.filter(function (s) { return s.sample === d.sample; })).length > 0;
    if (!hasFit && d.mode !== 'peak') d.mode = 'peak';
    var res = profileOf(d.sample, d.mode), axes = V.profileAxes(res.infos);
    if (!axes.length) axes = [{ id: 'level', label: 'Level', values: res.prof.levels }];
    if (!axes.some(function (a) { return a.id === d.axis; })) d.axis = axes[0].id;
    var axis = axes.filter(function (a) { return a.id === d.axis; })[0];

    var ctl = h('div', { class: 'controls' });
    if (sms.length > 1) {
      var ssel = h('select', { 'aria-label': 'Sample' });
      sms.forEach(function (sm) { var o = h('option', { value: sm.id, text: sm.name || '(unnamed)' }); if (sm === d.sample) o.selected = true; ssel.appendChild(o); });
      ssel.addEventListener('change', function () { d.sample = sms.filter(function (s) { return s.id === ssel.value; })[0]; renderDepth(); });
      ctl.appendChild(h('label', { class: 'field' }, 'Sample ', ssel));
    }
    var msel = h('select', { 'aria-label': 'Show' });
    DEPTH_MODES.forEach(function (m) {
      var o = h('option', { value: m[0], text: m[1] }); if (m[0] === d.mode) o.selected = true;
      if (m[0] !== 'peak' && !hasFit) o.disabled = true;
      msel.appendChild(o);
    });
    msel.addEventListener('change', function () { d.mode = msel.value; renderDepth(); });
    ctl.appendChild(h('label', { class: 'field' }, 'Show ', msel));
    var xsel = h('select', { 'aria-label': 'Horizontal axis' });
    axes.forEach(function (a) { var o = h('option', { value: a.id, text: a.label }); if (a === axis) o.selected = true; xsel.appendChild(o); });
    xsel.addEventListener('change', function () { d.axis = xsel.value; renderDepth(); });
    ctl.appendChild(h('label', { class: 'field' }, 'Against ', xsel));
    var dl = h('button', { type: 'button', text: 'Download depth_profile.csv' });
    dl.addEventListener('click', function () {
      saveText('depth_profile.csv', V.profileTable(res.prof, res.infos).map(function (r) { return r.map(V.csvField).join(','); }).join('\r\n') + '\r\n');
    });
    ctl.appendChild(dl);
    box.appendChild(ctl);
    var why = [];
    if (d.mode !== 'peak') why.push('Uses the regions ticked in the Quantification tab' + (S.q.transmission ? ', with the transmission function divided out' : '') + '.');
    if (axes.length && axes[0].id === 'level' && res.infos.some(function (i) { return i.etch !== null && i.etch !== undefined; })) {
      why.push('Etch times are all the same or not recorded, so the levels are shown by number.');
    } else if (!axes.some(function (a) { return a.id === 'depth'; })) {
      why.push('Enter the etch rate in the app (Sputter settings) to plot against depth.');
    }
    box.appendChild(h('p', { class: 'muted small', text: why.join(' ') }));
    if (!res.prof.series.length) {
      box.appendChild(h('p', { class: 'empty', text: 'Nothing to plot here: none of the ticked regions has an RSF and an area.' }));
      d.last = null;
      return;
    }
    var cv = h('canvas', { 'aria-label': 'Depth profile', role: 'img', id: 'depthCanvas' });
    var read = h('div', { class: 'readout', id: 'depthRead' });
    box.appendChild(h('div', { class: 'panel depth-panel' }, cv, read));
    d.last = { canvas: cv, read: read, res: res, axis: axis, hover: null };
    cv.addEventListener('mousemove', function (e) { d.last.hover = nearestLevel(d.last, e); depthReadout(d.last); drawDepth(); });
    cv.addEventListener('mouseleave', function () { d.last.hover = null; read.textContent = ''; drawDepth(); });
    cv.addEventListener('click', function (e) {
      var i = nearestLevel(d.last, e);
      if (i !== null) gotoLevel(d.sample, res.prof.levels[i]);
    });
    var rows = V.profileTable(res.prof, res.infos), tb = h('table', { class: 'grid quant' });
    rows.forEach(function (r, i) {
      var tr = h('tr');
      r.forEach(function (c) { tr.appendChild(h(i ? 'td' : 'th', { class: 'num', text: c })); });
      tb.appendChild(tr);
    });
    box.appendChild(h('div', { class: 'scroll' }, tb));
    drawDepth();
  }
  function nearestLevel(L, e) {
    if (!L || !L.pts) return null;
    var x = e.clientX - L.canvas.getBoundingClientRect().left, best = null, bd = Infinity;
    L.pts.forEach(function (px_, i) { var dd = Math.abs(px_ - x); if (dd < bd) { bd = dd; best = i; } });
    return bd < 40 ? best : null;
  }
  function depthReadout(L) {
    if (L.hover === null) { L.read.textContent = ''; return; }
    var i = L.hover, info = L.res.infos[i], ax = L.axis;
    var parts = ['Level ' + info.level + (ax.id !== 'level' ? ' · ' + ax.label + ' ' + sig6(ax.values[i]) : '')];
    L.res.prof.series.forEach(function (s) { if (s.values[i] !== null) parts.push(s.name + ' ' + V.fmtY(s.values[i])); });
    L.read.textContent = parts.join('   ·   ') + '   (click to open this level)';
  }
  function gotoLevel(sm, level) {
    var ids = sm.regions.map(function (r) { return r.id; });
    var lv = [];
    sm.regions.forEach(function (r) { if (r.level !== null && r.level !== undefined && lv.indexOf(r.level) < 0) lv.push(r.level); });
    lv.sort(function (a, b) { return a - b; });
    S.levelOn = true; S.levelIdx = Math.max(0, lv.indexOf(level));
    $('levelOn').checked = true;
    tickOnly(ids);
    showTab('plot');
  }
  function drawDepth() {
    var L = S.d.last;
    if (!L || S.tab !== 'depth') return;
    var cv = L.canvas, W = cv.clientWidth, H = cv.clientHeight, C = colours();
    if (!W || !H) return;
    var dpr = G.devicePixelRatio || 1;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    var ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
    var font = function (n, w) { return (w || '') + ' ' + n + 'px system-ui, "Segoe UI", Helvetica, Arial, sans-serif'; };
    var xs = L.axis.values.map(Number), cyc = cycle(), series = L.res.prof.series;
    var xlo = Math.min.apply(null, xs), xhi = Math.max.apply(null, xs);
    if (!(xhi > xlo)) { xlo -= 1; xhi += 1; }
    var xp = (xhi - xlo) * 0.04; xlo -= xp; xhi += xp;
    var yhi = 0;
    series.forEach(function (s) { s.values.forEach(function (v) { if (v !== null && v > yhi) yhi = v; }); });
    yhi = yhi > 0 ? yhi * 1.08 : 1;
    var gutter = 190, lay = { l: 64, t: 16, w: Math.max(60, W - 64 - gutter), h: Math.max(60, H - 16 - 46) };
    var X = function (v) { return lay.l + (v - xlo) / (xhi - xlo) * lay.w; }, Y = function (v) { return lay.t + (1 - v / yhi) * lay.h; };
    L.pts = xs.map(X);
    ctx.strokeStyle = C.muted; ctx.fillStyle = C.muted; ctx.lineWidth = 1; ctx.font = font(11);
    ctx.beginPath(); ctx.moveTo(lay.l + 0.5, lay.t); ctx.lineTo(lay.l + 0.5, lay.t + lay.h); ctx.lineTo(lay.l + lay.w, lay.t + lay.h + 0.5); ctx.stroke();
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    V.niceTicks(0, yhi, Math.max(3, Math.round(lay.h / 50))).forEach(function (t) {
      var y = Math.round(Y(t)) + 0.5;
      ctx.strokeStyle = C.grid; ctx.beginPath(); ctx.moveTo(lay.l, y); ctx.lineTo(lay.l + lay.w, y); ctx.stroke();
      ctx.fillStyle = C.muted; ctx.fillText(V.fmtY(t), lay.l - 6, y);
    });
    ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
    var ticks = V.niceTicks(xlo, xhi, Math.max(3, Math.round(lay.w / 90)));
    ticks.forEach(function (t) { ctx.fillStyle = C.muted; ctx.fillText(V.fmtY(t), X(t), lay.t + lay.h + 16); });
    ctx.fillStyle = C.fg; ctx.font = font(12);
    ctx.fillText(L.axis.label, lay.l + lay.w / 2, lay.t + lay.h + 36);
    var mode = S.d.mode, r0 = L.res.specs[0] ? L.res.specs[0].reg : {};
    var ylab = mode === 'peak' ? 'Peak maximum' + (r0.yunits ? ' (' + r0.yunits + ')' : '') : mode === 'share' ? 'Percent of the element' : 'Atomic %';
    ctx.save(); ctx.translate(14, lay.t + lay.h / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(ylab, 0, 0); ctx.restore();
    series.forEach(function (s, k) {
      var col = cyc[k % cyc.length], pen = false;
      ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = 1.6; ctx.lineJoin = 'round';
      ctx.beginPath();
      s.values.forEach(function (v, i) {
        if (v === null) { pen = false; return; }
        if (pen) ctx.lineTo(X(xs[i]), Y(v)); else { ctx.moveTo(X(xs[i]), Y(v)); pen = true; }
      });
      ctx.stroke();
      s.values.forEach(function (v, i) {
        if (v === null) return;
        ctx.beginPath(); ctx.arc(X(xs[i]), Y(v), L.hover === i ? 4.5 : (xs.length > 30 ? 1.8 : 3), 0, 6.2832); ctx.fill();
      });
    });
    if (L.hover !== null) {
      ctx.strokeStyle = C.accent; ctx.setLineDash([4, 3]); ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(X(xs[L.hover]) + 0.5, lay.t); ctx.lineTo(X(xs[L.hover]) + 0.5, lay.t + lay.h); ctx.stroke(); ctx.setLineDash([]);
    }
    ctx.font = font(11); ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    series.slice(0, 16).forEach(function (s, k) {
      var y = lay.t + 8 + k * 16, x = lay.l + lay.w + 14;
      ctx.fillStyle = cyc[k % cyc.length]; ctx.fillRect(x, y - 1.5, 14, 3);
      ctx.fillStyle = C.fg; ctx.fillText(s.name.length > 24 ? s.name.slice(0, 23) + '…' : s.name, x + 20, y);
    });
    ctx.textBaseline = 'alphabetic';
  }

  function renderFigures() {
    var box = clear($('tab-figures'));
    S.data.figures.forEach(function (f, i) {
      var fig = h('figure');
      f.pages.forEach(function (src, k) {
        var img = h('img', { src: src, alt: V.figureTitle(i + 1, f.name, ': ') });
        fig.appendChild(img);
        fig.appendChild(h('div', null, h('a', { href: src, download: 'figure_' + (i + 1) + (f.pages.length > 1 ? '_p' + (k + 1) : '') + '.png', text: 'Download PNG' })));
      });
      fig.appendChild(h('figcaption', null, h('strong', { text: V.figureTitle(i + 1, f.name) }), f.caption ? '\n' + f.caption : ''));
      box.appendChild(fig);
    });
  }

  function kvTable(pairs) {
    var t = h('table', { class: 'kv' });
    pairs.forEach(function (p) { t.appendChild(h('tr', null, h('th', { text: p[0] }), h('td', { text: p[1] }))); });
    return t;
  }
  function renderMeta() {
    var box = clear($('tab-meta')), sel = S.selected;
    if (!sel) {
      box.appendChild(h('p', { class: 'muted', text: 'Select a sample or a spectrum in the list to see its acquisition metadata.' }));
      return;
    }
    if (sel.kind === 'region') {
      var s = S.byId[sel.id];
      box.appendChild(h('h2', { text: (s.sample.name ? s.sample.name + ' – ' : '') + s.name }));
      box.appendChild(kvTable(Object.keys(s.reg.meta).map(function (k) { return [k, s.reg.meta[k]]; })));
      if (s.reg.note) box.appendChild(h('p', { class: 'note', text: 'Note: ' + s.reg.note }));
      return;
    }
    var sm = S.data.samples[+sel.id.slice(1)];
    box.appendChild(h('h2', { text: sm.name || '(unnamed)' }));
    var rows = sm.regions.map(function (r) { return r.meta; });
    var sum = V.summariseMeta(rows, ['Sample', 'Region', 'Source file', 'Notes']);
    if (sum.common.length) {
      box.appendChild(h('h3', { text: 'Common to every spectrum of this sample' }));
      box.appendChild(kvTable(sum.common));
    }
    if (sum.varying.length) {
      box.appendChild(h('h3', { text: 'What differs' }));
      var tb = h('table', { class: 'grid' }), hd = h('tr', null, h('th', { text: 'Spectrum' }));
      sum.varying.forEach(function (k) { hd.appendChild(h('th', { text: k })); });
      tb.appendChild(hd);
      sm.regions.forEach(function (r) {
        var tr = h('tr', null, h('td', { text: r.level !== null && r.level !== undefined ? r.name + ' · L' + r.level : r.name }));
        sum.varying.forEach(function (k) { tr.appendChild(h('td', { text: r.meta[k] === undefined ? '' : r.meta[k] })); });
        tb.appendChild(tr);
      });
      box.appendChild(h('div', { class: 'scroll' }, tb));
    }
    if (sm.note) box.appendChild(h('p', { class: 'note', text: 'Note: ' + sm.note }));
  }

  function renderNotes() {
    var box = clear($('tab-notes')), d = S.data, any = false;
    if ((d.build_notes || []).length) {
      any = true;
      box.appendChild(h('h2', { text: 'Left out or thinned to keep the file small' }));
      d.build_notes.forEach(function (t) { box.appendChild(h('p', { class: 'note', text: t })); });
    }
    if (d.details.summary.trim()) {
      any = true;
      box.appendChild(h('h2', { text: 'Summary' }));
      V.paragraphs(d.details.summary).forEach(function (p) { box.appendChild(h('p', { class: 'note', text: p })); });
    }
    if (d.calibration.trim()) {
      any = true;
      box.appendChild(h('h2', { text: 'Energy calibration' }));
      box.appendChild(h('p', { class: 'note', text: d.calibration }));
    }
    var notes = [];
    d.samples.forEach(function (s) {
      if (s.note) notes.push([s.name || '(unnamed)', s.note]);
      s.regions.forEach(function (r) { if (r.note) notes.push([(s.name ? s.name + ' – ' : '') + r.name, r.note]); });
    });
    if (notes.length) {
      any = true;
      box.appendChild(h('h2', { text: 'Notes on samples and spectra' }));
      box.appendChild(kvTable(notes));
    }
    box.appendChild(h('h2', { text: 'Source files' }));
    box.appendChild(kvTable(d.files.map(function (f) { return [f.name, f.format]; })));
    if (!any) box.insertBefore(h('p', { class: 'muted', text: 'No notes were written for this experiment.' }), box.firstChild);
  }

  function renderMethods() {
    var box = clear($('tab-methods'));
    var pre = h('div', { class: 'prose', id: 'methodsText', text: S.data.methods });
    var btn = h('button', { type: 'button', text: 'Copy text' });
    btn.addEventListener('click', function () {
      var done = function () { btn.textContent = 'Copied'; };
      var fail = function () {
        var r = document.createRange(); r.selectNodeContents(pre);
        var sel = G.getSelection(); sel.removeAllRanges(); sel.addRange(r);
        btn.textContent = 'Selected: press Ctrl+C';
      };
      if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(S.data.methods).then(done, fail);
      else fail();
    });
    box.appendChild(pre); box.appendChild(btn);
  }

  /* --------------------------------------------------------- holder photo */
  var photoCache = {};
  function currentHolder() { return S.data.holders[S.holderIdx] || null; }
  function hotSamples() {
    var hot = {};
    S.specs.forEach(function (s) { if (S.ticked.has(s.id) || isSelected(s)) hot[s.sample.name] = true; });
    return hot;
  }
  function renderHolder() {
    var box = clear($('tab-holder')), hs = S.data.holders;
    if (hs.length > 1) {
      var sel = h('select', { 'aria-label': 'Holder photo' });
      hs.forEach(function (x, i) { sel.appendChild(h('option', { value: String(i), text: x.file })); });
      sel.addEventListener('change', function () { S.holderIdx = +sel.value; drawHolder(); });
      box.appendChild(h('p', null, sel));
    }
    box.appendChild(h('div', { class: 'holder-wrap' }, h('canvas', { id: 'holderCanvas', 'aria-label': 'Holder photo with analysis positions', role: 'img' })));
    box.appendChild(h('div', { class: 'holder-info', id: 'holderInfo' }));
    var cv = $('holderCanvas');
    cv.addEventListener('click', function (e) {
      var hd = currentHolder(), lay = cv._lay;
      if (!hd || !lay) return;
      var rect = cv.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top;
      var best = null, bd = 18;
      Object.keys(hd.points).forEach(function (name) {
        var p = hd.points[name], d = Math.hypot(p[0] * lay.k - x, p[1] * lay.k - y);
        if (d <= bd) { bd = d; best = name; }
      });
      S.holderHot = best;
      var sm = S.data.samples.filter(function (s) { return s.name === best; })[0];
      if (sm) select({ kind: 'sample', id: sm.id }); else drawHolder();
    });
  }
  /* analysis-point markers with their names, halo'd so they read on any
     picture; `points` is {name: [x, y]} in picture pixels, `k` the display
     scale, `hot` the names to highlight. Returns the names drawn. */
  function paintMarkers(ctx, points, k, hot) {
    ctx.font = '12px system-ui, "Segoe UI", Helvetica, Arial, sans-serif'; ctx.textBaseline = 'middle';
    var names = Object.keys(points), placed = [];
    names.sort(function (a, b) { return (hot[b] ? 1 : 0) - (hot[a] ? 1 : 0); });
    names.forEach(function (name) {
      var p = points[name], x = p[0] * k, y = p[1] * k, on = !!hot[name];
      var col = on ? '#FF4D4D' : '#19E0FF', r = on ? 9 : 7;
      ctx.lineWidth = (on ? 2.4 : 1.8) + 2.6; ctx.strokeStyle = '#0B1116';
      ctx.beginPath(); ctx.arc(x, y, r, 0, 6.2832); ctx.stroke();
      ctx.lineWidth = on ? 2.4 : 1.8; ctx.strokeStyle = col;
      ctx.beginPath(); ctx.arc(x, y, r, 0, 6.2832); ctx.stroke();
      var text = name || '(unnamed)', w = ctx.measureText(text).width;
      var spots = [[r + 4, 10, 'left'], [r + 4, -10, 'left'], [-r - 4, 10, 'right'], [-r - 4, -10, 'right']], at = spots[0];
      for (var s = 0; s < spots.length; s++) {
        var lx = x + spots[s][0], ly = y + spots[s][1], x0 = spots[s][2] === 'left' ? lx : lx - w;
        var box2 = [x0 - 2, ly - 8, w + 4, 16];
        var hit = placed.some(function (b) { return box2[0] < b[0] + b[2] && box2[0] + box2[2] > b[0] && box2[1] < b[1] + b[3] && box2[1] + box2[3] > b[1]; });
        if (!hit) { at = spots[s]; placed.push(box2); break; }
        if (s === spots.length - 1) placed.push(box2);
      }
      ctx.textAlign = at[2]; ctx.font = (on ? 'bold ' : '') + '12px system-ui, "Segoe UI", Helvetica, Arial, sans-serif';
      ctx.lineWidth = 3.2; ctx.strokeStyle = '#0B1116'; ctx.lineJoin = 'round';
      ctx.strokeText(text, x + at[0], y + at[1]);
      ctx.fillStyle = col; ctx.fillText(text, x + at[0], y + at[1]);
    });
    return names;
  }
  /* the picture at its display size on a canvas, drawn once decoded */
  function withPicture(key, src, then) {
    var cached = photoCache[key];
    if (cached && cached.complete) { then(cached); return; }
    var img = new Image();
    img.onload = function () { photoCache[key] = img; then(img); };
    img.src = src;
  }
  function sizeCanvas(cv, w, h) {
    var dpr = G.devicePixelRatio || 1, ctx = cv.getContext('2d');
    cv.style.width = Math.round(w) + 'px'; cv.style.height = Math.round(h) + 'px';
    cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return ctx;
  }
  function drawHolder() {
    var hd = currentHolder(), cv = $('holderCanvas');
    if (!hd || !cv) return;
    var draw = function (img) {
      var box = cv.parentNode.clientWidth || 700, k = Math.min(1, box / hd.w) ;
      var dpr = G.devicePixelRatio || 1;
      cv.style.width = Math.round(hd.w * k) + 'px'; cv.style.height = Math.round(hd.h * k) + 'px';
      cv.width = Math.round(hd.w * k * dpr); cv.height = Math.round(hd.h * k * dpr);
      var ctx = cv.getContext('2d');
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.drawImage(img, 0, 0, hd.w * k, hd.h * k);
      cv._lay = { k: k };
      var names = paintMarkers(ctx, hd.points, k, hotSamples());
      var info = clear($('holderInfo'));
      if (!names.length) {
        info.appendChild(h('span', { class: 'muted', text: 'This file has no calibrated analysis positions for the photo.' }));
      } else if (S.holderHot) {
        var sm = S.data.samples.filter(function (s) { return s.name === S.holderHot; })[0];
        if (sm) {
          var b = h('button', { type: 'button', text: 'Show the spectra of ' + (sm.name || '(unnamed)') });
          b.addEventListener('click', function () {
            tickOnly(sm.regions.map(function (r) { return r.id; }));
            showTab('plot');
          });
          info.appendChild(h('span', { text: (sm.name || '(unnamed)') + ' · ' + sm.regions.length + ' spectra   ' }));
          info.appendChild(b);
        }
      } else {
        info.appendChild(h('span', { class: 'muted', text: 'Click a marker to select that sample.' }));
      }
    };
    var cached = photoCache[hd.file];
    if (cached && cached.complete) { draw(cached); return; }
    var img = new Image();
    img.onload = function () { photoCache[hd.file] = img; draw(img); };
    img.src = hd.photo;
  }

  /* ------------------------------------------------------ camera pictures */
  function sampleByName(name) { return S.data.samples.filter(function (s) { return s.name === name; })[0]; }
  function currentCam() { return S.data.cameras[S.camIdx] || null; }
  function renderCameras() {
    var box = clear($('tab-cameras')), cs = S.data.cameras || [];
    if (!cs.length) return;
    var sel = h('select', { id: 'camSel', 'aria-label': 'Camera picture' });
    cs.forEach(function (c, i) { sel.appendChild(h('option', { value: String(i), text: c.name })); });
    sel.addEventListener('change', function () { S.camIdx = +sel.value; drawCamera(); });
    box.appendChild(h('p', null, sel));
    box.appendChild(h('div', { class: 'cam-wrap' }, h('canvas', { id: 'camCanvas', 'aria-label': 'Camera picture with analysis positions', role: 'img' })));
    box.appendChild(h('div', { class: 'holder-info', id: 'camInfo' }));
    var cv = $('camCanvas'), drag = null, moved = false;
    cv.addEventListener('click', function (e) {
      var c = currentCam(), lay = cv._lay;
      if (moved) { moved = false; return; }          /* the end of a pan, not a click */
      if (!c || !lay) return;
      var rect = cv.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top, best = null, bd = 18;
      Object.keys(c.points).forEach(function (name) {
        var p = c.points[name], d = Math.hypot((p[0] - lay.ox) * lay.k - x, (p[1] - lay.oy) * lay.k - y);
        if (d <= bd) { bd = d; best = name; }
      });
      var sm = best ? sampleByName(best) : null;
      if (sm) select({ kind: 'sample', id: sm.id });
    });
    /* wheel zooms about the cursor, a drag pans, a double click shows the whole picture */
    cv.addEventListener('wheel', function (e) {
      var c = currentCam(), lay = cv._lay;
      if (!c || !lay) return;
      e.preventDefault();
      var rect = cv.getBoundingClientRect();
      var cx = lay.ox + (e.clientX - rect.left) / lay.k, cy = lay.oy + (e.clientY - rect.top) / lay.k;
      S.camView[c.id] = V.camZoom(S.camView[c.id] || null, c.w, c.h, e.deltaY < 0 ? 0.8 : 1.25, cx, cy);
      drawCamera();
    }, { passive: false });
    cv.addEventListener('mousedown', function (e) {
      if (e.button !== 0 || !S.camView[(currentCam() || {}).id]) return;
      drag = { x: e.clientX, y: e.clientY }; moved = false;
    });
    G.addEventListener('mousemove', function (e) {
      var c = currentCam(), lay = cv._lay;
      if (!drag || !c || !lay) return;
      var dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      if (!moved && Math.hypot(dx, dy) < 4) return;
      moved = true; drag.x = e.clientX; drag.y = e.clientY;
      S.camView[c.id] = V.camPan(S.camView[c.id], c.w, c.h, -dx / lay.k, -dy / lay.k);
      drawCamera();
    });
    G.addEventListener('mouseup', function () { drag = null; });
    cv.addEventListener('dblclick', function () {
      var c = currentCam(); if (!c) return;
      S.camView[c.id] = null; drawCamera();
    });
  }
  function drawCamera() {
    var c = currentCam(), cv = $('camCanvas');
    if (!c || !cv) return;
    if ($('camSel')) $('camSel').value = String(S.camIdx);
    withPicture('cam' + c.id, c.img, function (img) {
      var box = cv.parentNode.clientWidth || 700, k0 = Math.min(1, box / c.w), cw = c.w * k0, ch = c.h * k0;
      var view = S.camView[c.id] || null;
      view = view ? V.camFit(view.x, view.y, c.w, c.h) : null;
      S.camView[c.id] = view;
      var win = view || { x: [0, c.w], y: [0, c.h] }, k = cw / (win.x[1] - win.x[0]);
      var ctx = sizeCanvas(cv, cw, ch);
      ctx.drawImage(img, win.x[0], win.y[0], win.x[1] - win.x[0], win.y[1] - win.y[0], 0, 0, cw, ch);
      cv._lay = { k: k, ox: win.x[0], oy: win.y[0] };
      cv.style.cursor = view ? 'grab' : 'pointer';
      ctx.save(); ctx.translate(-win.x[0] * k, -win.y[0] * k);
      ctx.setLineDash([6, 4]); ctx.lineWidth = 1.6; ctx.strokeStyle = '#FFD23F';
      c.maps.forEach(function (m) { ctx.strokeRect(m.rect[0] * k, m.rect[1] * k, m.rect[2] * k, m.rect[3] * k); });
      ctx.setLineDash([]);
      var hot = hotSamples();
      if (c.sample) hot[c.sample] = true;
      paintMarkers(ctx, c.points, k, hot);
      ctx.restore();
      var mm = c.fov[0] >= 4 ? 1 : 0.5, bp = c.bar_px * mm * k, by = ch - 26;
      ctx.lineCap = 'butt'; ctx.strokeStyle = '#0B1116'; ctx.lineWidth = 7;
      ctx.beginPath(); ctx.moveTo(20, by); ctx.lineTo(20 + bp, by); ctx.stroke();
      ctx.strokeStyle = '#FFFFFF'; ctx.lineWidth = 3;
      ctx.beginPath(); ctx.moveTo(20, by); ctx.lineTo(20 + bp, by); ctx.stroke();
      ctx.font = '12px system-ui, "Segoe UI", Helvetica, Arial, sans-serif'; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
      ctx.lineWidth = 3; ctx.strokeStyle = '#0B1116'; ctx.fillStyle = '#FFFFFF';
      ctx.strokeText(mm + ' mm', 20 + bp / 2, by - 6); ctx.fillText(mm + ' mm', 20 + bp / 2, by - 6);
      var info = clear($('camInfo'));
      info.appendChild(h('span', { text: c.name + '  ·  ' + c.fov[0] + ' × ' + c.fov[1] + ' mm   ' }));
      if (view) {
        var rz = h('button', { type: 'button', text: 'Show the whole picture' });
        rz.addEventListener('click', function () { S.camView[c.id] = null; drawCamera(); });
        info.appendChild(rz);
      } else info.appendChild(h('span', { class: 'muted', text: 'Scroll to zoom, drag to move.   ' }));
      if (c.mosaic && c.desc) info.appendChild(h('div', { class: 'muted', text: c.desc }));
      var seen = {};
      c.maps.forEach(function (m) {
        var maps = S.data.maps.filter(function (x) { return x.sample === m.sample; });
        if (!maps.length || seen[m.sample]) return;
        seen[m.sample] = true;
        var b = h('button', { type: 'button', text: 'Open the SnapMap of ' + m.sample });
        b.addEventListener('click', function () { showTab('maps'); openMap(maps[0].id); });
        info.appendChild(b);
      });
      if (!Object.keys(c.points).length) info.appendChild(h('span', { class: 'muted', text: 'No analysis positions fall inside this picture.' }));
      else if (!c.maps.length) info.appendChild(h('span', { class: 'muted', text: 'Click a marker to select that sample.' }));
    });
  }

  /* ------------------------------------------------------------- SnapMaps */
  function currentMap() { return S.mapById[S.M.id] || null; }
  function saveText(name, text, type) {
    var blob = new Blob(['﻿' + text], { type: type || 'text/csv;charset=utf-8' });
    var a = h('a', { href: URL.createObjectURL(blob), download: name });
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 2000);
  }
  function renderMaps() {
    var box = clear($('tab-maps')), M = S.M, maps = S.data.maps || [];
    if (!maps.length) return;
    var mapSel = h('select', { id: 'mapSel', 'aria-label': 'SnapMap' });
    maps.forEach(function (m) { mapSel.appendChild(h('option', { value: m.id, text: m.sample + ' · ' + m.name })); });
    var scaleSel = h('select', { id: 'mapScale', 'aria-label': 'Colour scale' });
    Object.keys(V.SCALES).forEach(function (n) { scaleSel.appendChild(h('option', { value: n, text: n })); });
    var bg = h('input', { type: 'checkbox', id: 'mapBg' }), ov = h('input', { type: 'checkbox', id: 'mapOv' });
    var al = h('input', { type: 'range', id: 'mapAlpha', min: '0.15', max: '1', step: '0.05', value: String(M.alpha), 'aria-label': 'Map opacity' });
    var whole = h('button', { type: 'button', text: 'Whole map', title: 'Clear the chosen area' });
    var csvMap = h('button', { type: 'button', text: 'Map CSV' }), csvSpec = h('button', { type: 'button', text: 'Spectra CSV' });
    box.appendChild(h('div', { class: 'controls' },
      h('label', { class: 'field' }, 'Map', mapSel), h('label', { class: 'field' }, 'Colours', scaleSel),
      h('label', { class: 'field' }, bg, 'Remove background'), h('label', { class: 'field', id: 'mapOvField' }, ov, 'On camera image', al),
      whole, csvMap, csvSpec));
    box.appendChild(h('div', { class: 'maps-view' },
      h('canvas', { id: 'mapCanvas', 'aria-label': 'SnapMap image', role: 'img' }),
      h('canvas', { id: 'specCanvas', 'aria-label': 'Spectrum of the map', role: 'img' })));
    box.appendChild(h('p', { class: 'map-read muted', id: 'mapRead' }));
    box.appendChild(h('p', { class: 'muted small', text: 'Drag across the spectrum to choose the energy window; drag a box (or click a pixel) on the map to see that area\'s spectrum next to the whole map\'s.' }));
    mapSel.addEventListener('change', function () { openMap(mapSel.value); });
    scaleSel.addEventListener('change', function () { M.scale = scaleSel.value; drawMapView(); });
    bg.addEventListener('change', function () { M.bg = bg.checked; drawMapView(); });
    ov.addEventListener('change', function () { M.overlay = ov.checked; drawMapView(); });
    al.addEventListener('input', function () { M.alpha = +al.value; drawMapView(); });
    whole.addEventListener('click', function () { M.mask = null; M.roi = null; drawMapView(); });
    csvMap.addEventListener('click', function () {
      var m = currentMap();
      if (m && M.data) saveText((m.sample + ' ' + m.name + ' map').replace(/[^\w.\- ]+/g, '_') + '.csv', V.mapCsv(m, mapImage(m)));
    });
    csvSpec.addEventListener('click', function () {
      var m = currentMap();
      if (!m || !M.data) return;
      var e = M.energy, whole2 = M.total, roi = M.mask ? V.meanSpectrum(m, M.data, M.mask) : null, rows = ['Energy (eV),Whole map (counts per pixel)' + (roi ? ',Area ' + M.count + ' px (counts per pixel)' : '')];
      for (var i = 0; i < e.length; i++) rows.push(e[i] + ',' + +whole2[i].toPrecision(7) + (roi ? ',' + +roi[i].toPrecision(7) : ''));
      saveText((m.sample + ' ' + m.name + ' spectra').replace(/[^\w.\- ]+/g, '_') + '.csv', rows.join('\r\n') + '\r\n');
    });
    var mc = $('mapCanvas'), sc = $('specCanvas');
    mc.addEventListener('mousedown', function (e) { var p = mapPoint(e); if (p) { M.drag = { kind: 'roi', a: p, b: p }; } });
    sc.addEventListener('mousedown', function (e) { var x = specEnergy(e); if (x !== null) M.drag = { kind: 'win', a: x, b: x }; });
    mc.addEventListener('mousemove', function (e) { mapHover(e); });
    sc.addEventListener('mousemove', function (e) {
      var x = specEnergy(e);
      if (x !== null && !M.drag) $('mapRead').textContent = x.toFixed(2) + ' eV';
    });
    G.addEventListener('mousemove', function (e) {
      if (!M.drag) return;
      if (M.drag.kind === 'roi') { var p = mapPoint(e, true); if (p) M.drag.b = p; }
      else { var x = specEnergy(e, true); if (x !== null) { M.drag.b = x; M.win = [Math.min(M.drag.a, x), Math.max(M.drag.a, x)]; } }
      drawMapLater();
    });
    G.addEventListener('mouseup', function () {
      var d = M.drag, m = currentMap();
      if (!d) return;
      M.drag = null;
      if (d.kind === 'roi' && m && M.data) {
        var one = Math.abs(d.b[0] - d.a[0]) < Math.abs(m.dx) / 2 && Math.abs(d.b[1] - d.a[1]) < Math.abs(m.dy) / 2, r;
        if (one) {
          var px = V.pixelAt(m, d.a[0], d.a[1]);
          if (!px) { drawMapView(); return; }
          r = V.rectMask(m, m.x0 + px[0] * m.dx, m.y0 + px[1] * m.dy, m.x0 + px[0] * m.dx, m.y0 + px[1] * m.dy);
          M.roi = [m.x0 + px[0] * m.dx - m.dx / 2, m.y0 + px[1] * m.dy - m.dy / 2, m.x0 + px[0] * m.dx + m.dx / 2, m.y0 + px[1] * m.dy + m.dy / 2];
        } else {
          r = V.rectMask(m, d.a[0], d.a[1], d.b[0], d.b[1]);
          M.roi = [Math.min(d.a[0], d.b[0]), Math.min(d.a[1], d.b[1]), Math.max(d.a[0], d.b[0]), Math.max(d.a[1], d.b[1])];
        }
        if (r.count) { M.mask = r.mask; M.count = r.count; } else M.roi = M.mask ? M.roi : null;
      }
      drawMapView();
    });
  }
  var mapJob = 0;
  function drawMapLater() {
    if (mapJob) return;
    mapJob = G.requestAnimationFrame(function () { mapJob = 0; drawMapView(); });
  }
  function openMap(id) {
    var m = S.mapById[id], M = S.M;
    if (!m) return;
    M.id = id; M.data = null; M.loading = true; M.cache = null;
    if (M.mask && M.mask.length !== m.nx * m.ny) { M.mask = null; M.roi = null; }
    drawMapView();
    V.decodeMap(m).then(function (data) {
      if (M.id !== id) return;
      M.data = data; M.energy = V.axisValues(m.e); M.total = V.meanSpectrum(m, data, null);
      M.win = V.defaultWindow(M.energy, M.total);
      M.loading = false;
      drawMapView();
    }).catch(function (err) {
      if (M.id !== id) return;
      M.loading = false;
      $('mapRead').textContent = 'This map could not be decoded (' + (err && err.message ? err.message : err) + ').';
    });
  }
  function mapImage(m) {
    var M = S.M, key = [M.id, M.win[0], M.win[1], M.bg].join('|');
    if (!M.cache || M.cache.key !== key) {
      var img = V.mapImage(m, M.data, M.energy, M.win[0], M.win[1], M.bg);
      M.cache = { key: key, img: img, range: V.colourRange(img) };
    }
    return M.cache.img;
  }
  function mapPoint(e, clampIt) {
    var cv = $('mapCanvas'), lay = cv._lay;
    if (!lay || !S.M.data) return null;
    var r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    var inside = x >= lay.L && x <= lay.L + lay.pw && y >= lay.T && y <= lay.T + lay.ph;
    if (!inside && !clampIt) return null;
    x = Math.max(lay.L, Math.min(lay.L + lay.pw, x)); y = Math.max(lay.T, Math.min(lay.T + lay.ph, y));
    return [lay.vx0 + (x - lay.L) / lay.pw * (lay.vx1 - lay.vx0), lay.vy0 + (y - lay.T) / lay.ph * (lay.vy1 - lay.vy0)];
  }
  function specEnergy(e, clampIt) {
    var cv = $('specCanvas'), lay = cv._lay;
    if (!lay || !S.M.data) return null;
    var r = cv.getBoundingClientRect(), x = e.clientX - r.left;
    var inside = x >= lay.L && x <= lay.L + lay.pw;
    if (!inside && !clampIt) return null;
    x = Math.max(lay.L, Math.min(lay.L + lay.pw, x));
    return lay.e0 + (x - lay.L) / lay.pw * (lay.e1 - lay.e0);
  }
  function mapHover(e) {
    var m = currentMap(), p = mapPoint(e);
    if (!m || !p || S.M.drag) return;
    var px = V.pixelAt(m, p[0], p[1]);
    if (px) $('mapRead').textContent = 'x ' + Math.round(p[0]) + ' µm   y ' + Math.round(p[1]) + ' µm    pixel (' + px[0] + ', ' + px[1] + ')    value ' + V.fmtY(mapImage(m)[px[1] * m.nx + px[0]]);
  }
  function drawMapView() {
    var m = currentMap(), mc = $('mapCanvas'), sc = $('specCanvas'), M = S.M;
    if (!m || !mc) return;
    $('mapSel').value = m.id; $('mapScale').value = M.scale; $('mapBg').checked = M.bg; $('mapOv').checked = M.overlay && !!m.cam;
    $('mapOvField').style.display = m.cam ? '' : 'none';
    var C = colours(), W = mc.parentNode.clientWidth || 900, half = Math.max(280, (W - 12) / 2);
    if (G.matchMedia && G.matchMedia('(max-width: 820px)').matches) half = Math.max(280, W);   /* stacked */
    var reg = S.byId[m.region] || {};
    if (!M.data) {
      [mc, sc].forEach(function (cv) {
        var ctx = sizeCanvas(cv, half, 200);
        ctx.fillStyle = C.bg; ctx.fillRect(0, 0, half, 200);
        ctx.fillStyle = C.muted; ctx.font = '13px system-ui, sans-serif'; ctx.textAlign = 'center';
        ctx.fillText(M.loading ? 'Decoding the map…' : '', half / 2, 100);
      });
      return;
    }
    var img = mapImage(m), lo = M.cache.range[0], hi = M.cache.range[1];
    var ext = [m.x0 - m.dx / 2, m.x0 + (m.nx - 0.5) * m.dx, m.y0 - m.dy / 2, m.y0 + (m.ny - 0.5) * m.dy];   /* l, r, t, b */
    var cam = M.overlay && m.cam ? S.camById[m.cam.id] : null;
    var vx0 = ext[0], vx1 = ext[1], vy0 = ext[2], vy1 = ext[3];
    if (cam) { var px = (ext[1] - ext[0]) * 0.3, py = (ext[3] - ext[2]) * 0.3; vx0 -= px; vx1 += px; vy0 -= py; vy1 += py; }
    var L = 52, T = 26, B = 32, R = 64, pw = half - L - R, ph = pw * (vy1 - vy0) / (vx1 - vx0), H = ph + T + B;
    var ctx = sizeCanvas(mc, half, H), sx = pw / (vx1 - vx0), sy = ph / (vy1 - vy0);
    var X = function (x) { return L + (x - vx0) * sx; }, Y = function (y) { return T + (y - vy0) * sy; };
    mc._lay = { L: L, T: T, pw: pw, ph: ph, vx0: vx0, vx1: vx1, vy0: vy0, vy1: vy1 };
    var off = document.createElement('canvas');
    off.width = m.nx; off.height = m.ny;
    var octx = off.getContext('2d'), id = octx.createImageData(m.nx, m.ny), i;
    for (i = 0; i < img.length; i++) {
      var c3 = V.scaleColour(M.scale, (img[i] - lo) / (hi - lo));
      id.data[4 * i] = c3[0]; id.data[4 * i + 1] = c3[1]; id.data[4 * i + 2] = c3[2]; id.data[4 * i + 3] = 255;
    }
    octx.putImageData(id, 0, 0);
    var paint = function (photo) {
      ctx.fillStyle = C.bg; ctx.fillRect(0, 0, half, H);
      ctx.save(); ctx.beginPath(); ctx.rect(L, T, pw, ph); ctx.clip();
      if (photo) ctx.drawImage(photo, X(m.cam.ext[0]), Y(m.cam.ext[3]), (m.cam.ext[1] - m.cam.ext[0]) * sx, (m.cam.ext[2] - m.cam.ext[3]) * sy);
      ctx.globalAlpha = photo ? M.alpha : 1; ctx.imageSmoothingEnabled = false;
      ctx.drawImage(off, X(ext[0]), Y(ext[2]), (ext[1] - ext[0]) * sx, (ext[3] - ext[2]) * sy);
      ctx.globalAlpha = 1;
      var roi = M.drag && M.drag.kind === 'roi' ? [Math.min(M.drag.a[0], M.drag.b[0]), Math.min(M.drag.a[1], M.drag.b[1]), Math.max(M.drag.a[0], M.drag.b[0]), Math.max(M.drag.a[1], M.drag.b[1])] : M.roi;
      if (roi) { ctx.setLineDash([5, 3]); ctx.lineWidth = 1.6; ctx.strokeStyle = C.accent; ctx.strokeRect(X(roi[0]), Y(roi[1]), (roi[2] - roi[0]) * sx, (roi[3] - roi[1]) * sy); ctx.setLineDash([]); }
      ctx.restore();
      ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.strokeRect(L, T, pw, ph);
      ctx.fillStyle = C.muted; ctx.font = '11px system-ui, sans-serif'; ctx.textBaseline = 'top'; ctx.textAlign = 'center';
      V.niceTicks(vx0, vx1, 5).forEach(function (t) { ctx.fillText(String(t), X(t), T + ph + 4); });
      ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      V.niceTicks(vy0, vy1, 5).forEach(function (t) { ctx.fillText(String(t), L - 5, Y(t)); });
      ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillStyle = C.fg;
      ctx.fillText('X (µm)', L + pw / 2, H - 1);
      ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(m.name + '   ' + M.win[0].toFixed(1) + '–' + M.win[1].toFixed(1) + ' eV', L, 4);
      for (var s = 0; s < 64; s++) {                                   /* colour bar */
        var cc = V.scaleColour(M.scale, 1 - s / 63);
        ctx.fillStyle = V.rgbToHex(cc); ctx.fillRect(L + pw + 12, T + ph * s / 64, 12, ph / 64 + 1);
      }
      ctx.fillStyle = C.muted; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.fillText(V.fmtY(hi), L + pw + 28, T);
      ctx.textBaseline = 'bottom'; ctx.fillText(V.fmtY(lo), L + pw + 28, T + ph);
    };
    if (cam) withPicture('cam' + cam.id, cam.img, paint); else paint(null);
    drawSpectrum(m, reg, sc, half, H, C);
  }
  function drawSpectrum(m, reg, cv, W, H, C) {
    var M = S.M, e = M.energy, ctx = sizeCanvas(cv, W, H), L = 58, R = 12, T = 26, B = 32, pw = W - L - R, ph = H - T - B;
    var roi = M.mask ? V.meanSpectrum(m, M.data, M.mask) : null, i, lo = Infinity, hi = -Infinity;
    [M.total, roi].forEach(function (s) { if (s) for (i = 0; i < s.length; i++) { if (s[i] < lo) lo = s[i]; if (s[i] > hi) hi = s[i]; } });
    lo = Math.min(0, lo); hi = hi * 1.08 || 1;
    var e0 = e[0], e1 = e[e.length - 1], inv = !!reg.binding, a = inv ? Math.max(e0, e1) : Math.min(e0, e1), b = inv ? Math.min(e0, e1) : Math.max(e0, e1);
    var X = function (v) { return L + (v - a) / (b - a) * pw; }, Y = function (v) { return T + ph - (v - lo) / (hi - lo) * ph; };
    cv._lay = { L: L, pw: pw, e0: a, e1: b };
    ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
    var wx0 = X(M.win[0]), wx1 = X(M.win[1]);
    ctx.fillStyle = C.accent; ctx.globalAlpha = 0.18; ctx.fillRect(Math.min(wx0, wx1), T, Math.abs(wx1 - wx0), ph); ctx.globalAlpha = 1;
    var line = function (s, col) {
      ctx.strokeStyle = col; ctx.lineWidth = 1.6; ctx.beginPath();
      for (var k = 0; k < s.length; k++) { if (k) ctx.lineTo(X(e[k]), Y(s[k])); else ctx.moveTo(X(e[k]), Y(s[k])); }
      ctx.stroke();
    };
    line(M.total, roi ? C.muted : C.accent);
    if (roi) line(roi, C.accent);
    ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.strokeRect(L, T, pw, ph);
    ctx.fillStyle = C.muted; ctx.font = '11px system-ui, sans-serif'; ctx.textBaseline = 'top'; ctx.textAlign = 'center';
    V.niceTicks(Math.min(a, b), Math.max(a, b), 6).forEach(function (t) { ctx.fillText(String(t), X(t), T + ph + 4); });
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    V.niceTicks(lo, hi, 5).forEach(function (t) { ctx.fillText(V.fmtY(t), L - 5, Y(t)); });
    ctx.fillStyle = C.fg; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
    ctx.fillText((reg.elabel || 'Binding Energy') + ' (' + (reg.eunits || 'eV') + ')', L + pw / 2, H - 1);
    ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(roi ? 'grey: whole map · blue: area (' + M.count + ' px)' : 'whole map', L, 4);
    ctx.save(); ctx.translate(12, T + ph / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    ctx.fillText('counts per pixel', 0, 0); ctx.restore();
  }
  /* selecting a sample (or a map's own spectrum) brings up its picture / map */
  function followSelection(sel) {
    if (!sel) return;
    var name = '', spec = null;
    if (sel.kind === 'region') { spec = S.byId[sel.id]; name = spec ? spec.sample.name : ''; }
    else { var sm = S.data.samples.filter(function (s) { return s.id === sel.id; })[0]; name = sm ? sm.name : ''; }
    var cs = S.data.cameras || [], cur = currentCam();
    if (cs.length && !(cur && (cur.sample === name || (name && cur.points && cur.points[name])))) {
      var hitCam = -1;
      for (var i = 0; i < cs.length; i++) if (cs[i].sample === name) { hitCam = i; break; }
      /* no picture of its own: a mosaic that shows the sample's position */
      if (hitCam < 0 && name) for (var j = 0; j < cs.length; j++) if (cs[j].mosaic && cs[j].points[name]) { hitCam = j; break; }
      if (hitCam >= 0) S.camIdx = hitCam;
    }
    var maps = S.data.maps || [], cm = currentMap();
    if (maps.length && S.tab === 'maps') {
      if (spec && spec.reg.map) openMap(spec.reg.map);
      else if (!(cm && cm.sample === name)) { var hit = maps.filter(function (x) { return x.sample === name; })[0]; if (hit) openMap(hit.id); }
    }
  }

  /* ----------------------------------------------------------- image maps */
  /* Kratos imaging maps: single-energy images, stepped through one at a time.
     The pixel size is approximate (the file does not record the field of view,
     see kratosmap.py) and the page says so wherever a µm value shows. The
     smoothing only changes the picture: means, sharpness and CSVs use the
     counts as recorded. */
  var I_FILTERS = [['position', 'Same stage position'], ['energy', 'Same energy'], ['all', 'All maps']];
  var I_PLOTS = [['mean', 'Mean counts per pixel'], ['sharp', 'Sharpness (focus)']];
  var I_BARS = [10, 20, 50, 100, 200, 500];
  function currentImage() { return S.imgById[S.I.id] || null; }
  function imagesShown() {
    var all = S.data.imaging || [], cur = currentImage();
    return cur ? V.imageSelect(all, cur, S.I.filter) : all.slice();
  }
  /* decode what is not yet decoded; resolves when every listed image has its counts */
  function ensureCounts(list) {
    return Promise.all(list.map(function (m) {
      if (S.I.counts[m.id]) return null;
      return V.decodeMap(m).then(function (data) { S.I.counts[m.id] = V.imageCounts(m, data); });
    }));
  }
  function sharpOf(m) {
    var I = S.I;
    if (I.sharp[m.id] === undefined) I.sharp[m.id] = V.imageFocus(I.counts[m.id], m.nx, m.ny, 1.5);
    return I.sharp[m.id];
  }
  function blurred(m) {
    var I = S.I, key = m.id + '|' + I.sigma, c = I.blurCache;
    if (!c || c.key !== key) I.blurCache = c = { key: key, img: V.imageBlur(I.counts[m.id], m.nx, m.ny, I.sigma) };
    return c.img;
  }
  function renderImaging() {
    var box = clear($('tab-imaging')), I = S.I, all = S.data.imaging || [];
    if (!all.length) return;
    var filt = h('select', { id: 'imgFilter', 'aria-label': 'Which maps to step through' });
    I_FILTERS.forEach(function (f) { filt.appendChild(h('option', { value: f[0], text: f[1] })); });
    var scaleSel = h('select', { id: 'imgScale', 'aria-label': 'Colour scale' });
    Object.keys(V.SCALES).forEach(function (n) { scaleSel.appendChild(h('option', { value: n, text: n })); });
    var common = h('input', { type: 'checkbox', id: 'imgCommon' });
    var sig = h('input', { type: 'range', id: 'imgSigma', min: '0', max: '4', step: '0.25', value: String(I.sigma), 'aria-label': 'Smoothing in pixels' });
    var sigText = h('span', { id: 'imgSigmaText', class: 'muted', text: '0' });
    var plotSel = h('select', { id: 'imgPlot', 'aria-label': 'What to plot' });
    I_PLOTS.forEach(function (f) { plotSel.appendChild(h('option', { value: f[0], text: f[1] })); });
    var whole = h('button', { type: 'button', text: 'Whole image', title: 'Clear the chosen area' });
    var csvMap = h('button', { type: 'button', text: 'Map CSV' }), csvTab = h('button', { type: 'button', text: 'Table CSV' });
    box.appendChild(h('div', { class: 'controls' },
      h('label', { class: 'field' }, 'Show', filt), h('label', { class: 'field' }, 'Colours', scaleSel),
      h('label', { class: 'field' }, common, 'Same colour range'), h('label', { class: 'field' }, 'Smooth (px)', sig, sigText),
      h('label', { class: 'field' }, 'Plot', plotSel), whole, csvMap, csvTab));
    var prev = h('button', { type: 'button', text: '◀', 'aria-label': 'Previous map' }), next = h('button', { type: 'button', text: '▶', 'aria-label': 'Next map' });
    var slide = h('input', { type: 'range', id: 'imgSlide', min: '0', max: '0', step: '1', value: '0', 'aria-label': 'Map number' });
    var frameSel = h('select', { id: 'imgFrame', 'aria-label': 'Map' });
    box.appendChild(h('div', { class: 'controls img-nav' }, prev, slide, next, frameSel));
    box.appendChild(h('div', { class: 'maps-view' },
      h('canvas', { id: 'imgCanvas', 'aria-label': 'Imaging map', role: 'img' }),
      h('canvas', { id: 'imgSeries', 'aria-label': 'Measure against the maps shown', role: 'img' })));
    box.appendChild(h('p', { class: 'map-read muted', id: 'imgRead' }));
    box.appendChild(h('p', { class: 'muted small', text: S.data.imaging_note || '' }));
    box.appendChild(h('p', { class: 'muted small', text: 'Drag a box (or click a pixel) on the image for that area’s mean counts on the right. ' +
      'Smoothing, colours and the colour range change only the picture; the means, the sharpness and the CSVs are the counts as recorded.' }));
    box.appendChild(h('details', { class: 'img-meta' }, h('summary', { text: 'Acquisition details of this map' }), h('dl', { id: 'imgMeta' })));
    filt.addEventListener('change', function () { I.filter = filt.value; reshow(); });
    scaleSel.addEventListener('change', function () { I.scale = scaleSel.value; drawImaging(); });
    common.addEventListener('change', function () { I.common = common.checked; drawImaging(); });
    sig.addEventListener('input', function () { I.sigma = +sig.value; drawImaging(); });
    plotSel.addEventListener('change', function () { I.plot = plotSel.value; drawImaging(); });
    whole.addEventListener('click', function () { I.mask = null; I.roi = null; drawImaging(); });
    prev.addEventListener('click', function () { stepImage(-1); });
    next.addEventListener('click', function () { stepImage(1); });
    slide.addEventListener('input', function () { var sh = imagesShown(); if (sh[+slide.value]) openImage(sh[+slide.value].id); });
    frameSel.addEventListener('change', function () { var sh = imagesShown(); if (sh[frameSel.selectedIndex]) openImage(sh[frameSel.selectedIndex].id); });
    csvMap.addEventListener('click', function () {
      var m = currentImage();
      if (m && I.counts[m.id]) saveText((m.sample + ' ' + m.label).replace(/[^\w.\- ]+/g, '_') + '.csv',
        '# ' + m.sample + ' ' + m.label + ': counts as recorded; pixel size approximate (not in the file)\r\n' + V.mapCsv(m, I.counts[m.id]));
    });
    csvTab.addEventListener('click', function () {
      var sh = imagesShown();
      ensureCounts(sh).then(function () {
        var means = V.imageRoiMeans(sh.map(function (m) { return I.counts[m.id]; }), I.mask);
        saveText('image maps.csv', V.imageTableCsv(sh, means, sh.map(sharpOf)));
      });
    });
    var mc = $('imgCanvas');
    mc.addEventListener('mousedown', function (e) { var p = imagePoint(e); if (p) I.drag = { a: p, b: p }; });
    mc.addEventListener('mousemove', function (e) { imageHover(e); });
    G.addEventListener('mousemove', function (e) {
      if (!I.drag) return;
      var p = imagePoint(e, true);
      if (p) { I.drag.b = p; drawImageLater(); }
    });
    G.addEventListener('mouseup', function () {
      var d = I.drag, m = currentImage();
      if (!d) return;
      I.drag = null;
      if (m && I.counts[m.id]) {
        var one = Math.abs(d.b[0] - d.a[0]) < Math.abs(m.dx) / 2 && Math.abs(d.b[1] - d.a[1]) < Math.abs(m.dy) / 2, r;
        if (one) {
          var px = V.pixelAt(m, d.a[0], d.a[1]);
          if (!px) { drawImaging(); return; }
          var cx = m.x0 + px[0] * m.dx, cy = m.y0 + px[1] * m.dy;
          r = V.rectMask(m, cx, cy, cx, cy);
          I.roi = [cx - m.dx / 2, cy - m.dy / 2, cx + m.dx / 2, cy + m.dy / 2];
        } else {
          r = V.rectMask(m, d.a[0], d.a[1], d.b[0], d.b[1]);
          I.roi = [Math.min(d.a[0], d.b[0]), Math.min(d.a[1], d.b[1]), Math.max(d.a[0], d.b[0]), Math.max(d.a[1], d.b[1])];
        }
        if (r.count) { I.mask = r.mask; I.count = r.count; } else I.roi = I.mask ? I.roi : null;
      }
      drawImaging();
    });
  }
  var imgJob = 0;
  function drawImageLater() {
    if (imgJob) return;
    imgJob = G.requestAnimationFrame(function () { imgJob = 0; drawImaging(); });
  }
  /* open an image (and, the first time, on the filter that suits the series) */
  function openImage(id, first) {
    var I = S.I, m = S.imgById[id];
    if (!m) return;
    if (first) I.filter = V.imageDefaultFilter(S.data.imaging, m);
    I.id = id; I.loading = true;
    if (I.mask && I.mask.length !== m.nx * m.ny) { I.mask = null; I.roi = null; }
    drawImaging();
    ensureCounts(imagesShown().concat([m])).then(function () {
      if (I.id !== id) return;
      I.loading = false;
      drawImaging();
    }).catch(function (err) {
      if (I.id !== id) return;
      I.loading = false;
      $('imgRead').textContent = 'This map could not be decoded (' + (err && err.message ? err.message : err) + ').';
    });
  }
  function reshow() {                              /* the filter changed: stay on the current map */
    var sh = imagesShown(), m = currentImage();
    if (m) openImage(m.id);
    else if (sh.length) openImage(sh[0].id);
  }
  function stepImage(d) {
    var sh = imagesShown(), m = currentImage(), i = sh.indexOf(m);
    if (i < 0) return;
    i = Math.max(0, Math.min(sh.length - 1, i + d));
    openImage(sh[i].id);
  }
  function imagePoint(e, clampIt) {
    var cv = $('imgCanvas'), lay = cv._lay;
    if (!lay || !S.I.counts[S.I.id]) return null;
    var r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
    var inside = x >= lay.L && x <= lay.L + lay.pw && y >= lay.T && y <= lay.T + lay.ph;
    if (!inside && !clampIt) return null;
    x = Math.max(lay.L, Math.min(lay.L + lay.pw, x)); y = Math.max(lay.T, Math.min(lay.T + lay.ph, y));
    return [lay.vx0 + (x - lay.L) / lay.pw * (lay.vx1 - lay.vx0), lay.vy0 + (y - lay.T) / lay.ph * (lay.vy1 - lay.vy0)];
  }
  function imageHover(e) {
    var m = currentImage(), p = imagePoint(e);
    if (!m || !p || S.I.drag) return;
    var px = V.pixelAt(m, p[0], p[1]);
    if (px) $('imgRead').textContent = 'x ' + Math.round(p[0]) + ' µm   y ' + Math.round(p[1]) + ' µm (approx.)    pixel (' + px[0] + ', ' + px[1] +
      ')    counts ' + V.fmtY(S.I.counts[m.id][px[1] * m.nx + px[0]]);
  }
  function syncImageControls(shown, m) {
    var I = S.I, i = shown.indexOf(m), fs = $('imgFrame');
    $('imgFilter').value = I.filter; $('imgScale').value = I.scale; $('imgCommon').checked = I.common;
    $('imgSigma').value = String(I.sigma); $('imgSigmaText').textContent = String(I.sigma); $('imgPlot').value = I.plot;
    var sl = $('imgSlide');
    sl.max = String(Math.max(0, shown.length - 1)); sl.value = String(Math.max(0, i)); sl.disabled = shown.length < 2;
    var key = shown.map(function (f) { return f.id; }).join(',');
    if (fs._key !== key) {
      clear(fs);
      shown.forEach(function (f, k) { fs.appendChild(h('option', { value: f.id, text: (k + 1) + '. ' + f.label })); });
      fs._key = key;
    }
    fs.selectedIndex = Math.max(0, i);
    var dl = clear($('imgMeta')), meta = m.meta || {};
    Object.keys(meta).forEach(function (k) {
      if (meta[k] === '' || meta[k] === null || meta[k] === undefined) return;
      dl.appendChild(h('dt', { text: k })); dl.appendChild(h('dd', { text: String(meta[k]) }));
    });
  }
  function drawImaging() {
    var m = currentImage(), mc = $('imgCanvas'), sc = $('imgSeries'), I = S.I;
    if (!m || !mc) return;
    var shown = imagesShown();
    syncImageControls(shown, m);
    var C = colours(), W = mc.parentNode.clientWidth || 900, half = Math.max(280, (W - 12) / 2);
    if (G.matchMedia && G.matchMedia('(max-width: 820px)').matches) half = Math.max(280, W);   /* stacked */
    var ready = shown.every(function (f) { return I.counts[f.id]; });
    if (!I.counts[m.id]) {
      [mc, sc].forEach(function (cv) {
        var ctx = sizeCanvas(cv, half, 200);
        ctx.fillStyle = C.bg; ctx.fillRect(0, 0, half, 200);
        ctx.fillStyle = C.muted; ctx.font = '13px system-ui, sans-serif'; ctx.textAlign = 'center';
        ctx.fillText(I.loading ? 'Decoding the map…' : '', half / 2, 100);
      });
      return;
    }
    var img = blurred(m), range;
    if (I.common && ready) {
      var all = [];
      shown.forEach(function (f) { var b = V.imageBlur(I.counts[f.id], f.nx, f.ny, I.sigma); for (var k = 0; k < b.length; k++) all.push(b[k]); });
      range = V.colourRange(all);
    } else range = V.colourRange(img);
    var lo = range[0], hi = range[1];
    var vx0 = m.x0 - m.dx / 2, vx1 = m.x0 + (m.nx - 0.5) * m.dx, vy0 = m.y0 - m.dy / 2, vy1 = m.y0 + (m.ny - 0.5) * m.dy;
    var L = 52, T = 26, B = 32, R = 64, pw = half - L - R, ph = pw * (vy1 - vy0) / (vx1 - vx0), H = ph + T + B;
    var ctx = sizeCanvas(mc, half, H), sx = pw / (vx1 - vx0), sy = ph / (vy1 - vy0);
    var X = function (x) { return L + (x - vx0) * sx; }, Y = function (y) { return T + (y - vy0) * sy; };
    mc._lay = { L: L, T: T, pw: pw, ph: ph, vx0: vx0, vx1: vx1, vy0: vy0, vy1: vy1 };
    var off = document.createElement('canvas');
    off.width = m.nx; off.height = m.ny;
    var octx = off.getContext('2d'), id = octx.createImageData(m.nx, m.ny), i;
    for (i = 0; i < img.length; i++) {
      var c3 = V.scaleColour(I.scale, (img[i] - lo) / (hi - lo));
      id.data[4 * i] = c3[0]; id.data[4 * i + 1] = c3[1]; id.data[4 * i + 2] = c3[2]; id.data[4 * i + 3] = 255;
    }
    octx.putImageData(id, 0, 0);
    ctx.fillStyle = C.bg; ctx.fillRect(0, 0, half, H);
    ctx.save(); ctx.beginPath(); ctx.rect(L, T, pw, ph); ctx.clip();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, X(vx0), Y(vy0), (vx1 - vx0) * sx, (vy1 - vy0) * sy);
    var roi = I.drag ? [Math.min(I.drag.a[0], I.drag.b[0]), Math.min(I.drag.a[1], I.drag.b[1]), Math.max(I.drag.a[0], I.drag.b[0]), Math.max(I.drag.a[1], I.drag.b[1])] : I.roi;
    if (roi) { ctx.setLineDash([5, 3]); ctx.lineWidth = 1.6; ctx.strokeStyle = C.accent; ctx.strokeRect(X(roi[0]), Y(roi[1]), (roi[2] - roi[0]) * sx, (roi[3] - roi[1]) * sy); ctx.setLineDash([]); }
    var want = (vx1 - vx0) / 5, bar = I_BARS.reduce(function (a, b) { return Math.abs(b - want) < Math.abs(a - want) ? b : a; }, I_BARS[0]);
    var bx = X(vx0) + 0.05 * pw, by = T + ph - 0.07 * ph;      /* scale bar, bottom left */
    ctx.lineWidth = 3; ctx.strokeStyle = '#fff'; ctx.beginPath(); ctx.moveTo(bx, by); ctx.lineTo(bx + bar * sx, by); ctx.stroke();
    ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
    ctx.lineWidth = 3; ctx.strokeStyle = 'rgba(0,0,0,0.65)'; ctx.strokeText(bar + ' µm (approx.)', bx + bar * sx / 2, by - 4);
    ctx.fillStyle = '#fff'; ctx.fillText(bar + ' µm (approx.)', bx + bar * sx / 2, by - 4);
    ctx.restore();
    ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.strokeRect(L, T, pw, ph);
    ctx.fillStyle = C.muted; ctx.font = '11px system-ui, sans-serif'; ctx.textBaseline = 'top'; ctx.textAlign = 'center';
    V.niceTicks(vx0, vx1, 5).forEach(function (t) { ctx.fillText(String(t), X(t), T + ph + 4); });
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    V.niceTicks(vy0, vy1, 5).forEach(function (t) { ctx.fillText(String(t), L - 5, Y(t)); });
    ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillStyle = C.fg;
    ctx.fillText('X (µm, approx.)', L + pw / 2, H - 1);
    ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(m.label, L, 4);
    for (var s = 0; s < 64; s++) {                                   /* colour bar */
      var cc = V.scaleColour(I.scale, 1 - s / 63);
      ctx.fillStyle = V.rgbToHex(cc); ctx.fillRect(L + pw + 12, T + ph * s / 64, 12, ph / 64 + 1);
    }
    ctx.fillStyle = C.muted; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.fillText(V.fmtY(hi), L + pw + 28, T);
    ctx.textBaseline = 'bottom'; ctx.fillText(V.fmtY(lo), L + pw + 28, T + ph);
    drawImageSeries(sc, half, H, C, shown, m, ready);
  }
  function drawImageSeries(cv, W, H, C, shown, m, ready) {
    var I = S.I, ctx = sizeCanvas(cv, W, H), L = 62, R = 14, T = 26, B = 36, pw = W - L - R, ph = H - T - B, i;
    ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
    ctx.font = '12px system-ui, sans-serif'; ctx.textAlign = 'center'; ctx.fillStyle = C.fg; ctx.textBaseline = 'top';
    ctx.fillText(shown.length + ' map' + (shown.length === 1 ? '' : 's') + ' — ' +
      I_FILTERS.filter(function (f) { return f[0] === I.filter; })[0][1].toLowerCase(), L + pw / 2, 4);
    if (shown.length < 2) {
      ctx.fillStyle = C.muted; ctx.textBaseline = 'middle'; ctx.fillText('one map: nothing to compare', W / 2, H / 2);
      return;
    }
    if (!ready) { ctx.fillStyle = C.muted; ctx.textBaseline = 'middle'; ctx.fillText('Decoding the maps…', W / 2, H / 2); return; }
    var ax = V.imageSeriesAxis(shown), xs = ax[1], ys, ylab;
    if (I.plot === 'sharp') { ys = shown.map(sharpOf); ylab = 'Sharpness (a.u.)'; }
    else {
      ys = V.imageRoiMeans(shown.map(function (f) { return I.counts[f.id]; }), I.mask);
      ylab = 'Mean counts per pixel, ' + (I.mask ? 'area' : 'whole image');
    }
    var xlo = Math.min.apply(null, xs), xhi = Math.max.apply(null, xs), good = ys.filter(function (v) { return v === v; });
    var ylo = Math.min.apply(null, good), yhi = Math.max.apply(null, good);
    if (xhi === xlo) { xlo -= 1; xhi += 1; }
    var padY = (yhi - ylo) * 0.08 || Math.abs(yhi) * 0.1 || 1; ylo -= padY; yhi += padY;
    var X = function (v) { return L + (v - xlo) / (xhi - xlo) * pw; }, Y = function (v) { return T + ph - (v - ylo) / (yhi - ylo) * ph; };
    ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.strokeRect(L, T, pw, ph);
    ctx.fillStyle = C.muted; ctx.font = '11px system-ui, sans-serif'; ctx.textBaseline = 'top'; ctx.textAlign = 'center';
    V.niceTicks(xlo, xhi, 6).forEach(function (t) { ctx.fillText(String(t), X(t), T + ph + 4); });
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    V.niceTicks(ylo, yhi, 5).forEach(function (t) { ctx.fillText(String(t), L - 5, Y(t)); });
    ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillStyle = C.fg; ctx.fillText(ax[0], L + pw / 2, H - 1);
    ctx.save(); ctx.translate(12, T + ph / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = 'top'; ctx.fillText(ylab, 0, 0); ctx.restore();
    var order = xs.map(function (v, k) { return k; });
    if (ax[0].indexOf('Z') >= 0) order.sort(function (a, b) { return xs[a] - xs[b]; });   /* a focus curve is read along Z */
    ctx.strokeStyle = C.accent; ctx.lineWidth = 1.6; ctx.beginPath();
    var started = false;
    order.forEach(function (k) {
      if (ys[k] !== ys[k]) return;
      if (!started) { ctx.moveTo(X(xs[k]), Y(ys[k])); started = true; } else ctx.lineTo(X(xs[k]), Y(ys[k]));
    });
    ctx.stroke();
    ctx.fillStyle = C.accent;
    for (i = 0; i < xs.length; i++) if (ys[i] === ys[i]) { ctx.beginPath(); ctx.arc(X(xs[i]), Y(ys[i]), 3, 0, 6.283); ctx.fill(); }
    var cur = shown.indexOf(m);
    if (cur >= 0 && ys[cur] === ys[cur]) { ctx.strokeStyle = C.fg; ctx.lineWidth = 1.6; ctx.beginPath(); ctx.arc(X(xs[cur]), Y(ys[cur]), 7, 0, 6.283); ctx.stroke(); }
  }

  /* ------------------------------------------------------------ download */
  function downloadCsv() {
    var specs = S.specs.filter(function (s) { return S.ticked.has(s.id); });
    if (!specs.length) { $('notes').textContent = 'Tick some spectra first.'; return; }
    saveText('spectra.csv', V.buildCsv(specs));
  }

  /* ---------------------------------------------------------------- setup */
  function init(data) {
    S.data = data;
    S.specs = V.prepare(data);
    S.specs.forEach(function (s) { S.byId[s.id] = s; });
    (data.maps || []).forEach(function (m) { S.mapById[m.id] = m; });
    (data.cameras || []).forEach(function (c) { S.camById[c.id] = c; });
    data.cameras = data.cameras || []; data.maps = data.maps || []; data.imaging = data.imaging || [];
    data.imaging.forEach(function (m) { S.imgById[m.id] = m; });
    var d = data.details;
    $('title').textContent = d.title || 'Experiment data browser';
    document.title = $('title').textContent;
    $('subtitle').textContent = [d.customer, d.reference, d.operator, d.date].filter(Boolean).join('  ·  ');
    $('foot').textContent = 'Made with ' + data.tool + ' on ' + data.generated.replace('T', ' ') +
      '. Self-contained: it needs no network and opens in any modern browser.';
    buildTree();
    buildTabs();
    $('issField').hidden = !S.specs.some(function (s) { return s.reg.iss; });
    $('scaleField').hidden = !S.specs.some(function (s) { return s.reg.binding; });   /* nothing to switch */
    V.seedInclude(S.q.include, data.quant_include);
    V.quantSource.casa = !!data.casa_numbers;
    S.order = (data.panel_order || []).slice();
    V.fitSource.csv = !!(data.fit_csv && data.fit_csv.default);
    $('fit-csv').checked = V.fitSource.csv;
    $('fit-csv-field').hidden = !data.fit_csv;
    renderQuant(); renderFigures(); renderNotes(); renderMethods(); renderHolder(); renderMeta(); renderCameras(); renderMaps(); renderImaging();
    $('boot').hidden = true; $('app').hidden = false;
    showTab(!S.specs.length && data.imaging.length ? 'imaging' : 'plot');   /* a file of images only opens on them */
    applyTheme();

    $('filter').addEventListener('input', function (e) { S.filter = e.target.value; applyFilter(); });
    $('untick').addEventListener('click', function () { tickOnly([]); });
    $('mode').addEventListener('change', function (e) { S.mode = e.target.value; requestRender(); });
    $('norm').addEventListener('change', function (e) { S.norm = e.target.value; requestRender(); });
    $('offset').addEventListener('input', function (e) { S.offset = +e.target.value; requestRender(); });
    $('scale').addEventListener('change', function (e) {
      S.scale = e.target.value;
      S.panels.forEach(function (p) { p.zoom = null; });
      requestRender();
    });
    $('issaxis').addEventListener('change', function (e) {
      S.iss = e.target.value;
      S.panels.forEach(function (p) { p.zoom = null; });
      requestRender();
    });
    $('cols').addEventListener('change', function (e) { S.cols = e.target.value; requestRender(); });
    $('shape').addEventListener('change', function (e) { S.shape = e.target.value; requestRender(); });
    $('resetzoom').addEventListener('click', function () { S.panels.forEach(function (p) { p.zoom = null; }); requestRender(); });
    $('csv').addEventListener('click', downloadCsv);
    $('identify').addEventListener('click', function () {
      S.ident.on = !S.ident.on;
      $('identify').setAttribute('aria-pressed', S.ident.on ? 'true' : 'false');
      document.body.classList.toggle('identifying', S.ident.on);
      renderIdBox();
    });
    $('autolabel').addEventListener('change', function (e) { S.ident.auto = e.target.checked; requestRender(); });
    $('nearbySecondary').addEventListener('change', function (e) { S.ident.secondary = e.target.checked; requestRender(); });
    $('nearbyAuger').addEventListener('change', function (e) { S.ident.auger = e.target.checked; requestRender(); });
    V.FIT_LAYERS.forEach(function (k) {
      $('fit-' + k).addEventListener('change', function (e) { S.fit[k] = e.target.checked; requestRender(); });
    });
    $('fit-csv').addEventListener('change', function (e) {
      V.fitSource.csv = e.target.checked;
      requestRender(); renderQuant(); renderDepth();
    });
    $('zipall').addEventListener('click', downloadEverything);
    $('levPrev').addEventListener('click', function () { stepLevel(-1, false); });
    $('levNext').addEventListener('click', function () { stepLevel(1, false); });
    $('levPlay').addEventListener('click', function () { togglePlay(); });
    G.addEventListener('keydown', function (e) {
      if (S.tab !== 'plot' || e.altKey || e.ctrlKey || e.metaKey || e.shiftKey) return;
      var t = e.target && e.target.tagName;
      if (t === 'INPUT' || t === 'SELECT' || t === 'TEXTAREA' || S.levels.length < 2) return;
      if (e.key === 'ArrowLeft') { stepLevel(-1, false); e.preventDefault(); }
      else if (e.key === 'ArrowRight') { stepLevel(1, false); e.preventDefault(); }
    });
    $('levelOn').addEventListener('change', function (e) { S.levelOn = e.target.checked; requestRender(); });
    $('level').addEventListener('input', function (e) { S.levelIdx = +e.target.value; requestRender(); });
    $('theme').addEventListener('change', function (e) { S.theme = e.target.value; applyTheme(); });
    $('print').addEventListener('click', function () { G.print(); });
    G.addEventListener('beforeprint', function () { S.printing = true; applyTheme(); render(); redrawTab(); });
    G.addEventListener('afterprint', function () { S.printing = false; applyTheme(); });
    if (G.matchMedia) {
      var mq = G.matchMedia('(prefers-color-scheme: dark)');
      if (mq.addEventListener) mq.addEventListener('change', function () { if (S.theme === 'auto') applyTheme(); });
    }
    if (G.ResizeObserver) {
      new G.ResizeObserver(function () { requestRender(); redrawTab(); }).observe($('panels'));
    } else G.addEventListener('resize', requestRender);
    G.addEventListener('resize', function () { if (S.tab === 'cameras' || S.tab === 'maps' || S.tab === 'imaging') redrawTab(); });
    /* start with something on screen: the first sample, all of its spectra */
    if (data.samples.length) {
      var first = data.samples[0];
      setTicked(first.regions.map(function (r) { return r.id; }), true);
    }
  }
  G.XPSViewerState = S;

  var el = $('xps-data');
  if (!el) return;
  V.decode(el.textContent.trim()).then(init).catch(function (err) {
    var b = $('boot'), old = typeof DecompressionStream === 'undefined';
    b.className = 'boot error';
    b.textContent = old
      ? 'This browser is too old to open this page. Use Chrome or Edge 80+, Firefox 113+ or Safari 16.4+.'
      : 'The data in this file could not be read (' + (err && err.message ? err.message : err) +
        '). The file may have been damaged in transit: ask for a fresh copy.';
  });
})(typeof globalThis !== 'undefined' ? globalThis : window);
