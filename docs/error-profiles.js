/* Error Profiles: one radar per FP over the 14 FP-DeErr metrics, an overlay of up to four FPs, and a data table.
   Data: data/fp_profiles.json (built from the published leaderboard values by build_fp_profiles.py).
   Radius = 0.1 + 0.9 * score, where score runs from 0 at the inner ring (the worst end of the scale)
   to 1 at the outer ring (the best end). Vanilla JS and inline SVG only. */
(function () {
  'use strict';

  var NS = 'http://www.w3.org/2000/svg';
  var TASK = {
    // colours are CSS variables (dark values in error-profiles.html, light values in site-theme.css),
    // so the radars follow the light/dark switch without being redrawn
    'Force': { color: 'var(--ep-force)', label: 'Force prediction' },
    'Phase stability': { color: 'var(--ep-phase)', label: 'Phase stability' },
    'Elemental ordering': { color: 'var(--ep-order)', label: 'Elemental ordering' },
    'NEB': { color: 'var(--ep-neb)', label: 'Ion migration (NEB)' }
  };
  var FP_COLOR = 'var(--ep-fp)', MED_COLOR = 'var(--ep-med)', GRID = 'var(--ep-grid)', INNER = 'var(--ep-inner)';
  var OVERLAY = ['var(--ep-ov1)', 'var(--ep-ov2)', 'var(--ep-ov3)', 'var(--ep-ov4)'];
  var MAX_OVERLAY = 4, R0 = 0.1;
  var D, AX, N, FPS, BY, BESTV = [];
  var picked = [];

  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    for (var k in attrs) {
      // SVG presentation attributes cannot hold var(); colours given as CSS variables go into the style instead
      if ((k === 'fill' || k === 'stroke') && String(attrs[k]).indexOf('var(') === 0) e.style.setProperty(k, attrs[k]);
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }
  function h(tag, attrs, text) {
    var e = document.createElement(tag);
    for (var k in (attrs || {})) e.setAttribute(k, attrs[k]);
    if (text !== undefined) e.textContent = text;
    return e;
  }
  function ang(i) { return Math.PI / 2 + Math.PI / N + i * 2 * Math.PI / N; }
  function pt(c, R, i, r) { var a = ang(i); return [c[0] + r * R * Math.cos(a), c[1] - r * R * Math.sin(a)]; }

  function fmt(x) { return String(+x.toFixed(4)); }
  function unitOf(ax, x) {
    if (ax.unit === '%') return fmt(x) + '%';
    if (ax.unit === 'of 154') return fmt(x);
    return fmt(x) + (ax.unit ? ' ' + ax.unit : '');
  }
  function rangeText(ax) {
    var s = unitOf(ax, ax.inner) + ' → ' + unitOf(ax, ax.outer);
    return ax.unit === 'of 154' ? s + ' of 154' : s;
  }
  // tooltips: the precision stored in the source (v.decimals); tables: the precision the leaderboards publish
  // (NEB percentages 2 decimals, barrier MAE 4 decimals, all other metrics as stored).
  function pubDecimals(ax, v) {
    if (ax.task === 'NEB' && ax.unit === '%') return 2;
    if (ax.task === 'NEB' && ax.unit === 'eV') return 4;
    return v.decimals;
  }
  function withUnit(ax, s) {
    if (ax.unit === '%') return s + '%';
    if (ax.unit === 'of 154') return s + ' of 154';
    return s + (ax.unit ? ' ' + ax.unit : '');
  }
  function tipText(ax, v) { return withUnit(ax, v.value.toFixed(v.decimals)); }
  function valueText(ax, v) {
    var s = v.value.toFixed(pubDecimals(ax, v));
    if (ax.unit === '%') return s + '%';
    if (ax.unit === 'of 154') return s + ' of 154';
    return s + (ax.unit ? ' ' + ax.unit : '');
  }

  // ---------------------------------------------------------------- tooltip
  var tip;
  function showTip(e, html) {
    tip.innerHTML = html; tip.style.display = 'block';
    var x = e.clientX + 14, y = e.clientY + 14, w = tip.offsetWidth, hh = tip.offsetHeight;
    if (x + w > innerWidth - 8) x = e.clientX - w - 14;
    if (y + hh > innerHeight - 8) y = e.clientY - hh - 14;
    tip.style.left = x + 'px'; tip.style.top = y + 'px';
  }
  function hideTip() { tip.style.display = 'none'; }
  function esc(s) { return String(s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  // metric help for the two NEB axes that need it (axis 12 note checked against the data by the page test)
  var NOTE = {
    11: 'Paths that missed the NEB convergence criterion, out of 154; fewer such paths is further out.',
    12: '29 of 32 FPs lie between 89.5% and 96.7%; NEP89 (83.0%), eqV2 (55.0%) and GPTFF (47.0%) are lower.'
  };
  function tipHtml(fp, ax, v) {
    return '<b>' + esc(fp) + '</b><br>' + ax.axis + '. ' + esc(ax.metric) + ': <b>' + esc(tipText(ax, v)) + '</b>' +
      '<div class="t-m">scale ' + esc(rangeText(ax)) + ' (worst → best)</div>' +
      (NOTE[ax.axis] ? '<div class="t-m">' + esc(NOTE[ax.axis]) + '</div>' : '');
  }

  // ---------------------------------------------------------------- radar frame
  function frame(svg, c, R, o) {
    var g = el('g', {}, svg);
    [0.25, 0.5, 0.75, 1].forEach(function (q) {
      var r = R0 + (1 - R0) * q, p = [];
      for (var i = 0; i < N; i++) p.push(pt(c, R, i, r).join(','));
      el('polygon', { points: p.join(' '), fill: 'none', stroke: GRID, 'stroke-width': o.grid }, g);
    });
    var inner = [];
    for (var i = 0; i < N; i++) inner.push(pt(c, R, i, R0).join(','));
    el('polygon', { points: inner.join(' '), fill: 'none', stroke: INNER, 'stroke-width': o.grid }, g);
    for (i = 0; i < N; i++) {
      var a = pt(c, R, i, R0), b = pt(c, R, i, 1);
      el('line', { x1: a[0], y1: a[1], x2: b[0], y2: b[1], stroke: GRID, 'stroke-width': o.grid }, g);
    }
    var step = 2 * Math.PI / N, ra = 1.10 * R;
    Object.keys(TASK).forEach(function (t) {
      var idx = AX.map(function (ax, i) { return ax.task === t ? i : -1; }).filter(function (i) { return i >= 0; });
      var a0 = ang(idx[0]) - 0.42 * step, a1 = ang(idx[idx.length - 1]) + 0.42 * step;
      var p0 = [c[0] + ra * Math.cos(a0), c[1] - ra * Math.sin(a0)], p1 = [c[0] + ra * Math.cos(a1), c[1] - ra * Math.sin(a1)];
      el('path', { d: 'M' + p0.join(',') + ' A' + ra + ',' + ra + ' 0 0 0 ' + p1.join(','), fill: 'none', stroke: TASK[t].color,
        'stroke-width': o.arc, 'stroke-linecap': 'butt' }, g);
    });
    if (o.numbers) {
      for (i = 0; i < N; i++) {
        var q = pt(c, R, i, 1.25);
        var tx = el('text', { x: q[0], y: q[1], 'text-anchor': 'middle', 'dominant-baseline': 'central', fill: TASK[AX[i].task].color,
          'font-size': o.numbers, 'font-weight': 700 }, g);
        tx.textContent = AX[i].axis;
      }
    }
    var med = [];
    for (i = 0; i < N; i++) med.push(pt(c, R, i, R0 + (1 - R0) * AX[i].median_score).join(','));
    el('polygon', { points: med.join(' '), fill: 'none', stroke: MED_COLOR, 'stroke-width': o.med, 'stroke-dasharray': o.dash }, g);
    return g;
  }

  function profile(svg, c, R, fp, color, o) {
    var vals = BY[fp], p = [];
    for (var i = 0; i < N; i++) p.push(pt(c, R, i, vals[i].radius).join(','));
    var g = el('g', {}, svg);
    el('polygon', { points: p.join(' '), fill: color, 'fill-opacity': o.fill, stroke: color, 'stroke-width': o.line, 'stroke-linejoin': 'round' }, g);
    for (i = 0; i < N; i++) {
      var q = pt(c, R, i, vals[i].radius);
      el('circle', { cx: q[0], cy: q[1], r: o.dot, fill: color, stroke: 'var(--ep-dot)', 'stroke-width': o.dot * 0.35 }, g);
      var hit = el('circle', { cx: q[0], cy: q[1], r: o.hit, fill: 'transparent', class: 'ep-pt' }, g);
      (function (ax, v) {
        hit.addEventListener('mousemove', function (e) { showTip(e, tipHtml(fp, ax, v)); });
        hit.addEventListener('mouseleave', hideTip);
        var t = el('title', {}, hit); t.textContent = fp + ', ' + ax.axis + '. ' + ax.metric + ': ' + tipText(ax, v);
      })(AX[i], vals[i]);
    }
    return g;
  }

  // ---------------------------------------------------------------- key
  function taskNames(svg, c, R, fs, halo) {
    Object.keys(TASK).forEach(function (t) {
      var idx = AX.map(function (ax, i) { return ax.task === t ? i : -1; }).filter(function (i) { return i >= 0; });
      var a = (ang(idx[0]) + ang(idx[idx.length - 1])) / 2, r = 0.86 * R;
      var x = c[0] + r * Math.cos(a), y = c[1] - r * Math.sin(a), rot = -(a * 180 / Math.PI - 90);
      if (Math.sin(a) < 0) rot += 180;
      var tx = el('text', { x: x, y: y, 'text-anchor': 'middle', 'dominant-baseline': 'central', fill: TASK[t].color, 'font-size': fs,
        'font-weight': 700, transform: 'rotate(' + rot + ' ' + x + ' ' + y + ')', 'paint-order': 'stroke', stroke: halo, 'stroke-width': 4 }, svg);
      tx.textContent = TASK[t].label;
    });
  }

  // name lines as in the v6.4 key: names up to 26 characters stay on one line; longer ones put a threshold in parentheses
  // on its own line, otherwise wrap once at a space
  function nameLines(m) {
    if (m.length <= 26) return [m];
    var k = m.indexOf(' (');
    if (k > 0) return [m.slice(0, k), m.slice(k + 1)];
    var cut = m.lastIndexOf(' ', 26);
    return [m.slice(0, cut), m.slice(cut + 1)];
  }

  // labelled key: the 14 "N. Name" + "worst → best" labels around the circle, stacked per side without overlap and kept
  // clear of the task ring; the viewBox is then fitted to the drawn content.
  var KEY_FS = 15, KEY_LH = 18.5, KEY_GAP = 12, RING_CLEAR = 14;
  function labelledKey(svg) {
    var c = [500, 330], R = 190, arcW = 8;
    frame(svg, c, R, { grid: 1, arc: arcW, numbers: 0, med: 1.7, dash: '6 4' });
    taskNames(svg, c, R, 14, 'var(--ep-halo)');
    var ringOut = 1.10 * R + arcW / 2 + RING_CLEAR;
    var sides = { L: [], R: [] };
    AX.forEach(function (ax, i) {
      var a = ang(i), side = Math.cos(a) < 0 ? 'L' : 'R', lines = nameLines(ax.metric);
      var g = el('g', { class: 'ep-lbl', 'data-axis': ax.axis }, svg);
      var tx = el('text', { 'font-size': KEY_FS, fill: TASK[ax.task].color, 'text-anchor': side === 'L' ? 'end' : 'start' }, g);
      lines.concat([rangeText(ax)]).forEach(function (ln, j) {
        var ts = el('tspan', { x: 0, dy: j ? KEY_LH : 0 }, tx);
        if (j === 0) {
          var nb = el('tspan', { 'font-weight': 700 }, ts); nb.textContent = ax.axis + '. ';
          ts.appendChild(document.createTextNode(ln));
        } else ts.textContent = ln;
        if (j === lines.length) { ts.setAttribute('class', 'rng'); ts.setAttribute('fill-opacity', '0.85'); ts.setAttribute('font-size', KEY_FS - 1.5); }
      });
      var bb = tx.getBBox();
      sides[side].push({ g: g, tx: tx, a: a, h: bb.height, asc: -bb.y, want: c[1] - 1.24 * R * Math.sin(a), side: side });
    });
    Object.keys(sides).forEach(function (k) {
      var L = sides[k].sort(function (p, q) { return p.want - q.want; });
      L.forEach(function (o) { o.top = o.want - o.h / 2; });
      for (var i = 1; i < L.length; i++) L[i].top = Math.max(L[i].top, L[i - 1].top + L[i - 1].h + KEY_GAP);
      // pull the stack back up symmetrically if it was pushed below its wanted centre
      var shift = (L[L.length - 1].top + L[L.length - 1].h / 2 - L[L.length - 1].want) / 2;
      for (i = 0; i < L.length; i++) L[i].top -= Math.max(0, shift);
      for (i = L.length - 2; i >= 0; i--) L[i].top = Math.min(L[i].top, L[i + 1].top - L[i].h - KEY_GAP);
      L.forEach(function (o) {
        var t0 = o.top, t1 = o.top + o.h, dy = (t0 <= c[1] && t1 >= c[1]) ? 0 : Math.min(Math.abs(t0 - c[1]), Math.abs(t1 - c[1]));
        var clear = dy < ringOut ? Math.sqrt(ringOut * ringOut - dy * dy) : 0;
        var dx = Math.max(clear, 1.24 * R * Math.abs(Math.cos(o.a)), 18);
        var x = o.side === 'L' ? c[0] - dx : c[0] + dx;
        o.tx.setAttribute('transform', 'translate(' + x + ',' + (t0 + o.asc) + ')');
      });
    });
    var bb = svg.getBBox(), pad = 10;
    svg.setAttribute('viewBox', [bb.x - pad, bb.y - pad, bb.width + 2 * pad, bb.height + 2 * pad].map(function (v) { return Math.round(v); }).join(' '));
  }

  function buildKey() {
    labelledKey(document.getElementById('ep-key-svg'));
    var sm = document.getElementById('ep-key-svg-sm');
    frame(sm, [210, 210], 150, { grid: 1, arc: 7, numbers: 15, med: 1.6, dash: '6 4' });
    taskNames(sm, [210, 210], 150, 13, 'var(--ep-halo)');
    // legend
    var lg = document.getElementById('ep-legend');
    function sample(kind) {
      var s = el('svg', { viewBox: '0 0 34 10', 'aria-hidden': 'true' });
      if (kind === 'fp') el('line', { x1: 1, y1: 5, x2: 33, y2: 5, stroke: FP_COLOR, 'stroke-width': 2.4 }, s);
      else el('line', { x1: 1, y1: 5, x2: 33, y2: 5, stroke: MED_COLOR, 'stroke-width': 1.8, 'stroke-dasharray': '5 3' }, s);
      return s;
    }
    [['fp', 'FP'], ['med', 'Median of the ' + FPS.length + ' FPs'], [null, 'Outer ring = best'],
     [null, 'Inner ring = worst'], [null, 'Ranges: worst → best']].forEach(function (it) {
      var row = h('div', { class: 'lg' });
      if (it[0]) row.appendChild(sample(it[0]));
      row.appendChild(h('span', {}, it[1]));
      lg.appendChild(row);
    });
    // numbered list: shown only at phone width, where the labelled key is replaced by the compact one
    var box = document.getElementById('ep-metrics');
    Object.keys(TASK).forEach(function (t) {
      var d = h('div'), hd = h('h4', {}, TASK[t].label); hd.style.color = TASK[t].color;
      d.appendChild(hd);
      var ol = h('ol');
      AX.forEach(function (ax) {
        if (ax.task !== t) return;
        var li = h('li'), n = h('span', { class: 'num' }, ax.axis + '.');
        n.style.color = TASK[t].color;
        li.appendChild(n); li.appendChild(document.createTextNode(ax.metric));
        li.appendChild(h('span', { class: 'rng' }, rangeText(ax)));
        if (NOTE[ax.axis]) li.appendChild(h('span', { class: 'note' }, NOTE[ax.axis]));
        ol.appendChild(li);
      });
      d.appendChild(ol); box.appendChild(d);
    });
  }

  // ---------------------------------------------------------------- cards
  var cards = {};
  function buildCards() {
    var grid = document.getElementById('ep-grid');
    FPS.forEach(function (f) {
      var card = h('div', { class: 'ep-card', 'data-fp': f.name });
      card.appendChild(h('h3', {}, f.name));
      card.appendChild(h('div', { class: 'sub' }, f.training));
      var svg = el('svg', { viewBox: '0 0 240 240', role: 'img', 'aria-label': 'Error profile of ' + f.name });
      frame(svg, [120, 120], 82, { grid: 0.8, arc: 4, numbers: 10, med: 1.1, dash: '4 3' });
      profile(svg, [120, 120], 82, f.name, FP_COLOR, { fill: 0.2, line: 1.6, dot: 2.2, hit: 7 });
      card.appendChild(svg);
      var b = h('button', { type: 'button', class: 'ep-add', 'aria-pressed': 'false', title: 'Add ' + f.name + ' to the overlay' }, '+ overlay');
      b.addEventListener('click', function () { toggle(f.name); });
      card.appendChild(b);
      grid.appendChild(card);
      cards[f.name] = card;
    });
  }

  // ---------------------------------------------------------------- overlay
  function toggle(name) {
    var i = picked.indexOf(name);
    if (i >= 0) picked.splice(i, 1);
    else if (picked.length < MAX_OVERLAY) picked.push(name);
    drawOverlay();
  }
  function drawOverlay() {
    var svg = document.getElementById('ep-ov-svg');
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    var c = [210, 220], R = 165;
    frame(svg, c, R, { grid: 1, arc: 7, numbers: 15, med: 1.5, dash: '6 4' });
    picked.forEach(function (name, k) { profile(svg, c, R, name, OVERLAY[k], { fill: 0.1, line: 2.2, dot: 3.2, hit: 9 }); });
    // chips and select
    var chips = document.getElementById('ep-chips');
    chips.textContent = '';
    picked.forEach(function (name, k) {
      var ch = h('span', { class: 'ep-chip' }), dot = h('i'); dot.style.background = OVERLAY[k];
      ch.appendChild(dot); ch.appendChild(document.createTextNode(name));
      var x = h('button', { type: 'button', 'aria-label': 'Remove ' + name }, '×');
      x.addEventListener('click', function () { toggle(name); });
      ch.appendChild(x); chips.appendChild(ch);
    });
    var sel = document.getElementById('ep-select');
    sel.disabled = picked.length >= MAX_OVERLAY;
    Array.prototype.forEach.call(sel.options, function (o) { if (o.value) o.disabled = picked.indexOf(o.value) >= 0; });
    document.getElementById('ep-hint').textContent = picked.length >= MAX_OVERLAY ? 'four FPs selected' : 'up to four FPs';
    Object.keys(cards).forEach(function (name) {
      var b = cards[name].querySelector('.ep-add'), k = picked.indexOf(name);
      b.setAttribute('aria-pressed', k >= 0 ? 'true' : 'false');
      b.textContent = k >= 0 ? '✓ overlay' : '+ overlay';
      b.style.setProperty('--sel', k >= 0 ? OVERLAY[k] : '');
    });
    // values table
    var t = document.getElementById('ep-vals');
    t.textContent = '';
    var tr = h('tr');
    tr.appendChild(h('th', {}, 'Metric'));
    tr.appendChild(h('th', {}, 'Scale (worst → best)'));
    picked.forEach(function (name, k) {
      var th = h('th'), sw = h('span', { class: 'sw' }); sw.style.background = OVERLAY[k];
      th.appendChild(sw); th.appendChild(document.createTextNode(name)); tr.appendChild(th);
    });
    t.appendChild(tr);
    if (!picked.length) {
      var r0 = h('tr'), td0 = h('td', { colspan: 2 }, 'Select an FP above to list its values.');
      r0.appendChild(td0); t.appendChild(r0);
    }
    AX.forEach(function (ax, i) {
      if (!picked.length) return;
      var r = h('tr'), m = h('td'), num = h('b', {}, ax.axis + '. ');
      num.style.color = TASK[ax.task].color;
      m.appendChild(num); m.appendChild(document.createTextNode(ax.metric));
      r.appendChild(m);
      r.appendChild(h('td', { class: 'rng' }, rangeText(ax)));
      picked.forEach(function (name) { r.appendChild(h('td', {}, valueText(ax, BY[name][i]))); });
      t.appendChild(r);
    });
    if (typeof fpbUpdateShells === 'function') fpbUpdateShells();
    try {
      var u = new URL(location.href);
      if (picked.length) u.searchParams.set('overlay', picked.join(',')); else u.searchParams.delete('overlay');
      history.replaceState(null, '', u);
    } catch (e) {}
  }
  function buildOverlay() {
    var sel = document.getElementById('ep-select');
    sel.appendChild(h('option', { value: '' }, 'Add an FP…'));
    FPS.forEach(function (f) { sel.appendChild(h('option', { value: f.name }, f.name)); });
    sel.addEventListener('change', function () { if (sel.value) toggle(sel.value); sel.value = ''; });
    var q = new URLSearchParams(location.search).get('overlay');
    if (q) q.split(',').forEach(function (s) { s = s.trim(); if (BY[s] && picked.length < MAX_OVERLAY && picked.indexOf(s) < 0) picked.push(s); });
    drawOverlay();
  }

  // ---------------------------------------------------------------- data and source tables
  function buildTables() {
    var t = document.getElementById('ep-data'), tr = h('tr');
    t.textContent = '';                     // replaces the static header that fp-filter.js finds at load
    tr.appendChild(h('th', {}, 'FP'));
    AX.forEach(function (ax) {
      var th = h('th', { title: ax.metric + ' (' + rangeText(ax) + ')' }, ax.axis + '. ' + ax.metric + (ax.unit && ax.unit !== '%' ? ' (' + ax.unit + ')' : ax.unit === '%' ? ' (%)' : ''));
      th.style.color = TASK[ax.task].color;
      tr.appendChild(th);
    });
    tr.appendChild(h('th', { class: 'ver-col' }, 'Version (training)'));
    t.appendChild(tr);
    FPS.forEach(function (f) {
      var r = h('tr');
      r.appendChild(h('td', { class: 'fp-name' }, f.name));
      AX.forEach(function (ax, i) {
        var v = BY[f.name][i], s = v.value.toFixed(pubDecimals(ax, v));
        var td = h('td', { 'data-val': v.value, title: v.source }, s);
        if (v.value === BESTV[i]) td.classList.add('best');
        r.appendChild(td);
      });
      var vt = h('td', { class: 'training-col' });   // as on the leaderboards: checkpoint, then (training data)
      vt.appendChild(h('span', { class: 'ver' }, f.version));
      vt.appendChild(document.createTextNode(' '));
      vt.appendChild(h('span', { class: 'trn' }, f.version_training));
      r.appendChild(vt);
      t.appendChild(r);
    });
    var src = document.getElementById('ep-src'), hr = h('tr');
    ['#', 'Metric', 'Application', 'Source', 'Scale (worst → best)'].forEach(function (s) { hr.appendChild(h('th', {}, s)); });
    src.appendChild(hr);
    AX.forEach(function (ax, i) {
      var r = h('tr');
      r.appendChild(h('td', {}, String(ax.axis)));
      r.appendChild(h('td', {}, ax.metric));
      var app = h('td', {}, TASK[ax.task].label);
      app.style.color = TASK[ax.task].color;   // same colour as the application's section on the key
      r.appendChild(app);
      r.appendChild(h('td', {}, FPS[0].values[i].source.replace(/models\[fp_key=[^\]]*\]/, 'models[*]')));
      r.appendChild(h('td', {}, rangeText(ax) + (NOTE[ax.axis] ? '. ' + NOTE[ax.axis] : '')));
      src.appendChild(r);
    });
  }

  // ---------------------------------------------------------------- horizontal-scroll affordance
  // "← More metrics →" hint, round scroll buttons and edge fades, copied from force-error.html
  // (only the first-header lookup differs: these tables have no <thead>). The CSS is already on the page.
  function fpbShells() {
    document.querySelectorAll('.table-scroll').forEach(sc => {
      if (sc.parentElement && sc.parentElement.classList.contains('scroll-shell')) return;
      const shell = document.createElement('div');
      shell.className = 'scroll-shell';
      sc.parentNode.insertBefore(shell, sc);
      const hint = document.createElement('div');
      hint.className = 'scroll-hint';
      hint.innerHTML = '<span class="ar ar-l" aria-hidden="true">&#8592;</span>'
                     + '<span>More metrics</span>'
                     + '<span class="ar ar-r" aria-hidden="true">&#8594;</span>';
      shell.appendChild(hint);
      shell.appendChild(sc);
      ['prev', 'next'].forEach(dir => {
        const b = document.createElement('button');
        b.type = 'button';
        b.className = 'scroll-nudge ' + dir;
        b.setAttribute('aria-label', dir === 'prev' ? 'Scroll table left' : 'Scroll table right');
        b.innerHTML = dir === 'prev' ? '<svg width="17" height="17" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"><path d="M15 18l-6-6 6-6"/></svg>' : '<svg width="17" height="17" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"><path d="M9 18l6-6-6-6"/></svg>';
        b.addEventListener('click', () => sc.scrollBy(
          { left: (dir === 'prev' ? -1 : 1) * sc.clientWidth * 0.6, behavior: 'smooth' }));
        shell.appendChild(b);
      });
      sc.addEventListener('scroll', () => fpbUpdateShell(shell), { passive: true });
    });
  }
  function fpbUpdateShell(shell) {
    const sc = shell.querySelector('.table-scroll');
    if (!sc) return;
    const room = sc.scrollWidth - sc.clientWidth;
    const canLeft = sc.scrollLeft > 4;
    const canRight = sc.scrollLeft < room - 4;
    // A sliver of overflow is not worth a control: below this the table counts as
    // fitting, which also keeps the +/-4px direction tolerance from ever hiding both
    // arrows at once (that needs room <= 8).
    shell.classList.toggle('has-overflow', room > 12);
    shell.classList.toggle('at-end', !canRight);
    shell.classList.toggle('at-start', !canLeft);
    const prev = shell.querySelector('.scroll-nudge.prev');
    const next = shell.querySelector('.scroll-nudge.next');
    if (prev) { prev.classList.toggle('lit', canLeft); prev.disabled = !canLeft; }
    if (next) { next.classList.toggle('lit', canRight); next.disabled = !canRight; }
    const hintL = shell.querySelector('.scroll-hint .ar-l');
    const hintR = shell.querySelector('.scroll-hint .ar-r');
    if (hintL) hintL.classList.toggle('lit', canLeft);
    if (hintR) hintR.classList.toggle('lit', canRight);
    // Everything is measured against the <table> box itself, so the scroller's own
    // padding, the horizontal scrollbar below it, and anything outside the shell
    // (section header, dataset description, notes) are all excluded. The buttons are
    // centred on the table's midpoint and pulled back by half their own height.
    const tbl = sc.querySelector('table');
    if (!tbl) return;
    const top = tbl.offsetTop, h = tbl.offsetHeight;
    shell.style.setProperty('--fade-top', top + 'px');
    shell.style.setProperty('--fade-bottom', (shell.offsetHeight - (top + h)) + 'px');
    // The pinned identifier column is not part of the scrollable metric area, so the
    // left control and the left fade start where that column ends.
    const firstTh = tbl.querySelector('th');
    shell.style.setProperty('--sticky-w',
      (firstTh ? Math.round(firstTh.getBoundingClientRect().width) : 0) + 'px');
    shell.querySelectorAll('.scroll-nudge').forEach(b => { b.style.top = (top + h / 2) + 'px'; });
  }
  function fpbUpdateShells() { document.querySelectorAll('.scroll-shell').forEach(fpbUpdateShell); }
  window.addEventListener('resize', fpbUpdateShells);
  window.fpbUpdateShells = fpbUpdateShells;   // fp-filter.js calls this after hiding rows, as on the leaderboards

  // ---------------------------------------------------------------- follow the FP filter (fp-filter.js hides data-table rows)
  function followFilter() {
    var t = document.getElementById('ep-data');
    function sync() {
      var shown = 0;
      Array.prototype.forEach.call(t.querySelectorAll('tr'), function (r) {
        var td = r.querySelector('td.fp-name');
        if (!td) return;
        var hide = r.classList.contains('fpf-hide');
        cards[td.textContent].classList.toggle('fpf-hide', hide);
        if (!hide) shown++;
      });
      document.getElementById('ep-none').style.display = shown ? 'none' : 'block';
    }
    new MutationObserver(sync).observe(t, { subtree: true, attributes: true, attributeFilter: ['class'] });
    sync();
  }

  function init() {
    tip = h('div', { id: 'ep-tip', role: 'tooltip' });
    document.body.appendChild(tip);
    fetch('data/fp_profiles.json').then(function (r) { return r.json(); }).then(function (d) {
      D = d; AX = d.axes; N = AX.length; FPS = d.fps; BY = {};
      FPS.forEach(function (f) { BY[f.name] = f.values; });
      // best in column, as on the leaderboards: the maximum (or the minimum for lower-is-better metrics)
      // over all 32 FPs, so filtering never moves the mark
      BESTV = AX.map(function (ax, i) {
        var vals = FPS.map(function (f) { return f.values[i].value; });
        return ax.lower_is_better ? Math.min.apply(null, vals) : Math.max.apply(null, vals);
      });
      buildKey(); buildCards(); buildOverlay(); buildTables(); followFilter();
      fpbShells(); fpbUpdateShells();
    }).catch(function (e) {
      var g = document.getElementById('ep-grid');
      g.textContent = 'The profile data could not be loaded (' + e.message + ').';
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
