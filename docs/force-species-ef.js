/* Per-element force performance (species enrichment factor, EF) for every FP on the force leaderboards.
   A small periodic-table button beside each FP name in the three leaderboard tables opens a panel with four
   periodic tables: (a) highly accurate force predictions, (b) large-force-error atoms, (c) and (d) joint
   force magnitude-angle accuracy below 1 deg and 20 deg, with one tab per dataset.
   Data: data/force_species_ef_<dataset>.json, written by Force_error/scripts/export_species_ef.py.
   Every EF is computed here from the integer counts in those files. Colours, scales and number formats
   follow the manuscript figure code (ef_plot.py). The button sits inside the FP cell, so the FP filter
   (fp-filter.js), which ignores clicks on buttons and drops buttons from the FP name, is unaffected. */
(function () {
  'use strict';

  var DATASETS = [
    { id: 'matpes_pbe', tab: 'tab-pbe', label: 'MatPES-PBE' },
    { id: 'matpes_r2scan', tab: 'tab-r2scan', label: 'MatPES-r2SCAN' },
    { id: 'omat24_rattled_1000', tab: 'tab-rattled', label: 'OMat24 rattled-1000' }
  ];
  var PANELS = [
    { key: 'acc', letter: 'a', title: 'Highly accurate force predictions', cond: '|\u0394|F|| < 0.01 eV/\u00c5', lfe: false },
    { key: 'lfe', letter: 'b', title: 'Large-force-error atoms', cond: '|\u0394|F|| > 1 eV/\u00c5', lfe: true },
    { key: 'joint1', letter: 'c', title: 'Joint force magnitude-angle accuracy', cond: '|\u0394|F|| < 0.01 eV/\u00c5 and \u0394\u03b8 < 1\u00b0', lfe: false },
    { key: 'joint20', letter: 'd', title: 'Joint force magnitude-angle accuracy', cond: '|\u0394|F|| < 0.01 eV/\u00c5 and \u0394\u03b8 < 20\u00b0', lfe: false }
  ];
  var CASE_WORD = { acc: 'highly accurate predictions', lfe: 'large force errors', joint1: 'joint accurate predictions (< 1\u00b0)', joint20: 'joint accurate predictions (< 20\u00b0)' };

  /* ---------------------------------------------------------------- colour scale (ef_plot.py) */
  var STOPS = [[-6,'#321009'],[-4,'#50190b'],[-3,'#68210c'],[-2,'#89300e'],[-1.5,'#a44317'],
               [-1,'#d16b37'],[-0.5,'#efab7b'],[-0.2,'#f8d6b9'],[0,'#fcf9f1'],
               [0.2,'#c5e5d9'],[0.5,'#85c7b8'],[1,'#339e8d'],[1.5,'#05776b'],
               [2,'#005955'],[3,'#004147'],[4,'#00323a'],[6,'#001921']];
  var LARGE_STOPS = [[-4,'#bb4026'],[-3,'#d1542d'],[-2,'#eb7645'],[-1.5,'#f09364'],
                     [-1,'#f6b28c'],[-0.5,'#fad3b5'],[-0.2,'#fcede0'],[0,'#fcf9f1'],
                     [0.2,'#def2ea'],[0.5,'#bde9dc'],[1,'#93dbcc'],[1.5,'#72d0be'],
                     [2,'#51c5b2'],[3,'#28b39f'],[4,'#0da18d'],[5,'#008f7e'],[6,'#007b70']];
  function domain(lfe) { return lfe ? [-6, 4] : [-3, 3]; }
  function hex2rgb(h) { return [parseInt(h.substr(1, 2), 16), parseInt(h.substr(3, 2), 16), parseInt(h.substr(5, 2), 16)]; }
  function pyRound(x) { var f = Math.floor(x), d = x - f; if (d > 0.5) return f + 1; if (d < 0.5) return f; return f % 2 === 0 ? f : f + 1; }
  function shade(value, lfe) {
    var dm = domain(lfe), lo = dm[0], hi = dm[1];
    var z = value <= 0 ? lo : Math.max(lo, Math.min(hi, Math.log2(value)));
    if (lfe) z = -z;
    var stops = lfe ? LARGE_STOPS : STOPS;
    for (var i = 0; i + 1 < stops.length; i++) {
      var a = stops[i][0], b = stops[i + 1][0];
      if (z <= b) {
        var t = (z - a) / (b - a), c1 = hex2rgb(stops[i][1]), c2 = hex2rgb(stops[i + 1][1]);
        return '#' + [0, 1, 2].map(function (k) { return ('0' + pyRound(c1[k] + (c2[k] - c1[k]) * t).toString(16)).slice(-2); }).join('');
      }
    }
    return stops[stops.length - 1][1];
  }
  function ink(hex) {
    var v = hex2rgb(hex).map(function (c) { c /= 255; return c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4); });
    var lum = 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2];
    if (lum < 0.18) return '#ffffff';
    if (lum < 0.25) return '#010304';
    return '#092634';
  }

  /* ---------------------------------------------------------------- numbers (ef_plot.format_ef, decimals=1) */
  function fixed(v, p) {
    var s = v * Math.pow(10, p);
    if (Math.abs(s - Math.floor(s) - 0.5) < 1e-12 && Number.isInteger(s * 2)) {
      return (pyRound(s) / Math.pow(10, p)).toFixed(p);
    }
    return v.toFixed(p);
  }
  function formatEF(v) {
    if (v === 0) return '0';
    if (v < 0.1) {
      if (v < 0.01) return '<0.01';
      var places = -Math.floor(Math.log10(v)), val = fixed(v, places);
      return parseFloat(val) >= 0.1 ? '0.1' : val;
    }
    return fixed(v, 1);
  }
  function int(n) { return n.toLocaleString('en-US'); }
  function pct(x, n) { return (100 * x / n).toFixed(2) + ' %'; }

  /* ---------------------------------------------------------------- layout */
  var PERIODS = [
    [0, 'H . . . . . . . . . . . . . . . . He'],
    [0, 'Li Be . . . . . . . . . . B C N O F Ne'],
    [0, 'Na Mg . . . . . . . . . . Al Si P S Cl Ar'],
    [0, 'K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr'],
    [0, 'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe'],
    [0, 'Cs Ba . Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'],
    [3, 'La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu'],
    [3, 'Ac Th Pa U Np Pu']
  ];
  var CW = 34, CH = 38, GAP = 2, PADX = 6, TOP = 50, FGAP = 12;
  function cellPos(row, col) { return [PADX + col * CW, TOP + row * CH + (row >= 6 ? FGAP : 0)]; }

  function esc(s) { return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;'); }

  function panelSVG(d, fp, panel, dsLabel) {
    var rec = d.fps[fp], N = rec.n, X = rec.x[panel.key], minN = d.min_atoms, minP = d.min_parents;
    var k = d.fields, iN = k.indexOf('n'), iX = k.indexOf(panel.key), iP = k.indexOf(panel.key + '_parents');
    var W = PADX * 2 + 18 * CW, H = TOP + 8 * CH + FGAP + 96;
    var out = [], up = 0, down = 0;
    out.push('<svg class="sef-svg" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="' + esc(panel.letter + ' ' + panel.title + ', ' + panel.cond + ', ' + fp + ', ' + dsLabel) + '">');
    out.push('<text x="' + PADX + '" y="20" class="sef-t1"><tspan class="sef-letter">' + panel.letter + '</tspan>\u2002' + esc(panel.title) + '</text>');
    out.push('<text x="' + (PADX + 22) + '" y="40" class="sef-t2">' + esc(panel.cond) + '</text>');
    PERIODS.forEach(function (p, row) {
      var toks = p[1].split(' ');
      toks.forEach(function (el, j) {
        var col = p[0] + j, xy = cellPos(row, col), x = xy[0], y = xy[1];
        if (el === '.') {
          if (row === 5 && col === 2) out.push('<text x="' + (x + CW / 2) + '" y="' + (y + CH / 2 + 4) + '" class="sef-ln" text-anchor="middle">57\u201371</text>');
          return;
        }
        var r = rec.el[el], n = r ? r[iN] : 0;
        if (!r || n < minN) {
          out.push('<g><title>' + esc(el + ' \u00b7 ' + fp + ' \u00b7 ' + dsLabel + '\n' + int(n) + ' evaluated atoms (fewer than ' + int(minN) + '): no EF') + '</title>' +
            '<rect x="' + (x + GAP / 2) + '" y="' + (y + GAP / 2) + '" width="' + (CW - GAP) + '" height="' + (CH - GAP) + '" class="sef-low"/>' +
            '<text x="' + (x + 4) + '" y="' + (y + 15) + '" class="sef-sym sef-sym-low">' + el + '</text></g>');
          return;
        }
        var x_s = r[iX], par = r[iP];
        var ef = (x_s * N) / (n * X);
        var above = x_s * N > n * X, below = x_s * N < n * X;
        if (panel.lfe ? below : above) up++; else if (panel.lfe ? above : below) down++;
        var fill = shade(ef, panel.lfe), fg = ink(fill);
        var tip = el + ' \u00b7 ' + fp + ' \u00b7 ' + dsLabel + '\n' +
          'This element: ' + int(x_s) + ' of ' + int(n) + ' atoms (' + pct(x_s, n) + ')\n' +
          'All elements: ' + int(X) + ' of ' + int(N) + ' atoms (' + pct(X, N) + ')\n' +
          'EF = ' + (ef === 0 ? '0' : ef.toPrecision(3)) + '\n' +
          'Parent materials with ' + CASE_WORD[panel.key] + ': ' + int(par);
        out.push('<g><title>' + esc(tip) + '</title>' +
          '<rect x="' + (x + GAP / 2) + '" y="' + (y + GAP / 2) + '" width="' + (CW - GAP) + '" height="' + (CH - GAP) + '" fill="' + fill + '"/>' +
          '<text x="' + (x + 4) + '" y="' + (y + 15) + '" class="sef-sym" fill="' + fg + '">' + el + '</text>' +
          '<text x="' + (x + 4) + '" y="' + (y + 31) + '" class="sef-val' + (formatEF(ef).length > 4 ? ' sef-val-sm' : '') + '" fill="' + fg + '">' + formatEF(ef) + '</text>' +
          (par < minP ? '<circle cx="' + (x + CW - 6) + '" cy="' + (y + 7) + '" r="2.4" fill="' + fg + '"/>' : '') + '</g>');
      });
    });
    var fy = cellPos(6, 0)[1];
    out.push('<text x="' + (PADX + 3 * CW - 6) + '" y="' + (fy + CH / 2 + 4) + '" class="sef-ln" text-anchor="end">57\u201371</text>');
    out.push('<text x="' + (PADX + 3 * CW - 6) + '" y="' + (fy + CH + CH / 2 + 4) + '" class="sef-ln" text-anchor="end">89\u201394</text>');

    /* inset: reference rate and the number of elements on each side of EF = 1, favorable side first */
    var bx = PADX + 2 * CW + 6, by = TOP + 4, bw = 10 * CW - 12;
    var fav = panel.lfe ? 'EF < 1' : 'EF > 1', unf = panel.lfe ? 'EF > 1' : 'EF < 1';
    out.push('<rect x="' + bx + '" y="' + by + '" width="' + bw + '" height="' + (CH * 2 + 26) + '" class="sef-inset"/>');
    out.push('<text x="' + (bx + 10) + '" y="' + (by + 20) + '" class="sef-ih">All-atom rate</text>');
    out.push('<text x="' + (bx + bw - 10) + '" y="' + (by + 20) + '" class="sef-ih" text-anchor="end">' + pct(X, N) + '</text>');
    out.push('<text x="' + (bx + 10) + '" y="' + (by + 44) + '" class="sef-ib">' + fav + '</text>');
    out.push('<text x="' + (bx + bw - 10) + '" y="' + (by + 44) + '" class="sef-ib" text-anchor="end">' + up + ' elements</text>');
    out.push('<text x="' + (bx + 10) + '" y="' + (by + 66) + '" class="sef-ib">' + unf + '</text>');
    out.push('<text x="' + (bx + bw - 10) + '" y="' + (by + 66) + '" class="sef-ib" text-anchor="end">' + down + ' elements</text>');
    out.push('<text x="' + (bx + 10) + '" y="' + (by + 88) + '" class="sef-in">' + int(N) + ' evaluated atoms, ' + int(X) + ' with the outcome</text>');

    /* colour bar */
    var cy = TOP + 8 * CH + FGAP + 34, cx0 = PADX + 30, cx1 = W - PADX - 30, dm = domain(panel.lfe);
    var gid = 'sefg-' + panel.key + '-' + Math.random().toString(36).slice(2, 8);
    var stops = [];
    for (var s = 0; s <= 40; s++) { var z = dm[0] + (dm[1] - dm[0]) * s / 40; stops.push('<stop offset="' + (s / 40) + '" stop-color="' + shade(Math.pow(2, z), panel.lfe) + '"/>'); }
    out.push('<defs><linearGradient id="' + gid + '">' + stops.join('') + '</linearGradient></defs>');
    var leftLbl = panel.lfe ? 'Fewer large errors (favorable)' : 'Lower fraction (unfavorable)';
    var rightLbl = panel.lfe ? 'More large errors (unfavorable)' : 'Higher fraction (favorable)';
    out.push('<text x="' + (cx0 - 24) + '" y="' + (cy - 10) + '" class="sef-cb ' + (panel.lfe ? 'sef-good' : 'sef-bad') + '">' + leftLbl + '</text>');
    out.push('<text x="' + (cx1 + 24) + '" y="' + (cy - 10) + '" class="sef-cb ' + (panel.lfe ? 'sef-bad' : 'sef-good') + '" text-anchor="end">' + rightLbl + '</text>');
    out.push('<rect x="' + cx0 + '" y="' + cy + '" width="' + (cx1 - cx0) + '" height="12" fill="url(#' + gid + ')"/>');
    var ticks = panel.lfe ? [[-6, '\u22641/64\u00d7'], [-4, '1/16\u00d7'], [-2, '1/4\u00d7'], [-1, '1/2\u00d7'], [0, '1\u00d7'], [1, '2\u00d7'], [2, '4\u00d7'], [4, '\u226516\u00d7']]
                          : [[-3, '\u22641/8\u00d7'], [-2, '1/4\u00d7'], [-1, '1/2\u00d7'], [0, '1\u00d7'], [1, '2\u00d7'], [2, '4\u00d7'], [3, '\u22658\u00d7']];
    ticks.forEach(function (t) {
      var tx = cx0 + (cx1 - cx0) * (t[0] - dm[0]) / (dm[1] - dm[0]);
      out.push('<line x1="' + tx + '" x2="' + tx + '" y1="' + (cy + 12) + '" y2="' + (cy + 16) + '" class="sef-tick"/>');
      out.push('<text x="' + tx + '" y="' + (cy + 30) + '" class="sef-tl' + (t[0] === 0 ? ' sef-one' : '') + '" text-anchor="middle">' + t[1] + '</text>');
    });
    out.push('</svg>');
    return out.join('');
  }

  /* ---------------------------------------------------------------- data */
  var cache = {};
  function load(id) {
    if (!cache[id]) {
      cache[id] = fetch('data/force_species_ef_' + id + '.json', { cache: 'no-cache' }).then(function (r) {
        if (!r.ok) throw new Error(r.status);
        return r.json();
      });
    }
    return cache[id];
  }

  /* ---------------------------------------------------------------- dialog */
  var CSS = [
    '.sef-btn{display:inline-flex;align-items:center;justify-content:center;vertical-align:-3px;width:22px;height:20px;margin:0 0.35rem 0 0.3rem;padding:0;border:1px solid var(--border,#30363d);border-radius:4px;background:var(--surface2,#1c2230);color:var(--muted,#8b949e);cursor:pointer}',
    '.sef-btn:hover,.sef-btn:focus-visible{color:var(--accent,#58a6ff);border-color:var(--accent,#58a6ff);outline:none}',
    '.sef-btn svg,.sef-icon svg{width:15px;height:12px;display:block}',
    '.sef-icon{display:inline-flex;vertical-align:-1px;color:var(--accent,#58a6ff);border:1px solid var(--border,#30363d);border-radius:3px;padding:1px 2px;margin:0 0.1rem}',
    '#sef-dlg{position:fixed;inset:0;z-index:200;display:none;background:rgba(1,4,9,0.72);overflow-y:auto;padding:2.2rem 1rem}',
    'html[data-theme="light"] #sef-dlg{background:rgba(31,35,40,0.45)}',
    '#sef-dlg.open{display:block}',
    '#sef-box{max-width:1240px;margin:0 auto;background:var(--bg,#0d1117);border:1px solid var(--border,#30363d);border-radius:10px;padding:1.1rem 1.3rem 1.2rem;box-shadow:0 12px 40px rgba(0,0,0,0.5)}',
    '#sef-head{display:flex;align-items:flex-start;gap:1rem}',
    '#sef-head h3{margin:0;font-size:1.15rem;color:var(--heading,#e6edf3)}',
    '#sef-close{margin-left:auto;background:none;border:1px solid var(--border,#30363d);border-radius:6px;color:var(--muted,#8b949e);font-size:1.2rem;line-height:1;width:32px;height:32px;cursor:pointer;flex:none}',
    '#sef-close:hover{color:var(--heading,#e6edf3);border-color:var(--accent,#58a6ff)}',
    '#sef-sub{font-size:0.85rem;color:var(--muted,#8b949e);margin:0.35rem 0 0.8rem;line-height:1.55}',
    '#sef-tabs{display:flex;flex-wrap:wrap;gap:0.4rem;margin-bottom:0.4rem}',
    '#sef-tabs button{background:var(--surface,#161b22);border:1px solid var(--border,#30363d);border-bottom-width:2px;color:var(--muted,#8b949e);border-radius:6px;font:inherit;font-size:0.88rem;font-weight:600;padding:0.4rem 0.9rem;cursor:pointer}',
    '#sef-tabs button.active{color:var(--accent,#58a6ff);border-bottom-color:var(--accent,#58a6ff);background:var(--surface2,#1c2230)}',
    '#sef-tabs button:disabled{opacity:0.45;cursor:not-allowed}',
    '#sef-meta{font-size:0.82rem;color:var(--muted,#8b949e);margin:0.2rem 0 0.6rem}',
    '#sef-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:0.6rem 1.4rem}',
    '@media (max-width:900px){#sef-grid{grid-template-columns:minmax(0,1fr)}}',
    '.sef-svg{width:100%;height:auto;display:block;font-family:inherit}',
    '.sef-t1{font-size:17px;font-weight:700;fill:var(--heading,#e6edf3)}',
    '.sef-letter{font-weight:800}',
    '.sef-t2{font-size:13.5px;fill:var(--text,#c9d1d9)}',
    '.sef-sym{font-size:12.5px;font-weight:700}',
    '.sef-val{font-size:12px;font-weight:600}',
    '.sef-val-sm{font-size:9.5px}',
    '.sef-low{fill:none;stroke:var(--border,#30363d);stroke-width:1.2}',
    '.sef-sym-low{fill:var(--muted,#8b949e);font-weight:600}',
    '.sef-ln{font-size:11px;fill:var(--muted,#8b949e)}',
    '.sef-inset{fill:var(--surface,#161b22);stroke:var(--border,#30363d);stroke-width:1}',
    '.sef-ih{font-size:13px;font-weight:700;fill:var(--muted,#8b949e)}',
    '.sef-ib{font-size:13.5px;font-weight:700;fill:var(--heading,#e6edf3)}',
    '.sef-in{font-size:11px;fill:var(--muted,#8b949e)}',
    '.sef-cb{font-size:12.5px;font-weight:700}',
    '.sef-good{fill:#2aa392}', 'html[data-theme="light"] .sef-good{fill:#006b63}',
    '.sef-bad{fill:#e07a4a}', 'html[data-theme="light"] .sef-bad{fill:#a74117}',
    '.sef-tick{stroke:var(--muted,#8b949e);stroke-width:1}',
    '.sef-tl{font-size:11.5px;fill:var(--text,#c9d1d9)}', '.sef-one{font-weight:800}',
    '#sef-keys{display:flex;flex-wrap:wrap;gap:0.4rem 1.6rem;font-size:0.82rem;color:var(--muted,#8b949e);margin-top:0.7rem}',
    '#sef-keys .k-box{display:inline-block;width:12px;height:12px;border:1.2px solid var(--border,#30363d);vertical-align:-2px;margin-right:0.35rem}',
    '#sef-keys .k-dot{display:inline-block;width:5px;height:5px;border-radius:50%;background:var(--text,#c9d1d9);vertical-align:2px;margin-right:0.45rem}',
    '#sef-msg{font-size:0.9rem;color:var(--muted,#8b949e);padding:1.5rem 0}'
  ].join('\n');

  var ICON = '<svg viewBox="0 0 18 14" aria-hidden="true" fill="currentColor"><rect x="0" y="0" width="3" height="3"/><rect x="15" y="0" width="3" height="3"/>' +
    '<rect x="0" y="3.6" width="3" height="6.4"/><rect x="3.6" y="3.6" width="3" height="6.4"/><rect x="7.2" y="6.8" width="3.2" height="3.2"/>' +
    '<rect x="11" y="3.6" width="3.4" height="6.4"/><rect x="15" y="3.6" width="3" height="6.4"/><rect x="4" y="11.2" width="10.6" height="2.8"/></svg>';

  var dlg, state = { fp: null, ds: null, opener: null };

  function build() {
    dlg = document.createElement('div');
    dlg.id = 'sef-dlg';
    dlg.innerHTML =
      '<div id="sef-box" role="dialog" aria-modal="true" aria-labelledby="sef-title">' +
        '<div id="sef-head"><div><h3 id="sef-title"></h3></div>' +
        '<button type="button" id="sef-close" aria-label="Close">\u00d7</button></div>' +
        '<p id="sef-sub">Species enrichment factor (EF): the rate at which this FP meets each criterion for atoms of one element, ' +
        'divided by its rate over all evaluated atoms (|<i>F</i><sub>DFT</sub>| &gt; 0.01 eV/&Aring;) of the same dataset. ' +
        '<b>Teal is favorable in every panel</b>: a higher fraction for (a), (c) and (d), fewer large errors for (b). ' +
        'EF compares elements within one FP; to compare FPs, multiply by the all-atom rate in each inset, or use the leaderboard. ' +
        'Hover over an element for its counts.</p>' +
        '<div id="sef-tabs" role="tablist"></div>' +
        '<div id="sef-meta"></div>' +
        '<div id="sef-body"></div>' +
        '<div id="sef-keys"><span><span class="k-box"></span>Fewer than 2,000 atom observations (no EF)</span>' +
        '<span><span class="k-dot"></span>Fewer than 10 parent materials with the outcome for this FP</span></div>' +
      '</div>';
    document.body.appendChild(dlg);
    dlg.addEventListener('click', function (e) { if (e.target === dlg) close(); });
    dlg.querySelector('#sef-close').addEventListener('click', close);
    document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && dlg.classList.contains('open')) close(); });
  }

  function close() {
    dlg.classList.remove('open');
    document.documentElement.style.overflow = '';
    if (state.opener) state.opener.focus();
  }

  function render() {
    var body = dlg.querySelector('#sef-body'), meta = dlg.querySelector('#sef-meta');
    var ds = DATASETS.filter(function (d) { return d.id === state.ds; })[0];
    dlg.querySelectorAll('#sef-tabs button').forEach(function (b) {
      b.classList.toggle('active', b.dataset.ds === state.ds);
      b.setAttribute('aria-selected', b.dataset.ds === state.ds ? 'true' : 'false');
    });
    body.innerHTML = '<div id="sef-msg">Loading\u2026</div>';
    meta.textContent = '';
    load(state.ds).then(function (d) {
      if (!d.fps[state.fp]) { body.innerHTML = '<div id="sef-msg">' + esc(state.fp) + ' is not on the ' + esc(ds.label) + ' leaderboard.</div>'; return; }
      meta.textContent = ds.label + ' \u00b7 ' + int(d.fps[state.fp].n) + ' evaluated atoms (|F_DFT| > 0.01 eV/\u00c5) \u00b7 parent material = ' + d.parent_label;
      body.innerHTML = '<div id="sef-grid">' + PANELS.map(function (p) { return '<div>' + panelSVG(d, state.fp, p, ds.label) + '</div>'; }).join('') + '</div>';
    }).catch(function () {
      body.innerHTML = '<div id="sef-msg">The per-element data for ' + esc(ds.label) + ' could not be loaded.</div>';
    });
  }

  function open(fp, dsId, opener) {
    if (!dlg) build();
    state.fp = fp; state.ds = dsId; state.opener = opener;
    dlg.querySelector('#sef-title').textContent = fp + ': per-element force performance';
    var tabs = dlg.querySelector('#sef-tabs');
    tabs.innerHTML = '';
    DATASETS.forEach(function (d) {
      var b = document.createElement('button');
      b.type = 'button'; b.dataset.ds = d.id; b.textContent = d.label; b.setAttribute('role', 'tab');
      if (!onBoard(fp, d)) { b.disabled = true; b.title = fp + ' is not evaluated on ' + d.label; }
      b.addEventListener('click', function () { state.ds = d.id; render(); });
      tabs.appendChild(b);
    });
    dlg.classList.add('open');
    document.documentElement.style.overflow = 'hidden';
    render();
    dlg.querySelector('#sef-close').focus();
  }

  /* ---------------------------------------------------------------- buttons in the leaderboard tables */
  function cellName(td) {
    var c = td.cloneNode(true);
    c.querySelectorAll('sup, button, [class^="tag-"], [class*=" tag-"]').forEach(function (n) { n.remove(); });
    return c.textContent.replace(/[\s*\u2020\u2021\u00a7\u00b6\u2016#]+$/u, '').trim();
  }
  var BOARD = {};
  function onBoard(fp, d) { return !!(BOARD[d.id] && BOARD[d.id][fp]); }

  function init() {
    var st = document.createElement('style');
    st.textContent = CSS;
    document.head.appendChild(st);
    DATASETS.forEach(function (d) {
      var panel = document.getElementById(d.tab);
      if (!panel) return;
      BOARD[d.id] = {};
      panel.querySelectorAll('table.leaderboard td.fp-name').forEach(function (td) {
        var fp = cellName(td);
        if (!fp) return;
        BOARD[d.id][fp] = true;
        var b = document.createElement('button');
        b.type = 'button';
        b.className = 'sef-btn';
        b.innerHTML = ICON;
        b.title = 'Per-element force performance of ' + fp;
        b.setAttribute('aria-label', 'Show the per-element force performance of ' + fp);
        b.addEventListener('click', function (e) { e.stopPropagation(); open(fp, d.id, b); });
        var tag = td.querySelector('[class^="tag-"], [class*=" tag-"]');
        if (tag) td.insertBefore(b, tag); else td.appendChild(b);
      });
    });
    document.querySelectorAll('.sef-icon').forEach(function (s) { s.innerHTML = ICON; });
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
