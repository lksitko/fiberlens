(window.__fbBuilds = window.__fbBuilds || {})['coacc.js'] = "e22dd3c6e232";
// EXPERIMENTAL: co-accessibility triangle under the single-molecule panel (after Mola, mola.zhoulab.io).
//
// For every pair of bins (i, j) in the view: Pearson r, across the displayed reads, of the reads' binned signal.
//   m6A        : modification calls (p >= slider) / sites of that base on the read's own strand, per bin
//                (labelled with the chosen modification, e.g. 5mC)
//   footprints : 1 if less than half of the bin is covered by a (size-filtered) footprint, else 0
// Only bins lying wholly inside a read count for that read; a pair needs >= MIN_N reads.
// Drawn as a 45°-rotated matrix: the diagonal along the top, distance between the two bins downwards.
//
// Self-contained: index.html only loads this file. Delete the <script src="coacc.js"> line to remove it.
(function () {
  const LADDER = [10, 20, 50, 100, 200, 500, 1000, 2000];
  const MAX_BINS = 400, MIN_BINS = 40, MIN_N = 20, H_MAX = 340, R_PAPER = 0.6;
  const FALL = ['#ffffff', '#ffffcd', '#ffeda0', '#fed977', '#feb24c', '#fd8c3c', '#fc4e2a', '#e2191c', '#bd0026', '#7d0025', '#000000'];
  const NODATA = [240, 241, 244];
  const LUT = (() => {   // 256 colours interpolated along the 11 'fall' stops
    const st = FALL.map(hex), out = [];
    for (let k = 0; k < 256; k++) {
      const t = k / 255 * (st.length - 1), i = Math.min(st.length - 2, Math.floor(t)), f = t - i;
      out.push(st[i].map((c, m) => Math.round(c + (st[i + 1][m] - c) * f)));
    }
    return out;
  })();

  const pref = {
    get: (k, d) => { try { return localStorage.getItem('fb-coacc-' + k) ?? d; } catch (e) { return d; } },
    set: (k, v) => { try { localStorage.setItem('fb-coacc-' + k, v); } catch (e) {} },
  };

  // ------------------------------------------------------------------ DOM
  const style = document.createElement('style');
  style.textContent = `
    #coaccPanel .track-title select { font-size: 12px; }
    #coaccPanel .cbar { display: inline-flex; align-items: center; gap: 4px; font: 11px var(--mono); color: var(--muted); }
    #coaccPanel .cbar span.g { display: inline-block; width: 90px; height: 9px; border: 1px solid var(--line);
      background: linear-gradient(to right, ${FALL.join(',')}); }
    #coaccCv { cursor: crosshair; }
    #coaccGuides { position: absolute; left: 0; top: 0; pointer-events: none; overflow: visible; display: none; z-index: 2; }
    #coaccGuides line { stroke: #5b5bd6; stroke-width: 1; }
    #coaccGuides .leg { stroke-dasharray: 3 3; opacity: .8; }
    #coaccGuides rect { fill: none; stroke: #111; stroke-width: 1.5; }`;
  document.head.appendChild(style);

  const panel = document.createElement('div');
  panel.id = 'coaccPanel';
  panel.innerHTML = `
    <div class="track-title">Co-accessibility <span class="muted" id="coaccNote"></span>
      <label class="muted">signal <select id="coaccMetric"><option value="m6a">m6A</option><option value="nuc">footprints</option></select></label>
      <label class="muted">bin <select id="coaccBin"><option value="20">20 bp</option><option value="50">50 bp</option><option value="100">100 bp</option></select></label>
      <label class="muted">colours <select id="coaccScale"><option value="paper">0 to 0.6 (as Mola)</option><option value="auto">auto (99.5th pct)</option></select></label>
      <label class="muted" title="EXPERIMENTAL. Removes each molecule's overall labelling strength, so well- and weakly-labelled molecules do not make every pair of bins look correlated.&#10;m6A: each bin = the molecule's m6A fraction there ÷ its whole-read m6A fraction (read m6A, at the threshold of the last data load).&#10;Footprints: each bin = open (1) or closed (0) minus the fraction of the whole read free of footprints.&#10;Molecules with no m6A calls (or no footprint data) are left out."><input id="coaccNorm" type="checkbox"> normalise per read</label>
      <span class="cbar"><span>0</span><span class="g"></span><span id="coaccMax">0.6</span></span>
      <button id="coaccTsv" title="Download the correlation matrix of the current view (TSV)" style="padding:1px 8px">TSV</button>
    </div>
    <canvas id="coaccCv"></canvas>`;
  $('heatwrap').after(panel);
  // "m6A" in the panel follows the modification chosen in the main view (5mC, 5mC + 5hmC, ...)
  const modName = () => (typeof modOpt === 'function' ? modOpt() : { name: 'm6A', base: 'A' });
  const normLabel = panel.querySelector('#coaccNorm').parentElement, normTitle = normLabel.title;
  function relabelCoacc() {
    const o = modName();
    panel.querySelector('#coaccMetric option[value="m6a"]').textContent = o.name;
    normLabel.title = normTitle.replace(/m6A/g, o.name);
  }
  document.addEventListener('fb-modchange', relabelCoacc);
  // the panel sits inside #stack, whose mousedown (drag-zoom) calls preventDefault and would block these controls
  const head = panel.querySelector('.track-title');
  for (const t of ['mousedown', 'dblclick']) head.addEventListener(t, e => e.stopPropagation());
  head.addEventListener('mousemove', e => { e.stopPropagation(); hideTip(); });
  // hover guides: one vertical line per bin through all tracks, legs down to the hovered cell
  const guides = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  guides.id = 'coaccGuides';
  guides.innerHTML = '<line id="cgA"/><line id="cgB"/><line id="cgLA" class="leg"/><line id="cgLB" class="leg"/><rect id="cgCell"/>';
  $('stack').appendChild(guides);

  const toggle = document.createElement('label');
  toggle.title = 'EXPERIMENTAL: show the co-accessibility triangle below the single molecules';
  toggle.innerHTML = '<input id="coaccOn" type="checkbox"> co-accessibility';
  $('resample').before(toggle);

  $('coaccOn').checked = pref.get('on', '1') === '1';
  $('coaccMetric').value = pref.get('metric', 'm6a');
  $('coaccBin').value = pref.get('bin', '20');
  $('coaccScale').value = pref.get('scale', 'paper');
  $('coaccNorm').checked = pref.get('norm', '0') === '1';
  $('coaccNorm').onchange = () => { pref.set('norm', $('coaccNorm').checked ? '1' : '0'); drawCoacc(); };
  for (const [id, k] of [['coaccMetric', 'metric'], ['coaccBin', 'bin'], ['coaccScale', 'scale']])
    $(id).onchange = () => { pref.set(k, $(id).value); drawCoacc(); };
  $('coaccOn').onchange = () => { pref.set('on', $('coaccOn').checked ? '1' : '0'); drawCoacc(); };

  // ------------------------------------------------------------------ matrix
  let cache = { key: null, m: null }, geom = null;

  function compute() {
    const metric = $('coaccMetric').value === 'nuc' && meta?.nucBam ? 'nuc' : 'm6a';
    const thr = state.thr, req = +$('coaccBin').value;
    const norm = $('coaccNorm').checked;
    const key = [data.chrom, data.start, data.end, data.reads.length, seed, metric, req, thr, state.nmin, state.nmax, norm].join('|');
    if (cache.key === key && cache.data === data) return cache.m;
    const W = data.end - data.start;
    let k = Math.max(0, LADDER.indexOf(req));
    while (k > 0 && Math.floor(W / LADDER[k]) < MIN_BINS) k--;
    while (k < LADDER.length - 1 && Math.floor(W / LADDER[k]) > MAX_BINS) k++;
    const bs = LADDER[k], nb = Math.floor(W / bs);
    let m = null;
    if (nb >= 2) {
      const reads = metric === 'nuc' ? data.reads.filter(r => r.hasNuc) : data.reads, N = reads.length;
      const X = new Float32Array(nb * N).fill(NaN);   // column-major: X[b * N + read]
      let denP = null, denM = null;
      if (metric === 'm6a' && data.sitesPlusBp) {
        // expected A sites per bin for a forward / reverse read = sum over bp of (sites / reads) on that strand
        const covP = new Float64Array(W + 1), covM = new Float64Array(W + 1);
        for (const r of data.reads) { const c = r.strand === '+' ? covP : covM; c[r.s]++; c[r.e]--; }
        for (let i = 1; i <= W; i++) { covP[i] += covP[i - 1]; covM[i] += covM[i - 1]; }
        denP = new Float64Array(nb); denM = new Float64Array(nb);
        for (let i = 0; i < nb * bs; i++) {
          const b = Math.floor(i / bs), sp = data.sitesPlusBp[i], sm = data.sitesBp[i] - sp;
          if (covP[i]) denP[b] += sp / covP[i];
          if (covM[i]) denM[b] += sm / covM[i];
        }
      }
      const tmp = new Float32Array(nb);
      reads.forEach((r, fi) => {
        const b0 = Math.max(0, Math.ceil(r.s / bs)), b1 = Math.min(nb, Math.floor(r.e / bs));
        if (b1 <= b0) return;
        tmp.fill(0, b0, b1);
        if (metric === 'm6a') {
          for (let i = 0; i < r.c.length; i++) if (r.p[i] >= thr) { const b = Math.floor(r.c[i] / bs); if (b >= b0 && b < b1) tmp[b]++; }
          const den = r.strand === '+' ? denP : denM;
          // per-read normalisation: fold over the molecule's whole-read labelling (no calls at all -> left out)
          const scale = !norm ? 1 : r.lab > 0 ? 1 / r.lab : NaN;
          for (let b = b0; b < b1; b++) X[b * N + fi] = (!den ? tmp[b] : den[b] > 0 ? tmp[b] / den[b] : NaN) * scale;
        } else {
          for (const [a, e] of r.nucF) {
            const bA = Math.max(b0, Math.floor(a / bs)), bB = Math.min(b1 - 1, Math.floor((e - 1) / bs));
            for (let b = bA; b <= bB; b++) { const ov = Math.min(e, (b + 1) * bs) - Math.max(a, b * bs); if (ov > 0) tmp[b] += ov / bs; }
          }
          // accessible = mostly footprint-free; per-read normalisation subtracts the molecule's whole-read open fraction
          const off = !norm ? 0 : r.fp != null ? 1 - r.fp : NaN;
          for (let b = b0; b < b1; b++) X[b * N + fi] = (tmp[b] < 0.5 ? 1 : 0) - off;
        }
      });
      const R = new Float32Array(nb * nb).fill(NaN), n = new Uint16Array(nb * nb);
      for (let i = 0; i < nb; i++) {
        const oi = i * N;
        for (let j = i; j < nb; j++) {
          const oj = j * N;
          let c = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
          for (let f = 0; f < N; f++) {
            const x = X[oi + f], y = X[oj + f];
            if (x !== x || y !== y) continue;
            c++; sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y;
          }
          n[i * nb + j] = n[j * nb + i] = Math.min(c, 65535);
          if (c < MIN_N) continue;
          const vx = sxx - sx * sx / c, vy = syy - sy * sy / c;
          if (vx <= 1e-9 || vy <= 1e-9) continue;
          R[i * nb + j] = R[j * nb + i] = (sxy - sx * sy / c) / Math.sqrt(vx * vy);
        }
      }
      const used = norm ? reads.filter(r => metric === 'nuc' ? r.fp != null : r.lab > 0).length : N;
      m = { nb, bs, start: data.start, r: R, n, N: used, metric, strandNorm: !!denP, norm };
    }
    cache = { key, data, m };
    return m;
  }

  function autoScale(m) {
    const v = [];
    for (let i = 0; i < m.nb; i++) for (let j = i + 2; j < m.nb; j++) { const x = m.r[i * m.nb + j]; if (x === x) v.push(x); }
    if (!v.length) return 0.5;
    v.sort((a, b) => a - b);
    const q = v[Math.min(v.length - 1, Math.floor(0.995 * (v.length - 1)))];
    return Math.min(1, Math.max(0.1, Math.ceil(q / 0.05 - 1e-9) * 0.05));
  }

  // ------------------------------------------------------------------ drawing
  function drawCoacc() {
    const cv = $('coaccCv');
    panel.style.display = $('coaccOn').checked && data ? '' : 'none';
    geom = null;
    if (panel.style.display === 'none') return;
    const m = data.reads.length ? compute() : null;
    if (!m) { setupCanvas(cv, 30).clearRect(0, 0, cv.width, 30); $('coaccNote').textContent = '— not enough reads or bins'; return; }
    const rMax = $('coaccScale').value === 'auto' ? autoScale(m) : R_PAPER;
    $('coaccMax').textContent = rMax.toFixed(2).replace(/0$/, '');
    $('coaccNote').textContent = `Pearson r of binned ${m.metric === 'nuc' ? 'footprint-free (accessible)' : modName().name} signal across `
      + `${m.N} reads · ${m.bs} bp bins` + (m.norm ? ' · normalised per read' : '')
      + (m.metric === 'm6a' && !m.strandNorm ? ' · not strand-normalised (restart server)' : '')
      + (m.norm && m.N === 0 ? ' · no per-read data (restart server)' : '');

    const pw = plotW(), span = view.end - view.start, w = m.bs / span * pw, x0 = MARGIN + (m.start - view.start) / span * pw;
    const H = Math.max(40, Math.min(H_MAX, Math.ceil(m.nb * w / 2)) + 6);
    const ctx = setupCanvas(cv, H), dpr = window.devicePixelRatio || 1;
    const off = document.createElement('canvas'); off.width = off.height = m.nb;
    const oc = off.getContext('2d'), img = oc.createImageData(m.nb, m.nb);
    for (let j = 0; j < m.nb; j++) for (let i = 0; i < m.nb; i++) {
      const v = m.r[i * m.nb + j], o = (j * m.nb + i) * 4;
      const c = v !== v ? NODATA : LUT[Math.round(Math.max(0, Math.min(1, v / rMax)) * 255)];
      img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
    }
    oc.putImageData(img, 0, 0);
    ctx.save();
    ctx.beginPath(); ctx.rect(MARGIN, 0, pw, H); ctx.clip();
    // image pixel (i, j) -> x = x0 + w/2 (i + j), y = w/2 (j - i): bins i and j meet at their midpoint
    ctx.setTransform(dpr * w / 2, -dpr * w / 2, dpr * w / 2, dpr * w / 2, dpr * x0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, 0, 0);
    ctx.restore();
    drawRoiStrips(ctx, m, w, x0, H);
    // separation axis in the left margin
    const maxSep = 2 * H / w * m.bs, raw = maxSep / Math.max(1, H / 44), p10 = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 2.5, 5, 10].map(x => x * p10).find(s => s >= raw);
    ctx.font = '11px ' + C('--mono'); ctx.fillStyle = C('--muted'); ctx.textAlign = 'right'; ctx.strokeStyle = '#c6c9cf';
    for (let d = 0; d <= maxSep; d += step) {
      const y = Math.round(d / m.bs * w / 2) + .5; if (y > H - 2) break;
      ctx.beginPath(); ctx.moveTo(MARGIN - 4, y); ctx.lineTo(MARGIN, y); ctx.stroke();
      ctx.fillText(d === 0 ? '0' : fmtW(d), MARGIN - 6, Math.min(H - 2, y + 4));
    }
    geom = { m, w, x0, H, rMax };
  }

  // ROIs: the pairs involving a highlighted region form two 45° strips running down from it
  function drawRoiStrips(ctx, m, w, x0, H) {
    if (!rois.length) return;
    ctx.save();
    const xe = x0 + m.nb * w;
    ctx.beginPath(); ctx.rect(MARGIN, 0, plotW(), H); ctx.clip();   // inside the plot AND the matrix triangle
    ctx.beginPath(); ctx.moveTo(x0, 0); ctx.lineTo(xe, 0); ctx.lineTo((x0 + xe) / 2, (xe - x0) / 2); ctx.closePath(); ctx.clip();
    for (const r of rois) {
      if (r.chrom !== view.chrom || r.end <= view.start || r.start >= view.end) continue;
      const a = bp2x(r.start), b = Math.max(bp2x(r.end), a + 1), D = H * 2;
      for (const dir of [1, -1]) {
        ctx.beginPath(); ctx.moveTo(a, 0); ctx.lineTo(b, 0); ctx.lineTo(b + dir * D, D); ctx.lineTo(a + dir * D, D); ctx.closePath();
        ctx.fillStyle = C('--roi'); ctx.fill();
        ctx.strokeStyle = C('--roiedge'); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(a, 0); ctx.lineTo(a + dir * D, D); ctx.moveTo(b, 0); ctx.lineTo(b + dir * D, D); ctx.stroke();
      }
      ctx.fillStyle = C('--roiedge'); ctx.fillRect(a, 0, b - a, 2);
    }
    ctx.restore();
  }

  function cellAt(e) {
    if (!geom) return null;
    const rc = $('coaccCv').getBoundingClientRect(), x = e.clientX - rc.left, y = e.clientY - rc.top;
    if (x < MARGIN || x > MARGIN + plotW()) return null;
    const u = (x - geom.x0) / (geom.w / 2), v = y / (geom.w / 2);
    const i = Math.floor((u - v) / 2), j = Math.floor((u + v) / 2);   // inverse of the drawing transform
    const a = Math.min(i, j), b = Math.max(i, j);
    if (a < 0 || b >= geom.m.nb) return null;
    return { i: a, j: b };
  }
  const binTxt = (m, i) => `${fmt(m.start + i * m.bs + 1)}–${fmt(m.start + (i + 1) * m.bs)}`;

  // wrap the viewer's render and tooltip (both are globals of index.html's script)
  const baseRender = render;
  render = function () { baseRender(); drawCoacc(); };
  const baseTip = showTip;
  showTip = function (e) {
    if (e.target !== $('coaccCv')) { hideGuides(); return baseTip(e); }
    const c = cellAt(e); if (!c) { hideTip(); return; }
    const m = geom.m, r = m.r[c.i * m.nb + c.j], n = m.n[c.i * m.nb + c.j];
    showGuides(c);
    const tip = $('tip'), mid = i => fmt(m.start + (i + 0.5) * m.bs);
    tip.innerHTML = `<div class="h">${mid(c.i)} × ${mid(c.j)}</div>`
      + `<b>${r === r ? (r >= 0 ? '+' : '') + r.toFixed(3) : 'n/a'}</b> <span class="k">r ${m.metric === 'nuc' ? 'footprints' : modName().name}</span><br>`
      + `<span class="k">${fmtW((c.j - c.i) * m.bs)} apart · ${m.bs} bp bins · n = ${n}${n < MIN_N ? ` (< ${MIN_N})` : ''}</span><br>`
      + `<span class="k">bins ${binTxt(m, c.i)} and ${binTxt(m, c.j)} · click to zoom</span>`;
    tip.style.display = 'block';
    const tw = tip.offsetWidth; tip.style.left = (e.clientX + 16 + tw > innerWidth ? e.clientX - tw - 16 : e.clientX + 16) + 'px';
    tip.style.top = (e.clientY + 14) + 'px';
    $('crosshair').style.display = 'none';
  };

  function showGuides(c) {
    const m = geom.m, cv = $('coaccCv'), top = cv.offsetTop, st = $('stack');
    guides.setAttribute('width', st.clientWidth); guides.setAttribute('height', st.scrollHeight);
    const xa = geom.x0 + (c.i + 0.5) * geom.w, xb = geom.x0 + (c.j + 0.5) * geom.w;
    const xc = (xa + xb) / 2, yc = top + (xb - xa) / 2, s = Math.max(4, geom.w * 0.75);
    const set = (id, a) => { const el = guides.querySelector('#' + id); for (const k in a) el.setAttribute(k, a[k]); };
    set('cgA', { x1: xa, x2: xa, y1: 0, y2: top }); set('cgB', { x1: xb, x2: xb, y1: 0, y2: top });
    set('cgLA', { x1: xa, y1: top, x2: xc, y2: yc }); set('cgLB', { x1: xb, y1: top, x2: xc, y2: yc });
    set('cgCell', { x: xc - s / 2, y: yc - s / 2, width: s, height: s, transform: `rotate(45 ${xc} ${yc})` });
    guides.style.display = 'block';
  }
  const hideGuides = () => { guides.style.display = 'none'; };
  const baseHide = hideTip;
  hideTip = function () { hideGuides(); baseHide(); };

  // click a cell (without dragging) -> zoom to the two bins with some padding, as in Mola
  let down = null;
  $('coaccCv').addEventListener('mousedown', e => { down = { x: e.clientX, y: e.clientY }; });
  $('coaccCv').addEventListener('click', e => {
    if (!down || Math.abs(e.clientX - down.x) > 3 || Math.abs(e.clientY - down.y) > 3) return;
    const c = cellAt(e); if (!c) return;
    const m = geom.m, a = m.start + c.i * m.bs, b = m.start + (c.j + 1) * m.bs, pad = Math.max(100, (b - a) * 0.15);
    go({ chrom: view.chrom, start: a - pad, end: b + pad });
  });

  $('coaccTsv').onclick = () => {
    const m = cache.m; if (!m || !geom) return;
    const head = ['bin_start'].concat(Array.from({ length: m.nb }, (_, i) => m.start + i * m.bs));
    const rows = [head.join('\t')];
    for (let i = 0; i < m.nb; i++) {
      const row = [m.start + i * m.bs];
      for (let j = 0; j < m.nb; j++) { const v = m.r[i * m.nb + j]; row.push(v === v ? v.toFixed(4) : 'NA'); }
      rows.push(row.join('\t'));
    }
    const sig = m.metric === 'nuc' ? 'footprint' : modName().name;
    const tag = m.metric === 'nuc' ? 'nuc' : modName().name.replace(/[^A-Za-z0-9]+/g, '');
    save(new Blob([`# ${view.chrom} ${sig} co-accessibility, Pearson r, ${m.bs} bp bins (0-based starts), ${m.N} reads${m.norm ? ", normalised per read" : ""}\n` + rows.join('\n') + '\n'],
      { type: 'text/tab-separated-values' }), `coacc_${tag}_${view.chrom}_${m.start}_${m.start + m.nb * m.bs}.tsv`);
  };
})();
