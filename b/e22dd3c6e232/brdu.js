(window.__fbBuilds = window.__fbBuilds || {})['brdu.js'] = "e22dd3c6e232";
// EXPERIMENTAL: BrdU view. Active only when the server reports meta.mod === 'brdu' (MM tags T+T / T+B).
//
// Each read is cut, along the molecule (5'->3' of the sequenced strand), into consecutive windows of N called
// thymidines (default 300; a trailing remainder < N/2 joins the last window). Each window is coloured by its mean
// BrdU probability (ML/255), so colour = BrdU confidence. Windows are computed on the server (Store.brdu_windows).
//
// Self-contained: index.html only loads this file. Delete the <script src="brdu.js"> line to remove it.
(function () {
  // diverging: blue = confidently thymidine, grey = uncertain (p ~ 0.5), red = confidently BrdU
  const DIV = ['#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#e8e8e8', '#fddbc7', '#f4a582', '#d6604d', '#b2182b'];
  // sequential (stretched to the chosen maximum), for weakly labelled samples
  const SEQ = ['#f7f4f9', '#e7e1ef', '#d4b9da', '#c994c7', '#df65b0', '#e7298a', '#ce1256', '#980043', '#67001f'];
  const lut = stops => {
    const st = stops.map(hex), out = [];
    for (let k = 0; k < 256; k++) {
      const t = k / 255 * (st.length - 1), i = Math.min(st.length - 2, Math.floor(t)), f = t - i;
      out.push(st[i].map((c, m) => Math.round(c + (st[i + 1][m] - c) * f)));
    }
    return out;
  };
  const LUTS = { div: lut(DIV), seq: lut(SEQ) };
  const pref = {
    get: (k, d) => { try { return localStorage.getItem('fb-brdu-' + k) ?? d; } catch (e) { return d; } },
    set: (k, v) => { try { localStorage.setItem('fb-brdu-' + k, v); } catch (e) {} },
  };
  const on = () => meta && meta.mod === 'brdu';

  // ------------------------------------------------------------------ controls (hidden until a BrdU file set loads)
  const style = document.createElement('style');
  style.textContent = `
    #brduCtl { display: none; }
    #brduCtl .g { display: inline-block; width: 110px; height: 9px; border: 1px solid var(--line); vertical-align: middle; }
    #brduLegend { display: none; font: 11px var(--mono); color: var(--muted); gap: 4px; align-items: center; }
    #brduLegend .g { display: inline-block; width: 110px; height: 9px; border: 1px solid var(--line); }`;
  document.head.appendChild(style);
  const ctl = document.createElement('span');
  ctl.className = 'group'; ctl.id = 'brduCtl';
  ctl.title = 'EXPERIMENTAL BrdU view: each read is split into windows of N called thymidines along the molecule; colour = mean BrdU probability of the window';
  ctl.innerHTML = `<span style="color:var(--muted)">BrdU</span>
    <select id="brduMode" title="Windows: mean p of N consecutive thymidines along each read. Per thymidine: every called T at its reference position, so the same T lines up across reads (zoom in to a few hundred bp)">
      <option value="win">windows of</option><option value="t">per thymidine</option></select>
    <input id="brduBw" class="small" type="number" min="10" max="5000" step="10" title="Thymidines per window"><span id="brduBwU">T</span>
    <select id="brduScale" title="Colour scale">
      <option value="div">diverging (blue = low, grey = mid, red = high)</option>
      <option value="seq">sequential (white → dark)</option>
    </select>
    <label id="brduMaxL" title="Colour scale range in mean BrdU p: windows at or below the first value get the lowest colour, at or above the second the strongest">colour p
      <input id="brduMin" class="small" type="number" min="0" max="0.98" step="0.02"> –
      <input id="brduMax" class="small" type="number" min="0.02" max="1" step="0.02"></label>
    <select id="brduY" title="y-axis of the mean BrdU density track: follow the data in view, or always 0–1">
      <option value="auto">mean y: auto</option><option value="fixed">mean y: 0–1</option></select>`;
  const controls = document.querySelector('.controls');
  controls.insertBefore(ctl, $('span').parentElement);
  const leg = document.createElement('span');
  leg.id = 'brduLegend';
  $('ncount').parentElement.appendChild(leg);
  $('brduBw').value = pref.get('bw', '300');
  $('brduMode').value = pref.get('mode', 'win');
  { const h = new URLSearchParams(location.hash.slice(1)); if (h.get('bmode')) $('brduMode').value = h.get('bmode') === 't' ? 't' : 'win'; }  // link: #...&bmode=t
  $('brduScale').value = pref.get('scale', 'div');
  $('brduMax').value = pref.get('max2', '0.6');
  $('brduMin').value = pref.get('min', '0');
  $('brduY').value = pref.get('ymode', 'auto');
  // the mean track's title ("Mean accessibility" for m6A)
  const meanTitle = [...document.querySelectorAll('.track-title')].find(el => /Mean accessibility/.test(el.textContent));
  const meanTitleNode = meanTitle && [...meanTitle.childNodes].find(n => n.nodeType === 3 && /Mean accessibility/.test(n.nodeValue));
  const meanTitleText = meanTitleNode ? meanTitleNode.nodeValue : '';
  const meanNote = document.createElement('span');
  meanNote.className = 'muted'; meanNote.style.cssText = 'font-weight:normal;margin-left:6px';
  if (meanTitleNode) meanTitleNode.after(meanNote);

  const perT = () => $('brduMode').value === 't';
  const bw = () => perT() ? 1 : Math.max(10, Math.min(5000, Math.round(+$('brduBw').value || 300)));
  function scale() {
    const s = $('brduScale').value, mx = Math.max(0.02, Math.min(1, +$('brduMax').value || 0.6));
    const mn = Math.max(0, Math.min(mx - 0.01, +$('brduMin').value || 0));
    return { lut: LUTS[s], mn, mx, stops: s === 'div' ? DIV : SEQ };
  }
  function updateLegend() {
    const { mn, mx, stops } = scale();
    if (meanTitleNode) {
      meanTitleNode.nodeValue = on() ? 'Mean BrdU density' : meanTitleText;
      meanNote.textContent = on() ? (perT() ? '(mean p per thymidine, across reads)' : `(mean p of ${bw()}-T windows, across reads)`) : '';
    }
    $('brduBw').style.display = $('brduBwU').style.display = perT() ? 'none' : '';
    leg.innerHTML = `${perT() ? 'BrdU p per thymidine' : `mean BrdU p per ${bw()} T`} &nbsp;${mn > 0 ? '≤ ' + mn : '0'} <span class="g" style="background:linear-gradient(to right, ${stops.join(',')})"></span> ${mx >= 1 ? '1' : '≥ ' + mx}`;
  }

  // swap the m6A wording for BrdU in the static labels (restored when a non-BrdU file set loads)
  const relabel = [];
  for (const el of document.querySelectorAll('.controls label, .controls .group > span, .controls option, .track-title, .track-title .legend, #files'))
    for (const n of el.childNodes) if (n.nodeType === 3 && /m6A/.test(n.nodeValue)) relabel.push([n, n.nodeValue]);
  const titled = [...document.querySelectorAll('[title*="m6A"]')].map(el => [el, el.title]);
  let coaccWas = false;
  function applyMode() {
    const b = on();
    for (const [n, t] of relabel) n.nodeValue = b ? t.replace(/m6A/g, 'BrdU') : t;
    for (const [el, t] of titled) el.title = b ? t.replace(/m6A/g, 'BrdU').replace(/\bA sites\b/g, 'T sites') : t;
    ctl.style.display = b ? 'flex' : 'none';
    // the windows already smooth the signal; the bp smoothing (an m6A setting) is hidden, not changed
    $('smooth').parentElement.style.display = b ? 'none' : '';
    $('thr').parentElement.style.display = b ? 'none' : '';
    const grp = $('fmin').parentElement;
    if (b) grp.title = 'Per-read BrdU = thymidines with a BrdU call p >= 0.5 / all thymidines on the read\'s strand, over the WHOLE read. Empty = all reads are used. Click the histogram to set the minimum.';   // the m6A title is restored by the loop above
    leg.style.display = b ? 'inline-flex' : 'none';
    // the per-call m6A legend chip / footprint controls mean nothing here
    const chip = $('ncount').parentElement.querySelector('.legend');
    if (chip) chip.style.display = b ? 'none' : '';
    // co-accessibility (m6A / footprint correlation) has no BrdU meaning: off and hidden for BrdU file sets,
    // without touching the saved m6A preference (a programmatic change fires no onchange)
    const co = $('coaccOn');
    if (co) {
      if (b && co.parentElement.style.display !== 'none') { coaccWas = co.checked; co.checked = false; }
      else if (!b && co.parentElement.style.display === 'none') co.checked = coaccWas;
      co.parentElement.style.display = b ? 'none' : '';
      const panel = $('coaccCv')?.parentElement;
      if (panel && b) panel.style.display = 'none';
    }
    if (b) updateLegend();
    else if (meanTitleNode) { meanTitleNode.nodeValue = meanTitleText; meanNote.textContent = ''; }
  }

  // ------------------------------------------------------------------ hooks
  // BrdU tabs use a fixed call cutoff of p >= 0.5 (ML 128) wherever a threshold is still needed (read BrdU %,
  // cluster / mean-in-view sorting, co-accessibility). The slider is hidden, and its value (an m6A setting) is left alone.
  const thrDesc = Object.getOwnPropertyDescriptor(state, 'thr');
  Object.defineProperty(state, 'thr', { configurable: true, enumerable: true, get() { return on() ? 128 : thrDesc.get.call(state); } });
  const baseFetch = window.fetch;
  window.fetch = function (url, opts) {
    if (on() && typeof url === 'string' && url.startsWith('/api/region?')) url += '&bw=' + bw();
    // never let a BrdU tab overwrite the filters the m6A compare page reads from the server
    if (on() && url === '/api/settings' && opts && opts.method === 'POST') return Promise.resolve(new Response('{}'));
    return baseFetch.call(this, url, opts);
  };
  const baseApply = applyMeta;
  applyMeta = function (m) { meta = m; applyMode(); return baseApply(m); };
  document.addEventListener('fb-modchange', applyMode);   // another modification chosen in the same BAM

  $('brduMode').onchange = () => { pref.set('mode', $('brduMode').value); updateLegend(); fetchRegion(); };
  $('brduBw').onchange = () => { pref.set('bw', bw()); $('brduBw').value = bw(); updateLegend(); fetchRegion(); };
  $('brduScale').onchange = () => { pref.set('scale', $('brduScale').value); updateLegend(); render(); };
  $('brduMax').oninput = () => { pref.set('max2', $('brduMax').value); updateLegend(); render(); };
  $('brduMin').oninput = () => { pref.set('min', $('brduMin').value); updateLegend(); render(); };
  $('brduY').onchange = () => { pref.set('ymode', $('brduY').value); render(); };

  // ------------------------------------------------------------------ mean track ("Mean BrdU density")
  // windows mode: mean window p over the reads covering each pixel (same quantity as the heatmap colour), so
  //   replication origins / early-labelled regions show up as peaks;
  // per-thymidine mode: for every thymidine position, mean p over the reads that carry it there (one bar per T).
  // The y-axis follows the data in view (auto) unless set to 0–1.
  function tStats() {
    // per relative position: summed p and number of reads with a called thymidine there
    const W = data.end - data.start, sum = new Float64Array(W), cnt = new Uint32Array(W);
    for (const r of data.reads) for (const [a, , m] of r.bw) if (a >= 0 && a < W) { sum[a] += m / 1000; cnt[a]++; }
    return { sum, cnt };
  }
  const baseCurves = meanCurves;
  meanCurves = function () {
    if (!on() || !data || !data.reads.every(r => r.bw)) return baseCurves();
    const W = data.end - data.start, pw = Math.floor(plotW());
    const m6a = new Float64Array(pw).fill(NaN), nuc = new Float64Array(pw).fill(NaN);
    if (perT()) {
      const { sum, cnt } = data.tStats = tStats();
      for (let px = 0; px < pw; px++) {
        const a = Math.floor(px * W / pw), b = Math.max(a + 1, Math.floor((px + 1) * W / pw));
        let s = 0, c = 0; for (let i = a; i < b; i++) { s += sum[i]; c += cnt[i]; }
        if (c > 0) m6a[px] = s / c;
      }
      return { m6a, nuc, callsBp: new Float64Array(W) };
    }
    const sd = new Float64Array(W + 1), cd = new Float64Array(W + 1);
    for (const r of data.reads) for (const [a, b, m] of r.bw) {
      const a_ = Math.max(0, a), b_ = Math.min(W, b); if (b_ <= a_) continue;
      sd[a_] += m / 1000; sd[b_] -= m / 1000; cd[a_]++; cd[b_]--;
    }
    // prefix sums twice: per-bp values, then cumulative for per-pixel averages
    const ss = new Float64Array(W + 1), cs = new Float64Array(W + 1);
    let sv = 0, cv = 0;
    for (let i = 0; i < W; i++) { sv += sd[i]; cv += cd[i]; ss[i + 1] = ss[i] + sv; cs[i + 1] = cs[i] + cv; }
    for (let px = 0; px < pw; px++) {
      const a = Math.floor(px * W / pw), b = Math.max(a + 1, Math.floor((px + 1) * W / pw));
      const c = cs[b] - cs[a]; if (c > 0) m6a[px] = (ss[b] - ss[a]) / c;
    }
    return { m6a, nuc, callsBp: new Float64Array(W) };
  };

  const niceMax = v => {     // smallest of 0.05, 0.1, 0.2, 0.25, 0.3 … 1 above v
    for (const t of [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1]) if (v <= t) return t;
    return 1;
  };
  const baseMean = drawMean;
  drawMean = function () {
    if (!on() || !data || !data.reads.every(r => r.bw)) return baseMean();
    const ctx = setupCanvas($('mean'), MEAN_H), pw = Math.floor(plotW()), top = 8, h = MEAN_H - 18;
    const { m6a, nuc } = meanCurves(); data.curves = { m6a, nuc };
    const W = data.end - data.start, bpPx = plotW() / W, bars = perT() && bpPx >= 1.5;
    let vmax = 0;
    if (bars) { const { sum, cnt } = data.tStats; for (let i = 0; i < W; i++) if (cnt[i]) vmax = Math.max(vmax, sum[i] / cnt[i]); }
    else for (const v of m6a) if (v > vmax) vmax = v;
    const ymax = $('brduY').value === 'fixed' ? 1 : niceMax(vmax * 1.05), y = v => top + h - Math.min(v, ymax) / ymax * h;
    ctx.font = '11px ' + C('--mono'); ctx.fillStyle = C('--muted'); ctx.textAlign = 'right'; ctx.strokeStyle = C('--line');
    for (const t of [0, ymax / 2, ymax]) {
      ctx.fillText(String(+t.toFixed(3)), MARGIN - 8, y(t) + 4);
      ctx.beginPath(); ctx.moveTo(MARGIN, Math.round(y(t)) + .5); ctx.lineTo(MARGIN + pw, Math.round(y(t)) + .5); ctx.stroke();
    }
    if (bars) {
      // one bar per thymidine: + strand reads' T on the top strand, − strand reads' on the bottom; both pooled here
      const { sum, cnt } = data.tStats, bw_ = Math.max(1, bpPx - (bpPx >= 4 ? 1 : 0));
      ctx.fillStyle = C('--mean');
      for (let i = 0; i < W; i++) if (cnt[i]) { const v = sum[i] / cnt[i], x = MARGIN + i * bpPx; ctx.fillRect(x, y(v), bw_, y(0) - y(v)); }
    } else {
      const path = (arr, fill) => {
        ctx.beginPath(); let started = false, firstX = 0;
        for (let px = 0; px < pw; px++) {
          const v = arr[px], x = MARGIN + px + .5;
          if (isNaN(v)) { if (started && fill) { ctx.lineTo(x, y(0)); ctx.lineTo(firstX, y(0)); } started = false; continue; }
          if (!started) { firstX = x; if (fill) { ctx.moveTo(x, y(0)); ctx.lineTo(x, y(v)); } else ctx.moveTo(x, y(v)); started = true; }
          else ctx.lineTo(x, y(v));
        }
        if (started && fill) { ctx.lineTo(MARGIN + pw, y(0)); ctx.lineTo(firstX, y(0)); }
      };
      path(m6a, true); ctx.fillStyle = C('--meanfill'); ctx.fill();
      path(m6a, false); ctx.strokeStyle = C('--mean'); ctx.lineWidth = 1.2; ctx.stroke(); ctx.lineWidth = 1;
    }
    drawROI(ctx, MEAN_H, 1);
  };

  // reference track in BrdU mode: both strands, thymidines highlighted. Forward (+) reads carry their thymidines on
  // the top strand (reference T); reverse (-) reads on the bottom strand (reference A).
  const baseSeq = drawSeq;
  const COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
  drawSeq = function () {
    if (!on()) return baseSeq();
    const cv = $('seq');
    if (!data.seq) { cv.style.display = 'none'; return; }
    const RH = 13, ctx = setupCanvas(cv, 2 * RH + 2), W = view.end - view.start, bpPx = plotW() / W;
    cv.style.display = '';
    ctx.font = '10px ' + C('--mono');
    ctx.textAlign = 'right'; ctx.fillStyle = C('--muted');
    ctx.fillText("+ 5'", MARGIN - 6, RH - 3); ctx.fillText("− 3'", MARGIN - 6, 2 * RH - 1);
    ctx.textAlign = 'center';
    for (const [row, y] of [[0, 0], [1, RH + 2]]) for (let i = 0; i < W; i++) {
      const b = row ? COMP[data.seq[i]] || 'N' : data.seq[i], x = bp2x(view.start + i), isT = b === 'T';
      ctx.fillStyle = isT ? '#3d3d3d' : '#e4e4e4';
      ctx.fillRect(x, y, Math.max(bpPx - (bpPx >= 4 ? 1 : 0), 1), RH);
      if (bpPx >= 8) { ctx.fillStyle = isT ? '#fff' : '#777'; ctx.fillText(b, x + bpPx / 2, y + RH - 3); }
    }
  };

  const baseHeat = drawHeat;
  drawHeat = function () {
    if (!on() || !data || !data.reads.every(r => r.bw)) return baseHeat();
    const n = order.length, { total, rowH, viewport } = heatHeight(n);
    $('heatwrap').style.height = viewport + 'px';
    const cv = $('heat'), dpr = window.devicePixelRatio || 1, wCss = $('main').clientWidth - 24;
    const pw = Math.floor(plotW() * dpr), H = Math.max(1, Math.round(total * dpr)), X0 = Math.round(MARGIN * dpr);
    cv.width = Math.round(wCss * dpr); cv.height = H; cv.style.width = wCss + 'px'; cv.style.height = total + 'px';
    const ctx = cv.getContext('2d');
    rowLayout = { rowH, n };
    if (!n) { ctx.font = `${13 * dpr}px sans-serif`; ctx.fillStyle = C('--muted'); ctx.fillText('No reads in this window', X0, 30 * dpr); return; }
    const W = data.end - data.start, sx = pw / W, { lut, mn, mx } = scale();
    // per pixel: summed window mean and count (several reads share a pixel row when rows are < 1 px)
    const sumA = new Float32Array(pw * H), cntA = new Float32Array(pw * H), covA = new Float32Array(pw * H), sepA = new Uint8Array(pw * H);
    const rowV = new Float32Array(pw), rowK = new Uint8Array(pw), rowSep = new Uint8Array(pw);
    const rH = rowH * dpr, gap = rH >= 4 * dpr ? Math.max(1, Math.round(dpr)) : 0;
    for (let k = 0; k < n; k++) {
      const r = data.reads[order[k]];
      let y0 = Math.floor(k * rH), y1 = Math.max(y0 + 1, Math.floor((k + 1) * rH) - gap);
      if (y0 >= H) break; y1 = Math.min(y1, H);
      const x0 = Math.max(0, Math.floor(r.s * sx)), x1 = Math.min(pw, Math.max(x0 + 1, Math.ceil(r.e * sx)));
      rowK.fill(0, x0, x1); rowSep.fill(0, x0, x1);
      for (const [a, b, m] of r.bw) {
        const xa = Math.max(0, Math.floor(a * sx)), xb = Math.min(pw, Math.max(xa + 1, Math.ceil(b * sx)));
        for (let x = xa; x < xb; x++) { rowV[x] = m / 1000; rowK[x] = 1; }
        // a thin divider between windows once they are wide enough to tell apart
        if (!perT() && rH >= 4 * dpr && (b - a) * sx >= 8 * dpr && xa > x0 && xa < pw) rowSep[xa] = 1;
      }
      for (let y = y0; y < y1; y++) {
        const o = y * pw;
        for (let x = x0; x < x1; x++) {
          covA[o + x]++;
          if (rowK[x]) { sumA[o + x] += rowV[x]; cntA[o + x]++; }
          if (rowSep[x]) sepA[o + x] = 1;
        }
      }
    }
    const img = ctx.createImageData(pw, H), px = img.data, cov = hex(C('--cov'));
    for (let i = 0; i < pw * H; i++) {
      if (!covA[i]) continue;
      const o = i * 4;
      let c = cov;
      if (cntA[i]) c = lut[Math.max(0, Math.min(255, Math.round((sumA[i] / cntA[i] - mn) / (mx - mn) * 255)))];
      const d = sepA[i] ? 0.55 : 1;
      px[o] = c[0] * d + 255 * (1 - d); px[o + 1] = c[1] * d + 255 * (1 - d); px[o + 2] = c[2] * d + 255 * (1 - d); px[o + 3] = 255;
    }
    ctx.putImageData(img, X0, 0);
    drawROI(ctx, H, dpr);
    if (rH >= 10 * dpr) {
      ctx.font = `${10 * dpr}px ${C('--mono')}`; ctx.fillStyle = C('--muted'); ctx.textAlign = 'right';
      for (let k = 0; k < n; k++) ctx.fillText(data.reads[order[k]].strand, X0 - 6 * dpr, (k + .75) * rH);
    }
  };

  const baseTip = showTip;
  showTip = function (e) {
    baseTip(e);
    if (!on() || !data) return;
    const tip = $('tip');
    if (tip.style.display === 'none') return;
    let html = tip.innerHTML.replace(/mean m6A/g, 'mean BrdU p').replace(/m6A/g, 'BrdU').replace(/% of A /g, '% of T ').replace(/none \(p&lt;0\.5\)/, 'no call ≥ 0.5');
    if (perT() && data.tStats) {     // the thymidine under the cursor, pooled over reads
      const rel = Math.floor(x2bp(e.clientX - $('stack').getBoundingClientRect().left)) - data.start, { sum, cnt } = data.tStats;
      if (cnt[rel]) html += `<br><span class="k">this T, all reads</span> mean p <b>${(sum[rel] / cnt[rel]).toFixed(3)}</b> (${cnt[rel]} reads)`;
    }
    if (e.target === $('heat') && rowLayout && rowLayout.rowH >= 1) {
      const r = readAt(e.clientY), x = e.clientX - $('stack').getBoundingClientRect().left;
      if (r && r.bw) {
        const rel = Math.floor(x2bp(x)) - data.start;
        const tol = Math.max(0, Math.round((view.end - view.start) / plotW()));
        // single-T windows: the nearest thymidine within a pixel of the cursor
        let w = r.bw.find(([a, b]) => rel >= a && rel < b);
        if (!w && perT()) { let d = tol + 1; for (const x of r.bw) { const dd = Math.abs(x[0] - rel); if (dd < d) { d = dd; w = x; } } }
        html += w && w[3] === 1 ? `<br><span class="k">thymidine</span> ${fmt(data.start + w[0] + 1)} ${r.strand === '-' ? 'bottom strand (ref A)' : 'top strand (ref T)'} · BrdU p <b>${(w[2] / 1000).toFixed(3)}</b>`
          : w ? `<br><span class="k">BrdU window</span> ${fmt(data.start + w[0] + 1)}–${fmt(data.start + w[1])} (${fmtW(w[1] - w[0])}, ${w[3]} T)`
          + `<br><span class="k">window mean p</span> <b>${(w[2] / 1000).toFixed(3)}</b>`
          : `<br><span class="k">BrdU window</span> none here`;
      }
    }
    tip.innerHTML = html;
  };

  if (meta) applyMode();
})();
