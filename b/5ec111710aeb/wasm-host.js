// Fiber Browser, browser build: loaded in <head> of the unchanged index.html. Answers the page's
// /api/* requests from a Web Worker (Pyodide + WebAssembly BAM reader) instead of the Python server,
// and replaces the server-side folder browser with a local file picker. Nothing is uploaded.
(function () {
  // one build ID stamped into every file by web/build.sh; all parts of a running page must share it
  const BUILD = '5ec111710aeb';
  const worker = new Worker(new URL(`worker.js?v=${BUILD}`, document.currentScript.src), { type: 'module' });
  // a mix of versions (e.g. a cached old file during a deployment): reload once with fresh files
  function stale(where) {
    const key = 'fb-stale-reload';
    let tried = null; try { tried = sessionStorage.getItem(key); } catch (e) {}
    if (tried !== BUILD) {
      try { sessionStorage.setItem(key, BUILD); } catch (e) {}
      fetch(location.href, { cache: 'reload' }).finally(() => location.reload());
    } else {
      const t = `This page has mixed versions of its files (${where}). Please reload it without the cache (Shift + Reload).`;
      const show = () => {
        let b = document.getElementById('fbStale');
        if (!b) {
          b = document.createElement('div'); b.id = 'fbStale'; b.setAttribute('role', 'alert');
          b.style.cssText = 'position:fixed;top:0;left:0;right:0;z-index:2000;padding:10px 16px;background:#c0392b;color:#fff;font:14px system-ui,sans-serif';
          document.body.appendChild(b);
        }
        b.textContent = t;
      };
      document.body ? show() : document.addEventListener('DOMContentLoaded', show);
    }
  }
  // hosts like GitHub Pages let browsers keep index.html for a few minutes: if a newer build has been
  // published, switch to it at start-up (a new query string bypasses the cached page), at most once per build
  fetch(new URL('build.json', location.href), { cache: 'no-store' }).then(r => r.ok ? r.json() : null).then(j => {
    const newer = j && j.build;
    if (!newer || newer === BUILD || nextId > 0) return;
    const key = 'fb-newer-build';
    let tried = null; try { tried = sessionStorage.getItem(key); } catch (e) {}
    if (tried === newer) return;
    try { sessionStorage.setItem(key, newer); } catch (e) {}
    const u = new URL(location.href); u.searchParams.set('b', newer);
    location.replace(u);
  }).catch(() => {});
  let nextId = 0;
  const pending = new Map();
  let progressMsg = '';
  worker.onmessage = ({ data }) => {
    if ('progress' in data) { progressMsg = data.progress; showProgress(); return; }
    if (data.build !== undefined) { if (data.build !== BUILD) stale('worker ' + data.build); return; }
    const p = pending.get(data.id); pending.delete(data.id);
    if (!p) return;
    data.ok ? p.resolve(data) : p.reject(new Error(data.error));
  };
  const ask = (op, payload) => new Promise((resolve, reject) => {
    const id = ++nextId; pending.set(id, { resolve, reject }); worker.postMessage({ id, op, ...payload });
  });

  let meta = null;
  const EMPTY = { sid: '1', loaded: false, recent: [], roots: [], remote: false, startDir: '', sessions: ['1'] };
  const reply = (o, status = 200) => new Response(typeof o === 'string' ? o : JSON.stringify(o),
    { status, headers: { 'Content-Type': 'application/json' } });
  let uiReady; const uiPatched = new Promise(r => { uiReady = r; });

  // region requests: one at a time; a request superseded (aborted) while waiting is never sent
  let regionChain = Promise.resolve();
  let firstView = false;
  const fmtBp = x => Number(x).toLocaleString('en-US');
  function region(q, signal) {
    if (firstView) setBusy(true, `Reading ${q.chrom}:${fmtBp(q.start)}–${fmtBp(q.end)}…`);
    const run = regionChain.then(async () => {
      if (signal?.aborted) throw new DOMException('aborted', 'AbortError');
      const r = await ask('region', { q });
      window.__fbLastRegion = r.result; window.__fbLastMs = r.ms; window.__fbLastQ = q; window.__fbTiming = r.timing;   // for tests
      const t0 = performance.now(); requestAnimationFrame(() => setTimeout(() => { window.__fbDrawMs = performance.now() - t0; }));
      return r.result;
    });
    regionChain = run.catch(() => {});
    // the first view after loading: keep the card up until the page has drawn it (or the request failed)
    if (firstView) {
      const done = () => { firstView = false; setBusy(false); };
      run.then(() => requestAnimationFrame(() => setTimeout(done)),
               e => { if (e?.name !== 'AbortError') done(); });   // superseded requests keep the card up
    }
    return run;
  }

  const realFetch = window.fetch.bind(window);
  window.fetch = async (input, opts = {}) => {
    const u = new URL(typeof input === 'string' ? input : input.url, location.href);
    const m = u.pathname.match(/\/api\/(.+)$/);
    if (!m) return realFetch(input, opts);
    switch (m[1]) {
      case 'meta': await uiPatched; return reply(meta || EMPTY);
      case 'region': return reply(await region(Object.fromEntries(u.searchParams), opts.signal));
      case 'settings': return reply({});
      case 'session/new': return reply({ sid: '1' });
      case 'liftover': return reply({ status: 'error', reason: 'linking different references is not available in the browser version' });
      default: return reply({ error: 'not available in the browser version' }, 400);
    }
  };

  // ---------------------------------------------------------------- file picker
  const SLOTS = [
    { key: 'bam', label: 'Modification BAM', hint: 'required · select the .bam and its .bai together (⌘-click) · a fibertools BAM (ns/nl tags) gives footprints too', accept: '.bam,.bai,.csi' },
    { key: 'nuc', label: 'Footprints', hint: 'optional · fibertools BED, or a BAM with its .bai', accept: '.bed,.bam,.bai,.csi' },
    { key: 'fasta', label: 'Reference FASTA', hint: 'optional · sequence track · FASTA, with its .fai if you have one', accept: '.fa,.fasta,.fna,.fai' },
    { key: 'gff', label: 'Genes GFF/GTF', hint: 'optional · gene track', accept: '.gff,.gff3,.gtf' },
  ];
  const picked = {};
  const $ = id => document.getElementById(id);
  const isIdx = f => /\.(bai|csi)$/i.test(f.name);

  // index names htslib would look for next to a BAM: x.bam.bai, x.bai, x.bam.csi
  const idxNames = bam => [bam + '.bai', bam.replace(/\.bam$/i, '.bai'), bam + '.csi'];
  const IDX_KEY = { bam: 'bai', nuc: 'nucIdx' };
  function assign(key, list) {
    const files = [...list];
    const out = {};
    const pairIndex = (main, idxKey) => {
      const idx = files.filter(isIdx);
      if (!main || !/\.bam$/i.test(main.name)) return;
      const named = idx.find(f => idxNames(main.name).includes(f.name));
      out[idxKey] = named || (idx.length === 1 ? idx[0] : undefined);
      if (!named && idx.length === 1) note(key, `the index ${idx[0].name} does not have the BAM's name; using it anyway`, false);
    };
    if (key === 'bam') { out.bam = files.find(f => /\.bam$/i.test(f.name)); pairIndex(out.bam, 'bai'); }
    if (key === 'nuc') { out.nuc = files.find(f => /\.(bed|bam)$/i.test(f.name)); pairIndex(out.nuc, 'nucIdx'); }
    if (key === 'fasta') { out.fasta = files.find(f => /\.(fa|fasta|fna)$/i.test(f.name)); out.fai = files.find(f => /\.fai$/i.test(f.name)); }
    if (key === 'gff') out.gff = files[0];
    // picking a new BAM replaces the old pair
    if (IDX_KEY[key]) { delete picked[key]; delete picked[IDX_KEY[key]]; }
    Object.assign(picked, out);
    describe();
    checkIndex(key);
  }
  // a BAM without its index: say which file to add, or how to make it
  function checkIndex(key) {
    const main = picked[key], ik = IDX_KEY[key];
    if (!ik || !main || !/\.bam$/i.test(main.name) || picked[ik]) { note(key, ''); return true; }
    note(key, `No index for ${main.name}. Choose it again together with ${main.name}.bai (⌘-click / Ctrl-click both files), `
      + `or drop both files here. If there is no .bai, create it next to the BAM with:<code>samtools index ${main.name}</code>`, true);
    return false;
  }
  function note(key, html, err) {
    const el = $('wpn_' + key); if (!el) return;
    el.innerHTML = html; el.className = 'wp-note2' + (err ? ' err' : '');
  }

  // dropped files: BAMs (+ their indexes by name) -> modification BAM, a second BAM or a BED -> footprints,
  // FASTA (+ .fai) -> reference, GFF/GTF -> genes
  function dropFiles(files) {
    const bams = files.filter(f => /\.bam$/i.test(f.name)), idx = files.filter(isIdx);
    const idxOf = b => idx.filter(i => idxNames(b.name).includes(i.name));
    // the BAM with a nucleosome-sounding name goes to footprints when two are dropped
    bams.sort((a, b) => /nuc/i.test(a.name) - /nuc/i.test(b.name));
    if (bams[0]) assign('bam', [bams[0], ...(bams.length === 1 ? idx : idxOf(bams[0]))]);
    const bed = files.find(f => /\.bed(\.gz)?$/i.test(f.name));
    if (bams[1]) assign('nuc', [bams[1], ...idxOf(bams[1])]);
    else if (bed) assign('nuc', [bed]);
    const fa = files.filter(f => /\.(fa|fasta|fna|fai)$/i.test(f.name));
    if (fa.length) assign('fasta', fa);
    const gff = files.find(f => /\.(gff3?|gtf)(\.gz)?$/i.test(f.name));
    if (gff) assign('gff', [gff]);
    if (!bams.length && !bed && !fa.length && !gff) msg('None of the dropped files is a BAM, BED, FASTA or GFF.', true);
  }
  function describe() {
    const show = (k, a, b) => $('wp_' + k).textContent = [picked[a]?.name, picked[b]?.name].filter(Boolean).join('  +  ') || 'none';
    show('bam', 'bam', 'bai'); show('nuc', 'nuc', 'nucIdx'); show('fasta', 'fasta', 'fai'); show('gff', 'gff');
  }
  function buildPicker() {
    const d = document.createElement('div');
    d.id = 'wpDlg';
    d.innerHTML = `<div class="wp-box">
      <h3>Open local files</h3>
      <p class="wp-note">Choose files below, or drop them all onto this box at once. Files are read in this browser tab only; nothing is uploaded.</p>
      ${SLOTS.map(s => `<div class="wp-row"><span class="wp-lbl">${s.label}<small>${s.hint}</small></span>
        <label class="wp-btn">Choose…<input type="file" multiple accept="${s.accept}" data-slot="${s.key}"></label>
        <span class="wp-names" id="wp_${s.key}">none</span>
        <button class="wp-clear" data-clear="${s.key}" title="Clear">×</button>
        <div class="wp-note2" id="wpn_${s.key}"></div></div>`).join('')}
      <div class="wp-msg" id="wpMsg"></div>
      <div class="wp-actions"><span class="wp-credit">BAM reading by <a href="https://github.com/DNAReplicationLab/nanalogue" target="_blank" rel="noopener">nanalogue</a> · <a href="licenses/" target="_blank" rel="noopener">third-party licences</a></span><button id="wpCancel">Cancel</button><button id="wpLoad" class="wp-primary">Load</button></div>
    </div>`;
    document.body.appendChild(d);
    const ov = document.createElement('div');
    ov.id = 'wpBusy';
    ov.innerHTML = `<div class="wb-card" role="status" aria-live="polite"><div class="wb-spin"></div>
      <div><div class="wb-step" id="wbStep">Loading…</div><div class="wb-sub">Your files are read in this tab; nothing is uploaded.</div></div></div>`;
    document.body.appendChild(ov);
    const css = document.createElement('style');
    css.textContent = `#wpDlg{position:fixed;inset:0;background:rgba(0,0,0,.35);display:none;align-items:center;justify-content:center;z-index:1000}
      #wpDlg .wp-box{background:var(--bg,#fff);color:inherit;border-radius:8px;padding:18px 20px;width:min(720px,calc(100vw - 32px));box-shadow:0 10px 40px rgba(0,0,0,.25);font:13px system-ui,sans-serif}
      #wpDlg h3{margin:0 0 4px} .wp-note{margin:0 0 12px;opacity:.7}
      .wp-row{display:grid;grid-template-columns:200px auto 1fr auto;gap:4px 10px;align-items:center;padding:6px 0;border-top:1px solid rgba(128,128,128,.2)}
      #wpDlg.drag .wp-box{outline:2px dashed #3d7dd8;outline-offset:-6px}
      .wp-note2{grid-column:1/-1;font-size:12px} .wp-note2:empty{display:none} .wp-note2.err{color:#c0392b}
      .wp-note2 code{display:block;margin-top:3px;padding:3px 6px;background:rgba(128,128,128,.12);border-radius:3px;font:12px ui-monospace,monospace;user-select:all;color:inherit}
      .wp-lbl small{display:block;opacity:.6;font-size:11px} .wp-names{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;opacity:.85}
      .wp-btn{border:1px solid rgba(128,128,128,.5);border-radius:4px;padding:3px 10px;cursor:pointer;background:none;color:inherit;font:inherit;white-space:nowrap} .wp-btn input{display:none}
      .wp-clear{border:none;background:none;cursor:pointer;font-size:16px;color:inherit}
      .wp-msg{min-height:18px;margin:10px 0 4px} .wp-msg.err{color:#c0392b}
      .wp-actions{display:flex;gap:8px;justify-content:flex-end;align-items:center} .wp-primary{font-weight:600}
      .wp-credit{margin-right:auto;font-size:11px;opacity:.7} .wp-credit a{color:inherit}
      #wpBusy{position:fixed;inset:0;display:none;align-items:center;justify-content:center;z-index:1001;background:rgba(255,255,255,.55)}
      #wpBusy .wb-card{display:flex;gap:14px;align-items:center;background:var(--bg,#fff);color:inherit;border-radius:8px;padding:16px 22px;
        box-shadow:0 8px 30px rgba(0,0,0,.18);font:14px system-ui,sans-serif;max-width:calc(100vw - 32px)}
      #wpBusy .wb-sub{font-size:12px;opacity:.6;margin-top:2px}
      #wpBusy .wb-spin{width:22px;height:22px;flex:none;border-radius:50%;border:3px solid rgba(128,128,128,.25);border-top-color:#3d7dd8;animation:wbspin .8s linear infinite}
      @keyframes wbspin{to{transform:rotate(360deg)}}
      @media (prefers-reduced-motion:reduce){#wpBusy .wb-spin{animation:none;border-top-color:rgba(128,128,128,.25)}}
      @media (prefers-color-scheme:dark){#wpBusy{background:rgba(0,0,0,.45)} #wpBusy .wb-card{background:var(--bg,#1e1e1e)}}
      @media (max-width:600px){.wp-row{grid-template-columns:1fr auto auto}.wp-names{grid-column:1/-1}}`;
    document.head.appendChild(css);
    d.addEventListener('change', e => {
      const k = e.target.dataset?.slot; if (k) { assign(k, e.target.files); e.target.value = ''; }
    });
    d.addEventListener('click', e => {
      const k = e.target.dataset?.clear;
      if (k) {
        for (const x of { bam: ['bam', 'bai'], nuc: ['nuc', 'nucIdx'], fasta: ['fasta', 'fai'], gff: ['gff'] }[k]) delete picked[x];
        note(k, ''); describe();
      }
    });
    d.addEventListener('dragover', e => { e.preventDefault(); d.classList.add('drag'); });
    d.addEventListener('dragleave', e => { if (e.target === d) d.classList.remove('drag'); });
    d.addEventListener('drop', e => { e.preventDefault(); d.classList.remove('drag'); dropFiles([...e.dataTransfer.files]); });
    $('wpCancel').onclick = () => d.style.display = 'none';
    $('wpLoad').onclick = loadPicked;
  }
  // full-page "loading" card: from Load until the first view is drawn
  let busy = false;
  function setBusy(on, step) {
    busy = on;
    const ov = $('wpBusy'); if (!ov) return;
    ov.style.display = on ? 'flex' : 'none';
    if (step) $('wbStep').textContent = step;
  }
  function msg(t, err) { const m = $('wpMsg'); if (m) { m.textContent = t; m.className = 'wp-msg' + (err ? ' err' : ''); } }
  function showProgress() {
    if (busy) { if (progressMsg) $('wbStep').textContent = progressMsg; return; }
    if ($('wpDlg')?.style.display === 'flex') msg(progressMsg);
    else if (typeof window.status === 'function' && progressMsg) window.status(progressMsg, false);
  }
  function openPicker() {
    $('wpCancel').style.display = meta ? '' : 'none';
    $('wpDlg').style.display = 'flex';
    msg(progressMsg);
  }
  async function loadPicked() {
    if (!picked.bam) return msg('Choose the modification BAM first.', true);
    if (!checkIndex('bam') | !checkIndex('nuc')) return msg('A BAM index is missing (see above).', true);
    $('wpLoad').disabled = true;
    $('wpDlg').style.display = 'none';
    setBusy(true, progressMsg || 'Opening files…');
    try {
      const r = await ask('load', { files: picked });
      meta = JSON.parse(r.result);
      firstView = true;
      window.applyMeta(meta);      // starts the first region request (see region())
      if (meta.warnings?.length) window.status(meta.warnings.join(' '), true, 8000);
    } catch (e) {
      setBusy(false);
      $('wpDlg').style.display = 'flex';
      msg(e.message, true);
    }
    finally { $('wpLoad').disabled = false; }
  }
  // test hook (localhost only): ?testfiles=<manifest.json> loads files by URL instead of the picker
  async function testLoad(url) {
    const man = await (await realFetch(url)).json();
    for (const [k, href] of Object.entries(man)) {
      const b = await (await realFetch(new URL(href, new URL(url, location.href)))).blob();
      picked[k] = new File([b], href.split('/').pop());
    }
    describe();
    await loadPicked();
  }

  document.addEventListener('DOMContentLoaded', () => {
    buildPicker();
    const page = document.querySelector('meta[name="fb-build"]')?.content;
    const parts = { 'index.html': page, ...(window.__fbBuilds || {}) };
    const off = Object.entries(parts).filter(([, b]) => b !== BUILD);
    if (off.length) stale(off.map(([k, b]) => `${k} ${b}`).join(', '));
    window.openFiles = openPicker;
    for (const id of ['filesBtn', 'files']) if ($(id)) $(id).onclick = openPicker;
    for (const id of ['splitBtn', 'newWinBtn', 'compareBtn', 'sessChip']) if ($(id)) $(id).style.display = 'none';
    // linking views across windows needs the server's sessions: not in the browser version
    if ($('link')) { $('link').checked = false; $('link').parentElement.style.display = 'none'; }
    uiReady();
    const t = new URLSearchParams(location.search).get('testfiles');
    if (t && /^(localhost|127\.0\.0\.1)$/.test(location.hostname)) testLoad(t).catch(e => msg(e.message, true));
  });
})();
