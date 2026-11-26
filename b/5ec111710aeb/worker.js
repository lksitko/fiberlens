// Fiber Browser (browser build) worker: Pyodide runs src/fiberbrowser/webapp.py + core.py; the Rust/WASM
// reader (wasm/reader) reads the user's BAMs. Files never leave the computer: they are read here in
// pieces with FileReaderSync. File-reading layer adapted from nanalogue-webassembly by Sathish
// Thiyagarajan (MIT).
import { loadPyodide } from 'https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.mjs';
import { WASI, File as WasiFile, OpenFile, ConsoleStdout, PreopenDirectory, wasi }
  from 'https://cdn.jsdelivr.net/npm/@bjorn3/browser_wasi_shim@0.4.2/+esm';

const BUILD = '5ec111710aeb';            // stamped by web/build.sh; must match the page's
const versioned = path => new URL(`${path}?v=${BUILD}`, import.meta.url);
self.postMessage({ build: BUILD });

// ---------------------------------------------------------------- user files, read lazily
class LocalFile extends WasiFile {
  constructor(blob) { super(new Uint8Array(), { readonly: true }); this.blob = blob; }
  get size() { return BigInt(this.blob.size); }
  path_open(oflags, rights, flags) {
    if ((rights & BigInt(wasi.RIGHTS_FD_WRITE)) || (oflags & wasi.OFLAGS_TRUNC)) return { ret: wasi.ERRNO_PERM, fd_obj: null };
    const fd = new LocalOpenFile(this);
    if (flags & wasi.FDFLAGS_APPEND) fd.fd_seek(0n, wasi.WHENCE_END);
    return { ret: 0, fd_obj: fd };
  }
}
// htslib reads in small pieces; each FileReaderSync call has a fixed cost, so read ahead in 4 MB chunks
// (a few chunks cached per file; BAM access within a region is mostly sequential).
const CHUNK = 4 << 20, KEEP = 6;
function readRange(file, start, size) {
  const blob = file.blob, end = Math.min(start + size, blob.size);
  if (end <= start) return new Uint8Array();
  const cache = file.chunks ??= new Map(), sync_ = file.sync ??= new FileReaderSync();
  const out = new Uint8Array(end - start);
  for (let pos = start; pos < end;) {
    const c = Math.floor(pos / CHUNK);
    let buf = cache.get(c);
    if (buf) { cache.delete(c); cache.set(c, buf); }       // keep most recently used last
    else {
      buf = new Uint8Array(sync_.readAsArrayBuffer(blob.slice(c * CHUNK, Math.min((c + 1) * CHUNK, blob.size))));
      cache.set(c, buf);
      if (cache.size > KEEP) cache.delete(cache.keys().next().value);
    }
    const off = pos - c * CHUNK, n = Math.min(buf.length - off, end - pos);
    out.set(buf.subarray(off, off + n), pos - start);
    pos += n;
  }
  return out;
}
class LocalOpenFile extends OpenFile {
  fd_pread(size, offset) {
    if (offset < 0n || offset > BigInt(Number.MAX_SAFE_INTEGER)) return { ret: wasi.ERRNO_INVAL, data: new Uint8Array() };
    try { return { ret: 0, data: readRange(this.file, Number(offset), size) }; }
    catch { return { ret: wasi.ERRNO_IO, data: new Uint8Array() }; }
  }
  fd_read(size) {
    const r = this.fd_pread(size, this.file_pos);
    if (!r.ret) this.file_pos += BigInt(r.data.length);
    return r;
  }
  fd_seek(offset, whence) {
    const base = whence === wasi.WHENCE_SET ? 0n : whence === wasi.WHENCE_CUR ? this.file_pos : whence === wasi.WHENCE_END ? this.file.size : null;
    if (base === null || base + offset < 0n) return { ret: wasi.ERRNO_INVAL, offset: 0n };
    this.file_pos = base + offset;
    return { ret: 0, offset: this.file_pos };
  }
  fd_allocate() { return wasi.ERRNO_PERM; }
  fd_filestat_set_size() { return wasi.ERRNO_PERM; }
}

// ---------------------------------------------------------------- reader (WASI reactor)
let readerModule;       // compiled once
let reader;             // { call(text) -> [responseText, Uint8Array|null] }
let blobs = new Map();  // name -> File (for Python: FASTA, GFF, BED)
const sync = new FileReaderSync();

async function makeReader(files) {
  readerModule ??= await WebAssembly.compileStreaming(fetch(versioned('./fiberbrowser_reader.wasm'), { cache: 'no-cache' }));
  const dir = new Map();
  for (const [name, f] of files) dir.set(name, new LocalFile(f));
  dir.set('out.bin', new WasiFile(new Uint8Array()));
  let stdout = '', stderr = '';
  const dec = new TextDecoder();
  const rt = new WASI(['fiberbrowser-reader'], ['REF_PATH=/no-network'], [
    new OpenFile(new WasiFile(new Uint8Array())),
    new ConsoleStdout(b => { stdout += dec.decode(b, { stream: true }); }),
    new ConsoleStdout(b => { stderr += new TextDecoder().decode(b); }),
    new PreopenDirectory('/', dir),
  ], { debug: false });
  const inst = await WebAssembly.instantiate(readerModule, { wasi_snapshot_preview1: rt.wasiImport });
  rt.initialize(inst);
  return {
    call(text) {
      stdout = ''; stderr = '';
      const req = JSON.parse(text);
      rt.fds[0] = new OpenFile(new WasiFile(new TextEncoder().encode(text)));
      inst.exports.request();
      let resp = stdout;
      if (stderr && resp.includes('"error"')) { const o = JSON.parse(resp); o.error += '\n' + stderr.trim(); resp = JSON.stringify(o); }
      const blob = req.out && !resp.includes('"error"') ? dir.get(req.out.replace(/^\//, ''))?.data : null;
      return [resp, blob ?? null];
    },
  };
}

// exposed to Python as `fbjs`
self.fbjs = {
  call: text => reader.call(text),
  read: (name, off, n) => new Uint8Array(sync.readAsArrayBuffer(blobs.get(name).slice(off, off + n))),
  size: name => blobs.get(name).size,
  text: name => sync.readAsText(blobs.get(name)),
};

// ---------------------------------------------------------------- Python
let py;
const progress = msg => self.postMessage({ progress: msg });
async function bootPython() {
  progress('Loading Python (Pyodide)…');
  py = await loadPyodide();
  progress('Loading NumPy and SciPy…');
  await py.loadPackage(['numpy', 'scipy']);
  py.FS.mkdirTree('/home/pyodide/fiberbrowser');
  for (const f of ['__init__.py', 'core.py', 'webapp.py']) {
    const r = await fetch(versioned(`./py/fiberbrowser/${f}`), { cache: 'no-cache' });
    if (!r.ok) throw new Error(`cannot load ${f} (${r.status})`);
    py.FS.writeFile(`/home/pyodide/fiberbrowser/${f}`, await r.text());
  }
  py.runPython(`
import sys, json
sys.path.insert(0, "/home/pyodide")
from fiberbrowser import webapp
from js import fbjs
import scipy.cluster.hierarchy   # imported now, not on the first view (slow the first time in Pyodide)
from fiberbrowser import core as _core
BUILDS = {"core.py": getattr(_core, "__build__", None), "webapp.py": getattr(webapp, "__build__", None)}

class JsIO:
    def call(self, req):
        r = fbjs.call(json.dumps(req))
        return json.loads(r[0]), (r[1].to_bytes() if r[1] is not None else None)
    def read(self, name, off, n):
        return fbjs.read(name, off, n).to_bytes()
    def size(self, name):
        return int(fbjs.size(name))
    def text(self, name):
        return str(fbjs.text(name))

SESSION = None
def fb_load(files_json):
    global SESSION
    SESSION = webapp.Session(JsIO(), json.loads(files_json))
    return json.dumps(SESSION.meta(), separators=(",", ":"))
import time as _t
def fb_region(q_json):
    if SESSION is None:
        return json.dumps({"error": "no files loaded"})
    out = SESSION.region(json.loads(q_json))
    t0 = _t.perf_counter()
    s = json.dumps(out, separators=(",", ":"))
    SESSION.timing["py_json"] = round((_t.perf_counter() - t0) * 1000)
    return s
def fb_timing():
    return json.dumps(SESSION.timing if SESSION else {})
`);
  for (const [f, b] of Object.entries(py.globals.get('BUILDS').toJs({ dict_converter: Object.fromEntries })))
    if (b !== BUILD) self.postMessage({ build: `${f} ${b}` });
  progress('');
}
const pyReady = bootPython();

// ---------------------------------------------------------------- messages
const EXT = { bam: 'input.bam', nuc: 'nuc' };
let queue = Promise.resolve();
self.onmessage = ({ data }) => {
  queue = queue.then(async () => {
    const { id, op } = data;
    try {
      await pyReady;
      if (op === 'load') {
        // name the picked files inside the reader's private file system
        const f = data.files, files = new Map(), names = { labels: {} };
        const add = (key, file, name) => { if (!file) return; files.set(name, file); blobs.set(name, file); names[key] = name; };
        add('bam', f.bam, 'input.bam');
        add('bai', f.bai, f.bai && f.bai.name.toLowerCase().endsWith('.csi') ? 'input.bam.csi' : 'input.bam.bai');
        if (f.nuc) {
          const bed = /\.bed(\.gz)?$/i.test(f.nuc.name);
          add('nuc', f.nuc, bed ? 'nuc.bed' + (f.nuc.name.endsWith('.gz') ? '.gz' : '') : 'nuc.bam');
          if (!bed) add('nucIdx', f.nucIdx, f.nucIdx && f.nucIdx.name.toLowerCase().endsWith('.csi') ? 'nuc.bam.csi' : 'nuc.bam.bai');
        }
        add('fasta', f.fasta, 'ref.fa' + (/\.gz$/i.test(f.fasta?.name || '') ? '.gz' : ''));
        add('fai', f.fai, 'ref.fa.fai');
        add('gff', f.gff, 'genes.gff');
        for (const k of ['bam', 'nuc', 'fasta', 'gff']) if (f[k]) names.labels[k] = f[k].name;
        reader = await makeReader(files);
        progress('Opening files…');
        const meta = py.globals.get('fb_load')(JSON.stringify(names));
        progress('');
        self.postMessage({ id, ok: true, result: meta });
      } else if (op === 'region') {
        const t = performance.now();
        const res = py.globals.get('fb_region')(JSON.stringify(data.q));
        self.postMessage({ id, ok: true, result: res, ms: performance.now() - t, timing: py.globals.get('fb_timing')() });
      }
    } catch (e) {
      console.error(e);     // full Python traceback in the browser console
      progress('');
      self.postMessage({ id, ok: false, error: String(e.message || e).split('\n').filter(Boolean).slice(-1)[0] });
    }
  });
};
