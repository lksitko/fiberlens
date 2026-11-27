"""Browser (WebAssembly) build of the Fiber Browser: the session behind the page.

Runs in Pyodide inside a Web Worker. It plays the part of server.py's Store and /api handlers, but
reads the user's local files through `io`, an object supplied by the worker (JavaScript):

    io.call(request: dict) -> (response: dict, blob: bytes | None)   # the Rust/WASM BAM reader
    io.read(name, offset, n) -> bytes                                # byte range of a picked file
    io.size(name) -> int
    io.text(name) -> str                                             # whole small text file

Pure Python + NumPy (through core.py), so it is also tested natively (wasm/tests).
"""
import time
from collections import OrderedDict

from . import core

MAX_WINDOW = 200_000
READ_CACHE_SIZE = 6_000
MAX_FASTA_NO_INDEX = 300_000_000    # build a .fai in memory only for FASTAs up to this size


class Session:
    def __init__(self, io, files):
        """files: names given to the picked files, keys bam, bai, nuc, nucIdx, fasta, fai, gff (optional ones may be None),
        plus display names under `labels`."""
        self.io = io
        self.files = files
        self.labels = files.get("labels", {})
        self.cache = OrderedDict()
        self.segs = {}                  # contig -> reads already scanned (see list_reads)
        self.voff = {}                  # read id -> BGZF virtual offset from the last `list` (reads seek, not scan)
        self.warnings = []
        self.timing = {}

        h = self.call({"type": "header", "bam": files["bam"], "index": files.get("bai")})
        contigs = [{"name": c["name"], "length": c["length"]} for c in h["contigs"]]
        mapped = {c["name"]: c["mapped"] for c in h["contigs"]}
        self.contigs = [c for c in contigs if (mapped.get(c["name"]) or 0) > 0] or contigs
        self.mods = core.mod_options(h["mm"])     # modifications in the file; the first is the default
        self.mod = self.mods[0]["kind"]

        self.nuc_bed = None
        self.nuc_bam = None
        # a fibertools BAM (ns/nl tags) gives footprints itself: no second file, no second pass
        self.nuc_in_bam = not files.get("nuc") and h.get("nuc_tags", 0) > 0
        if files.get("nuc"):
            if core.is_bed(files["nuc"]):
                if files["nuc"].endswith(".gz"):
                    raise ValueError("gzipped footprint BED is not supported in the browser yet; use the plain .bed")
                self.nuc_bed = core.load_nuc_bed_lines(io.text(files["nuc"]).splitlines())
            else:
                self.nuc_bam = files["nuc"]
                self.call({"type": "header", "bam": self.nuc_bam, "index": files.get("nucIdx")})   # fail early

        self.fasta = None
        if files.get("fasta"):
            name = files["fasta"]
            if name.endswith(".gz"):
                raise ValueError("compressed FASTA is not supported in the browser; use the plain FASTA (+ .fai)")
            if files.get("fai"):
                fai = io.text(files["fai"])
            else:
                size = io.size(name)
                if size > MAX_FASTA_NO_INDEX:
                    raise ValueError("large FASTA without an index: pick its .fai as well")
                fai = core.build_fai(io.read(name, 0, size))
            self.fasta = core.Fasta(fai, lambda off, n: io.read(name, off, n))
        self.genes = core.load_gff_lines(io.text(files["gff"]).splitlines()) if files.get("gff") else []

    # ------------------------------------------------------------------ reader
    def _tick(self, key, t0):
        self.timing[key] = self.timing.get(key, 0) + round((time.perf_counter() - t0) * 1000)

    def call(self, req):
        t0 = time.perf_counter()
        resp, _ = self.io.call(req)
        self._tick("reader_" + req["type"], t0)
        if "error" in resp:
            raise ValueError(resp["error"])
        return resp

    def call_blob(self, req):
        t0 = time.perf_counter()
        resp, blob = self.io.call(req)
        self._tick("reader_" + req["type"], t0)
        if "error" in resp:
            raise ValueError(resp["error"])
        return resp, blob

    def _put(self, key, val):
        self.cache[key] = val
        if len(self.cache) > READ_CACHE_SIZE:
            self.cache.popitem(last=False)

    def sel(self, mod_id=None):
        """The modification option with this id (e.g. "C+m" or "C+m,C+h"); the default for None / unknown ids."""
        return next((o for o in self.mods if o["id"] == mod_id), self.mods[0])

    def parse_batch(self, ids, region, sel):
        todo = [i for i in ids if ("raw", sel["id"], i) not in self.cache]
        if todo:
            chrom, start, end = region
            resp, blob = self.call_blob({
                "type": "reads", "bam": self.files["bam"], "index": self.files.get("bai"),
                "chrom": chrom, "start": start, "end": end, "ids": todo, "voffs": [self.voff.get(i, -1) for i in todo],
                "mod": sel["kind"], "base": sel["base"], "strand": sel["strand"], "codes": sel["codes"],
                "min_prob": core.min_prob_for(sel), "min_sum": core.MIN_PROB, "out": "out.bin"})
            self.timing["scanned"] = self.timing.get("scanned", 0) + resp.get("scanned", 0)
            if resp.get("errors"):
                bad = list(resp["errors"].items())
                self.warnings.append(f"{len(bad)} read(s) with unreadable modification tags, e.g. {bad[0][0]}: {bad[0][1]}")
            t0 = time.perf_counter()
            for raw in core.raws_from_reader(resp, blob):
                self._put(("raw", sel["id"], raw["id"]), core.parse_read(raw, sel))
                if self.nuc_in_bam:
                    self._put(("nuc", raw["id"]), core.parse_nuc(raw["fp"]) if "fp" in raw else
                              {"nucs": [], "msps": [], "missing": True})
            self._tick("py_parse", t0)
        out = []
        for i in ids:
            self.cache.move_to_end(("raw", sel["id"], i))
            out.append(self.cache[("raw", sel["id"], i)])
        return out

    def footprints(self, parsed, region):
        nucs = {}
        if self.nuc_bed is not None:
            for p in parsed:
                iv = self.nuc_bed.get(p["id"])
                if iv is not None:
                    nucs[p["id"]] = {"nucs": iv, "msps": []}
        elif self.nuc_in_bam:
            for p in parsed:
                nucs[p["id"]] = self.cache.get(("nuc", p["id"]), {"nucs": [], "msps": [], "missing": True})
        elif self.nuc_bam is not None:
            want = []
            for p in parsed:
                key = ("nuc", p["id"])
                if key in self.cache:
                    nucs[p["id"]] = self.cache[key]
                else:
                    want.append(p["id"])
            if want:
                chrom, start, end = region
                lst = self.list_reads(chrom, start, end, which="nuc")
                vo = dict(zip(lst["ids"], lst["voff"]))
                resp, blob = self.call_blob({"type": "nuc", "bam": self.nuc_bam, "index": self.files.get("nucIdx"),
                                             "chrom": chrom, "start": start, "end": end, "ids": want,
                                             "voffs": [vo.get(i, -1) for i in want], "out": "out.bin"})
                got = core.nucs_from_reader(resp, blob)
                for rid in want:
                    v = got.get(rid, {"nucs": [], "msps": [], "missing": True})
                    self._put(("nuc", rid), v)
                    nucs[rid] = v
        return nucs

    # ------------------------------------------------------------------ incremental read lists
    # Long reads: finding the reads that overlap a window means decoding every read that starts up to a read
    # length before it. So per contig we keep the reads already scanned, as one stretch of the BAM file
    # [lo, hi) in file order, complete for read starts below `cov_end`; a pan or zoom only scans what is new.
    MAX_SEG = 400_000

    def _scan(self, chrom, start, end, bam=None, index=None, **kw):
        return self.call({"type": "scan", "bam": bam or self.files["bam"], "index": index or self.files.get("bai"),
                          "chrom": chrom, "start": start, "end": end, **kw})

    def list_reads(self, chrom, start, end, which="bam"):
        """Primary reads overlapping chrom:start-end of the main BAM, or of the footprint BAM (which="nuc")."""
        files = {"bam": self.files["bam"], "index": self.files.get("bai")} if which == "bam" else \
            {"bam": self.nuc_bam, "index": self.files.get("nucIdx")}
        _scan = lambda *a, **kw: self._scan(*a, **files, **kw)
        seg = self.segs.get((which, chrom))
        if seg is not None and len(seg["ids"]) > self.MAX_SEG:
            seg = None
        if seg is None:
            r = _scan(chrom, start, end)
            seg = {"lo": r["first_voff"], "hi": r["next_voff"], "cov_end": end if r["next_voff"] >= 0 else 1 << 62,
                   **{k: list(r[k]) for k in ("ids", "reverse", "start", "end", "voff")}}
            if seg["lo"] < 0:       # nothing indexed here
                return {k: [] for k in ("ids", "reverse", "start", "end", "voff")}
            self.segs[(which, chrom)] = seg
        else:
            # where reads overlapping `start` may begin; earlier than the stretch -> scan the gap before it
            m = _scan(chrom, start, end, from_voff=seg["lo"], stop_voff=seg["lo"])["min_voff"]
            if 0 <= m < seg["lo"]:
                r = _scan(chrom, start, 1 << 62, from_voff=m, stop_voff=seg["lo"])
                for k in ("ids", "reverse", "start", "end", "voff"):
                    seg[k] = list(r[k]) + seg[k]
                seg["lo"] = m
            if end > seg["cov_end"] and seg["hi"] >= 0:
                r = _scan(chrom, start, end, from_voff=seg["hi"])
                for k in ("ids", "reverse", "start", "end", "voff"):
                    seg[k].extend(r[k])
                seg["hi"] = r["next_voff"]
                seg["cov_end"] = end if r["next_voff"] >= 0 else 1 << 62
        out = {k: [] for k in ("ids", "reverse", "start", "end", "voff")}
        for rid, rev, s, e, v in zip(seg["ids"], seg["reverse"], seg["start"], seg["end"], seg["voff"]):
            if s < end and e > start:
                out["ids"].append(rid); out["reverse"].append(rev); out["start"].append(s); out["end"].append(e)
                out["voff"].append(v)
        return out

    # ------------------------------------------------------------------ /api
    def meta(self):
        return {
            "sid": "1", "recent": [], "roots": [], "remote": False, "sessions": ["1"], "startDir": "",
            "loaded": True,
            "contigs": self.contigs,
            "bam": self.labels.get("bam", self.files["bam"]),
            "nucBam": self.labels.get("nuc") if self.files.get("nuc") else ("footprint tags in BAM" if self.nuc_in_bam else None),
            "paths": {k: self.labels.get(k) for k in ("bam", "nuc", "fasta", "gff")} | {"nucBam": self.labels.get("nuc")},
            "hasSeq": self.fasta is not None,
            "hasGenes": bool(self.genes),
            "mod": self.mod,
            "mods": self.mods,
            "warnings": self.warnings,
        }

    def region(self, q):
        """Same parameters and checks as server.py's /api/region (q: query-string dict)."""
        self.warnings = []
        self.timing = {}
        chrom = q["chrom"]
        start = max(0, int(q["start"]))
        end = int(q["end"])
        clen = {c["name"]: c["length"] for c in self.contigs}.get(chrom)
        if clen is None:
            return {"error": f"unknown contig {chrom}"}
        end = min(end, clen)
        if end - start > MAX_WINDOW:
            return {"error": f"window too large (max {MAX_WINDOW:,} bp)"}
        if end <= start:
            return {"error": "empty window"}
        n = int(q.get("n", 500))
        thr = int(q.get("thr", 230))
        span = q.get("span", "0") == "1"
        seed = q.get("seed", "0")
        nmin = int(q.get("nmin") or 0)
        nmax = int(q.get("nmax") or 0)
        strand = q.get("strand", "all")
        fmin = float(q.get("fmin") or 0) / 100
        fmax = float(q.get("fmax") or 0) / 100
        bw = max(1, min(5000, int(q.get("bw") or 300)))
        sel = self.sel(q.get("mod") or None)
        try:
            return self._region(chrom, start, end, n, thr, span, seed, nmin, nmax, strand, fmin, fmax, bw, sel)
        except ValueError as e:
            return {"error": str(e)}

    def _region(self, chrom, start, end, n, thr, span, seed, nmin, nmax, strand, fmin, fmax, bw, sel):
        region = (chrom, start, end)
        lst = self.list_reads(chrom, start, end)
        self.voff.update(zip(lst["ids"], lst.get("voff", [])))
        cands = []
        for rid, rev, s, e in zip(lst["ids"], lst["reverse"], lst["start"], lst["end"]):
            if span and (s > start or e < end):
                continue
            if (strand == "+" and rev) or (strand == "-" and not rev):
                continue
            cands.append((rid, rid))
        parsed, total, labelling, seen, filtering = core.select_reads(
            cands, lambda ids: self.parse_batch(ids, region, sel), n, thr, seed, fmin, fmax)
        nucs = self.footprints(parsed, region)
        t0 = time.perf_counter()
        out = core.region_payload(parsed, nucs, chrom, start, end, thr, total, labelling, seen, filtering,
                                  nmin, nmax, bw, sel, nuc_loaded=self.nuc_bam is not None or self.nuc_bed is not None or self.nuc_in_bam)
        self._tick("py_payload", t0)
        if self.fasta is not None and end - start <= 20_000 and chrom in self.fasta.references:
            out["seq"] = self.fasta.fetch(chrom, start, end).upper()
        out["genes"] = [g for g in self.genes if g["chrom"] == chrom and g["end"] > start and g["start"] < end]
        if self.warnings:
            out["warnings"] = self.warnings
        return out

__build__ = "e22dd3c6e232"
