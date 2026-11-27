"""Analysis core of the Fiber Browser: everything after the BAM has been read.

No pysam, no file access: functions here take plain per-read arrays and return what the web UI
draws. The local server (server.py) feeds it from pysam + nanalogue; the browser build feeds it
from a WebAssembly nanalogue/seqlib reader through Pyodide. Keep it NumPy (+ SciPy for clustering).

A read handed to the core ("raw read") is a dict:
    id        str
    reverse   bool
    start,end int, reference span (0-based, half-open)
    seq       bytes, query sequence in BAM SEQ orientation
    cigar     (ops int array, lens int array), BAM CIGAR op codes
    has_mm    bool, read carries an MM tag at all
    mods      (ref_pos int array, prob uint8 array), every modification call of the displayed
              modification (m6A or BrdU) on aligned bases, ML 0..255, in any order. Uncalled
              positions follow the MM tag: '.' (implicit) -> present with prob 0, '?' -> absent.
"""
import hashlib

import numpy as np

MIN_PROB = 128      # ML >= 128 (p >= 0.5) is sent to the client; the slider filters above this
MAX_BRDU_WINDOWS = 1_500_000   # EXPERIMENTAL BrdU: cap on windows per response

M6A_CODES = ("a", "Y")
BRDU_CODES = ("T", "B", "472552")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "N": "N"}
# display names of MM modification codes (SAM spec + ChEBI ids); anything else shows as "<base>+<code>"
MOD_NAMES = {
    "A": {"a": "m6A", "Y": "m6A", "17596": "inosine", "69426": "2'-O-methyl-A", "A": "modified A"},
    "C": {"m": "5mC", "h": "5hmC", "f": "5fC", "c": "5caC", "21839": "4mC", "19228": "2'-O-methyl-C", "C": "modified C"},
    "G": {"o": "8oxoG", "19229": "2'-O-methyl-G", "G": "modified G"},
    "T": {"g": "5hmU", "e": "5fU", "b": "5caU", "B": "BrdU", "472552": "BrdU", "T": "BrdU", "17802": "pseudouridine"},
    "U": {"17802": "pseudouridine", "19227": "2'-O-methyl-U", "U": "modified U"},
    "N": {"n": "xanthosine", "N": "modified base"},
}


def read_hash(name):
    return int.from_bytes(hashlib.md5(name.encode()).digest()[:8], "little")


# ---------------------------------------------------------------------- which modification
def mm_channels(tags):
    """MM tags (or their group heads, "C+m?;C+h?") -> [(base, strand, code)] by first appearance, with counts."""
    seen = {}
    for tag in tags:
        for part in str(tag).split(";"):
            head = part.split(",")[0].strip()
            if len(head) < 3 or head[1] not in "+-":
                continue
            base, strand, rest = head[0].upper(), head[1], head[2:].rstrip("?.")
            if not rest:
                continue
            for code in ([rest] if rest.isdigit() else list(rest)):
                seen[(base, strand, code)] = seen.get((base, strand, code), 0) + 1
    return seen


def mod_name(base, code):
    return MOD_NAMES.get(base, {}).get(code, f"{base}+{code}")


def _option(chans):
    base, strand = chans[0][0], chans[0][1]
    codes = [c for _, _, c in chans]
    brdu = base == "T" and all(c in BRDU_CODES for c in codes)
    names = [mod_name(base, c) for c in codes]
    return {"id": ",".join(f"{base}{strand}{c}" for c in codes), "name": " + ".join(names),
            "tags": ", ".join(f"{base}{strand}{c}" for c in codes),
            "base": base, "strand": strand, "codes": codes, "kind": "brdu" if brdu else "m6a"}


def _rank(ch):
    base, _strand, code = ch
    if base == "A" and code in M6A_CODES:
        return 0
    if base == "T" and code in BRDU_CODES:
        return 1
    return {"m": 2, "h": 3}.get(code, 4) if base == "C" else 5


def mod_options(tags):
    """Modifications a viewer can show for these MM tags: one option per modification found, then one
    combined option (probabilities added) per base and strand that carries several, e.g. 5mC + 5hmC.
    The first option is the default (6mA if present, else BrdU, else 5mC, ...). Never empty."""
    found = mm_channels(tags)
    chans = sorted(found, key=lambda ch: (_rank(ch), -found[ch]))
    opts = [_option([ch]) for ch in chans]
    groups = {}
    for ch in chans:
        groups.setdefault(ch[:2], []).append(ch)
    opts += [_option(g) for g in groups.values() if len(g) > 1]
    return opts or [_option([("A", "+", "a")])]


def mod_from_mm(tags):
    """Kind of the default modification: 'brdu' (thymidine analogue, windowed view) or 'm6a' (dot view)."""
    return mod_options(tags)[0]["kind"]


def as_sel(mod):
    """A modification option (dict from mod_options) or the legacy names 'm6a' / 'brdu'."""
    if isinstance(mod, dict):
        return mod
    if mod == "brdu":
        return _option([("T", "+", "B")]) | {"codes": list(BRDU_CODES)}
    return _option([("A", "+", "a")]) | {"codes": list(M6A_CODES)}


def min_prob_for(sel):
    """Lowest ML a reader must hand over: everything for BrdU windows and for summed (combined) options."""
    return 0 if sel["kind"] == "brdu" or len(sel["codes"]) > 1 else MIN_PROB


def merge_calls(ref, prob):
    """Add up the probabilities of several modifications called at the same position (capped at 255)."""
    ref = np.asarray(ref, dtype=np.int64)
    if len(ref) == 0:
        return ref, np.asarray(prob, dtype=np.int64)
    u, inv = np.unique(ref, return_inverse=True)
    tot = np.bincount(inv.ravel(), weights=np.asarray(prob, dtype=np.float64), minlength=len(u))
    return u, np.minimum(tot, 255).astype(np.int64)


# ---------------------------------------------------------------------- per read
def q2r(cigar, ref_start, qlen):
    """Query position -> reference position (-1 where unaligned), vectorised over CIGAR blocks."""
    ops, lens = (np.asarray(x, dtype=np.int64) for x in cigar)
    out = np.full(qlen, -1, dtype=np.int64)
    if len(ops) == 0:
        return out
    q_adv = np.where(np.isin(ops, (0, 1, 4, 7, 8)), lens, 0)    # M I S = X
    r_adv = np.where(np.isin(ops, (0, 2, 3, 7, 8)), lens, 0)    # M D N = X
    q0 = np.cumsum(q_adv) - q_adv
    r0 = ref_start + np.cumsum(r_adv) - r_adv
    m = np.isin(ops, (0, 7, 8)) & (lens > 0)
    if not m.any():
        return out
    L = lens[m].astype(np.intp)     # repeat counts must be the platform index type (int32 in Pyodide)
    within = np.arange(L.sum()) - np.repeat(np.cumsum(L) - L, L)
    out[np.repeat(q0[m], L) + within] = np.repeat(r0[m], L) + within
    return out


def parse_read(raw, mod):
    """Raw read -> parsed read (sites, calls >= MIN_PROB and, for BrdU, every called thymidine).

    `mod` is a modification option (mod_options) or 'm6a' / 'brdu'. Sites are the modified base on the
    strand the MM tag names (+: the sequenced strand, -: its complement), in SEQ orientation."""
    sel = as_sel(mod)
    brdu = sel["kind"] == "brdu"
    rev = raw["reverse"]
    seq = np.frombuffer(raw["seq"], dtype="S1")
    qr = q2r(raw["cigar"], raw["start"], len(seq))
    b = sel["base"] if sel["base"] in COMP else "A"
    other = (sel["strand"] == "-") != rev       # SEQ shows the complement of the modified base
    base = (COMP[b] if other else b).encode()
    site_q = np.nonzero(seq == base)[0] if b != "N" else np.arange(len(seq))
    site_r = qr[site_q]
    site_r = np.sort(site_r[site_r >= 0]).astype(np.int32)

    ref, prob = raw["mods"]
    ref = np.asarray(ref, dtype=np.int64)
    prob = np.asarray(prob, dtype=np.int64)
    ok = ref >= 0
    ref, prob = ref[ok], prob[ok]
    if len(sel["codes"]) > 1 and not brdu:     # combined option: add the probabilities per position
        ref, prob = merge_calls(ref, prob)
    order = np.argsort(ref, kind="stable")
    ref, prob = ref[order], prob[order]
    keep = prob >= MIN_PROB
    parsed = {
        "id": raw["id"],
        "strand": "-" if rev else "+",
        "start": int(raw["start"]),
        "end": int(raw["end"]),
        "sites": site_r,
        "calls": ref[keep].astype(np.int32),
        "probs": prob[keep].astype(np.uint8),
    }
    if brdu:
        # EXPERIMENTAL BrdU: called thymidines in molecule (5'->3' of the sequenced strand) order.
        # A read without any MM tag counts every thymidine as unlabelled, as before.
        if raw.get("has_mm", True):
            tr, tp = ref, prob
        else:
            tr, tp = site_r.astype(np.int64), np.zeros(len(site_r), np.int64)
        if rev:
            tr, tp = tr[::-1], tp[::-1]
        parsed["t_ref"] = tr.astype(np.int32)
        parsed["t_prob"] = tp.astype(np.uint8)
        parsed["t_win"] = {}
    return parsed


def parse_nuc(raw):
    """fibertools ns/nl (nucleosomes) and as/al (MSPs) -> reference intervals.

    `raw` needs reverse, start, cigar, qlen and optional ns/nl/as/al integer lists. Each feature becomes
    (first aligned reference position, last aligned reference position + 1) of its query interval.
    """
    qr = q2r(raw["cigar"], raw["start"], raw["qlen"])
    L = raw["qlen"]
    idx = np.arange(L)
    valid = qr >= 0
    # nearest aligned query position at or after / at or before each position
    nxt = np.minimum.accumulate(np.where(valid, idx, L)[::-1])[::-1] if L else idx
    prv = np.maximum.accumulate(np.where(valid, idx, -1)) if L else idx

    def intervals(stag, ltag):
        if raw.get(stag) is None or not len(raw[stag]):
            return []
        s = np.asarray(raw[stag], dtype=np.int64)
        l = np.asarray(raw[ltag], dtype=np.int64)
        if raw["reverse"]:      # fibertools stores reverse-read features in original molecule orientation
            s = L - s - l
        a = np.clip(s, 0, L)
        b = np.clip(s + l, 0, L)
        ok = b > a
        a, b = a[ok], b[ok]
        j1 = nxt[a]
        j2 = prv[b - 1]
        ok = (j1 < L) & (j1 <= b - 1) & (j2 >= a)
        return list(zip(qr[j1[ok]].tolist(), (qr[j2[ok]] + 1).tolist()))

    return {"nucs": intervals("ns", "nl"), "msps": intervals("as", "al")}


def brdu_windows(p, bw):
    """EXPERIMENTAL BrdU: consecutive windows of `bw` called thymidines along the molecule.

    Returns numpy arrays (ref_start, ref_end, mean_p_x1000, n_T); a trailing remainder < bw/2 joins the
    last window. bw = 1 gives single thymidines (base resolution).
    """
    if bw in p["t_win"]:
        return p["t_win"][bw]
    tr, tp = p["t_ref"], p["t_prob"].astype(np.int64)
    n = len(tr)
    if bw == 1:
        out = (tr, tr + 1, np.rint(tp / 255 * 1000).astype(np.int32), np.ones(n, np.int32))
    elif n == 0:
        e = np.zeros(0, np.int32)
        out = (e, e, e, e)
    else:
        cuts = np.arange(0, n, bw)
        if len(cuts) > 1 and n - cuts[-1] < bw / 2:
            cuts = cuts[:-1]
        cnt = np.diff(np.append(cuts, n))
        out = (np.minimum.reduceat(tr, cuts), np.maximum.reduceat(tr, cuts) + 1,
               np.rint(np.add.reduceat(tp, cuts) / cnt / 255 * 1000).astype(np.int32), cnt.astype(np.int32))
    if bw > 1:      # single-T windows are just the per-T arrays; no need to keep a copy
        p["t_win"][bw] = out
    return out


def read_labelling(p, thr):
    """Fraction of the read's sites (whole read, own strand) carrying a call with ML >= thr."""
    return float(np.count_nonzero(p["probs"] >= thr)) / max(len(p["sites"]), 1)


# ---------------------------------------------------------------------- read selection
def select_reads(cands, parse_batch, n, thr, seed, fmin=0.0, fmax=0.0, histogram=True):
    """Pick the displayed reads: seeded random order, whole-read labelling filter.

    cands: list of (read name, handle) for the primary reads already passing span/strand filters.
    parse_batch: list of handles -> list of parsed reads (same order); called in chunks so that
    whole-region readers (nanalogue) are asked once per chunk, not once per read.
    Returns (parsed, total, labelling, seen, filtering).
    """
    total = len(cands)
    salt = str(seed)
    cands = sorted(cands, key=lambda c: read_hash(salt + c[0]))
    filtering = fmin > 0 or fmax > 0
    parsed, labelling, seen = [], [], 0
    chunk = max(n, 300) if n > 0 else total
    i, done = 0, False
    while i < total and not done:
        batch = parse_batch([h for _, h in cands[i:i + chunk]])
        for p in batch:
            seen += 1
            f = read_labelling(p, thr)
            labelling.append(f)
            if (not fmin or f >= fmin) and (not fmax or f <= fmax):
                parsed.append(p)
                if 0 < n <= len(parsed):
                    done = True
                    break
        i += chunk
        chunk *= 2
    # without a filter the first n reads are the sample; keep a few more for the histogram only
    if not filtering and histogram and seen < 300:
        for p in parse_batch([h for _, h in cands[seen:300]]):
            labelling.append(read_labelling(p, thr))
    return parsed, total, labelling, seen, filtering


# ---------------------------------------------------------------------- responses
def profile_payload(parsed, nucs, start, end, thr, total, nmin=0, nmax=0, nuc_loaded=False):
    """EXPERIMENTAL (compare view): per-bp sums over the sampled reads."""
    W = end - start
    sites = np.zeros(W, dtype=np.int64)
    calls = np.zeros(W, dtype=np.int64)
    cov = np.zeros(W + 1, dtype=np.int64)
    nuc = np.zeros(W + 1, dtype=np.int64)
    for p in parsed:
        si, se = np.searchsorted(p["sites"], [start, end])
        np.add.at(sites, p["sites"][si:se] - start, 1)
        ci, ce = np.searchsorted(p["calls"], [start, end])
        c = p["calls"][ci:ce][p["probs"][ci:ce] >= thr] - start
        np.add.at(calls, c, 1)
        cov[max(p["start"], start) - start] += 1
        cov[min(p["end"], end) - start] -= 1
        for a, b in nucs.get(p["id"], {}).get("nucs", []):
            if b <= start or a >= end or (nmin and b - a < nmin) or (nmax and b - a > nmax):
                continue
            nuc[max(a, start) - start] += 1
            nuc[min(b, end) - start] -= 1
    return {
        "sites": sites, "calls": calls, "cov": np.cumsum(cov)[:W], "nuc": np.cumsum(nuc)[:W],
        "total": total, "n": len(parsed), "nucLoaded": nuc_loaded,
    }


def region_payload(parsed, nucs, chrom, start, end, thr, total, labelling, seen, filtering,
                   nmin=0, nmax=0, bw=300, mod="m6a", nuc_loaded=False):
    """The /api/region response (without reference sequence and genes, which the caller adds)."""
    msel = as_sel(mod)
    mod = msel["kind"]
    passed_est = total if not filtering else (
        len(parsed) if seen == total else round(len(parsed) / max(seen, 1) * total))
    W = end - start
    reads = []
    site_lists = []
    sites_bp = np.zeros(W, dtype=np.int64)
    sites_plus_bp = np.zeros(W, dtype=np.int64)   # EXPERIMENTAL co-accessibility: A sites of forward reads only
    nwin = 0                                       # EXPERIMENTAL BrdU: windows sent so far
    for p in parsed:
        s = np.searchsorted(p["calls"], start)
        e = np.searchsorted(p["calls"], end)
        si = np.searchsorted(p["sites"], start)
        se = np.searchsorted(p["sites"], end)
        sl = p["sites"][si:se] - start
        site_lists.append(sl)
        np.add.at(sites_bp, sl, 1)
        if p["strand"] == "+":
            np.add.at(sites_plus_bp, sl, 1)
        nd = nucs.get(p["id"], {})
        clip = lambda iv: [[max(a, start) - start, min(b, end) - start] for a, b in iv if b > start and a < end]
        # footprints keep their full extent (may run past the window) so the UI can filter on true size
        near = lambda iv: [[a - start, b - start] for a, b in iv if b > start and a < end]
        reads.append({
            "id": p["id"],
            "strand": p["strand"],
            "start": p["start"],
            "end": p["end"],
            "s": max(p["start"], start) - start,
            "e": min(p["end"], end) - start,
            "c": (p["calls"][s:e] - start).tolist(),
            "p": p["probs"][s:e].tolist(),
            "nsites": int(se - si),
            "nuc": near(nd.get("nucs", [])),
            "msp": clip(nd.get("msps", [])),
            "hasNuc": p["id"] in nucs and not nucs[p["id"]].get("missing"),
            "lab": round(read_labelling(p, thr), 5),
            # EXPERIMENTAL co-accessibility: fraction of the whole read covered by footprints
            "fp": round(sum(b - a for a, b in nd.get("nucs", [])) / max(p["end"] - p["start"], 1), 5),
        })
        if mod == "brdu":   # EXPERIMENTAL BrdU windows overlapping the view (view-relative coords)
            ws, we, wm, wk = brdu_windows(p, bw)
            sel = (we > start) & (ws < end)
            nwin += int(sel.sum())
            if nwin > MAX_BRDU_WINDOWS:
                raise ValueError(f"too many BrdU windows to draw ({bw} T per window over {W:,} bp); "
                                 "zoom in, lower Max reads or use a larger BrdU window")
            reads[-1]["bw"] = np.stack([ws[sel] - start, we[sel] - start, wm[sel], wk[sel]], axis=1).tolist()

    orders = compute_orders(reads, site_lists, W, thr, nmin, nmax)
    return {
        "chrom": chrom, "start": start, "end": end,
        "total": total, "n": len(reads),
        "passed": passed_est, "passedExact": not filtering or seen == total,
        "labelling": [round(x, 5) for x in labelling], "reads": reads, "orders": orders, "sitesBp": sites_bp.tolist(),
        "sitesPlusBp": sites_plus_bp.tolist(),
        "nucLoaded": nuc_loaded,
        "mod": mod, "bwSize": bw,
        "modId": msel["id"], "modName": msel["name"], "modBase": msel["base"],
    }


def compute_orders(reads, site_lists, W, thr, nmin=0, nmax=0):
    n = len(reads)
    if n == 0:
        return {}
    idx = list(range(n))
    orders = {
        "start": sorted(idx, key=lambda i: (reads[i]["start"], reads[i]["end"])),
        "end": sorted(idx, key=lambda i: (reads[i]["end"], reads[i]["start"])),
        "strand": sorted(idx, key=lambda i: (reads[i]["strand"], reads[i]["start"])),
    }
    nb = int(min(200, max(10, W // 20)))
    edges = np.linspace(0, W, nb + 1)
    cov = np.zeros((n, nb))
    m6a = np.zeros((n, nb))
    nucm = np.zeros((n, nb))
    for i, r in enumerate(reads):
        b0 = np.searchsorted(edges, r["s"], side="right") - 1
        b1 = np.searchsorted(edges, r["e"], side="left")
        cov[i, max(b0, 0):b1] = 1
        sites = site_lists[i]
        calls = np.array([c for c, p in zip(r["c"], r["p"]) if p >= thr], dtype=np.int64)
        sc = np.bincount(np.clip(np.searchsorted(edges, sites, side="right") - 1, 0, nb - 1), minlength=nb) if len(sites) else np.zeros(nb)
        cc = np.bincount(np.clip(np.searchsorted(edges, calls, side="right") - 1, 0, nb - 1), minlength=nb) if len(calls) else np.zeros(nb)
        with np.errstate(invalid="ignore", divide="ignore"):
            m6a[i] = np.where(sc > 0, cc / np.maximum(sc, 1), 0)
        for a, b in r["nuc"]:
            if (nmin and b - a < nmin) or (nmax and b - a > nmax):
                continue
            ba = max(int(a * nb / W), 0)
            bb = min(int(np.ceil(b * nb / W)), nb)
            nucm[i, ba:bb] = 1
    frac = np.array([
        (sum(1 for p in r["p"] if p >= thr) / r["nsites"]) if r["nsites"] else 0.0 for r in reads
    ])
    orders["accessibility"] = sorted(idx, key=lambda i: -frac[i])
    orders["cluster"] = cluster(m6a, cov)
    if any(r["nuc"] for r in reads):
        orders["cluster_nuc"] = cluster(nucm, cov)
    return orders


def cluster(mat, cov):
    from scipy.cluster.hierarchy import leaves_list, linkage
    n = mat.shape[0]
    if n < 3:
        return list(range(n))
    X = mat.copy()
    # uncovered bins -> column mean among covered reads, so partial reads still cluster sensibly
    colmean = np.nan_to_num(np.sum(X * cov, 0) / np.maximum(cov.sum(0), 1))
    X = np.where(cov > 0, X, colmean)
    # light smoothing across neighbouring bins
    k = np.array([0.25, 0.5, 0.25])
    X = np.apply_along_axis(lambda row: np.convolve(row, k, mode="same"), 1, X)
    Z = linkage(X, method="ward")
    return leaves_list(Z).tolist()


# ---------------------------------------------------------------------- WebAssembly reader output
# The browser build's Rust reader (wasm/reader) answers `reads` / `nuc` requests with a JSON
# header and a binary blob of arrays; these turn them into the raw dicts used above.
def _blob_arrays(layout, blob):
    return {k: np.frombuffer(blob, dtype=dt, count=n, offset=o) for k, (o, dt, n) in layout.items()}


def _cigar(raw_cigar):
    c = raw_cigar.astype(np.int64)
    return c & 0xF, c >> 4


def raws_from_reader(resp, blob):
    """`reads` response -> list of raw reads (in request order; reads the reader did not find are skipped)."""
    a = _blob_arrays(resp["layout"], blob)
    so, co, mo = a["seq_off"], a["cigar_off"], a["mod_off"]
    out = []
    for i, rid in enumerate(resp["ids"]):
        m = resp["meta"][i]
        if m is None:
            continue
        rev, start, end, has_mm = m
        out.append({
            "id": rid, "reverse": rev, "start": start, "end": end, "has_mm": has_mm,
            "seq": a["seq"][so[i]:so[i + 1]].tobytes(),
            "cigar": _cigar(a["cigar"][co[i]:co[i + 1]]),
            "mods": (a["mod_ref"][mo[i]:mo[i + 1]], a["mod_prob"][mo[i]:mo[i + 1]]),
        })
        if resp.get("fp_has"):     # footprint tags in the same BAM
            fp = {"reverse": rev, "start": start, "qlen": int(so[i + 1] - so[i]), "cigar": out[-1]["cigar"]}
            for k, t in enumerate(("ns", "nl", "as", "al")):
                o = a[t + "_off"]
                fp[t] = a[t][o[i]:o[i + 1]].tolist() if resp["fp_has"][i][k] else None
            out[-1]["fp"] = fp
    return out


def nucs_from_reader(resp, blob):
    """`nuc` response -> {read id: parsed footprints}."""
    a = _blob_arrays(resp["layout"], blob)
    co = a["cigar_off"]
    out = {}
    for i, rid in enumerate(resp["ids"]):
        m = resp["meta"][i]
        if m is None:
            continue
        rev, start, qlen = m
        raw = {"reverse": rev, "start": start, "qlen": qlen, "cigar": _cigar(a["cigar"][co[i]:co[i + 1]])}
        for k, t in enumerate(("ns", "nl", "as", "al")):
            o = a[t + "_off"]
            raw[t] = a[t][o[i]:o[i + 1]].tolist() if resp["has"][i][k] else None
        out[rid] = core_parse_nuc(raw)
    return out


core_parse_nuc = parse_nuc


# ---------------------------------------------------------------------- text inputs (GFF, footprint BED, FASTA)
def load_gff_lines(lines):
    genes = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            if line.startswith("##FASTA"):
                break
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "transcript", "mRNA"):
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        name = attrs.get("gene") or attrs.get("Name") or attrs.get("gene_name") or attrs.get("ID", "")
        genes.append({"chrom": f[0], "start": int(f[3]) - 1, "end": int(f[4]), "strand": f[6], "name": name})
    return genes


def is_bed(path):
    return path.lower().endswith((".bed", ".bed.gz"))


def load_nuc_bed_lines(lines):
    """read ID -> sorted [(start, end)] footprints in reference coordinates."""
    out = {}
    for line in lines:
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        start, name = int(f[1]), f[3]
        iv = out.setdefault(name, [])
        if len(f) >= 12:
            # BED12: each block is a footprint; fibertools adds 0-1 bp placeholder blocks at the read ends
            for size, off in zip(f[10].strip(",").split(","), f[11].strip(",").split(",")):
                if int(size) > 1:
                    iv.append((start + int(off), start + int(off) + int(size)))
        else:
            iv.append((start, int(f[2])))
    for iv in out.values():
        iv.sort()
    return out


class Fasta:
    """Plain (uncompressed) FASTA read through its .fai index; `read(offset, n) -> bytes` does the I/O.

    Without an index, `build_fai` makes one from the whole file (fine for small genomes).
    """

    def __init__(self, fai_text, read):
        self.read = read
        self.index = {}
        for line in fai_text.splitlines():
            f = line.split("\t")
            if len(f) >= 5:
                self.index[f[0]] = tuple(int(x) for x in f[1:5])   # length, offset, line bases, line width
        self.references = list(self.index)

    def fetch(self, chrom, start, end):
        length, off, lb, lw = self.index[chrom]
        start, end = max(0, start), min(end, length)
        if end <= start:
            return ""
        a = off + (start // lb) * lw + start % lb
        b = off + ((end - 1) // lb) * lw + (end - 1) % lb + 1
        return self.read(a, b - a).decode("ascii").replace("\n", "").replace("\r", "")[: end - start]


def build_fai(data):
    """samtools-style .fai text for FASTA bytes (equal-length lines per record)."""
    out, name, length, off, lb, lw = [], None, 0, 0, 0, 0
    pos = 0
    for line in data.split(b"\n"):
        n = len(line) + 1
        if line.startswith(b">"):
            if name is not None:
                out.append(f"{name}\t{length}\t{off}\t{lb}\t{lw}")
            name, length, off, lb, lw = line[1:].split()[0].decode(), 0, pos + n, 0, 0
        elif name is not None and line.strip():
            bases = len(line.rstrip(b"\r"))
            if lb == 0:
                lb, lw = bases, n
            length += bases
        pos += n
    if name is not None:
        out.append(f"{name}\t{length}\t{off}\t{lb}\t{lw}")
    return "\n".join(out) + "\n"

__build__ = "e22dd3c6e232"
