"""FASTQ reading, structural validation, read statistics, header inspection and pairing checks.

Design rules (data integrity first):
  * Sequence and quality strings are never modified here.
  * Pair identity is checked on the *base ID*: the first whitespace-delimited token of the header
    with a trailing '/1' or '/2' removed (and only that; '.1' in 'SRR123.1' is the spot number).
  * Header normalisation is a separate, opt-in function that refuses to write a pair whose base IDs
    differ.
"""

from __future__ import annotations

import gzip
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path


class FastqFormatError(Exception):
    pass


SEQ_ALLOWED = b"ACGTNRYKMSWBDHVUacgtnrykmswbdhvu."
Q_ALLOWED = bytes(range(33, 127))
_Q_LOW_20 = bytes(range(33, 33 + 20))   # Phred+33 chars with Q < 20
_Q_LOW_30 = bytes(range(33, 33 + 30))   # Phred+33 chars with Q < 30
CASAVA_COMMENT_RE = re.compile(rb"^([12]):[YN]:\d+")


# --------------------------------------------------------------------------------------
# Reading (gzip via pigz when available, with exit-code checking => truncation is detected)
# --------------------------------------------------------------------------------------
class FastqReader:
    def __init__(self, path: Path, pigz: str | None = None):
        self.path = Path(path)
        self.pigz = pigz
        self.proc = None
        self._errf = None
        if self.path.suffix == ".gz":
            if pigz:
                self._errf = tempfile.TemporaryFile()
                self.proc = subprocess.Popen([pigz, "-dc", str(self.path)], stdout=subprocess.PIPE,
                                             stderr=self._errf, bufsize=1024 * 1024)
                self.fh = self.proc.stdout
            else:
                self.fh = gzip.open(self.path, "rb")
        else:
            self.fh = open(self.path, "rb", buffering=1024 * 1024)

    def close(self, check: bool = True) -> None:
        try:
            if self.proc:
                # drain to let the decompressor finish (only reached at EOF or on early abort)
                self.fh.close()
                rc = self.proc.wait()
                if check and rc != 0:
                    self._errf.seek(0)
                    msg = self._errf.read().decode("utf-8", "replace").strip()
                    raise FastqFormatError(f"Decompression failed for {self.path} (exit {rc}): {msg}")
            else:
                self.fh.close()
        except (OSError, EOFError, gzip.BadGzipFile) as exc:
            if check:
                raise FastqFormatError(f"Decompression failed for {self.path}: {exc}") from exc
        finally:
            if self._errf:
                self._errf.close()

    def records(self):
        """Yield (header, seq, plus, qual) as bytes without line endings, validating structure."""
        fh = self.fh
        n = 0
        try:
            while True:
                h = fh.readline()
                if not h:
                    return
                s = fh.readline()
                p = fh.readline()
                q = fh.readline()
                n += 1
                if not q:
                    raise FastqFormatError(f"{self.path}: truncated record #{n} (file ends mid-record)")
                h, s, p, q = h.rstrip(b"\r\n"), s.rstrip(b"\r\n"), p.rstrip(b"\r\n"), q.rstrip(b"\r\n")
                if not h.startswith(b"@") or len(h) < 2:
                    raise FastqFormatError(f"{self.path}: record #{n} header does not start with '@': {h[:80]!r}")
                if not p.startswith(b"+"):
                    raise FastqFormatError(f"{self.path}: record #{n} separator line does not start with '+'")
                if len(s) != len(q):
                    raise FastqFormatError(f"{self.path}: record #{n} ({h[:60]!r}) sequence length {len(s)} "
                                           f"!= quality length {len(q)}")
                yield h, s, p, q
        except (OSError, EOFError, gzip.BadGzipFile) as exc:
            raise FastqFormatError(f"{self.path}: read error at record #{n}: {exc}") from exc


# --------------------------------------------------------------------------------------
# Header helpers
# --------------------------------------------------------------------------------------
def first_token(header: bytes) -> bytes:
    return header[1:].split(None, 1)[0] if len(header) > 1 else b""


def base_id(header: bytes) -> bytes:
    tok = first_token(header)
    if tok.endswith(b"/1") or tok.endswith(b"/2"):
        return tok[:-2]
    return tok


def mate_tag(header: bytes) -> str:
    """Return '1'/'2' if the header carries an explicit mate tag (/1,/2 or Casava 'N:Y/N:..'), else ''."""
    tok = first_token(header)
    if tok.endswith(b"/1"):
        return "1"
    if tok.endswith(b"/2"):
        return "2"
    parts = header[1:].split(None, 1)
    if len(parts) == 2:
        m = CASAVA_COMMENT_RE.match(parts[1])
        if m:
            return m.group(1).decode()
    return ""


def header_style(header: bytes) -> str:
    tok = first_token(header)
    parts = header[1:].split(None, 1)
    comment = parts[1] if len(parts) == 2 else b""
    if tok.endswith(b"/1") or tok.endswith(b"/2"):
        return "slash_mate_suffix"
    if CASAVA_COMMENT_RE.match(comment):
        return "casava_1.8"
    if re.match(rb"^[SED]RR\d+\.\d+$", tok):
        return "sra_fasterq_dump"
    return "other"


# --------------------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------------------
@dataclass
class FastqStats:
    path: str = ""
    reads: int = 0
    bases: int = 0
    q20_bases: int = 0
    q30_bases: int = 0
    gc_bases: int = 0
    min_len: int = 0
    max_len: int = 0
    length_counts: Counter = field(default_factory=Counter)
    header_style: str = ""
    first_header: str = ""
    invalid_seq_records: int = 0
    invalid_qual_records: int = 0
    empty_reads: int = 0
    median_override: float | None = None
    n50: int = 0

    def add(self, s: bytes, q: bytes) -> None:
        L = len(s)
        self.reads += 1
        self.bases += L
        self.length_counts[L] += 1
        if L == 0:
            self.empty_reads += 1
        self.q20_bases += len(q.translate(None, _Q_LOW_20))
        self.q30_bases += len(q.translate(None, _Q_LOW_30))
        self.gc_bases += s.count(b"G") + s.count(b"C") + s.count(b"g") + s.count(b"c")
        if s.translate(None, SEQ_ALLOWED):
            self.invalid_seq_records += 1
        if q.translate(None, Q_ALLOWED):
            self.invalid_qual_records += 1

    def finalize(self) -> None:
        if self.length_counts:
            self.min_len = min(self.length_counts)
            self.max_len = max(self.length_counts)
            half, cum = self.bases / 2, 0
            for L in sorted(self.length_counts, reverse=True):
                cum += L * self.length_counts[L]
                if cum >= half:
                    self.n50 = L
                    break

    @property
    def mean_len(self) -> float:
        return self.bases / self.reads if self.reads else 0.0

    def median_len(self) -> float:
        if self.median_override is not None:
            return self.median_override
        if not self.reads:
            return 0.0
        half, cum = self.reads / 2, 0
        for L in sorted(self.length_counts):
            cum += self.length_counts[L]
            if cum >= half:
                return float(L)
        return float(self.max_len)

    def pct(self, x: int) -> float:
        return round(100.0 * x / self.bases, 2) if self.bases else 0.0

    def summary(self) -> dict:
        return {"reads": self.reads, "bases": self.bases, "min_len": self.min_len,
                "mean_len": round(self.mean_len, 2), "median_len": self.median_len(),
                "max_len": self.max_len, "n50": self.n50, "pct_q20": self.pct(self.q20_bases),
                "pct_q30": self.pct(self.q30_bases), "pct_gc": self.pct(self.gc_bases),
                "header_style": self.header_style, "first_header": self.first_header,
                "invalid_seq_records": self.invalid_seq_records,
                "invalid_qual_records": self.invalid_qual_records, "empty_reads": self.empty_reads}

    def to_json(self) -> dict:
        d = self.summary()
        d["path"] = self.path
        d["length_counts"] = {str(k): v for k, v in sorted(self.length_counts.items())}
        return d


@dataclass
class ScanResult:
    stats: list            # list[FastqStats], one per file
    errors: list           # critical problems
    warnings: list
    pairs_checked: int = 0
    pair_mismatches: int = 0
    mismatch_examples: list = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors


def _structure_issues(st: FastqStats) -> tuple[list, list]:
    errors, warns = [], []
    if st.reads == 0:
        errors.append(f"{st.path}: contains no reads")
    if st.invalid_seq_records:
        errors.append(f"{st.path}: {st.invalid_seq_records} records with non-IUPAC sequence characters")
    if st.invalid_qual_records:
        errors.append(f"{st.path}: {st.invalid_qual_records} records with quality characters outside Phred+33 range")
    if st.empty_reads:
        warns.append(f"{st.path}: {st.empty_reads} zero-length reads")
    return errors, warns


def scan_single(path: Path, pigz: str | None = None) -> ScanResult:
    st = FastqStats(path=str(path))
    errors, warns = [], []
    rd = FastqReader(path, pigz)
    try:
        for h, s, _p, q in rd.records():
            if st.reads == 0:
                st.header_style = header_style(h)
                st.first_header = h.decode("utf-8", "replace")
            if not first_token(h):
                raise FastqFormatError(f"{path}: record #{st.reads + 1} has an empty read identifier")
            st.add(s, q)
        rd.close(check=True)
    except FastqFormatError as exc:
        rd.close(check=False)
        errors.append(str(exc))
    st.finalize()
    e, w = _structure_issues(st)
    return ScanResult([st], errors + e, warns + w)


def scan_pair(r1: Path, r2: Path, pigz: str | None = None, check_n: int | None = None) -> ScanResult:
    """Read R1 and R2 in lock-step: per-file stats + equal counts + identical base IDs + mate tags."""
    s1, s2 = FastqStats(path=str(r1)), FastqStats(path=str(r2))
    errors, warns, examples = [], [], []
    mismatches = 0
    swapped_tags = 0
    checked = 0
    rd1, rd2 = FastqReader(r1, pigz), FastqReader(r2, pigz)
    it1, it2 = rd1.records(), rd2.records()
    try:
        while True:
            a = next(it1, None)
            b = next(it2, None)
            if a is None and b is None:
                break
            if a is None or b is None:
                # count the remainder of the longer file so the report is exact
                longer, st = (it2, s2) if a is None else (it1, s1)
                rec = b if a is None else a
                st.add(rec[1], rec[3])
                for _h, s, _p, q in longer:
                    st.add(s, q)
                errors.append(f"R1/R2 read counts differ: R1={s1.reads:,} R2={s2.reads:,}")
                break
            h1, h2 = a[0], b[0]
            if s1.reads == 0:
                s1.header_style, s2.header_style = header_style(h1), header_style(h2)
                s1.first_header = h1.decode("utf-8", "replace")
                s2.first_header = h2.decode("utf-8", "replace")
            s1.add(a[1], a[3])
            s2.add(b[1], b[3])
            if check_n is None or checked < check_n:
                checked += 1
                b1, b2 = base_id(h1), base_id(h2)
                if not b1 or not b2:
                    raise FastqFormatError(f"empty read identifier at pair #{s1.reads}")
                if b1 != b2:
                    mismatches += 1
                    if len(examples) < 5:
                        examples.append(f"pair #{s1.reads}: {h1.decode(errors='replace')} | {h2.decode(errors='replace')}")
                t1, t2 = mate_tag(h1), mate_tag(h2)
                if (t1 and t1 != "1") or (t2 and t2 != "2"):
                    swapped_tags += 1
        rd1.close(check=True)
        rd2.close(check=True)
    except FastqFormatError as exc:
        rd1.close(check=False)
        rd2.close(check=False)
        errors.append(str(exc))
    for st in (s1, s2):
        st.finalize()
        e, w = _structure_issues(st)
        errors += e
        warns += w
    if mismatches:
        errors.append(f"{mismatches:,} of {checked:,} checked pairs have different R1/R2 read IDs "
                      f"(first: {examples[0] if examples else ''})")
    if swapped_tags:
        errors.append(f"{swapped_tags:,} pairs carry mate tags inconsistent with R1=1/R2=2")
    if check_n is not None and checked < s1.reads:
        warns.append(f"Pairing IDs checked for the first {checked:,} of {s1.reads:,} pairs (validation.pairing_check=sample)")
    return ScanResult([s1, s2], errors, warns, checked, mismatches, examples)


# --------------------------------------------------------------------------------------
# Trinity compatibility
# --------------------------------------------------------------------------------------
def trinity_header_assessment(scan: ScanResult, paired: bool) -> tuple[list, list]:
    """Critical issues and notes about whether these files can be given to Trinity --left/--right."""
    issues, notes = [], []
    if not scan.ok:
        issues.append("FASTQ validation failed; not Trinity-compatible until fixed")
    if paired:
        st1, st2 = scan.stats
        if st1.reads != st2.reads:
            issues.append("unequal R1/R2 read counts")
        if scan.pair_mismatches:
            issues.append("R1/R2 read identifiers do not correspond")
        notes.append(f"header style R1={st1.header_style} R2={st2.header_style}; "
                     f"example R1 '{st1.first_header[:70]}' / R2 '{st2.first_header[:70]}'")
        if st1.header_style == "sra_fasterq_dump" and st2.header_style == "sra_fasterq_dump":
            notes.append("fasterq-dump style: identical IDs in R1/R2 without /1,/2; pairs are matched by "
                         "file order (Trinity >= 2.x appends /1,/2 itself when converting reads)")
    else:
        notes.append(f"header style {scan.stats[0].header_style}")
    return issues, notes


# --------------------------------------------------------------------------------------
# Optional header normalisation (validated)
# --------------------------------------------------------------------------------------
class _GzWriter:
    def __init__(self, path: Path, pigz: str | None, threads: int = 2, level: int = 6):
        self.path = Path(path)
        self._out = None
        if pigz:
            self._out = open(self.path, "wb")
            self.proc = subprocess.Popen([pigz, "-p", str(max(1, threads)), f"-{level}", "-c"],
                                         stdin=subprocess.PIPE, stdout=self._out)
            self.fh = self.proc.stdin
        else:
            self.proc = None
            self.fh = gzip.open(self.path, "wb", compresslevel=level)

    def write(self, b: bytes) -> None:
        self.fh.write(b)

    def close(self) -> None:
        self.fh.close()
        if self.proc:
            rc = self.proc.wait()
            self._out.close()
            if rc != 0:
                raise FastqFormatError(f"compression failed for {self.path} (exit {rc})")


def normalize_pair_headers(r1: Path, r2: Path, out1: Path, out2: Path, pigz: str | None,
                           keep_comment: bool = False, threads: int = 2) -> int:
    """Write copies whose IDs are '<baseID>/1' and '<baseID>/2'. Sequence/quality are copied verbatim.

    Aborts (and removes partial output) if any pair's base IDs differ or the counts differ.
    Returns the number of pairs written.
    """
    tmp1, tmp2 = Path(str(out1) + ".partial"), Path(str(out2) + ".partial")
    w1, w2 = _GzWriter(tmp1, pigz, threads), _GzWriter(tmp2, pigz, threads)
    rd1, rd2 = FastqReader(r1, pigz), FastqReader(r2, pigz)
    n = 0
    try:
        it1, it2 = rd1.records(), rd2.records()
        while True:
            a, b = next(it1, None), next(it2, None)
            if a is None and b is None:
                break
            if a is None or b is None:
                raise FastqFormatError("R1/R2 read counts differ during header normalisation")
            b1, b2 = base_id(a[0]), base_id(b[0])
            if b1 != b2:
                raise FastqFormatError(f"pair #{n + 1}: read IDs differ ({b1!r} vs {b2!r}); refusing to rewrite")
            n += 1
            for w, rec, mate in ((w1, a, b"/1"), (w2, b, b"/2")):
                parts = rec[0][1:].split(None, 1)
                hdr = b"@" + b1 + mate
                if keep_comment and len(parts) == 2:
                    hdr += b" " + parts[1]
                w.write(hdr + b"\n" + rec[1] + b"\n+\n" + rec[3] + b"\n")
        rd1.close(check=True)
        rd2.close(check=True)
        w1.close()
        w2.close()
    except Exception:
        for r in (rd1, rd2):
            r.close(check=False)
        for w in (w1, w2):
            try:
                w.close()
            except Exception:  # noqa: BLE001
                pass
        for t in (tmp1, tmp2):
            t.unlink(missing_ok=True)
        raise
    os.replace(tmp1, out1)
    os.replace(tmp2, out2)
    return n


def compress_fastq(src: Path, dst: Path, pigz: str | None, threads: int, level: int, logger,
                   log_prefix: Path) -> None:
    """Compress ``src`` -> ``dst`` (via .partial + integrity test), keeping ``src`` until verified."""
    from .utils import run_cmd, PipelineError
    partial = Path(str(dst) + ".partial")
    if pigz:
        run_cmd([pigz, "-p", max(1, threads), f"-{level}", "-c", src], logger,
                log_prefix=log_prefix, stdout_file=partial)
        run_cmd([pigz, "-t", partial], logger, log_prefix=Path(str(log_prefix) + ".test"))
    else:
        with open(src, "rb") as fi, gzip.open(partial, "wb", compresslevel=level) as fo:
            shutil.copyfileobj(fi, fo, 4 * 1024 * 1024)
        with gzip.open(partial, "rb") as fh:
            while fh.read(4 * 1024 * 1024):
                pass
    if partial.stat().st_size == 0:
        raise PipelineError(f"Compressed file {partial} is empty")
    os.replace(partial, dst)


def gzip_test(path: Path, pigz: str | None, gzip_bin: str | None, logger, log_prefix: Path) -> bool:
    from .utils import run_cmd
    tool = pigz or gzip_bin
    if tool:
        return run_cmd([tool, "-t", path], logger, log_prefix=log_prefix, check=False).ok
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(4 * 1024 * 1024):
                pass
        return True
    except (OSError, EOFError):
        return False


# --------------------------------------------------------------------------------------
# Fast engine: seqkit stats (+ Python pairing check on the first N pairs)
# --------------------------------------------------------------------------------------
def _seqkit_stats(files: list, seqkit: str, threads: int) -> dict:
    import csv
    import io
    p = subprocess.run([seqkit, "stats", "-a", "-T", "-j", str(max(1, threads)), *map(str, files)],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    if p.returncode != 0:
        raise FastqFormatError(f"seqkit stats failed (exit {p.returncode}): "
                               f"{p.stderr.decode('utf-8', 'replace').strip()[-500:]}")
    rows = list(csv.DictReader(io.StringIO(p.stdout.decode()), delimiter="\t"))
    return {r["file"]: r for r in rows}


def _stats_from_seqkit(path: Path, row: dict) -> FastqStats:
    st = FastqStats(path=str(path))
    st.reads = int(float(row.get("num_seqs", 0)))
    st.bases = int(float(row.get("sum_len", 0)))
    st.min_len = int(float(row.get("min_len", 0)))
    st.max_len = int(float(row.get("max_len", 0)))
    q20 = float(row.get("Q20(%)", 0) or 0)
    q30 = float(row.get("Q30(%)", 0) or 0)
    gc = float(row.get("GC(%)", 0) or 0)
    st.q20_bases = int(round(st.bases * q20 / 100))
    st.q30_bases = int(round(st.bases * q30 / 100))
    st.gc_bases = int(round(st.bases * gc / 100))
    st.median_override = float(row.get("Q2", 0) or 0)
    st.n50 = int(float(row.get("N50", 0) or 0))
    return st


def _first_records(path: Path, n: int, pigz: str | None):
    rd = FastqReader(path, pigz)
    out = []
    try:
        for i, rec in enumerate(rd.records()):
            if i >= n:
                break
            out.append(rec)
    finally:
        rd.close(check=False)
    return out


def seqkit_scan(files: list, seqkit: str, threads: int, pigz: str | None, check_n: int) -> ScanResult:
    """Counts/bases/Q20/Q30/GC from seqkit (which also rejects malformed FASTQ and broken gzip),
    plus header style and (for pairs) base-ID agreement of the first ``check_n`` records."""
    errors, warns, examples = [], [], []
    try:
        rows = _seqkit_stats(files, seqkit, threads)
    except FastqFormatError as exc:
        return ScanResult([FastqStats(path=str(f)) for f in files], [str(exc)], [])
    stats = [_stats_from_seqkit(Path(f), rows.get(str(f), {})) for f in files]
    heads = []
    for f, st in zip(files, stats):
        try:
            recs = _first_records(Path(f), check_n if len(files) == 2 else 1, pigz)
        except FastqFormatError as exc:
            errors.append(str(exc))
            recs = []
        heads.append(recs)
        if recs:
            st.header_style = header_style(recs[0][0])
            st.first_header = recs[0][0].decode("utf-8", "replace")
    for st in stats:
        if st.reads == 0:
            errors.append(f"{st.path}: contains no reads")
    mism, checked = 0, 0
    if len(files) == 2:
        if stats[0].reads != stats[1].reads:
            errors.append(f"R1/R2 read counts differ: R1={stats[0].reads:,} R2={stats[1].reads:,}")
        for a, b in zip(heads[0], heads[1]):
            checked += 1
            if base_id(a[0]) != base_id(b[0]):
                mism += 1
                if len(examples) < 5:
                    examples.append(f"pair #{checked}: {a[0].decode(errors='replace')} | {b[0].decode(errors='replace')}")
            t1, t2 = mate_tag(a[0]), mate_tag(b[0])
            if (t1 and t1 != "1") or (t2 and t2 != "2"):
                errors.append(f"pair #{checked}: mate tags inconsistent with R1=1/R2=2")
                break
        if mism:
            errors.append(f"{mism:,} of {checked:,} checked pairs have different R1/R2 read IDs "
                          f"(first: {examples[0]})")
        if checked < stats[0].reads:
            warns.append(f"Pairing IDs checked for the first {checked:,} of {stats[0].reads:,} pairs "
                         f"(validation.engine=seqkit); counts compared for all")
    return ScanResult(stats, errors, warns, checked, mism, examples)
