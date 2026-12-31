"""Unit tests for accession handling, FASTQ validation, pairing and header normalisation."""
import gzip
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from sra2trinity.accessions import build_samples, read_accession_file, read_user_metadata, validate_accession  # noqa: E402
from sra2trinity.config import DEFAULTS, deep_merge, validate_config  # noqa: E402
from sra2trinity.fastq import (base_id, header_style, mate_tag, normalize_pair_headers, scan_pair,  # noqa: E402
                               scan_single)
from sra2trinity.trimming import trim_steps  # noqa: E402


def write_fq(path, records, gz=True):
    op = gzip.open if gz else open
    with op(path, "wt") as fh:
        for h, s, q in records:
            fh.write(f"@{h}\n{s}\n+\n{q}\n")


def recs(n, fmt, L=20):
    return [(fmt.format(i=i), "ACGT" * (L // 4), "I" * L) for i in range(1, n + 1)]


# ---------------- accessions ----------------
def test_validate_accession():
    assert validate_accession("SRR1234567")
    assert validate_accession("ERR000123")
    assert validate_accession("DRR123456")
    for bad in ("SRX123456", "SRR12", "srr1234567", "SRR12345a", "GSM123456", ""):
        assert not validate_accession(bad)


def test_build_samples_dedup_invalid_names(tmp_path):
    f = tmp_path / "acc.txt"
    f.write_text("# comment\nSRR1111111\nsrr1111111\nSRR2222222, SRR3333333\nBAD123\n\n")
    accs = read_accession_file(f)
    meta = tmp_path / "m.tsv"
    meta.write_text("sample_name\trun_accession\tlayout\tcondition\n"
                    "Leaf ctrl/1\tSRR1111111\tPAIRED\tctrl\nLeaf_ctrl_1\tSRR2222222\tSE\theat\n")
    plan = build_samples(accs, read_user_metadata(meta))
    assert [s.accession for s in plan.samples] == ["SRR1111111", "SRR2222222", "SRR3333333"]
    assert plan.duplicates == ["SRR1111111"]
    assert plan.invalid == ["BAD123"]
    names = [s.name for s in plan.samples]
    assert names[0] == "Leaf_ctrl_1"
    assert names[1] == "Leaf_ctrl_1_SRR2222222"   # name clash -> renamed, never merged
    assert names[2] == "SRR3333333"
    assert plan.samples[0].expected_layout == "PAIRED"
    assert plan.samples[1].expected_layout == "SINGLE"


def test_metadata_requires_run_column(tmp_path):
    m = tmp_path / "m.tsv"
    m.write_text("sample\ttissue\nA\tleaf\n")
    with pytest.raises(ValueError):
        read_user_metadata(m)


# ---------------- headers ----------------
@pytest.mark.parametrize("hdr,base,tag,style", [
    (b"@SRR123.5 5 length=100", b"SRR123.5", "", "sra_fasterq_dump"),
    (b"@SRR123.5/1", b"SRR123.5", "1", "slash_mate_suffix"),
    (b"@SRR123.5/2 extra", b"SRR123.5", "2", "slash_mate_suffix"),
    (b"@M01:1:FC:1:1101:1000:2000 2:N:0:ACGT", b"M01:1:FC:1:1101:1000:2000", "2", "casava_1.8"),
    (b"@read_7", b"read_7", "", "other"),
])
def test_header_parsing(hdr, base, tag, style):
    assert base_id(hdr) == base
    assert mate_tag(hdr) == tag
    assert header_style(hdr) == style


def test_spot_number_not_stripped():
    # '.1' is the SRA spot number, not a mate suffix
    assert base_id(b"@SRR1.1 1 length=50") != base_id(b"@SRR1.2 2 length=50")


# ---------------- validation ----------------
def test_scan_pair_ok_fasterq_style(tmp_path):
    r = recs(50, "SRR9.{i} {i} length=20")
    write_fq(tmp_path / "a_1.fq.gz", r)
    write_fq(tmp_path / "a_2.fq.gz", r)
    res = scan_pair(tmp_path / "a_1.fq.gz", tmp_path / "a_2.fq.gz")
    assert res.ok, res.errors
    assert res.stats[0].reads == res.stats[1].reads == 50
    assert res.pairs_checked == 50
    assert res.stats[0].pct(res.stats[0].q30_bases) == 100.0


def test_scan_pair_slash_and_casava(tmp_path):
    write_fq(tmp_path / "1.fq.gz", recs(10, "R{i}/1"))
    write_fq(tmp_path / "2.fq.gz", recs(10, "R{i}/2"))
    assert scan_pair(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz").ok
    write_fq(tmp_path / "c1.fq.gz", recs(10, "M:1:F:1:1:{i}:9 1:N:0:AC"))
    write_fq(tmp_path / "c2.fq.gz", recs(10, "M:1:F:1:1:{i}:9 2:N:0:AC"))
    assert scan_pair(tmp_path / "c1.fq.gz", tmp_path / "c2.fq.gz").ok


def test_scan_pair_detects_swapped_mates(tmp_path):
    write_fq(tmp_path / "1.fq.gz", recs(5, "R{i}/2"))
    write_fq(tmp_path / "2.fq.gz", recs(5, "R{i}/1"))
    res = scan_pair(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz")
    assert not res.ok and any("mate tags" in e for e in res.errors)


def test_scan_pair_count_mismatch(tmp_path):
    write_fq(tmp_path / "1.fq.gz", recs(10, "S.{i} {i}"))
    write_fq(tmp_path / "2.fq.gz", recs(9, "S.{i} {i}"))
    res = scan_pair(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz")
    assert not res.ok
    assert res.stats[0].reads == 10 and res.stats[1].reads == 9
    assert any("counts differ" in e for e in res.errors)


def test_scan_pair_order_mismatch(tmp_path):
    r = recs(10, "S.{i} {i}")
    write_fq(tmp_path / "1.fq.gz", r)
    write_fq(tmp_path / "2.fq.gz", r[1:] + r[:1])
    res = scan_pair(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz")
    assert not res.ok and res.pair_mismatches == 10


def test_structure_errors(tmp_path):
    p = tmp_path / "bad.fq"
    p.write_text("@r1\nACGT\n+\nIII\n")
    assert any("quality length" in e for e in scan_single(p).errors)
    p.write_text("r1\nACGT\n+\nIIII\n")
    assert any("does not start with '@'" in e for e in scan_single(p).errors)
    p.write_text("@r1\nACGT\n+\nIIII\n@r2\nACGT\n")
    assert any("truncated" in e for e in scan_single(p).errors)
    p.write_text("@r1\nAC#T\n+\nIIII\n")
    assert any("non-IUPAC" in e for e in scan_single(p).errors)
    p.write_text("")
    assert any("no reads" in e for e in scan_single(p).errors)


def test_truncated_gzip_detected(tmp_path):
    p = tmp_path / "t.fq.gz"
    write_fq(p, recs(2000, "S.{i} {i}", 100))
    data = p.read_bytes()
    p.write_bytes(data[: len(data) // 2])
    assert not scan_single(p).ok
    import shutil
    pigz = shutil.which("pigz")
    if pigz:
        assert not scan_single(p, pigz).ok


# ---------------- header normalisation ----------------
def test_normalize_headers(tmp_path):
    r = recs(30, "SRR9.{i} {i} length=20")
    write_fq(tmp_path / "1.fq.gz", r)
    write_fq(tmp_path / "2.fq.gz", r)
    n = normalize_pair_headers(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz", tmp_path / "o1.fq.gz",
                               tmp_path / "o2.fq.gz", None)
    assert n == 30
    with gzip.open(tmp_path / "o1.fq.gz", "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[0] == "@SRR9.1/1" and lines[1] == r[0][1] and lines[3] == r[0][2]
    with gzip.open(tmp_path / "o2.fq.gz", "rt") as fh:
        assert fh.readline().strip() == "@SRR9.1/2"
    assert scan_pair(tmp_path / "o1.fq.gz", tmp_path / "o2.fq.gz").ok


def test_normalize_refuses_mismatch(tmp_path):
    r = recs(5, "S.{i} {i}")
    write_fq(tmp_path / "1.fq.gz", r)
    write_fq(tmp_path / "2.fq.gz", r[::-1])
    with pytest.raises(Exception):
        normalize_pair_headers(tmp_path / "1.fq.gz", tmp_path / "2.fq.gz", tmp_path / "o1.fq.gz",
                               tmp_path / "o2.fq.gz", None)
    assert not (tmp_path / "o1.fq.gz").exists() and not (tmp_path / "o1.fq.gz.partial").exists()


# ---------------- config / trimmomatic ----------------
def test_trim_steps_and_config():
    cfg = deep_merge(DEFAULTS, {"trimmomatic": {"minlen": 50, "extra_steps": ["HEADCROP:5"]}})
    validate_config(cfg)
    pe = trim_steps(cfg, Path("/a/TruSeq3-PE-2.fa"), True)
    assert pe == ["ILLUMINACLIP:/a/TruSeq3-PE-2.fa:2:30:10:2:True", "LEADING:3", "TRAILING:3",
                  "SLIDINGWINDOW:4:15", "HEADCROP:5", "MINLEN:50"]
    se = trim_steps(cfg, Path("/a/TruSeq3-SE.fa"), False)
    assert se[0] == "ILLUMINACLIP:/a/TruSeq3-SE.fa:2:30:10"
    bad = deep_merge(DEFAULTS, {"extraction": {"split_mode": "split-spot"}})
    with pytest.raises(ValueError):
        validate_config(bad)


# ---------------- assay routing ----------------
from sra2trinity.assays import ASSAYS, check_run_against_assay, norm_platform  # noqa: E402


def test_platform_and_strategy_checks():
    e, w = check_run_against_assay("rnaseq", "OXFORD_NANOPORE", "RNA-Seq", "TRANSCRIPTOMIC")
    assert e and "long reads" in e[0]
    e, w = check_run_against_assay("rnaseq", "ILLUMINA", "WGS", "GENOMIC")
    assert not e and len(w) == 2
    e, w = check_run_against_assay("rnaseq", "ILLUMINA", "RNA-Seq", "TRANSCRIPTOMIC")
    assert not e and not w
    assert norm_platform("MGISEQ-2000") == "DNBSEQ" and norm_platform("ONT") == "OXFORD_NANOPORE"


def test_every_stage_has_a_runner_method():
    from sra2trinity.pipeline import SampleRunner
    for a in ASSAYS.values():
        for st in a["sample_stages"]:
            assert hasattr(SampleRunner, f"st_{st}"), st


def test_seqkit_engine(tmp_path):
    import shutil as _sh
    from sra2trinity.fastq import seqkit_scan
    sk = _sh.which("seqkit")
    if not sk:
        pytest.skip("seqkit not installed")
    r = recs(100, "S.{i} {i}")
    write_fq(tmp_path / "1.fq.gz", r)
    write_fq(tmp_path / "2.fq.gz", r)
    res = seqkit_scan([tmp_path / "1.fq.gz", tmp_path / "2.fq.gz"], sk, 1, None, 50)
    assert res.ok and res.stats[0].reads == 100 and res.pairs_checked == 50
    write_fq(tmp_path / "3.fq.gz", r[:99])
    res = seqkit_scan([tmp_path / "1.fq.gz", tmp_path / "3.fq.gz"], sk, 1, None, 50)
    assert any("counts differ" in e for e in res.errors)
    p = tmp_path / "t.fq.gz"
    write_fq(p, recs(3000, "S.{i} {i}", 100))
    d = p.read_bytes()
    p.write_bytes(d[: len(d) // 2])
    assert not seqkit_scan([p], sk, 1, None, 10).ok


def test_cli_imports_and_help(capsys):
    from sra2trinity import cli
    with pytest.raises(SystemExit) as e:
        cli.main(["--help"])
    assert e.value.code == 0
    out = capsys.readouterr().out
    assert "--assemble" in out and "--reference-transcripts" in out and "--assay" not in out
