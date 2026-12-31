"""Accession parsing/validation, user metadata reading and sample-name assignment."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

RUN_ACCESSION_RE = re.compile(r"^(SRR|ERR|DRR)\d{6,}$")
SAFE_NAME_RE = re.compile(r"[^A-Za-z0-9._-]+")

# accepted column aliases in the user metadata file (case-insensitive)
COLUMN_ALIASES = {
    "sample": ["sample", "sample_name", "samplename", "name", "sample_id"],
    "run": ["run", "run_accession", "srr", "accession", "sra_run", "srr_accession"],
    "layout": ["layout", "library_layout", "librarylayout"],
    "organism": ["organism", "scientific_name", "species"],
    "tissue": ["tissue", "tissue_type"],
    "condition": ["condition", "treatment", "group", "experimental_condition"],
    "replicate": ["replicate", "rep", "biological_replicate"],
    # optional grouping label carried into reports
    "group": ["group_id", "biosample", "bio_sample", "sample_group", "individual", "sm"],
    "platform": ["platform", "instrument_platform", "seq_platform"],
    "model": ["model", "instrument_model", "instrument"],
}


@dataclass
class Sample:
    accession: str
    name: str
    user_meta: dict = field(default_factory=dict)
    ncbi_meta: dict = field(default_factory=dict)
    expected_layout: str = ""   # PAIRED / SINGLE / "" (unknown)


def validate_accession(acc: str) -> bool:
    return bool(RUN_ACCESSION_RE.match(acc))


def read_accession_file(path: Path) -> list[str]:
    accs = []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        # tolerate comma/whitespace separated lists on one line
        accs.extend(tok.strip().upper() for tok in re.split(r"[,\s]+", line) if tok.strip())
    return accs


def sanitize_name(name: str) -> str:
    clean = SAFE_NAME_RE.sub("_", name.strip()).strip("._-")
    return clean


def _norm_header(h: str) -> str:
    return h.strip().lower().replace(" ", "_").replace("-", "_")


def read_user_metadata(path: Path) -> list[dict]:
    """Read a TSV/CSV metadata file. Returns rows with canonical keys plus all original columns."""
    text = Path(path).read_text()
    first = text.splitlines()[0] if text else ""
    delim = "\t" if first.count("\t") >= first.count(",") else ","
    reader = csv.DictReader([ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")],
                            delimiter=delim)
    rows = []
    hdr_map = {}
    for h in reader.fieldnames or []:
        nh = _norm_header(h)
        for canon, aliases in COLUMN_ALIASES.items():
            if nh in aliases and canon not in hdr_map.values():
                hdr_map[h] = canon
                break
    if "run" not in hdr_map.values():
        raise ValueError(f"Metadata file {path} needs a run accession column "
                         f"(one of: {', '.join(COLUMN_ALIASES['run'])})")
    for r in reader:
        row = {k: (v or "").strip() for k, v in r.items() if k is not None}
        for orig, canon in hdr_map.items():
            row[canon] = (r.get(orig) or "").strip()
        row["run"] = row["run"].upper()
        rows.append(row)
    return rows


@dataclass
class AccessionPlan:
    samples: list[Sample]
    invalid: list[str]
    duplicates: list[str]
    warnings: list[str]


def build_samples(accessions: list[str], meta_rows: list[dict]) -> AccessionPlan:
    """Validate/deduplicate accessions and assign (unique, filesystem-safe) sample names."""
    warnings: list[str] = []
    meta_by_run: dict[str, dict] = {}
    for r in meta_rows:
        run = r.get("run", "")
        if run in meta_by_run:
            warnings.append(f"Metadata lists {run} more than once; using the first row")
            continue
        meta_by_run[run] = r

    if not accessions:  # metadata file alone defines the accession list
        accessions = [r["run"] for r in meta_rows if r.get("run")]

    seen, uniq, dups, invalid = set(), [], [], []
    for a in accessions:
        a = a.strip().upper()
        if a in seen:
            dups.append(a)
            continue
        seen.add(a)
        if not validate_accession(a):
            invalid.append(a)
            continue
        uniq.append(a)

    samples, used_names = [], {}
    for a in uniq:
        meta = meta_by_run.get(a, {})
        raw_name = meta.get("sample") or a
        name = sanitize_name(raw_name) or a
        if name != raw_name:
            warnings.append(f"Sample name '{raw_name}' sanitized to '{name}'")
        if name in used_names:
            # Never merge different runs silently under one name.
            new = f"{name}_{a}"
            warnings.append(f"Sample name '{name}' already used by {used_names[name]}; "
                            f"{a} renamed to '{new}' (runs are NOT merged)")
            name = new
        used_names[name] = a
        layout = (meta.get("layout") or "").upper()
        layout = "PAIRED" if layout.startswith("PAIR") or layout == "PE" else (
            "SINGLE" if layout.startswith("SING") or layout == "SE" else "")
        samples.append(Sample(accession=a, name=name, user_meta=meta, expected_layout=layout))
    for a in meta_by_run:
        if a not in seen and accessions:
            warnings.append(f"Metadata row for {a} has no matching accession in the input list (ignored)")
    return AccessionPlan(samples=samples, invalid=invalid, duplicates=sorted(set(dups)), warnings=warnings)
