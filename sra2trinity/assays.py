"""Assay profile: which stages run, and which runs are compatible with it.

This release contains the RNA-seq profile only (SRA -> QC -> trimming -> Trinity). The profile
structure is kept so that further assay types can be added without changing the stage engine."""

from __future__ import annotations

ASSAYS = {
    "rnaseq": {
        "description": "Short-read RNA-seq -> Trinity-ready reads (optional Trinity assembly + quantification)",
        "read_type": "short",
        "strategies": {"RNA-SEQ", "MIRNA-SEQ", "NCRNA-SEQ", "SSRNA-SEQ", "EST", "FL-CDNA", "OTHER"},
        "sources": {"TRANSCRIPTOMIC", "TRANSCRIPTOMIC SINGLE CELL", "METATRANSCRIPTOMIC", "OTHER"},
        "sample_stages": ["download", "extract", "raw_validation", "raw_fastqc", "trimming",
                          "trimmed_validation", "trimmed_fastqc", "statistics", "strandedness",
                          "trinity_prep", "cleanup"],
    },
}

LONG_READ_PLATFORMS = {"OXFORD_NANOPORE", "PACBIO_SMRT", "PACBIO"}
SHORT_READ_PLATFORMS = {"ILLUMINA", "BGISEQ", "DNBSEQ", "MGISEQ", "ION_TORRENT", "ELEMENT", "ULTIMA",
                        "LS454", "ABI_SOLID", "COMPLETE_GENOMICS", "CAPILLARY", "HELICOS"}
MGI_PLATFORMS = {"BGISEQ", "DNBSEQ", "MGISEQ"}

ALL_STAGES = []
for _a in ASSAYS.values():
    for _s in _a["sample_stages"]:
        if _s not in ALL_STAGES:
            ALL_STAGES.append(_s)


def norm_platform(p: str) -> str:
    p = (p or "").strip().upper().replace(" ", "_")
    if p in ("ONT", "NANOPORE", "OXFORD_NANOPORE_TECHNOLOGIES"):
        return "OXFORD_NANOPORE"
    if p in ("PACBIO", "PACBIO_SMRT", "PACIFIC_BIOSCIENCES"):
        return "PACBIO_SMRT"
    if p.startswith("MGI") or p.startswith("DNBSEQ"):
        return "DNBSEQ"
    return p


def check_run_against_assay(assay: str, platform: str, strategy: str, source: str) -> tuple[list, list]:
    """Return (errors, warnings). Platform mismatches are errors; strategy/source mismatches warnings."""
    a = ASSAYS[assay]
    errors, warns = [], []
    plat = norm_platform(platform)
    if plat:
        if a["read_type"] == "short" and plat in LONG_READ_PLATFORMS:
            errors.append(f"platform {plat} produces long reads; this pipeline handles short-read RNA-seq only")
    strat = (strategy or "").strip().upper()
    if strat and a["strategies"] and strat not in a["strategies"]:
        warns.append(f"LibraryStrategy '{strategy}' is unusual for assay '{assay}'")
    src = (source or "").strip().upper()
    if src and a["sources"] and src not in a["sources"]:
        warns.append(f"LibrarySource '{source}' is unusual for assay '{assay}'")
    return errors, warns

