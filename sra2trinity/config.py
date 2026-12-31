"""Configuration: built-in defaults deep-merged with a user YAML file."""

from __future__ import annotations

import copy
from pathlib import Path

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None

DEFAULTS: dict = {
    "assay": "rnaseq",                 # only 'rnaseq' in this release
    "tools": {
        # Leave empty to search: this value -> PATH -> $CONDA_PREFIX/bin
        "prefetch": "",
        "fasterq_dump": "",
        "vdb_validate": "",
        "fastqc": "",
        "multiqc": "",
        "trimmomatic": "",       # wrapper executable (e.g. bioconda 'trimmomatic')
        "trimmomatic_jar": "",   # alternative: path to trimmomatic-*.jar (run with java -jar)
        "java": "",
        "pigz": "",
        "gzip": "",
        "seqkit": "",
        # RNA-seq extras
        "salmon": "",
        "trinity": "",
        "bowtie2": "",
        "bowtie2_build": "",
    },
    "resources": {
        "threads": 4,
        "jobs": 1,                     # samples processed concurrently
        "memory_gb": 8,                # total memory budget, divided across jobs
        "max_concurrent_downloads": 2,
    },
    "metadata": {
        "fetch_ncbi": True,
        "fallback_ena": True,
        "email": "",
        "api_key": "",                 # or set env NCBI_API_KEY
        "timeout_s": 60,
        "retries": 3,
        "batch_size": 50,
        "layout_conflict": "fail",     # fail | trust_data  (metadata layout != extracted files)
    },
    "download": {
        "retries": 3,
        "retry_wait_s": 30,
        "max_size": "200G",            # prefetch --max-size
        "prefetch_extra_args": [],
        "validate": True,              # vdb-validate after prefetch
    },
    "extraction": {
        "split_mode": "split-files",   # split-files | split-3
        "skip_technical": True,
        "fasterq_mem": "",             # e.g. "1G" -> fasterq-dump --mem
        "extra_args": [],
        "compression_level": 6,
    },
    "disk": {
        "check": True,
        "min_free_gb": 20,
        # estimated extraction footprint = SRA size x multiplier (FASTQ + fasterq-dump temp)
        "extract_multiplier": 10,
    },
    "headers": {
        # preserve: keep fasterq-dump/Trimmomatic headers untouched (validated for pairing).
        # append_mate_suffix: write Trinity_Input copies with '@<baseID>/1' and '@<baseID>/2'
        #                     after validating every pair's base ID matches.
        "trinity_header_mode": "preserve",
        "keep_comment": False,         # with append_mate_suffix: keep text after the first space
    },
    "fastqc": {
        "memory_mb": 512,
        "extra_args": [],
    },
    "multiqc": {
        "config": "",                  # optional MultiQC YAML; default: config/multiqc_config.yaml if present
        "extra_args": [],
    },
    "trimmomatic": {
        "phred": 33,
        "java_mem": "",                # e.g. "4G"; default derived from memory_gb/jobs
        "adapters": "auto",            # auto | path to a FASTA file
        "adapter_dir": "",             # directory holding TruSeq3-PE-2.fa etc. (auto-detected if empty)
        "adapter_pe": "TruSeq3-PE-2.fa",
        "adapter_se": "TruSeq3-SE.fa",
        "adapter_nextera_pe": "NexteraPE-PE.fa",
        "adapter_mgi_pe": "MGI-PE.fa",    # shipped in <pipeline>/adapters/ ; used for BGISEQ/DNBSEQ runs
        "adapter_mgi_se": "MGI-SE.fa",
        "auto_detect_nextera": True,   # use raw FastQC adapter content to choose Nextera vs TruSeq
        "illuminaclip": {
            "seed_mismatches": 2,
            "palindrome_clip_threshold": 30,
            "simple_clip_threshold": 10,
            "min_adapter_length": 2,
            "keep_both_reads": True,
        },
        "leading": 3,
        "trailing": 3,
        "slidingwindow": {"window_size": 4, "required_quality": 15},
        "minlen": 36,
        "extra_steps": [],             # e.g. ["HEADCROP:10"] inserted before MINLEN
    },
    "validation": {
        # python: full per-record scan with length histograms (default for rnaseq)
        # seqkit: seqkit stats for counts/bases/Q20/Q30 + Python ID check of the first
        #         pairing_sample_n pairs (much faster for very large runs)
        # auto  : python (full scan) for rnaseq
        "engine": "auto",
        "pairing_check": "full",       # full: every record | sample: first N records
        "pairing_sample_n": 1000000,
        "fail_on_fastqc_fail": False,  # FastQC FAIL flags are recorded; set True to make them critical
    },
    "platform": {
        "mismatch": "fail",            # fail | warn : run's platform incompatible with the assay
        "strategy_mismatch": "warn",   # warn | fail : LibraryStrategy/Source unusual for the assay
    },
    "rnaseq": {
        "reference_transcripts": "",   # optional FASTA (related species is fine) for pre-assembly strandedness
        "strandedness_reads": 500000,  # read pairs used for strandedness detection
        "assemble": False,             # also: --assemble
        "ss_lib_type": "auto",         # auto | none | RF | FR | R | F  (Trinity --SS_lib_type)
        "trinity_extra_args": [],
        "backmap_reads": 2000000,      # pairs per sample used for the bowtie2 back-mapping rate
        "min_backmap_pct": 70,         # warn below this overall alignment rate
    },
    "trinity_input": {
        "link_mode": "hardlink",       # hardlink (fallback copy) | symlink | copy
        "include_unpaired": False,     # never mixed into paired files; listed separately if True
    },
    "cleanup": {
        "remove_temp": True,
        "remove_sra_after_extraction": False,
        "remove_uncompressed": True,
    },
    "checksums": {
        "sra": True,
        "raw_fastq": True,
    },
}


def deep_merge(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: Path | None) -> dict:
    if path is None:
        return copy.deepcopy(DEFAULTS)
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    if yaml is None:
        raise ImportError("PyYAML is required to read the config file (pip install pyyaml).")
    user = yaml.safe_load(path.read_text()) or {}
    if not isinstance(user, dict):
        raise ValueError(f"Config file {path} must contain a YAML mapping.")
    unknown = set(user) - set(DEFAULTS)
    if unknown:
        raise ValueError(f"Unknown top-level config section(s) in {path}: {sorted(unknown)}")
    cfg = deep_merge(DEFAULTS, user)
    validate_config(cfg)
    return cfg


def validate_config(cfg: dict) -> None:
    from .assays import ASSAYS
    if cfg["assay"] not in ASSAYS:
        raise ValueError(f"assay must be one of {sorted(ASSAYS)}")
    if cfg["validation"]["engine"] not in ("auto", "python", "seqkit"):
        raise ValueError("validation.engine must be auto, python or seqkit")
    if cfg["rnaseq"]["ss_lib_type"] not in ("auto", "none", "RF", "FR", "R", "F"):
        raise ValueError("rnaseq.ss_lib_type must be auto, none, RF, FR, R or F")

    if cfg["extraction"]["split_mode"] not in ("split-files", "split-3"):
        raise ValueError("extraction.split_mode must be 'split-files' or 'split-3'")
    if cfg["headers"]["trinity_header_mode"] not in ("preserve", "append_mate_suffix"):
        raise ValueError("headers.trinity_header_mode must be 'preserve' or 'append_mate_suffix'")
    if cfg["trinity_input"]["link_mode"] not in ("hardlink", "symlink", "copy"):
        raise ValueError("trinity_input.link_mode must be hardlink, symlink or copy")
    if cfg["metadata"]["layout_conflict"] not in ("fail", "trust_data"):
        raise ValueError("metadata.layout_conflict must be 'fail' or 'trust_data'")
    if cfg["validation"]["pairing_check"] not in ("full", "sample"):
        raise ValueError("validation.pairing_check must be 'full' or 'sample'")
    t = cfg["trimmomatic"]
    if int(t["phred"]) not in (33, 64):
        raise ValueError("trimmomatic.phred must be 33 or 64")
    for key in ("leading", "trailing", "minlen"):
        if int(t[key]) < 0:
            raise ValueError(f"trimmomatic.{key} must be >= 0")
