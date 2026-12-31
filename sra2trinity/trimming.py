"""Trimmomatic command construction, adapter selection, execution and summary parsing."""

from __future__ import annotations

import re
from pathlib import Path

from .utils import PipelineError, run_cmd


PROJECT_ADAPTERS = Path(__file__).resolve().parent.parent / "adapters"


def choose_adapter(cfg: dict, adapter_dir: Path | None, paired: bool, raw_fastqc: list | None,
                   logger, platform: str = "") -> tuple[Path, str]:
    """Return (adapter FASTA, reason). Honours an explicit path; otherwise auto-selects."""
    t = cfg["trimmomatic"]
    if t["adapters"] and t["adapters"] != "auto":
        p = Path(t["adapters"]).expanduser()
        if not p.is_file():
            raise PipelineError(f"Configured adapter FASTA not found: {p}")
        return p, "user-specified"
    if platform in ("BGISEQ", "DNBSEQ", "MGISEQ"):
        p = Path(t.get("adapter_mgi_pe" if paired else "adapter_mgi_se") or "")
        if not p.is_absolute():
            p = PROJECT_ADAPTERS / p.name
        if not p.is_file():
            raise PipelineError(f"MGI/DNBSEQ adapter FASTA not found: {p}")
        logger.info("Adapter reference: %s (platform %s)", p, platform)
        return p, f"MGI/DNBSEQ adapters (platform {platform})"
    if adapter_dir is None:
        raise PipelineError("Trimmomatic adapter directory not found. Set trimmomatic.adapter_dir or "
                            "trimmomatic.adapters in the config (see README: 'Adapter reference').")
    name = t["adapter_pe"] if paired else t["adapter_se"]
    reason = "default TruSeq3"
    if paired and t.get("auto_detect_nextera", True) and raw_fastqc:
        nextera = max((r["adapter_by_type"].get("Nextera Transposase Sequence", 0.0) for r in raw_fastqc),
                      default=0.0)
        universal = max((r["adapter_by_type"].get("Illumina Universal Adapter", 0.0) for r in raw_fastqc),
                        default=0.0)
        if nextera >= 1.0 and nextera > universal:
            name = t["adapter_nextera_pe"]
            reason = f"Nextera adapter content in raw FastQC ({nextera:.1f}% > TruSeq/Universal {universal:.1f}%)"
        else:
            reason = (f"TruSeq3 (raw FastQC max adapter content: Universal {universal:.1f}%, "
                      f"Nextera {nextera:.1f}%)")
    p = adapter_dir / name
    if not p.is_file():
        raise PipelineError(f"Adapter FASTA {p} not found")
    logger.info("Adapter reference: %s (%s)", p, reason)
    return p, reason


def trim_steps(cfg: dict, adapter: Path, paired: bool) -> list[str]:
    t = cfg["trimmomatic"]
    ic = t["illuminaclip"]
    clip = (f"ILLUMINACLIP:{adapter}:{ic['seed_mismatches']}:{ic['palindrome_clip_threshold']}:"
            f"{ic['simple_clip_threshold']}")
    if paired:
        clip += f":{ic['min_adapter_length']}:{'True' if ic['keep_both_reads'] else 'False'}"
    steps = [clip]
    if int(t["leading"]) > 0:
        steps.append(f"LEADING:{t['leading']}")
    if int(t["trailing"]) > 0:
        steps.append(f"TRAILING:{t['trailing']}")
    sw = t.get("slidingwindow")
    if sw:
        steps.append(f"SLIDINGWINDOW:{sw['window_size']}:{sw['required_quality']}")
    steps += [str(s) for s in (t.get("extra_steps") or [])]
    steps.append(f"MINLEN:{t['minlen']}")
    return steps


def trimmomatic_base(tools: dict, java_mem: str) -> list:
    if tools.get("trimmomatic"):
        base = [tools["trimmomatic"]]
        if java_mem:
            base.append(f"-Xmx{java_mem}")   # bioconda wrapper forwards -Xmx to the JVM
        return base
    if tools.get("trimmomatic_jar"):
        return [tools.get("java") or "java", *( [f"-Xmx{java_mem}"] if java_mem else []), "-jar",
                tools["trimmomatic_jar"]]
    return ["trimmomatic"]


def trimmomatic_cmd(tools: dict, cfg: dict, threads: int, java_mem: str, inputs: list, outputs: list,
                    summary: Path, adapter: Path, paired: bool) -> list:
    mode = "PE" if paired else "SE"
    return [*trimmomatic_base(tools, java_mem), mode, "-threads", max(1, threads),
            f"-phred{cfg['trimmomatic']['phred']}", "-summary", summary,
            *inputs, *outputs, *trim_steps(cfg, adapter, paired)]


def parse_summary(path: Path) -> dict:
    vals = {}
    for ln in Path(path).read_text().splitlines():
        if ":" in ln:
            k, v = ln.split(":", 1)
            v = v.strip()
            try:
                vals[k.strip()] = float(v) if "." in v else int(v)
            except ValueError:
                vals[k.strip()] = v
    return vals


def run_trimmomatic(cmd: list, logger, log_path: Path, summary: Path) -> dict:
    """Run Trimmomatic; its stderr is kept as <sample>.trimmomatic.log (parsed by MultiQC)."""
    res = run_cmd(cmd, logger, log_prefix=log_path.with_suffix(""), check=False)
    # rename the captured stderr to the MultiQC-recognised log name
    err = Path(res.stderr_path) if res.stderr_path else None
    if err and err.exists():
        err.replace(log_path)
    if not res.ok:
        raise PipelineError(f"Trimmomatic failed (exit {res.returncode}); see {log_path}")
    text = log_path.read_text(errors="replace") if log_path.exists() else ""
    if "Completed successfully" not in text:
        raise PipelineError(f"Trimmomatic did not report 'Completed successfully'; see {log_path}")
    if not summary.exists():
        raise PipelineError(f"Trimmomatic summary file missing: {summary}")
    return parse_summary(summary)
