"""FastQC / MultiQC execution and FastQC report parsing."""

from __future__ import annotations

import zipfile
from pathlib import Path

from .utils import PipelineError, run_cmd

FASTQC_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def fastqc_basename(fq: Path) -> str:
    name = Path(fq).name
    for suf in FASTQC_SUFFIXES:
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def fastqc_cmd(tools: dict, files: list, outdir: Path, threads: int, cfg: dict) -> list:
    cmd = [tools["fastqc"] or "fastqc", "--outdir", outdir, "--threads", max(1, threads), "--quiet"]
    mem = int(cfg["fastqc"].get("memory_mb") or 0)
    if mem:
        cmd += ["--memory", mem]   # FastQC >= 0.12
    cmd += list(cfg["fastqc"].get("extra_args") or [])
    cmd += [str(f) for f in files]
    return cmd


def run_fastqc(files: list, outdir: Path, tools: dict, cfg: dict, threads: int, logger,
               log_prefix: Path) -> list[dict]:
    outdir.mkdir(parents=True, exist_ok=True)
    res = run_cmd(fastqc_cmd(tools, files, outdir, threads, cfg), logger, log_prefix=log_prefix, check=False)
    if not res.ok and "--memory" in res.stderr_tail:
        # older FastQC without --memory
        cmd = [c for c in fastqc_cmd(tools, files, outdir, threads, cfg)]
        i = cmd.index("--memory")
        del cmd[i:i + 2]
        res = run_cmd(cmd, logger, log_prefix=log_prefix, check=False)
    if not res.ok:
        raise PipelineError(f"FastQC failed (exit {res.returncode}): {res.stderr_tail[-500:]}")
    results = []
    for f in files:
        base = fastqc_basename(Path(f))
        html, zp = outdir / f"{base}_fastqc.html", outdir / f"{base}_fastqc.zip"
        if not (html.exists() and zp.exists() and zp.stat().st_size > 0):
            raise PipelineError(f"FastQC report missing for {f} (expected {html.name} and {zp.name})")
        parsed = parse_fastqc_zip(zp)
        parsed.update({"file": str(f), "html": str(html), "zip": str(zp)})
        results.append(parsed)
    return results


def parse_fastqc_zip(zp: Path) -> dict:
    """Return module statuses plus key metrics from fastqc_data.txt."""
    out = {"modules": {}, "total_sequences": "", "gc_pct": "", "sequence_length": "",
           "max_adapter_pct": 0.0, "adapter_by_type": {}, "overrepresented_count": 0,
           "poor_quality_reads": "", "total_dedup_pct": ""}
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        summ = next((n for n in names if n.endswith("/summary.txt")), None)
        data = next((n for n in names if n.endswith("/fastqc_data.txt")), None)
        if summ:
            for ln in z.read(summ).decode().splitlines():
                parts = ln.split("\t")
                if len(parts) >= 2:
                    out["modules"][parts[1]] = parts[0]
        if data:
            section, header = None, []
            for ln in z.read(data).decode().splitlines():
                if ln.startswith(">>END_MODULE"):
                    section = None
                    continue
                if ln.startswith(">>"):
                    section = ln[2:].split("\t")[0]
                    header = []
                    continue
                if section == "Basic Statistics" and "\t" in ln and not ln.startswith("#"):
                    k, v = ln.split("\t", 1)
                    if k == "Total Sequences":
                        out["total_sequences"] = v
                    elif k == "%GC":
                        out["gc_pct"] = v
                    elif k == "Sequence length":
                        out["sequence_length"] = v
                    elif k == "Sequences flagged as poor quality":
                        out["poor_quality_reads"] = v
                elif section == "Sequence Duplication Levels" and ln.startswith("#Total Deduplicated"):
                    out["total_dedup_pct"] = ln.split("\t")[1]
                elif section == "Adapter Content":
                    if ln.startswith("#"):
                        header = ln[1:].split("\t")
                        continue
                    vals = ln.split("\t")
                    for i, v in enumerate(vals[1:], 1):
                        try:
                            f = float(v)
                        except ValueError:
                            continue
                        name = header[i] if i < len(header) else f"col{i}"
                        out["adapter_by_type"][name] = max(out["adapter_by_type"].get(name, 0.0), f)
                        out["max_adapter_pct"] = max(out["max_adapter_pct"], f)
                elif section == "Overrepresented sequences" and ln and not ln.startswith("#"):
                    out["overrepresented_count"] += 1
    return out


def multiqc_cmd(tools: dict, indirs: list, outdir: Path, title: str, filename: str, cfg: dict,
                mqc_config: Path | None) -> list:
    cmd = [tools["multiqc"] or "multiqc", *[str(d) for d in indirs], "--outdir", outdir,
           "--filename", filename, "--title", title, "--force", "--data-format", "tsv"]
    if mqc_config and Path(mqc_config).exists():
        cmd += ["--config", mqc_config]
    cmd += list(cfg["multiqc"].get("extra_args") or [])
    return cmd


def run_multiqc(indirs: list, outdir: Path, title: str, filename: str, tools: dict, cfg: dict,
                mqc_config: Path | None, logger, log_prefix: Path) -> Path:
    outdir.mkdir(parents=True, exist_ok=True)
    run_cmd(multiqc_cmd(tools, indirs, outdir, title, filename, cfg, mqc_config), logger,
            log_prefix=log_prefix)
    report = outdir / f"{filename}.html"
    if not report.exists():
        raise PipelineError(f"MultiQC did not produce {report}")
    return report
