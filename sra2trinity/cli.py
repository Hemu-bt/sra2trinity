"""Command-line interface and project-level orchestration."""

from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import sys
import time
from pathlib import Path

from . import __version__
from .accessions import build_samples, read_accession_file, read_user_metadata, validate_accession
from .config import load_config, validate_config
from .deps import dependency_report, find_adapter_dir, resolve_tools
from .download import fasterq_cmd, prefetch_cmd, vdb_validate_cmd
from .metadata import REPORT_COLUMNS, metadata_row, retrieve_metadata
from .assays import ASSAYS
from .pipeline import Layout, SampleRunner, STAGES, run_samples
from .utils import StateStore
from .qc import run_multiqc
from .reports import collect_states, write_json, write_multiqc_custom_content, write_project_reports
from .trimming import trim_steps
from .utils import cmd_to_str, md5sum, now_iso, setup_logger, write_tsv

PROJECT_DIR = Path(__file__).resolve().parent.parent

EPILOG = """examples:
  python sra2trinity.py --accessions input/sra_accessions.txt --outdir Project_RNAseq --threads 16 --resume
  python sra2trinity.py --accession SRR1234567 --outdir Project_RNAseq --threads 8
  python sra2trinity.py --metadata input/sample_metadata.tsv --outdir Project_RNAseq --jobs 2 --threads 16
  python sra2trinity.py --accessions acc.txt --outdir Project_RNAseq --assemble --reference-transcripts related.fa
  python sra2trinity.py --accessions input/sra_accessions.txt --outdir Project_RNAseq --dry-run

exit codes: 0 all samples succeeded | 1 one or more samples failed | 2 usage, config or dependency error
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="sra2trinity.py",
        description=f"sra2trinity v{__version__}: NCBI SRA download -> FastQC/MultiQC -> Trimmomatic -> "
                    "validated, Trinity-ready FASTQ files with metadata, statistics and a sample manifest.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=EPILOG)
    g = p.add_argument_group("input")
    g.add_argument("--accessions", type=Path, help="text file with run accessions (SRR/ERR/DRR), one per line")
    g.add_argument("--accession", action="append", default=[], metavar="SRR",
                   help="a single run accession (repeatable); combined with --accessions if both given")
    g.add_argument("--metadata", type=Path,
                   help="TSV/CSV with sample_name, run_accession and optional layout, organism, tissue, "
                        "condition, replicate columns. If no accession list is given, its runs are used.")
    g.add_argument("--outdir", type=Path, default=Path("Project_RNAseq"), help="project output directory")
    g.add_argument("--reference-transcripts", type=Path,
                   help="rnaseq: transcripts of the same/related species for pre-assembly strandedness")
    g.add_argument("--assemble", action="store_true",
                   help="rnaseq: run Trinity on READY samples, then TrinityStats, back-mapping and salmon")

    g.add_argument("--config", type=Path, help="YAML config (default: config/config.yaml next to this script, if present)")
    r = p.add_argument_group("resources")
    r.add_argument("--threads", type=int, help="total CPU threads (split across --jobs)")
    r.add_argument("--jobs", type=int, help="number of samples processed concurrently")
    r.add_argument("--memory", type=float, metavar="GB", help="total memory budget in GB (split across --jobs)")
    c = p.add_argument_group("execution control")
    c.add_argument("--resume", action="store_true",
                   help="skip stages already completed with verified outputs; re-run failed/missing ones")
    c.add_argument("--force", action="store_true",
                   help="re-run every stage, including re-downloading and re-extracting")
    c.add_argument("--dry-run", action="store_true", help="show the plan and commands; run nothing")
    c.add_argument("--check-deps", action="store_true", help="check tools and versions, then exit")
    c.add_argument("--no-metadata-fetch", action="store_true", help="do not query NCBI/ENA for run metadata")
    c.add_argument("--skip-download", action="store_true",
                   help="do not run prefetch; use SRA files already in <outdir>/sra or raw FASTQ already in "
                        "<outdir>/fastq/raw (<sample>_R1/_R2/_SE.fastq.gz)")
    c.add_argument("--skip-raw-qc", action="store_true", help="skip FastQC/MultiQC on raw reads")
    c.add_argument("--skip-trimming", action="store_true",
                   help="stop after raw QC (no trimming, final QC or Trinity input)")
    c.add_argument("--skip-final-qc", action="store_true", help="skip FastQC/MultiQC on trimmed reads")
    c.add_argument("--keep-sra", action="store_true",
                   help="never delete SRA files (default already keeps them unless config cleanup.remove_sra_after_extraction is true)")
    c.add_argument("--remove-sra", action="store_true",
                   help="delete each SRA file after the sample completes successfully")
    c.add_argument("--keep-temp", action="store_true", help="keep temporary files after successful validation")
    c.add_argument("--quiet", action="store_true", help="log to files only, not to the terminal")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def check_args(args, parser) -> None:
    if args.resume and args.force:
        parser.error("--resume and --force are mutually exclusive")
    if args.keep_sra and args.remove_sra:
        parser.error("--keep-sra and --remove-sra are mutually exclusive")
    if args.skip_trimming and args.skip_final_qc:
        parser.error("--skip-final-qc is redundant with --skip-trimming (no trimmed reads are produced)")
    if args.skip_download and args.remove_sra:
        parser.error("--remove-sra cannot be combined with --skip-download")
    if args.reference_transcripts is not None and not args.reference_transcripts.is_file():
        parser.error(f"file not found: {args.reference_transcripts}")
    if args.check_deps:
        return
    if not (args.accessions or args.accession or args.metadata):
        parser.error("provide --accessions FILE, --accession SRR, or --metadata FILE")
    for f in (args.accessions, args.metadata, args.config):
        if f is not None and not f.is_file():
            parser.error(f"file not found: {f}")
    if args.threads is not None and args.threads < 1:
        parser.error("--threads must be >= 1")
    if args.jobs is not None and args.jobs < 1:
        parser.error("--jobs must be >= 1")
    if args.memory is not None and args.memory <= 0:
        parser.error("--memory must be > 0")


def needed_groups(cfg: dict, args) -> set:
    """Tool groups (see deps.TOOL_SPECS) required by these settings and skip flags."""
    n = {"multiqc"}
    if not args.skip_download:
        n.add("download")
    if cfg["validation"]["engine"] == "seqkit":
        n.add("seqkit")
    if not (args.skip_raw_qc and (args.skip_trimming or args.skip_final_qc)):
        n.add("qc")
    if not args.skip_trimming:
        n.add("trimming")
        if cfg["rnaseq"]["reference_transcripts"] or cfg["rnaseq"]["assemble"]:
            n.add("rna_quant")
        if cfg["rnaseq"]["assemble"]:
            n.add("rna_assembly")
    return n


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    check_args(args, parser)

    cfg_path = args.config or (PROJECT_DIR / "config" / "config.yaml"
                               if (PROJECT_DIR / "config" / "config.yaml").exists() else None)
    try:
        cfg = load_config(cfg_path)
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: configuration: {exc}", file=sys.stderr)
        return 2
    res = cfg["resources"]
    if args.threads:
        res["threads"] = args.threads
    if args.jobs:
        res["jobs"] = args.jobs
    if args.memory:
        res["memory_gb"] = args.memory
    if args.no_metadata_fetch:
        cfg["metadata"]["fetch_ncbi"] = False
    if args.remove_sra:
        cfg["cleanup"]["remove_sra_after_extraction"] = True
    if args.keep_temp:
        cfg["cleanup"]["remove_temp"] = False
    if args.reference_transcripts:
        cfg["rnaseq"]["reference_transcripts"] = str(args.reference_transcripts.resolve())
    if args.assemble:
        cfg["rnaseq"]["assemble"] = True
    try:
        validate_config(cfg)
    except ValueError as exc:
        print(f"ERROR: configuration: {exc}", file=sys.stderr)
        return 2
    assay = cfg["assay"]
    needed = needed_groups(cfg, args)

    if args.check_deps:
        rows, problems = dependency_report(cfg, needed | {"download"})

        tools = resolve_tools(cfg)
        adir = find_adapter_dir(cfg, tools)
        print(f"{'tool':<14}{'status':<11}{'required':<31}{'version':<45}path")
        for r in rows:
            print(f"{r['tool']:<14}{r['status']:<11}{r['required']:<31}{r['version'][:44]:<45}{r['path']}")
        print(f"\nTrimmomatic adapter directory: {adir or 'NOT FOUND (set trimmomatic.adapter_dir)'}")
        print(f"Config used: {cfg_path or 'built-in defaults'}")
        if problems or not adir:
            print("\nPROBLEMS:\n  - " + "\n  - ".join(problems + ([] if adir else ["adapter directory not found"])))
            return 2
        print("\nAll dependencies found.")
        return 0

    L = Layout(args.outdir)
    if not args.dry_run:
        L.create(assay)
    else:
        L.logs.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    master_log_path = L.logs / "pipeline_master.log"
    log = setup_logger("master", [master_log_path, L.logs / f"run_{stamp}.log"], console=not args.quiet)
    log.info("=" * 90)
    log.info("sra2trinity v%s started (%s); command: %s", __version__, now_iso(), " ".join(sys.argv))
    log.info("Output directory: %s | config: %s", L.root, cfg_path or "built-in defaults")

    # ---------------- dependencies ----------------
    rows, problems = dependency_report(cfg, needed)
    tools = resolve_tools(cfg)
    adapter_dir = find_adapter_dir(cfg, tools) if "trimming" in needed else None
    if "trimming" in needed and not adapter_dir and cfg["trimmomatic"]["adapters"] in ("", "auto"):
        problems.append("Trimmomatic adapter directory not found (set trimmomatic.adapter_dir or trimmomatic.adapters)")
    if not args.dry_run:
        write_tsv(L.reports / "software_versions.tsv", rows)
    for r in rows:
        log.info("dependency %-13s %-8s %s %s", r["tool"], r["status"], r["version"], r["path"])
    if problems:
        for pr in problems:
            log.error("Dependency problem: %s", pr)
        if not args.dry_run:
            log.error("Aborting. Run 'python sra2trinity.py --check-deps' for details.")
            return 2
    if not tools.get("pigz"):
        log.warning("pigz not found: using single-threaded gzip (slower)")

    # ---------------- accessions + metadata ----------------
    accs = []
    if args.accessions:
        accs += read_accession_file(args.accessions)
    accs += [a.strip().upper() for a in args.accession]
    meta_rows = []
    if args.metadata:
        try:
            meta_rows = read_user_metadata(args.metadata)
        except ValueError as exc:
            log.error("%s", exc)
            return 2
    plan = build_samples(accs, meta_rows)
    for w in plan.warnings:
        log.warning(w)
    for d in plan.duplicates:
        log.warning("Duplicate accession %s in input: processed once", d)
    for bad in plan.invalid:
        log.error("Invalid accession format: '%s' (skipped)", bad)
    samples = plan.samples
    if not samples:
        log.error("No valid accessions to process.")
        if not args.dry_run:
            write_project_reports(L, [], {}, plan.invalid, plan.duplicates, cfg)
        return 2 if not plan.invalid else 1
    log.info("%d valid accession(s): %s", len(samples), ", ".join(f"{s.name}={s.accession}" for s in samples))

    remote = retrieve_metadata([s.accession for s in samples], cfg, log)
    for s in samples:
        s.ncbi_meta = remote.get(s.accession, {})
        lay = (s.ncbi_meta.get("LibraryLayout") or "").upper()
        if lay in ("PAIRED", "SINGLE"):
            if s.expected_layout and s.expected_layout != lay:
                log.warning("%s: user metadata layout %s differs from NCBI %s; using NCBI", s.name,
                            s.expected_layout, lay)
            s.expected_layout = lay
    if not args.dry_run:
        write_tsv(L.reports / "sample_metadata.tsv", [metadata_row(s) for s in samples], REPORT_COLUMNS)
        for f in (args.accessions, args.metadata):
            if f:
                shutil.copy2(f, L.input / Path(f).name)
        if args.accession:
            (L.input / "cli_accessions.txt").write_text("\n".join(args.accession) + "\n")

    # ---------------- resources ----------------
    jobs = max(1, min(int(res["jobs"]), len(samples)))
    threads_total = int(res["threads"])
    if jobs > threads_total:
        log.warning("--jobs (%d) > --threads (%d): reducing jobs to %d", jobs, threads_total, threads_total)
        jobs = threads_total
    tpj = max(1, threads_total // jobs)
    mem_job = float(res["memory_gb"]) / jobs
    java_mem = cfg["trimmomatic"]["java_mem"] or f"{max(1, int(mem_job * 0.75))}G"
    cpus = os.cpu_count() or 1
    if threads_total > cpus:
        log.warning("Requested %d threads but this machine reports %d CPUs", threads_total, cpus)
    log.info("Resources: %d concurrent sample(s) x %d thread(s); %.1f GB per job (Trimmomatic -Xmx%s); "
             "max %d concurrent downloads", jobs, tpj, mem_job, java_mem, res["max_concurrent_downloads"])

    flags = {"resume": args.resume, "force": args.force, "skip_download": args.skip_download,
             "skip_raw_qc": args.skip_raw_qc, "skip_trimming": args.skip_trimming,
             "skip_final_qc": args.skip_final_qc, "keep_sra": args.keep_sra, "keep_temp": args.keep_temp}
    ctx = {"cfg": cfg, "tools": tools, "outdir": str(L.root), "flags": flags, "threads_per_job": tpj,
           "mem_per_job_gb": mem_job,
           "java_mem": java_mem, "adapter_dir": str(adapter_dir) if adapter_dir else "",
           "master_log": str(master_log_path), "console": not args.quiet}

    if args.dry_run:
        dry_run_report(samples, ctx, L, log)
        return 0

    # ---------------- project-level preparation ----------------
    proj_logs = L.logs / "commands" / "_project"
    try:
        if assay == "rnaseq" and cfg["rnaseq"]["reference_transcripts"]:
            from .rnaseq_extra import salmon_index
            ctx["salmon_ref_index"] = str(salmon_index(Path(cfg["rnaseq"]["reference_transcripts"]),
                                                       L.temp / "_project" / "salmon_ref_idx", tools,
                                                       threads_total, log, proj_logs / "salmon_index_ref"))
    except Exception as exc:  # noqa: BLE001
        log.error("Project preparation failed: %s", exc)
        return 2

    # resolved config for reproducibility
    try:
        import yaml
        (L.config / "config.resolved.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    except ImportError:
        (L.config / "config.resolved.json").write_text(json.dumps(cfg, indent=2))
    mqc_cfg = Path(cfg["multiqc"]["config"]) if cfg["multiqc"]["config"] else PROJECT_DIR / "config" / "multiqc_config.yaml"

    # ---------------- per-sample processing ----------------
    t0 = time.time()
    results = run_samples(samples, ctx, jobs, log)
    for r in results:
        log.info("Sample %-25s %s %s", r["sample"], r["status"], r.get("error", ""))

    # ---------------- project-level analysis ----------------
    states = collect_states(L.state, [s.name for s in samples])
    project = StateStore(L.state / "_project.json")
    project_results = {}
    mqc_status = {}
    if assay == "rnaseq" and cfg["rnaseq"]["assemble"]:
        write_project_reports(L, samples, states, plan.invalid, plan.duplicates, cfg)  # manifest first
        import csv as _csv
        with open(L.reports / "trinity_sample_manifest.tsv") as fh:
            ready = [r for r in _csv.DictReader(fh, delimiter="\t") if r["Status"] == "READY"]
        strand = [states[s.name].extra("strandedness") for s in samples
                  if states[s.name].stage("strandedness").get("status") == "done"]
        if ready:
            from .rnaseq_extra import run_assembly_and_quant
            try:
                ar = run_assembly_and_quant(L, ready, cfg, tools, threads_total, float(res["memory_gb"]), log,
                                            strand, project.data)
                project_results["trinity"] = ar
                project.set_stage("trinity_assembly", "done", ar.get("fasta", ""), extra=ar)
                log.info("Trinity: %s transcripts / %s genes, contig N50 %s; back-mapping %s",
                         ar.get("n_transcripts"), ar.get("n_genes"), ar.get("contig_N50_all"),
                         [(b["Sample"], b["overall_alignment_pct"]) for b in ar.get("backmapping", [])])
            except Exception as exc:  # noqa: BLE001
                log.error("Trinity assembly/quantification failed: %s", exc)
                project.set_stage("trinity_assembly", "failed", str(exc)[:1000])
                mqc_status["trinity_assembly"] = f"failed: {exc}"
        else:
            log.warning("--assemble: no READY samples")

    # ---------------- MultiQC ----------------
    if not args.skip_raw_qc and any(L.qc_raw_fastqc.rglob("*_fastqc.zip")):
        try:
            run_multiqc([L.qc_raw_fastqc], L.qc_raw_multiqc, "Raw reads QC", "multiqc_raw", tools, cfg,
                        mqc_cfg, log, L.logs / "commands" / "multiqc_raw")
            mqc_status["raw"] = "done"
        except Exception as exc:  # noqa: BLE001
            log.error("Raw MultiQC failed: %s", exc)
            mqc_status["raw"] = f"failed: {exc}"
    stat_rows = [states[s.name].extra("statistics").get("row") for s in samples
                 if states[s.name].stage("statistics").get("status") == "done"]
    stat_rows = [r for r in stat_rows if r]
    final_dirs = []
    if not args.skip_trimming:
        if not args.skip_final_qc:
            final_dirs.append(L.qc_trim_fastqc)
        final_dirs += [L.qc_trim_logs]
        write_multiqc_custom_content(L.qc_trim_custom / "read_accounting_mqc.tsv", stat_rows)
        final_dirs.append(L.qc_trim_custom)
        if L.qc_assembly.exists():
            final_dirs.append(L.qc_assembly)
    final_dirs = [d for d in final_dirs if d.exists()]
    if final_dirs and any(any(d.rglob("*")) for d in final_dirs):
        try:
            run_multiqc(final_dirs, L.qc_trim_multiqc, "Trimmed reads QC (Trimmomatic + FastQC)",
                        "multiqc_trimmed", tools, cfg, mqc_cfg, log, L.logs / "commands" / "multiqc_final")
            mqc_status["trimmed"] = "done"
        except Exception as exc:  # noqa: BLE001
            log.error("Final MultiQC failed: %s", exc)
            mqc_status["trimmed"] = f"failed: {exc}"

    # ---------------- reports ----------------
    summary = write_project_reports(L, samples, states, plan.invalid, plan.duplicates, cfg)
    input_checksums = {}
    for f in (args.accessions, args.metadata, cfg_path):
        if f:
            input_checksums[str(f)] = md5sum(Path(f))
    for s in samples:
        st = states[s.name]
        if st.extra("download").get("sra_md5"):
            input_checksums[f"{s.accession}.sra"] = st.extra("download")["sra_md5"]
        for k, v in st.extra("extract").get("md5", {}).items():
            input_checksums[k] = v
    write_json(L.reports / "run_info.json", {
        "pipeline": "sra2trinity", "version": __version__, "finished": now_iso(),
        "runtime_s": round(time.time() - t0, 1), "command": sys.argv, "host": platform.node(),
        "python": platform.python_version(), "config_file": str(cfg_path) if cfg_path else None,
        "config": cfg, "flags": flags, "jobs": jobs, "threads_per_job": tpj, "java_mem": java_mem,
        "adapter_dir": str(adapter_dir) if adapter_dir else None, "software": rows, "multiqc": mqc_status,
        "assay": assay, "project_results": project_results,
        "samples": {s.name: {"accession": s.accession, "status": states[s.name].data.get("status"),
                             "failed_stage": states[s.name].data.get("failed_stage", ""),
                             "stages": {k: v.get("status") for k, v in states[s.name].data["stages"].items()}}
                    for s in samples},
        "invalid_accessions": plan.invalid, "duplicate_accessions": plan.duplicates,
        "checksums_md5": input_checksums})
    log.info("Finished in %.1f min: %d succeeded, %d failed (of %d valid + %d invalid accessions). "
             "Reports: %s", (time.time() - t0) / 60, summary["n_success"], summary["n_failed"], len(samples),
             len(plan.invalid), L.reports)
    log.info("Trinity manifest: %s", L.reports / "trinity_sample_manifest.tsv")
    any_bad = summary["n_failed"] > 0 or any(v != "done" for v in mqc_status.values())
    return 1 if any_bad else 0


def dry_run_report(samples, ctx, L, log) -> None:
    cfg, tools, flags = ctx["cfg"], ctx["tools"], ctx["flags"]
    log.info("DRY RUN: nothing will be executed or written (except this log).")
    for s in samples:
        runner_state = (L.state / f"{s.name}.json")
        done = {}
        if runner_state.exists():
            from .utils import StateStore
            st = StateStore(runner_state)
            done = {k: st.is_done(k) for k in ASSAYS[cfg["assay"]]["sample_stages"]}
        log.info("---- %s (%s), expected layout %s ----", s.name, s.accession, s.expected_layout or "unknown (from data)")
        for stg in ASSAYS[cfg["assay"]]["sample_stages"]:
            action = "run"
            if stg == "download" and flags["skip_download"]:
                action = "skip (--skip-download)"
            elif stg == "raw_fastqc" and flags["skip_raw_qc"]:
                action = "skip (--skip-raw-qc)"
            elif stg in SampleRunner.AFTER_TRIM and flags["skip_trimming"]:
                action = "skip (--skip-trimming)"
            elif stg == "trimmed_fastqc" and flags["skip_final_qc"]:
                action = "skip (--skip-final-qc)"
            elif done.get(stg) and not flags["force"] and (stg in ("download", "extract") or flags["resume"]):
                action = "reuse (completed, outputs verified)"
            log.info("  %-20s %s", stg, action)
        sra = L.sra / s.accession / f"{s.accession}.sra"
        log.info("  cmd: %s", cmd_to_str(prefetch_cmd(tools, s.accession, L.sra, cfg, flags["force"])))
        log.info("  cmd: %s", cmd_to_str(vdb_validate_cmd(tools, sra)))
        log.info("  cmd: %s", cmd_to_str(fasterq_cmd(tools, sra, L.temp / s.name / "fasterq_out",
                                                     L.temp / s.name / "fasterq_tmp", ctx["threads_per_job"], cfg)))
        paired = s.expected_layout != "SINGLE"
        adir = Path(ctx["adapter_dir"]) if ctx["adapter_dir"] else Path("<adapter_dir>")
        ad = adir / (cfg["trimmomatic"]["adapter_pe"] if paired else cfg["trimmomatic"]["adapter_se"])
        log.info("  trimmomatic %s steps: %s", "PE" if paired else "SE", " ".join(trim_steps(cfg, ad, paired)))
