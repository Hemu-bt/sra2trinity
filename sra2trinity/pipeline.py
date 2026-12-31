"""Per-sample stage execution with resume support, plus the multi-sample orchestrator."""

from __future__ import annotations

import json
import logging
import multiprocessing as mp
import os
import shutil
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path

from . import __version__
from .accessions import Sample
from .assays import ALL_STAGES, ASSAYS, MGI_PLATFORMS, check_run_against_assay, norm_platform
from .download import download_sra, extract_fastq, locate_sra, estimated_sra_bytes
from .fastq import (compress_fastq, normalize_pair_headers, scan_pair, scan_single, seqkit_scan,
                    trinity_header_assessment)
from .qc import run_fastqc
from .trimming import choose_adapter, run_trimmomatic, trimmomatic_cmd
from .utils import PipelineError, StateStore, link_or_copy, md5sum, now_iso, setup_logger

STAGES = ALL_STAGES
ACQUISITION = {"download", "extract"}  # reused when valid unless --force (never re-downloaded silently)

_DL_SEMAPHORE = None


def _init_worker(sem):
    global _DL_SEMAPHORE
    _DL_SEMAPHORE = sem


# --------------------------------------------------------------------------------------------------
class Layout:
    """All output paths for one project directory."""

    def __init__(self, outdir: Path):
        o = Path(outdir).resolve()
        self.root = o
        self.input = o / "input"
        self.sra = o / "sra"
        self.raw = o / "fastq" / "raw"
        self.trim_paired = o / "fastq" / "trimmed" / "paired"
        self.trim_unpaired = o / "fastq" / "trimmed" / "unpaired"
        self.trim_single = o / "fastq" / "trimmed" / "single"
        self.qc_raw_fastqc = o / "QC" / "Raw" / "FastQC"
        self.qc_raw_multiqc = o / "QC" / "Raw" / "MultiQC"
        self.qc_trim_fastqc = o / "QC" / "Trimmed" / "FastQC"
        self.qc_trim_multiqc = o / "QC" / "Trimmed" / "MultiQC"
        self.qc_trim_logs = o / "QC" / "Trimmed" / "Trimmomatic"
        self.qc_trim_custom = o / "QC" / "Trimmed" / "custom_content"
        self.trinity = o / "Trinity_Input"
        self.reports = o / "reports"
        self.per_sample = o / "reports" / "per_sample"
        self.logs = o / "logs"
        self.state = o / "logs" / "state"
        self.temp = o / "temp"
        self.config = o / "config"
        # created on demand
        self.qc_assembly = o / "QC" / "Assembly"
        self.qc_strand = o / "QC" / "Strandedness"
        self.trinity_out = o / "trinity_assembly"
        self.quant = o / "quant"

    COMMON = ("input", "sra", "raw", "reports", "per_sample", "logs", "state", "temp", "config")

    def create(self, assay: str = "rnaseq") -> None:
        names = list(self.COMMON)
        if ASSAYS[assay]["read_type"] == "short":
            names += ["trim_paired", "trim_unpaired", "trim_single", "qc_raw_fastqc", "qc_raw_multiqc",
                      "qc_trim_fastqc", "qc_trim_multiqc", "qc_trim_logs", "qc_trim_custom"]
        if assay == "rnaseq":
            names += ["trinity"]
        for n in names:
            getattr(self, n).mkdir(parents=True, exist_ok=True)


# --------------------------------------------------------------------------------------------------
class SampleRunner:
    def __init__(self, sample: Sample, ctx: dict):
        self.s = sample
        self.ctx = ctx
        self.cfg = ctx["cfg"]
        self.tools = ctx["tools"]
        self.L = Layout(ctx["outdir"])
        self.flags = ctx["flags"]
        self.threads = ctx["threads_per_job"]
        self.name = sample.name
        self.cmd_logs = self.L.logs / "commands" / self.name
        self.cmd_logs.mkdir(parents=True, exist_ok=True)
        self.log = setup_logger(f"sample.{self.name}",
                                [self.L.logs / "samples" / f"{self.name}.log", ctx["master_log"]],
                                console=ctx.get("console", True))
        self.state = StateStore(self.L.state / f"{self.name}.json")
        self.state.data.update({"sample": self.name, "accession": sample.accession})
        self.dirty = False   # once a stage really runs, every later stage must run again
        self.pigz = self.tools.get("pigz")
        self.assay = self.cfg["assay"]
        self.state.data["assay"] = self.assay
        self.soft_warnings: list[str] = []
        eng = self.cfg["validation"]["engine"]
        if eng == "auto":
            eng = "python" if self.assay == "rnaseq" else "seqkit"
        if eng == "seqkit" and not self.tools.get("seqkit"):
            eng = "python"
        self.engine = eng

    def platform(self) -> str:
        return norm_platform(self.s.ncbi_meta.get("Platform") or self.s.user_meta.get("platform", ""))

    def model(self) -> str:
        return self.s.ncbi_meta.get("Model") or self.s.user_meta.get("model", "")

    # ---- stage control -------------------------------------------------------------------------
    def should_skip(self, stage: str) -> bool:
        if self.flags["force"]:
            return False
        if stage in ACQUISITION:
            return self.state.is_done(stage) and not self.dirty
        return self.flags["resume"] and not self.dirty and self.state.is_done(stage)

    def run_stage(self, stage: str, func, skip_reason: str | None = None, critical: bool = True):
        if skip_reason:
            self.log.info("[%s] skipped: %s", stage, skip_reason)
            self.state.set_stage(stage, "skipped", skip_reason)
            return None
        if self.should_skip(stage):
            self.log.info("[%s] already completed and outputs verified; skipping (resume)", stage)
            return self.state.extra(stage)
        self.dirty = True
        started = now_iso()
        self.state.set_stage(stage, "running", started=started)
        self.log.info("[%s] started", stage)
        try:
            outputs, extra, msg = func()
        except Exception as exc:  # noqa: BLE001
            msg = str(exc) if isinstance(exc, PipelineError) else f"{type(exc).__name__}: {exc}"
            self.log.error("[%s] FAILED: %s", stage, msg)
            if not isinstance(exc, PipelineError):
                self.log.debug(traceback.format_exc())
                (self.cmd_logs / f"{stage}.traceback.txt").write_text(traceback.format_exc())
            if not critical:
                self.log.warning("[%s] optional stage failed; sample continues: %s", stage, msg)
                self.state.set_stage(stage, "warning", msg, started=started)
                self.soft_warnings.append(f"{stage}: {msg[:300]}")
                return None
            self.state.set_stage(stage, "failed", msg, started=started)
            raise PipelineError(f"{stage}: {msg}") from exc
        self.state.set_stage(stage, "done", msg or "", outputs=outputs or [], extra=extra or {},
                             started=started)
        self.log.info("[%s] done%s", stage, f": {msg}" if msg else "")
        return extra or {}

    # ---- file naming -----------------------------------------------------------------------------
    def raw_files(self) -> dict:
        n = self.name
        return {"R1": self.L.raw / f"{n}_R1.fastq.gz", "R2": self.L.raw / f"{n}_R2.fastq.gz",
                "SE": self.L.raw / f"{n}_SE.fastq.gz", "orphans": self.L.raw / f"{n}_orphans.fastq.gz"}

    def trimmed_files(self) -> dict:
        n = self.name
        return {"R1P": self.L.trim_paired / f"{n}_R1.paired.fastq.gz",
                "R2P": self.L.trim_paired / f"{n}_R2.paired.fastq.gz",
                "R1U": self.L.trim_unpaired / f"{n}_R1.unpaired.fastq.gz",
                "R2U": self.L.trim_unpaired / f"{n}_R2.unpaired.fastq.gz",
                "SE": self.L.trim_single / f"{n}_SE.trimmed.fastq.gz"}

    def layout(self) -> str:
        return self.state.data.get("layout", "")

    # ---- stages ----------------------------------------------------------------------------------
    def st_download(self):
        acc = self.s.accession
        if not self.flags["force"] and self.state.is_done("extract"):
            return [], {"note": "raw FASTQ already extracted"}, "raw FASTQ present; download not needed"
        sra = download_sra(acc, self.L.sra, self.tools, self.cfg, self.log, self.cmd_logs,
                           self.flags["force"], estimated_sra_bytes(self.s.ncbi_meta), _DL_SEMAPHORE)
        extra = {"sra_path": str(sra), "sra_bytes": sra.stat().st_size}
        if self.cfg["checksums"]["sra"]:
            extra["sra_md5"] = md5sum(sra)
        return [sra], extra, f"validated {sra.name}"

    def _existing_raw(self) -> dict | None:
        rf = self.raw_files()
        if rf["R1"].exists() and rf["R2"].exists():
            return {"layout": "PAIRED", "files": [rf["R1"], rf["R2"]]}
        if rf["SE"].exists():
            return {"layout": "SINGLE", "files": [rf["SE"]]}
        return None

    def st_extract(self):
        rf = self.raw_files()
        sra = locate_sra(self.s.accession, self.L.sra)
        if sra is None:
            existing = self._existing_raw()
            if existing and self.flags["skip_download"]:
                self.log.info("Using pre-existing raw FASTQ files: %s", [str(p) for p in existing["files"]])
                layout = existing["layout"]
                outs = existing["files"]
                self._check_layout(layout)
                self.state.data["layout"] = layout
                extra = {"layout": layout, "source": "pre-existing FASTQ"}
                if self.cfg["checksums"]["raw_fastq"]:
                    extra["md5"] = {p.name: md5sum(p) for p in outs}
                return outs, extra, f"{layout} (pre-existing files)"
            raise PipelineError(f"No SRA file for {self.s.accession} in {self.L.sra}"
                                + (" and no pre-existing raw FASTQ (--skip-download)" if self.flags["skip_download"] else ""))
        tmp_out = self.L.temp / self.name / "fasterq_out"
        tmp_fq = self.L.temp / self.name / "fasterq_tmp"
        got = extract_fastq(self.s.accession, sra, tmp_out, tmp_fq, self.tools, self.cfg, self.threads,
                            self.log, self.cmd_logs)
        layout = "PAIRED" if got["R1"] and got["R2"] else "SINGLE"
        self._check_layout(layout)
        level = int(self.cfg["extraction"]["compression_level"])
        mapping = ([("R1", rf["R1"]), ("R2", rf["R2"])] if layout == "PAIRED" else [("SE", rf["SE"])])
        if got.get("orphans"):
            mapping.append(("orphans", rf["orphans"]))
        outs = [dst for _k, dst in mapping]
        # compress R1 and R2 (and orphans) concurrently, splitting the thread budget
        n_par = max(1, min(len(mapping), self.threads))
        t_each = max(1, self.threads // n_par)
        with ThreadPoolExecutor(max_workers=n_par) as ex:
            futs = [ex.submit(compress_fastq, got[key], dst, self.pigz, t_each, level, self.log,
                              self.cmd_logs / f"compress_{key}") for key, dst in mapping]
            for f in futs:
                f.result()
        for i, tech in enumerate(got["technical"], 3):
            dst = self.L.raw / f"{self.name}_read{i}.fastq.gz"
            compress_fastq(tech, dst, self.pigz, self.threads, level, self.log, self.cmd_logs / f"compress_read{i}")
            self.log.warning("Additional read file %s kept separately as %s (not used)", tech.name, dst.name)
        # remove uncompressed copies only after every compressed file passed its integrity test
        if self.cfg["cleanup"]["remove_uncompressed"]:
            for p in tmp_out.glob("*.fastq"):
                p.unlink()
        self.state.data["layout"] = layout
        extra = {"layout": layout, "source": str(sra), "orphan_file": str(rf["orphans"]) if got.get("orphans") else ""}
        if self.cfg["checksums"]["raw_fastq"]:
            extra["md5"] = {p.name: md5sum(p) for p in outs}
        return outs, extra, layout

    def _check_layout(self, detected: str) -> None:
        exp = self.s.expected_layout
        if exp and exp != detected:
            msg = (f"Library layout conflict: metadata says {exp} but extracted data is {detected}")
            if self.cfg["metadata"]["layout_conflict"] == "fail":
                raise PipelineError(msg + " (set metadata.layout_conflict: trust_data to override)")
            self.log.warning(msg + "; trusting the data")

    def st_raw_validation(self):
        rf = self.raw_files()
        layout = self.layout() or self.state.extra("extract").get("layout")
        self.state.data["layout"] = layout
        files = [rf["R1"], rf["R2"]] if layout == "PAIRED" else [rf["SE"]]
        for f in files:
            if not f.exists() or f.stat().st_size == 0:
                raise PipelineError(f"raw file missing or empty: {f}")
        # the scan decompresses every byte (pigz/seqkit verify the gzip CRC), so no separate gzip -t
        scan = self.scan(files)
        issues, notes = trinity_header_assessment(scan, layout == "PAIRED")
        orphan_reads = 0
        if rf["orphans"].exists():
            orphan_reads = scan_single(rf["orphans"], self.pigz).stats[0].reads
        out = {"layout": layout, "stats": [s.to_json() for s in scan.stats], "errors": scan.errors,
               "warnings": scan.warnings, "pairs_checked": scan.pairs_checked, "header_notes": notes,
               "orphan_reads_from_sra": orphan_reads}
        (self.L.per_sample / f"{self.name}.raw_validation.json").write_text(json.dumps(out, indent=1))
        for w in scan.warnings:
            self.log.warning(w)
        for n in notes:
            self.log.info("Header inspection: %s", n)
        if scan.errors:
            raise PipelineError("raw FASTQ validation failed: " + " | ".join(scan.errors))
        msg = f"{layout}; " + ", ".join(f"{Path(s.path).name}={s.reads:,} reads" for s in scan.stats)
        if layout == "PAIRED":
            msg += f"; {scan.pairs_checked:,} pairs ID-matched"
        return files, out, msg

    def scan(self, files: list):
        """Validate 1 (single) or 2 (paired) FASTQ files with the configured engine."""
        if self.engine == "seqkit":
            self.log.info("Validation engine: seqkit (counts for all records, IDs for the first %s pairs)",
                          f"{int(self.cfg['validation']['pairing_sample_n']):,}")
            return seqkit_scan(files, self.tools["seqkit"], self.threads, self.pigz,
                               int(self.cfg["validation"]["pairing_sample_n"]))
        check_n = None if self.cfg["validation"]["pairing_check"] == "full" else int(self.cfg["validation"]["pairing_sample_n"])
        if len(files) == 2:
            return scan_pair(files[0], files[1], self.pigz, check_n)
        return scan_single(files[0], self.pigz)

    def st_raw_fastqc(self):
        rf = self.raw_files()
        files = [rf["R1"], rf["R2"]] if self.layout() == "PAIRED" else [rf["SE"]]
        outdir = self.L.qc_raw_fastqc / self.name
        res = run_fastqc(files, outdir, self.tools, self.cfg, min(self.threads, len(files)), self.log,
                         self.cmd_logs / "fastqc_raw")
        outs = [Path(r["zip"]) for r in res] + [Path(r["html"]) for r in res]
        return outs, {"reports": res}, self._fastqc_msg(res)

    def _fastqc_msg(self, res: list) -> str:
        parts = []
        for r in res:
            warn = [m for m, s in r["modules"].items() if s == "WARN"]
            fail = [m for m, s in r["modules"].items() if s == "FAIL"]
            parts.append(f"{Path(r['file']).name}: {len(warn)} WARN, {len(fail)} FAIL")
            if fail:
                self.log.warning("FastQC FAIL modules for %s: %s", Path(r["file"]).name, ", ".join(fail))
            if warn:
                self.log.info("FastQC WARN modules for %s: %s", Path(r["file"]).name, ", ".join(warn))
        if self.cfg["validation"]["fail_on_fastqc_fail"] and any(
                s == "FAIL" for r in res for s in r["modules"].values()):
            raise PipelineError("FastQC reported FAIL modules and validation.fail_on_fastqc_fail is true")
        return "; ".join(parts)

    def st_trimming(self):
        paired = self.layout() == "PAIRED"
        rf, tf = self.raw_files(), self.trimmed_files()
        raw_fqc = self.state.extra("raw_fastqc").get("reports") if self.state.is_done("raw_fastqc") else None
        adir = Path(self.ctx["adapter_dir"]) if self.ctx.get("adapter_dir") else None
        adapter, reason = choose_adapter(self.cfg, adir, paired, raw_fqc, self.log,
                                         platform=self.platform())
        tmp = self.L.temp / self.name / "trim"
        if tmp.exists():
            shutil.rmtree(tmp)
        tmp.mkdir(parents=True)
        summary = self.L.qc_trim_logs / f"{self.name}.trimmomatic.summary.txt"
        self.L.qc_trim_logs.mkdir(parents=True, exist_ok=True)
        log_path = self.L.qc_trim_logs / f"{self.name}.trimmomatic.log"
        if paired:
            outs_tmp = [tmp / tf[k].name for k in ("R1P", "R1U", "R2P", "R2U")]
            cmd = trimmomatic_cmd(self.tools, self.cfg, self.threads, self.ctx["java_mem"],
                                  [rf["R1"], rf["R2"]], outs_tmp, summary, adapter, True)
        else:
            outs_tmp = [tmp / tf["SE"].name]
            cmd = trimmomatic_cmd(self.tools, self.cfg, self.threads, self.ctx["java_mem"],
                                  [rf["SE"]], outs_tmp, summary, adapter, False)
        summ = run_trimmomatic(cmd, self.log, log_path, summary)
        finals = ([tf["R1P"], tf["R1U"], tf["R2P"], tf["R2U"]] if paired else [tf["SE"]])
        for src, dst in zip(outs_tmp, finals):
            if not src.exists():
                raise PipelineError(f"Trimmomatic output missing: {src}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(src, dst)
        extra = {"summary": summ, "adapter": str(adapter), "adapter_reason": reason,
                 "command": [str(c) for c in cmd]}
        if paired:
            msg = (f"input pairs {summ.get('Input Read Pairs')}, both surviving {summ.get('Both Surviving Reads')}"
                   f" ({summ.get('Both Surviving Read Percent')}%), dropped {summ.get('Dropped Reads')}")
        else:
            msg = f"input {summ.get('Input Reads')}, surviving {summ.get('Surviving Reads')}"
        return finals + [log_path, summary], extra, msg

    def st_trimmed_validation(self):
        paired = self.layout() == "PAIRED"
        tf = self.trimmed_files()
        summ = self.state.extra("trimming").get("summary", {})
        raw = self.state.extra("raw_validation")
        raw_reads = [s["reads"] for s in raw.get("stats", [])]
        errors, warns = [], []
        res: dict = {"layout": self.layout()}
        files = [tf["R1P"], tf["R2P"], tf["R1U"], tf["R2U"]] if paired else [tf["SE"]]
        for f in files:
            if not f.exists():
                raise PipelineError(f"trimmed file missing: {f}")
        if paired:
            sp = self.scan([tf["R1P"], tf["R2P"]])
            u1 = self.scan([tf["R1U"]])
            u2 = self.scan([tf["R2U"]])
            # empty unpaired files are legitimate
            u_err = [e for e in u1.errors + u2.errors if "contains no reads" not in e]
            errors += sp.errors + u_err
            warns += sp.warnings
            n_pairs = sp.stats[0].reads
            n_u1, n_u2 = u1.stats[0].reads, u2.stats[0].reads
            if n_pairs == 0:
                errors.append("no read pairs survived trimming")
            exp = {"Both Surviving Reads": n_pairs, "Forward Only Surviving Reads": n_u1,
                   "Reverse Only Surviving Reads": n_u2}
            for k, v in exp.items():
                if k in summ and int(summ[k]) != v:
                    errors.append(f"read count mismatch for '{k}': Trimmomatic {summ[k]} vs file {v}")
            in_pairs = int(summ.get("Input Read Pairs", -1))
            if raw_reads and in_pairs != raw_reads[0]:
                errors.append(f"Trimmomatic input pairs {in_pairs} != raw pairs {raw_reads[0]}")
            dropped = int(summ.get("Dropped Reads", 0))
            if in_pairs >= 0 and n_pairs + n_u1 + n_u2 + dropped != in_pairs:
                errors.append(f"read accounting does not add up: {n_pairs}+{n_u1}+{n_u2}+{dropped} != {in_pairs}")
            issues, notes = trinity_header_assessment(sp, True)
            errors += issues if sp.ok else []
            res.update({"paired": [s.to_json() for s in sp.stats], "unpaired_R1": u1.stats[0].to_json(),
                        "unpaired_R2": u2.stats[0].to_json(), "pairs_checked": sp.pairs_checked,
                        "header_notes": notes})
            msg = f"{n_pairs:,} pairs ID-matched; unpaired R1={n_u1:,} R2={n_u2:,}"
        else:
            ss = self.scan([tf["SE"]])
            errors += ss.errors
            warns += ss.warnings
            n = ss.stats[0].reads
            if "Surviving Reads" in summ and int(summ["Surviving Reads"]) != n:
                errors.append(f"surviving reads mismatch: Trimmomatic {summ['Surviving Reads']} vs file {n}")
            if raw_reads and int(summ.get("Input Reads", -1)) != raw_reads[0]:
                errors.append(f"Trimmomatic input reads {summ.get('Input Reads')} != raw reads {raw_reads[0]}")
            if raw_reads and n + int(summ.get("Dropped Reads", 0)) != raw_reads[0]:
                errors.append("read accounting does not add up for single-end trimming")
            res.update({"single": ss.stats[0].to_json()})
            msg = f"{n:,} reads"
        res["errors"], res["warnings"] = errors, warns
        (self.L.per_sample / f"{self.name}.trimmed_validation.json").write_text(json.dumps(res, indent=1))
        for w in warns:
            self.log.warning(w)
        if errors:
            raise PipelineError("trimmed FASTQ validation failed: " + " | ".join(errors))
        return files, res, msg

    def st_trimmed_fastqc(self):
        tf = self.trimmed_files()
        files = ([tf["R1P"], tf["R2P"], tf["R1U"], tf["R2U"]] if self.layout() == "PAIRED" else [tf["SE"]])
        tv = self.state.extra("trimmed_validation")
        nonempty = []
        for f in files:
            empty = False
            if f == tf["R1U"]:
                empty = tv.get("unpaired_R1", {}).get("reads", 1) == 0
            elif f == tf["R2U"]:
                empty = tv.get("unpaired_R2", {}).get("reads", 1) == 0
            if empty:
                self.log.info("Skipping FastQC for empty file %s", f.name)
            else:
                nonempty.append(f)
        res = run_fastqc(nonempty, self.L.qc_trim_fastqc / self.name, self.tools, self.cfg,
                         min(self.threads, len(nonempty)), self.log, self.cmd_logs / "fastqc_trimmed")
        outs = [Path(r["zip"]) for r in res] + [Path(r["html"]) for r in res]
        return outs, {"reports": res}, self._fastqc_msg(res)

    def st_statistics(self):
        from .reports import sample_statistics
        row, lengths = sample_statistics(self.name, self.s.accession, self.state)
        p = self.L.per_sample / f"{self.name}.statistics.json"
        p.write_text(json.dumps({"row": row, "length_distribution": lengths}, indent=1))
        return [p], {"row": row, "length_distribution": lengths}, (
            f"{row.get('Pct_reads_retained', '')}% reads retained")

    def st_trinity_prep(self):
        paired = self.layout() == "PAIRED"
        tf = self.trimmed_files()
        mode = self.cfg["trinity_input"]["link_mode"]
        hdr_mode = self.cfg["headers"]["trinity_header_mode"]
        T = self.L.trinity
        T.mkdir(parents=True, exist_ok=True)
        outs, extra = [], {"layout": self.layout(), "header_mode": hdr_mode}
        if paired:
            left, right = T / tf["R1P"].name, T / tf["R2P"].name
            if hdr_mode == "append_mate_suffix":
                n = normalize_pair_headers(tf["R1P"], tf["R2P"], left, right, self.pigz,
                                           self.cfg["headers"]["keep_comment"], self.threads)
                self.log.info("Wrote %d header-normalised pairs to Trinity_Input", n)
                extra["method"] = "normalised copy"
            else:
                extra["method"] = link_or_copy(tf["R1P"], left, mode)
                link_or_copy(tf["R2P"], right, mode)
            tv = self.state.extra("trimmed_validation")
            expected = tv.get("paired", [{}])[0].get("reads")
            same = all(_same_file(a, b) for a, b in ((left, tf["R1P"]), (right, tf["R2P"])))
            if same and expected is not None:
                # hard link to the very file validated in trimmed_validation: no need to read it again
                n_pairs, notes = expected, tv.get("header_notes", []) + ["identical file (hard link) to validated trimmed output"]
            else:
                # copy, symlink or normalised headers: check exactly the files Trinity will read
                scan = self.scan([left, right])
                issues, notes = trinity_header_assessment(scan, True)
                if issues:
                    raise PipelineError("Trinity input check failed: " + "; ".join(issues + scan.errors))
                n_pairs = scan.stats[0].reads
                if expected is not None and n_pairs != expected:
                    raise PipelineError(f"Trinity input has {n_pairs} pairs, expected {expected}")
            outs = [left, right]
            extra.update({"left": str(left), "right": str(right), "pairs": n_pairs, "notes": notes})
            if self.cfg["trinity_input"]["include_unpaired"]:
                ul = T / "unpaired"
                for k in ("R1U", "R2U"):
                    link_or_copy(tf[k], ul / tf[k].name, mode)
                extra["unpaired_dir"] = str(ul)
            msg = f"{n_pairs:,} pairs ready ({extra['method']})"
        else:
            se = T / tf["SE"].name
            extra["method"] = link_or_copy(tf["SE"], se, mode)
            expected = self.state.extra("trimmed_validation").get("single", {}).get("reads")
            if _same_file(se, tf["SE"]) and expected is not None:
                n = expected
            else:
                scan = self.scan([se])
                if scan.errors:
                    raise PipelineError("Trinity input check failed: " + "; ".join(scan.errors))
                n = scan.stats[0].reads
            outs = [se]
            extra.update({"single": str(se), "reads": n})
            msg = f"{n:,} single-end reads ready ({extra['method']})"
        return outs, extra, msg

    def st_cleanup(self):
        removed = []
        tmp = self.L.temp / self.name
        if self.cfg["cleanup"]["remove_temp"] and not self.flags["keep_temp"] and tmp.exists():
            shutil.rmtree(tmp)
            removed.append(str(tmp))
        if (self.cfg["cleanup"]["remove_sra_after_extraction"] and not self.flags["keep_sra"]):
            sra = locate_sra(self.s.accession, self.L.sra)
            if sra:
                shutil.rmtree(sra.parent) if sra.parent.name == self.s.accession else sra.unlink()
                removed.append(str(sra))
        return [], {"removed": removed}, f"removed {len(removed)} item(s)" if removed else "nothing removed"

    # ---- assay-specific stages (implemented in their own modules) -------------------------------
    def st_strandedness(self):
        from .rnaseq_extra import st_strandedness
        return st_strandedness(self)

    # ---- driver ----------------------------------------------------------------------------------
    SOFT_STAGES = {"strandedness"}
    AFTER_TRIM = {"trimming", "trimmed_validation", "trimmed_fastqc", "statistics", "strandedness",
                  "trinity_prep"}

    def skip_reason(self, stage: str) -> str | None:
        f = self.flags
        if stage == "download" and f["skip_download"]:
            return "--skip-download"
        if stage == "raw_fastqc" and f["skip_raw_qc"]:
            return "--skip-raw-qc"
        if stage in self.AFTER_TRIM and f["skip_trimming"]:
            return "--skip-trimming"
        if stage == "trimmed_fastqc" and f["skip_final_qc"]:
            return "--skip-final-qc"
        if stage == "strandedness" and not self.cfg["rnaseq"]["reference_transcripts"]:
            return "no rnaseq.reference_transcripts (strandedness is reported after --assemble instead)"
        return None

    def assay_check(self) -> None:
        nm = self.s.ncbi_meta
        errs, warns = check_run_against_assay(self.assay, self.platform(),
                                              nm.get("LibraryStrategy", ""), nm.get("LibrarySource", ""))
        if self.cfg["platform"]["strategy_mismatch"] == "fail":
            errs, warns = errs + warns, []
        for w in warns:
            self.log.warning("Assay check: %s", w)
            self.soft_warnings.append(f"assay_check: {w}")
        if errs:
            msg = "; ".join(errs)
            if self.cfg["platform"]["mismatch"] == "fail":
                self.state.set_stage("assay_check", "failed", msg)
                raise PipelineError(f"assay_check: {msg}")
            self.log.warning("Assay check: %s (platform.mismatch=warn)", msg)
            self.soft_warnings.append(f"assay_check: {msg}")

    def run(self) -> dict:
        f = self.flags
        self.log.info("==== Sample %s (%s) | assay: %s | platform: %s | expected layout: %s ====", self.name,
                      self.s.accession, self.assay, self.platform() or "unknown",
                      self.s.expected_layout or "unknown")
        self.state.data["status"] = "RUNNING"
        self.state.data["started"] = now_iso()
        self.state.save()
        failed_stage, message, status = "", "", "SUCCESS"
        try:
            self.assay_check()
            if (not f["skip_download"] and not self.state.is_done("extract")
                    and locate_sra(self.s.accession, self.L.sra) is None):
                self.dirty = True  # raw FASTQ must be (re)made and no SRA file is present: download again
            for stage in ASSAYS[self.assay]["sample_stages"]:
                reason = self.skip_reason(stage)
                if reason == "--skip-trimming":
                    status = "INCOMPLETE_TRIMMING_SKIPPED"
                self.run_stage(stage, getattr(self, f"st_{stage}"), reason,
                               critical=stage not in self.SOFT_STAGES)
                if stage == "extract" and not self.layout():
                    self.state.data["layout"] = self.state.extra("extract").get("layout", "")
        except PipelineError as exc:
            status = "FAILED"
            failed_stage, _, message = str(exc).partition(": ")
            self.log.error("Sample %s FAILED at stage '%s'. Temporary files kept for inspection.",
                           self.name, failed_stage)
        except Exception as exc:  # noqa: BLE001
            status, failed_stage, message = "FAILED", "internal", f"{type(exc).__name__}: {exc}"
            self.log.error("Unexpected error: %s\n%s", message, traceback.format_exc())
        self.state.data.update({"status": status, "failed_stage": failed_stage, "message": message,
                                "warnings": self.soft_warnings, "finished": now_iso()})
        self.state.save()
        self.log.info("==== Sample %s finished: %s%s ====", self.name, status,
                      f" ({len(self.soft_warnings)} warning(s))" if self.soft_warnings else "")
        return {"sample": self.name, "status": status}


def _same_file(a: Path, b: Path) -> bool:
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def process_sample(sample_dict: dict, ctx: dict) -> dict:
    sample = Sample(**sample_dict)
    try:
        return SampleRunner(sample, ctx).run()
    except Exception as exc:  # noqa: BLE001  (e.g. logger/state creation failure)
        return {"sample": sample.name, "status": "FAILED", "error": f"{type(exc).__name__}: {exc}"}


def run_samples(samples: list[Sample], ctx: dict, jobs: int, master_log: logging.Logger) -> list[dict]:
    results = []
    if jobs <= 1 or len(samples) <= 1:
        global _DL_SEMAPHORE
        _DL_SEMAPHORE = None
        for s in samples:
            results.append(process_sample(asdict(s), ctx))
        return results
    mctx = mp.get_context("spawn")
    with mctx.Manager() as manager:
        sem = manager.BoundedSemaphore(max(1, int(ctx["cfg"]["resources"]["max_concurrent_downloads"])))
        with ProcessPoolExecutor(max_workers=jobs, mp_context=mctx, initializer=_init_worker,
                                 initargs=(sem,)) as ex:
            futs = {ex.submit(process_sample, asdict(s), ctx): s for s in samples}
            for fut in as_completed(futs):
                s = futs[fut]
                try:
                    results.append(fut.result())
                except Exception as exc:  # noqa: BLE001
                    master_log.error("Worker for %s crashed: %s", s.name, exc)
                    results.append({"sample": s.name, "status": "FAILED", "error": str(exc)})
    return results
