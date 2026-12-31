"""SRA download (prefetch), validation (vdb-validate) and FASTQ extraction (fasterq-dump)."""

from __future__ import annotations

import re
import shutil
import time
from pathlib import Path

from .utils import PipelineError, free_bytes, human_bytes, run_cmd

VDB_BAD_PATTERNS = re.compile(r"(is corrupt|could not be|not consistent|checksum mismatch|failed|error:|err:)",
                              re.IGNORECASE)


# ------------------------------- command builders (also used by --dry-run) ------------------------
def prefetch_cmd(tools: dict, acc: str, sra_dir: Path, cfg: dict, force: bool) -> list:
    cmd = [tools["prefetch"] or "prefetch", acc, "--output-directory", sra_dir,
           "--max-size", cfg["download"]["max_size"]]
    if force:
        cmd += ["--force", "all"]
    cmd += list(cfg["download"].get("prefetch_extra_args") or [])
    return cmd


def vdb_validate_cmd(tools: dict, sra_path: Path) -> list:
    return [tools["vdb_validate"] or "vdb-validate", sra_path]


def fasterq_cmd(tools: dict, sra_path: Path, outdir: Path, tmpdir: Path, threads: int, cfg: dict) -> list:
    e = cfg["extraction"]
    cmd = [tools["fasterq_dump"] or "fasterq-dump", sra_path,
           f"--{e['split_mode']}", "--threads", max(1, threads), "--temp", tmpdir,
           "--outdir", outdir, "--force"]
    if e.get("skip_technical", True):
        cmd.append("--skip-technical")
    if e.get("fasterq_mem"):
        cmd += ["--mem", e["fasterq_mem"]]
    cmd += list(e.get("extra_args") or [])
    return cmd


# ------------------------------- helpers ------------------------------------------------------------
def locate_sra(acc: str, sra_dir: Path) -> Path | None:
    for cand in (sra_dir / acc / f"{acc}.sra", sra_dir / acc / f"{acc}.sralite",
                 sra_dir / f"{acc}.sra", sra_dir / f"{acc}.sralite"):
        if cand.is_file() and cand.stat().st_size > 0:
            return cand
    return None


def check_disk(path: Path, needed_bytes: int, min_free_gb: float, what: str, logger) -> None:
    free = free_bytes(path)
    need = max(needed_bytes, int(min_free_gb * 1024 ** 3))
    logger.info("Disk check (%s) at %s: free %s, required %s", what, path, human_bytes(free), human_bytes(need))
    if free < need:
        raise PipelineError(f"Insufficient disk space for {what} at {path}: free {human_bytes(free)}, "
                            f"need ~{human_bytes(need)} (adjust disk.min_free_gb / disk.extract_multiplier "
                            f"or free space)")


def estimated_sra_bytes(ncbi_meta: dict) -> int | None:
    try:
        mb = float(ncbi_meta.get("size_MB") or "")
        return int(mb * 1024 * 1024)
    except ValueError:
        return None


# ------------------------------- stages -------------------------------------------------------------
def download_sra(acc: str, sra_dir: Path, tools: dict, cfg: dict, logger, log_dir: Path,
                 force: bool, est_bytes: int | None, dl_semaphore=None) -> Path:
    """prefetch with retries; each attempt is followed by vdb-validate. Returns the validated SRA path."""
    retries = int(cfg["download"]["retries"])
    wait = float(cfg["download"]["retry_wait_s"])
    sra_dir.mkdir(parents=True, exist_ok=True)
    if cfg["disk"]["check"]:
        check_disk(sra_dir, int((est_bytes or 0) * 1.1), cfg["disk"]["min_free_gb"], "SRA download", logger)
    last_err = ""
    for attempt in range(1, retries + 1):
        logger.info("prefetch %s attempt %d/%d", acc, attempt, retries)
        if dl_semaphore is not None:
            dl_semaphore.acquire()
        try:
            res = run_cmd(prefetch_cmd(tools, acc, sra_dir, cfg, force and attempt == 1), logger,
                          log_prefix=log_dir / f"prefetch.attempt{attempt}", check=False)
        finally:
            if dl_semaphore is not None:
                dl_semaphore.release()
        sra = locate_sra(acc, sra_dir)
        if res.ok and sra:
            if not cfg["download"].get("validate", True):
                return sra
            ok, msg = validate_sra(sra, tools, logger, log_dir / f"vdb-validate.attempt{attempt}")
            if ok:
                return sra
            last_err = f"vdb-validate failed: {msg}"
            logger.error("%s: %s; removing the corrupt file and retrying", acc, last_err)
            sra.unlink(missing_ok=True)
            force = True  # next prefetch must not trust a partial/corrupt local copy
        else:
            text = res.stderr_tail + "\n" + res.stdout_tail
            last_err = f"prefetch exit {res.returncode}: {text.strip()[-600:]}"
            if re.search(r"(not found|cannot resolve|invalid accession|no data|does not exist)", text, re.I):
                raise PipelineError(f"{acc}: accession could not be resolved by NCBI ({last_err})")
        if attempt < retries:
            logger.warning("Retrying %s in %.0f s", acc, wait * attempt)
            time.sleep(wait * attempt)
    raise PipelineError(f"{acc}: download failed after {retries} attempts. Last error: {last_err}")


def validate_sra(sra: Path, tools: dict, logger, log_prefix: Path) -> tuple[bool, str]:
    res = run_cmd(vdb_validate_cmd(tools, sra), logger, log_prefix=log_prefix, check=False)
    text = (res.stderr_tail or "") + "\n" + (res.stdout_tail or "")
    if not res.ok:
        return False, f"exit {res.returncode}: {text.strip()[-500:]}"
    bad = [ln for ln in text.splitlines() if VDB_BAD_PATTERNS.search(ln)]
    if bad:
        return False, "; ".join(bad[:5])
    return True, "consistent"


def extract_fastq(acc: str, sra: Path, raw_tmp: Path, tmp_dir: Path, tools: dict, cfg: dict,
                  threads: int, logger, log_dir: Path) -> dict:
    """Run fasterq-dump; return {'R1','R2','SE','orphans','technical': [paths]} of uncompressed FASTQs."""
    if raw_tmp.exists():
        shutil.rmtree(raw_tmp)
    raw_tmp.mkdir(parents=True)
    tmp_dir.mkdir(parents=True, exist_ok=True)
    if cfg["disk"]["check"]:
        need = int(sra.stat().st_size * float(cfg["disk"]["extract_multiplier"]))
        check_disk(raw_tmp, need, cfg["disk"]["min_free_gb"], "FASTQ extraction", logger)
    run_cmd(fasterq_cmd(tools, sra, raw_tmp, tmp_dir, threads, cfg), logger,
            log_prefix=log_dir / "fasterq-dump")
    stem = sra.name.rsplit(".", 1)[0]
    files = {p.name: p for p in raw_tmp.glob("*.fastq")}
    out = {"R1": None, "R2": None, "SE": None, "orphans": None, "technical": []}
    r1, r2, r0 = files.get(f"{stem}_1.fastq"), files.get(f"{stem}_2.fastq"), files.get(f"{stem}.fastq")
    extra = sorted(p for n, p in files.items() if re.match(rf"{re.escape(stem)}_[3-9]\.fastq$", n))
    if r1 and r2:
        out["R1"], out["R2"] = r1, r2
        out["orphans"] = r0  # split-3 unmated reads, kept separately, never mixed into pairs
    elif r1 and not r2:
        out["SE"] = r1
        if r0:
            raise PipelineError(f"{acc}: unexpected fasterq-dump outputs {sorted(files)}")
    elif r0:
        out["SE"] = r0
    else:
        raise PipelineError(f"{acc}: fasterq-dump produced no FASTQ files (found: {sorted(files)})")
    out["technical"] = extra
    for k in ("R1", "R2", "SE"):
        if out[k] is not None and out[k].stat().st_size == 0:
            raise PipelineError(f"{acc}: extracted file {out[k]} is empty")
    return out
