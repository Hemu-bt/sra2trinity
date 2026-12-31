"""Shared helpers: safe subprocess execution, logging, state tracking, small file utilities."""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import logging
import os
import shlex
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence


class PipelineError(RuntimeError):
    """A critical, sample-level failure. The sample is marked FAILED and processing of it stops."""


def now_iso() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


# --------------------------------------------------------------------------------------
# Logging
# --------------------------------------------------------------------------------------
LOG_FORMAT = "%(asctime)s [%(levelname)s] [%(name)s] %(message)s"


def setup_logger(name: str, log_files: Sequence[Path], console: bool = True,
                 level: int = logging.INFO) -> logging.Logger:
    """Return a logger writing to every file in ``log_files`` (append mode) and optionally stderr."""
    logger = logging.getLogger(name)
    logger.setLevel(level)
    logger.propagate = False
    for h in list(logger.handlers):
        logger.removeHandler(h)
        h.close()
    fmt = logging.Formatter(LOG_FORMAT, datefmt="%Y-%m-%d %H:%M:%S")
    for lf in log_files:
        Path(lf).parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(lf, mode="a", encoding="utf-8")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    if console:
        sh = logging.StreamHandler()
        sh.setFormatter(fmt)
        logger.addHandler(sh)
    return logger


# --------------------------------------------------------------------------------------
# Safe subprocess execution
# --------------------------------------------------------------------------------------
@dataclass
class CmdResult:
    cmd: list
    returncode: int
    duration_s: float
    stdout_path: str | None = None
    stderr_path: str | None = None
    stdout_tail: str = ""
    stderr_tail: str = ""
    dry_run: bool = False

    @property
    def ok(self) -> bool:
        return self.returncode == 0


def _tail(path: Path | None, n_lines: int = 25) -> str:
    if not path or not Path(path).exists():
        return ""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - 16384))
            data = fh.read().decode("utf-8", errors="replace")
        return "\n".join(data.splitlines()[-n_lines:])
    except OSError:
        return ""


def cmd_to_str(cmd: Sequence) -> str:
    return shlex.join([str(c) for c in cmd])


def tool_env(exe: str, env: dict | None = None) -> dict | None:
    """If ``exe`` is an absolute path (e.g. a tool from another conda env set in the config), put its
    directory first on PATH for that process, so the tool finds its own interpreter and helper programs."""
    d = os.path.dirname(str(exe))
    if not os.path.isabs(str(exe)) or not d:
        return env
    e = dict(env if env is not None else os.environ)
    parts = e.get("PATH", "").split(os.pathsep)
    if parts and parts[0] == d:
        return e
    e["PATH"] = os.pathsep.join([d] + parts)
    return e


def run_cmd(cmd: Sequence, logger: logging.Logger, log_prefix: Path | None = None,
            cwd: Path | None = None, env: dict | None = None, check: bool = True,
            dry_run: bool = False, timeout: float | None = None,
            stdout_file: Path | None = None) -> CmdResult:
    """Run an external command WITHOUT a shell (argument list only).

    stdout/stderr are written to ``<log_prefix>.stdout`` / ``.stderr`` so that every
    command's output and exit code is captured. If ``stdout_file`` is given, stdout is
    written there instead (e.g. for decompression streams).
    """
    cmd = [str(c) for c in cmd]
    cmd_str = cmd_to_str(cmd)
    if dry_run:
        logger.info("[DRY-RUN] %s", cmd_str)
        return CmdResult(cmd, 0, 0.0, dry_run=True)

    out_path = Path(stdout_file) if stdout_file else (Path(f"{log_prefix}.stdout") if log_prefix else None)
    err_path = Path(f"{log_prefix}.stderr") if log_prefix else None
    for p in (out_path, err_path):
        if p:
            p.parent.mkdir(parents=True, exist_ok=True)

    logger.info("RUN: %s", cmd_str)
    t0 = time.time()
    out_fh = open(out_path, "wb") if out_path else subprocess.DEVNULL
    err_fh = open(err_path, "wb") if err_path else subprocess.PIPE
    try:
        proc = subprocess.run(cmd, stdout=out_fh, stderr=err_fh, cwd=cwd,
                              env=tool_env(cmd[0], env), timeout=timeout, check=False)
        rc = proc.returncode
        stderr_inline = proc.stderr.decode("utf-8", "replace") if (err_path is None and proc.stderr) else ""
    except FileNotFoundError as exc:
        rc = 127
        stderr_inline = f"Executable not found: {exc}"
    except subprocess.TimeoutExpired:
        rc = 124
        stderr_inline = f"Command timed out after {timeout} s"
    finally:
        if out_path:
            out_fh.close()
        if err_path:
            err_fh.close()
    dur = time.time() - t0
    res = CmdResult(cmd, rc, dur,
                    stdout_path=str(out_path) if out_path else None,
                    stderr_path=str(err_path) if err_path else None,
                    stdout_tail=_tail(out_path) if (out_path and not stdout_file) else "",
                    stderr_tail=_tail(err_path) if err_path else stderr_inline[-4000:])
    if rc == 0:
        logger.info("DONE (exit 0, %.1f s): %s", dur, cmd[0])
    else:
        logger.error("FAILED (exit %d, %.1f s): %s", rc, dur, cmd_str)
        if res.stderr_tail:
            logger.error("stderr tail:\n%s", res.stderr_tail)
        if check:
            raise PipelineError(f"Command failed with exit code {rc}: {cmd_str}\n{res.stderr_tail}")
    return res


# --------------------------------------------------------------------------------------
# Per-sample state (resume support)
# --------------------------------------------------------------------------------------
class StateStore:
    """JSON file recording per-stage status, timings, messages and output files for one sample."""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.data: dict = {"stages": {}}
        if self.path.exists():
            try:
                self.data = json.loads(self.path.read_text())
                self.data.setdefault("stages", {})
            except (json.JSONDecodeError, OSError):
                self.data = {"stages": {}}

    def save(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(self.data, indent=2, default=str))
        os.replace(tmp, self.path)

    def stage(self, name: str) -> dict:
        return self.data["stages"].get(name, {})

    def set_stage(self, name: str, status: str, message: str = "", outputs: Iterable = (),
                  extra: dict | None = None, started: str | None = None) -> None:
        rec = {"status": status, "message": message, "updated": now_iso()}
        if started:
            rec["started"] = started
        outs = []
        for o in outputs:
            p = Path(o)
            outs.append({"path": str(p), "size": p.stat().st_size if p.exists() else None})
        rec["outputs"] = outs
        if extra:
            rec["extra"] = extra
        self.data["stages"][name] = rec
        self.save()

    def is_done(self, name: str) -> bool:
        """True only if the stage succeeded AND all recorded outputs still exist with the same size."""
        rec = self.stage(name)
        if rec.get("status") not in ("done", "skipped_ok"):
            return False
        for o in rec.get("outputs", []):
            p = Path(o["path"])
            if not p.exists():
                return False
            if o.get("size") is not None and p.is_file() and p.stat().st_size != o["size"]:
                return False
        return True

    def extra(self, name: str) -> dict:
        return self.stage(name).get("extra", {}) or {}


# --------------------------------------------------------------------------------------
# File helpers
# --------------------------------------------------------------------------------------
def md5sum(path: Path, chunk: int = 4 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def free_bytes(path: Path) -> int:
    p = Path(path)
    while not p.exists():
        p = p.parent
    return shutil.disk_usage(p).free


def human_bytes(n: float | int | None) -> str:
    if n is None:
        return "NA"
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024:
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} PB"


def link_or_copy(src: Path, dst: Path, mode: str = "hardlink") -> str:
    """Place ``src`` at ``dst`` using hardlink (fallback copy), symlink, or copy. Returns the method used."""
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    if mode == "symlink":
        os.symlink(os.path.relpath(Path(src).resolve(), dst.parent.resolve()), dst)
        return "symlink"
    if mode == "hardlink":
        try:
            os.link(src, dst)
            return "hardlink"
        except OSError:
            pass
    shutil.copy2(src, dst)
    return "copy"


def write_tsv(path: Path, rows: list[dict], columns: list[str] | None = None) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        columns = []
        for r in rows:
            for k in r:
                if k not in columns:
                    columns.append(k)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            vals = []
            for c in columns:
                v = r.get(c, "")
                v = "" if v is None else str(v)
                vals.append(v.replace("\t", " ").replace("\n", " "))
            fh.write("\t".join(vals) + "\n")
    os.replace(tmp, path)


def run_pipeline_cmds(cmds: list, logger: logging.Logger, log_prefix: Path, stdout_file: Path | None = None,
                      dry_run: bool = False) -> None:
    """Run ``cmd1 | cmd2 | ...`` WITHOUT a shell. Each command's stderr goes to <log_prefix>.<i>.stderr.
    Raises PipelineError if any command in the chain exits non-zero (no silent pipe failures)."""
    cmds = [[str(c) for c in cmd] for cmd in cmds]
    text = " | ".join(cmd_to_str(c) for c in cmds) + (f" > {stdout_file}" if stdout_file else "")
    if dry_run:
        logger.info("[DRY-RUN] %s", text)
        return
    logger.info("RUN: %s", text)
    Path(log_prefix).parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    procs, errs = [], []
    prev = None
    out_fh = open(stdout_file, "wb") if stdout_file else subprocess.DEVNULL
    try:
        for i, cmd in enumerate(cmds):
            ef = open(f"{log_prefix}.{i}.stderr", "wb")
            errs.append(ef)
            last = i == len(cmds) - 1
            try:
                p = subprocess.Popen(cmd, stdin=prev.stdout if prev else subprocess.DEVNULL,
                                     stdout=out_fh if last else subprocess.PIPE, stderr=ef,
                                     env=tool_env(cmd[0]))
            except FileNotFoundError as exc:
                for q in procs:
                    q.kill()
                raise PipelineError(f"Executable not found: {exc}") from exc
            if prev:
                prev.stdout.close()  # let upstream get SIGPIPE if downstream exits
            procs.append(p)
            prev = p
        rcs = [p.wait() for p in procs]
    finally:
        for ef in errs:
            ef.close()
        if stdout_file:
            out_fh.close()
    dur = time.time() - t0
    bad = [(cmds[i][0], rc) for i, rc in enumerate(rcs) if rc != 0]
    if bad:
        tails = "\n".join(_tail(Path(f"{log_prefix}.{i}.stderr"), 10) for i, rc in enumerate(rcs) if rc != 0)
        logger.error("FAILED pipeline (%.1f s): %s -> %s\n%s", dur, text, bad, tails)
        raise PipelineError(f"Command pipeline failed {bad}: {text}\n{tails}")
    logger.info("DONE (%.1f s): %s", dur, " | ".join(Path(c[0]).name for c in cmds))


def first_records_to_file(src: Path, dst: Path, n: int, pigz: str | None) -> int:
    """Write the first n FASTQ records of src to dst (gzip if dst ends with .gz). Returns records written."""
    import gzip as _gz
    from .fastq import FastqReader
    rd = FastqReader(src, pigz)
    k = 0
    opener = _gz.open if str(dst).endswith(".gz") else open
    with opener(dst, "wb") as out:
        try:
            for h, s, p, q in rd.records():
                if k >= n:
                    break
                out.write(h + b"\n" + s + b"\n+\n" + q + b"\n")
                k += 1
        finally:
            rd.close(check=False)
    return k
