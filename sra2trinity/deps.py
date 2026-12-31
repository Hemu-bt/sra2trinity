"""Locate external tools (without assuming they are on PATH), report versions, find adapter FASTA files."""

from __future__ import annotations

import glob
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path

# key -> (executable names to search, version command args, required-for)
TOOL_SPECS = {
    "prefetch": (["prefetch"], ["--version"], "download"),
    "vdb_validate": (["vdb-validate"], ["--version"], "download"),
    "fasterq_dump": (["fasterq-dump"], ["--version"], "download"),
    "fastqc": (["fastqc"], ["--version"], "qc"),
    "multiqc": (["multiqc"], ["--version"], "multiqc"),
    "trimmomatic": (["trimmomatic", "TrimmomaticPE"], ["-version"], "trimming"),
    "java": (["java"], ["-version"], "trimming"),
    "pigz": (["pigz"], ["--version"], "optional"),
    "gzip": (["gzip"], ["--version"], "core"),
    "seqkit": (["seqkit"], ["version"], "seqkit"),
    # RNA-seq extras
    "salmon": (["salmon"], ["--version"], "rna_quant"),
    "trinity": (["Trinity"], ["--version"], "rna_assembly"),
    "bowtie2": (["bowtie2"], ["--version"], "rna_assembly"),
    "bowtie2_build": (["bowtie2-build"], ["--version"], "rna_assembly"),
}
CORE_UTILS = ["cat", "sort", "head", "df"]


def _search_dirs() -> list[str]:
    dirs = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        dirs.append(os.path.join(prefix, "bin"))
    # the Python running this pipeline may live inside the conda env even if it is not activated
    dirs.append(os.path.dirname(os.path.realpath(sys.executable)))
    dirs.append(os.path.dirname(sys.executable))
    return dirs


def find_tool(key: str, cfg_tools: dict) -> str | None:
    """Resolve a tool: explicit config path -> PATH -> conda env / interpreter bin dir."""
    explicit = (cfg_tools or {}).get(key) or ""
    if explicit:
        p = Path(os.path.expanduser(explicit))
        if p.is_file() and os.access(p, os.X_OK):
            return str(p)
        found = shutil.which(explicit)
        if found:
            return found
        return None  # explicit path given but unusable: do not silently fall back
    names = TOOL_SPECS.get(key, ([key],))[0]
    for n in names:
        found = shutil.which(n)
        if found:
            return found
    for d in _search_dirs():
        for n in names:
            cand = os.path.join(d, n)
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return cand
    return None


def tool_version(path: str, args: list[str]) -> str:
    try:
        p = subprocess.run([path, *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=60, check=False)
        txt = p.stdout.decode("utf-8", "replace")
    except Exception as exc:  # noqa: BLE001
        return f"ERROR: {exc}"
    lines = [ln.strip() for ln in txt.splitlines()
             if ln.strip() and not ln.startswith("Picked up _JAVA_OPTIONS")]
    for ln in lines:
        if " : " in ln:  # sra-tools style: '/path/to/fasterq-dump : 3.1.1'
            ln = Path(ln.split(" : ")[0]).name + " " + ln.split(" : ")[-1]
        m = re.search(r"\d+\.\d+(\.\d+)?", ln)
        if m:
            return ln[:120]
    return lines[0][:120] if lines else "unknown"


def resolve_tools(cfg: dict) -> dict:
    """Return {key: path or None}. Handles the trimmomatic jar alternative."""
    tools = {k: find_tool(k, cfg["tools"]) for k in TOOL_SPECS}
    jar = cfg["tools"].get("trimmomatic_jar") or ""
    tools["trimmomatic_jar"] = str(Path(jar).expanduser()) if jar and Path(jar).expanduser().is_file() else None
    return tools


def dependency_report(cfg: dict, needed: set[str]) -> tuple[list[dict], list[str]]:
    """Check tools; ``needed`` is a subset of {'download','qc','trimming'}. Returns (rows, problems)."""
    tools = resolve_tools(cfg)
    rows, problems = [], []
    rows.append({"tool": "python", "path": sys.executable, "version": platform.python_version(),
                 "required": "yes", "status": "OK" if sys.version_info >= (3, 8) else "TOO_OLD"})
    try:
        import yaml  # noqa: F401
        rows.append({"tool": "pyyaml", "path": "", "version": getattr(yaml, "__version__", "?"),
                     "required": "yes", "status": "OK"})
    except ImportError:
        rows.append({"tool": "pyyaml", "path": "", "version": "", "required": "yes", "status": "MISSING"})
        problems.append("Python package 'pyyaml' is missing (pip install pyyaml)")

    for key, (_names, vargs, group) in TOOL_SPECS.items():
        path = tools[key]
        if key == "trimmomatic" and not path and tools.get("trimmomatic_jar"):
            path_disp, ver, status = tools["trimmomatic_jar"], "jar", "OK (jar)"
        elif path:
            path_disp, ver, status = path, tool_version(path, vargs), "OK"
        else:
            path_disp, ver, status = "", "", "MISSING"
        if key == "java" and not tools.get("trimmomatic_jar"):
            required = "no (only for trimmomatic jar)"
        elif group in ("optional", "seqkit") and group not in needed:
            required = "no"
        elif group == "core":
            required = "yes"
        else:
            required = "yes" if group in needed else "no (stage skipped)"
        rows.append({"tool": key, "path": path_disp, "version": ver, "required": required, "status": status})
        if status == "MISSING" and required == "yes":
            explicit = cfg["tools"].get(key)
            hint = f" (configured path '{explicit}' is not executable)" if explicit else ""
            problems.append(f"Required tool '{key}' not found{hint}")
    if "trimming" in needed and tools.get("trimmomatic_jar") and not tools.get("java"):
        problems.append("trimmomatic_jar is configured but 'java' was not found")
    for cu in CORE_UTILS:
        p = shutil.which(cu)
        rows.append({"tool": cu, "path": p or "", "version": "", "required": "yes",
                     "status": "OK" if p else "MISSING"})
        if not p:
            problems.append(f"GNU core utility '{cu}' not found")
    return rows, problems


def find_adapter_dir(cfg: dict, tools: dict) -> Path | None:
    """Locate the Trimmomatic 'adapters' directory shipped with the installation."""
    explicit = cfg["trimmomatic"].get("adapter_dir")
    if explicit:
        p = Path(explicit).expanduser()
        return p if p.is_dir() else None
    candidates: list[str] = []
    roots = []
    if tools.get("trimmomatic"):
        real = Path(os.path.realpath(tools["trimmomatic"]))
        roots += [real.parent, real.parent.parent]
    if tools.get("trimmomatic_jar"):
        roots.append(Path(tools["trimmomatic_jar"]).parent)
    if os.environ.get("CONDA_PREFIX"):
        roots.append(Path(os.environ["CONDA_PREFIX"]))
    roots.append(Path(sys.executable).resolve().parent.parent)
    roots.append(Path(__file__).resolve().parent.parent)  # project dir (user-supplied adapters/)
    for r in roots:
        candidates += glob.glob(str(r / "adapters"))
        candidates += glob.glob(str(r / "share" / "trimmomatic*" / "adapters"))
        candidates += glob.glob(str(r / "trimmomatic*" / "adapters"))
    for c in candidates:
        if Path(c, "TruSeq3-PE-2.fa").exists() or Path(c, "TruSeq3-PE.fa").exists():
            return Path(c)
    return None
