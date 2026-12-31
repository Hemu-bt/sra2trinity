"""RNA-seq extras: library strandedness (salmon -l A), Trinity assembly, TrinityStats, bowtie2
back-mapping rate and a salmon quantification matrix."""

from __future__ import annotations

import json
import os
import re
import shutil
from pathlib import Path

from .utils import PipelineError, first_records_to_file, run_cmd, write_tsv

LIBTYPE_TO_TRINITY = {"ISR": "RF", "ISF": "FR", "SR": "R", "SF": "F", "IU": "none", "U": "none"}


def salmon_index(fasta: Path, idx: Path, tools: dict, threads: int, logger, log_prefix: Path) -> Path:
    marker = idx / ".source.json"
    info = {"fasta": str(Path(fasta).resolve()), "size": Path(fasta).stat().st_size}
    if idx.exists() and marker.exists() and json.loads(marker.read_text()) == info:
        return idx
    if idx.exists():
        shutil.rmtree(idx)
    run_cmd([tools["salmon"], "index", "-t", fasta, "-i", idx, "-p", max(1, threads)], logger,
            log_prefix=log_prefix)
    marker.write_text(json.dumps(info))
    return idx


def parse_libformat(qdir: Path) -> dict:
    lf = json.loads((qdir / "lib_format_counts.json").read_text())
    meta = qdir / "aux_info" / "meta_info.json"
    pm = json.loads(meta.read_text()).get("percent_mapped") if meta.exists() else None
    exp = lf.get("expected_format", "")
    counts = {k: v for k, v in lf.items() if re.fullmatch(r"[IOM]?[SU][FR]?", k)}
    # strand-specific fraction: for paired libraries ISR vs ISF, for single SR vs SF
    if exp.startswith("I") or "ISR" in counts or "ISF" in counts:
        a, b = counts.get("ISR", 0), counts.get("ISF", 0)
    else:
        a, b = counts.get("SR", 0), counts.get("SF", 0)
    frac = round(max(a, b) / (a + b), 4) if (a + b) else None
    return {"salmon_libtype": exp, "trinity_ss_lib_type": LIBTYPE_TO_TRINITY.get(exp, "none"),
            "strand_fraction": frac, "percent_mapped": pm,
            "compatible_fragment_ratio": lf.get("compatible_fragment_ratio")}


def st_strandedness(r):
    """Pre-assembly strandedness from a subsample mapped to rnaseq.reference_transcripts."""
    idx = Path(r.ctx["salmon_ref_index"])
    tf = r.trimmed_files()
    n = int(r.cfg["rnaseq"]["strandedness_reads"])
    tmp = r.L.temp / r.name / "strand"
    tmp.mkdir(parents=True, exist_ok=True)
    out = r.L.qc_strand / r.name
    if out.exists():
        shutil.rmtree(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [r.tools["salmon"], "quant", "-i", idx, "-l", "A", "-p", max(1, r.threads), "-o", out]
    if r.layout() == "PAIRED":
        s1, s2 = tmp / "sub_1.fq.gz", tmp / "sub_2.fq.gz"
        first_records_to_file(tf["R1P"], s1, n, r.pigz)
        first_records_to_file(tf["R2P"], s2, n, r.pigz)
        cmd += ["-1", s1, "-2", s2]
    else:
        s1 = tmp / "sub.fq.gz"
        first_records_to_file(tf["SE"], s1, n, r.pigz)
        cmd += ["-r", s1]
    run_cmd(cmd, r.log, log_prefix=r.cmd_logs / "salmon_strandedness")
    res = parse_libformat(out)
    shutil.rmtree(tmp, ignore_errors=True)
    if res["percent_mapped"] is not None and res["percent_mapped"] < 10:
        r.log.warning("Only %.1f%% of reads mapped to the reference transcripts: strandedness call is unreliable",
                      res["percent_mapped"])
        res["reliable"] = False
    else:
        res["reliable"] = True
    msg = (f"salmon libtype {res['salmon_libtype']} -> Trinity --SS_lib_type {res['trinity_ss_lib_type']} "
           f"(strand fraction {res['strand_fraction']}, {res['percent_mapped']}% mapped)")
    return [out / "lib_format_counts.json"], res, msg


# ================================================================================ project level
def choose_ss_lib_type(cfg: dict, strand_results: list, logger) -> str:
    v = cfg["rnaseq"]["ss_lib_type"]
    if v != "auto":
        return "" if v == "none" else v
    calls = {x["trinity_ss_lib_type"] for x in strand_results if x.get("reliable")}
    if len(calls) == 1:
        c = calls.pop()
        logger.info("Strandedness from reference mapping: %s", c)
        return "" if c == "none" else c
    if len(calls) > 1:
        logger.warning("Samples disagree on strandedness (%s); assembling without --SS_lib_type", calls)
    return ""


def _find_trinity_output(outdir: Path) -> Path | None:
    for cand in (Path(str(outdir) + ".Trinity.fasta"), outdir / "Trinity.fasta"):
        if cand.exists() and cand.stat().st_size > 0:
            return cand
    return None


def run_assembly_and_quant(L, rows: list, cfg: dict, tools: dict, threads: int, mem_gb: float, logger,
                           strand_results: list, project_state) -> dict:
    """rows: READY manifest rows (dicts with Sample, Library_type, Left_reads, Right_reads, Single_end_reads,
    Condition). Assembles paired samples (or single-end if there are no paired ones) - never mixed."""
    log_dir = L.logs / "commands" / "_project"
    log_dir.mkdir(parents=True, exist_ok=True)
    pe = [x for x in rows if x["Library_type"] == "PAIRED"]
    se = [x for x in rows if x["Library_type"] == "SINGLE"]
    use, kind = (pe, "PAIRED") if pe else (se, "SINGLE")
    if not use:
        raise PipelineError("no READY samples to assemble")
    if pe and se:
        logger.warning("Assembling the %d paired-end samples only; %d single-end samples are not mixed in",
                       len(pe), len(se))
    ss = choose_ss_lib_type(cfg, strand_results, logger)
    if kind == "SINGLE" and ss in ("RF", "FR"):
        ss = ss[0]
    sf = L.reports / "trinity_assembly_samples_file.txt"
    lines = []
    for x in use:
        cond = x.get("Condition") or x["Sample"]
        lines.append("\t".join([cond, x["Sample"], x["Left_reads"], x["Right_reads"]]) if kind == "PAIRED"
                     else "\t".join([cond, x["Sample"], x["Single_end_reads"]]))
    sf.write_text("\n".join(lines) + "\n")
    signature = {"samples": lines, "ss": ss, "extra": cfg["rnaseq"]["trinity_extra_args"]}
    fasta = _find_trinity_output(L.trinity_out)
    done = project_state.get("trinity", {})
    result = {"kind": kind, "ss_lib_type": ss or "none", "samples_file": str(sf)}
    if fasta and done.get("signature") == signature:
        logger.info("Trinity assembly already complete for these inputs: %s (skipping)", fasta)
    else:
        cmd = [tools["trinity"], "--seqType", "fq", "--samples_file", sf, "--CPU", max(1, threads),
               "--max_memory", f"{max(1, int(mem_gb))}G", "--output", L.trinity_out]
        if ss:
            cmd += ["--SS_lib_type", ss]
        cmd += [str(a) for a in cfg["rnaseq"]["trinity_extra_args"]]
        if L.trinity_out.exists():
            shutil.rmtree(L.trinity_out)
        run_cmd(cmd, logger, log_prefix=log_dir / "trinity")
        fasta = _find_trinity_output(L.trinity_out)
        if not fasta:
            raise PipelineError("Trinity finished but no Trinity.fasta was found")
        project_state["trinity"] = {"signature": signature}
    result["fasta"] = str(fasta)
    gtm = Path(str(fasta) + ".gene_trans_map")
    result["gene_trans_map"] = str(gtm) if gtm.exists() else ""
    L.qc_assembly.mkdir(parents=True, exist_ok=True)

    # ---- TrinityStats.pl
    tstats = L.qc_assembly / "TrinityStats.txt"
    trin_home = Path(os.path.realpath(tools["trinity"])).parent
    ts_script = next((p for p in (trin_home / "util" / "TrinityStats.pl",
                                  trin_home.parent / "opt" / "trinity" / "util" / "TrinityStats.pl")
                      if p.exists()), None)
    if ts_script:
        run_cmd([ts_script, fasta], logger, log_prefix=log_dir / "TrinityStats", stdout_file=tstats)
        txt = tstats.read_text()
        def grab(label, section):
            sec = txt.split(section, 1)[-1] if section else txt
            m = re.search(rf"{label}:\s*(\d+)", sec)
            return int(m.group(1)) if m else None
        result["n_genes"] = grab("Total trinity 'genes'", "")
        result["n_transcripts"] = grab("Total trinity transcripts", "")
        result["contig_N50_all"] = grab("Contig N50", "Stats based on ALL transcript contigs")
        result["contig_N50_longest_isoform"] = grab("Contig N50", "ONLY LONGEST ISOFORM per 'GENE'")
    else:
        logger.warning("TrinityStats.pl not found next to %s", tools["trinity"])

    # ---- bowtie2 back-mapping (read representation)
    bt = []
    if tools.get("bowtie2") and tools.get("bowtie2_build"):
        idx = L.temp / "_project" / "bowtie2_idx" / "Trinity"
        idx.parent.mkdir(parents=True, exist_ok=True)
        run_cmd([tools["bowtie2_build"], "--threads", max(1, threads), fasta, idx], logger,
                log_prefix=log_dir / "bowtie2_build")
        n = int(cfg["rnaseq"]["backmap_reads"])
        for x in use:
            tmp = L.temp / "_project" / x["Sample"]
            tmp.mkdir(parents=True, exist_ok=True)
            pigz = tools.get("pigz")
            if kind == "PAIRED":
                a, b = tmp / "bm_1.fq.gz", tmp / "bm_2.fq.gz"
                first_records_to_file(Path(x["Left_reads"]), a, n, pigz)
                first_records_to_file(Path(x["Right_reads"]), b, n, pigz)
                reads = ["-1", a, "-2", b]
            else:
                a = tmp / "bm.fq.gz"
                first_records_to_file(Path(x["Single_end_reads"]), a, n, pigz)
                reads = ["-U", a]
            res = run_cmd([tools["bowtie2"], "-p", max(1, threads), "-q", "--no-unal", "-k", 20, "-x", idx,
                           *reads, "-S", os.devnull], logger, log_prefix=log_dir / f"bowtie2_{x['Sample']}")
            txt = Path(res.stderr_path).read_text()
            m = re.search(r"([\d.]+)% overall alignment rate", txt)
            cm = re.search(r"([\d.]+)%\) aligned concordantly exactly 1 time", txt)
            cm2 = re.search(r"([\d.]+)%\) aligned concordantly >1 times", txt)
            rate = float(m.group(1)) if m else None
            conc = round(float(cm.group(1)) + float(cm2.group(1)), 2) if (cm and cm2) else None
            bt.append({"Sample": x["Sample"], "overall_alignment_pct": rate, "concordant_pct": conc})
            if rate is not None and rate < float(cfg["rnaseq"]["min_backmap_pct"]):
                logger.warning("%s: only %.1f%% of reads map back to the assembly", x["Sample"], rate)
            shutil.rmtree(tmp, ignore_errors=True)
        shutil.rmtree(idx.parent, ignore_errors=True)
        write_tsv(L.qc_assembly / "read_backmapping.tsv", bt)
    result["backmapping"] = bt

    # ---- salmon quantification (all READY samples of the assembled library type)
    if tools.get("salmon"):
        qidx = salmon_index(fasta, L.temp / "_project" / "salmon_trinity_idx", tools, threads, logger,
                            log_dir / "salmon_index_trinity")
        L.quant.mkdir(parents=True, exist_ok=True)
        post_strand = []
        for x in use:
            qd = L.quant / x["Sample"]
            cmd = [tools["salmon"], "quant", "-i", qidx, "-l", "A", "-p", max(1, threads), "-o", qd,
                   "--validateMappings"]
            if result["gene_trans_map"]:
                cmd += ["-g", result["gene_trans_map"]]
            cmd += (["-1", x["Left_reads"], "-2", x["Right_reads"]] if kind == "PAIRED"
                    else ["-r", x["Single_end_reads"]])
            run_cmd(cmd, logger, log_prefix=log_dir / f"salmon_quant_{x['Sample']}")
            lf = parse_libformat(qd)
            lf["Sample"] = x["Sample"]
            post_strand.append(lf)
        write_tsv(L.reports / "strandedness_post_assembly.tsv", post_strand,
                  ["Sample", "salmon_libtype", "trinity_ss_lib_type", "strand_fraction", "percent_mapped",
                   "compatible_fragment_ratio"])
        result["post_assembly_strandedness"] = post_strand
        stranded = {p["trinity_ss_lib_type"] for p in post_strand if p["trinity_ss_lib_type"] != "none"}
        if stranded and not ss:
            logger.warning("Reads look stranded (%s) on the assembly but Trinity ran without --SS_lib_type; "
                           "consider re-assembling with rnaseq.ss_lib_type set", stranded)
            result["strandedness_warning"] = f"stranded {sorted(stranded)} but assembled as unstranded"
        _quant_matrices(L.quant, [x["Sample"] for x in use], bool(result["gene_trans_map"]))
        result["quant_dir"] = str(L.quant)
    return result


def _quant_matrices(qroot: Path, samples: list, genes: bool) -> None:
    for level, fname in (("transcript", "quant.sf"), ("gene", "quant.genes.sf")):
        if level == "gene" and not genes:
            continue
        counts, tpm, ids = {}, {}, []
        for s in samples:
            f = qroot / s / fname
            if not f.exists():
                continue
            with open(f) as fh:
                next(fh)
                for ln in fh:
                    p = ln.rstrip("\n").split("\t")
                    if p[0] not in counts:
                        counts[p[0]], tpm[p[0]] = {}, {}
                        ids.append(p[0])
                    counts[p[0]][s] = p[4]
                    tpm[p[0]][s] = p[3]
        for kind, data in (("counts", counts), ("TPM", tpm)):
            rows = [{"Name": i, **{s: data[i].get(s, "0") for s in samples}} for i in ids]
            write_tsv(qroot / f"{level}_{kind}.matrix.tsv", rows, ["Name", *samples])
