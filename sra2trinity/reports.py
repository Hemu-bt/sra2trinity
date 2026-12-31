"""Per-sample statistics and project-level report files."""

from __future__ import annotations

import json
from pathlib import Path

from .utils import StateStore, write_tsv

READ_STAT_COLUMNS = [
    "Sample", "Accession", "Library_type",
    "Raw_reads", "Raw_read_pairs", "Raw_bases", "Raw_len_min", "Raw_len_mean", "Raw_len_median", "Raw_len_max",
    "Raw_pct_Q20", "Raw_pct_Q30", "Raw_pct_GC", "SRA_unmated_reads_kept_aside",
    "Trimmed_read_pairs", "Paired_reads_retained", "Unpaired_R1_reads", "Unpaired_R2_reads",
    "Unpaired_reads_retained", "Reads_retained_total", "Reads_discarded", "Trimmomatic_dropped_pairs",
    "Pct_reads_retained", "Pct_pairs_retained",
    "Trimmed_bases_total", "Trimmed_bases_paired_or_SE", "Final_len_min", "Final_len_mean", "Final_len_median",
    "Final_len_max", "Final_pct_Q20", "Final_pct_Q30", "Final_pct_GC",
]


def _combine(stats: list[dict]) -> dict:
    """Combine per-file stats dicts (with length_counts) into one."""
    reads = sum(s["reads"] for s in stats)
    bases = sum(s["bases"] for s in stats)
    lc: dict[int, int] = {}
    for s in stats:
        for k, v in s.get("length_counts", {}).items():
            lc[int(k)] = lc.get(int(k), 0) + v
    def wpct(key):
        return round(sum(s[key] * s["bases"] for s in stats) / bases, 2) if bases else 0.0
    med = 0
    if reads:
        cum = 0
        for L in sorted(lc):
            cum += lc[L]
            if cum >= reads / 2:
                med = L
                break
    if not lc and reads:  # seqkit engine: no histogram, use per-file summaries
        nz = [s for s in stats if s.get("reads")]
        mn = min(s.get("min_len", 0) for s in nz)
        mx = max(s.get("max_len", 0) for s in nz)
        med = max(nz, key=lambda s: s["reads"]).get("median_len", 0)
    else:
        mn, mx = (min(lc), max(lc)) if lc else (0, 0)
    return {"reads": reads, "bases": bases, "min": mn, "max": mx,
            "mean": round(bases / reads, 2) if reads else 0, "median": med,
            "q20": wpct("pct_q20"), "q30": wpct("pct_q30"), "gc": wpct("pct_gc")}


def _pct(a, b):
    return round(100.0 * a / b, 2) if b else ""


def sample_statistics(name: str, acc: str, state: StateStore) -> tuple[dict, list[dict]]:
    raw = state.extra("raw_validation")
    tv = state.extra("trimmed_validation")
    summ = state.extra("trimming").get("summary", {})
    layout = raw.get("layout", "")
    row = {"Sample": name, "Accession": acc, "Library_type": layout}
    lengths = []
    rstats = raw.get("stats", [])
    rc = _combine(rstats)
    row.update({"Raw_reads": rc["reads"], "Raw_bases": rc["bases"], "Raw_len_min": rc["min"],
                "Raw_len_mean": rc["mean"], "Raw_len_median": rc["median"], "Raw_len_max": rc["max"],
                "Raw_pct_Q20": rc["q20"], "Raw_pct_Q30": rc["q30"], "Raw_pct_GC": rc["gc"],
                "SRA_unmated_reads_kept_aside": raw.get("orphan_reads_from_sra", 0)})
    labels = ["R1", "R2"] if layout == "PAIRED" else ["SE"]
    for lab, s in zip(labels, rstats):
        for k, v in s.get("length_counts", {}).items():
            lengths.append({"Sample": name, "Stage": "raw", "Read": lab, "Length": int(k), "Count": v})
    if layout == "PAIRED":
        p = tv.get("paired", [])
        u1, u2 = tv.get("unpaired_R1", {}), tv.get("unpaired_R2", {})
        pc = _combine(p)
        allc = _combine(p + [u1, u2])
        pairs_raw = rstats[0]["reads"]
        pairs_t = p[0]["reads"]
        retained = pc["reads"] + u1["reads"] + u2["reads"]
        row.update({"Raw_read_pairs": pairs_raw, "Trimmed_read_pairs": pairs_t,
                    "Paired_reads_retained": pc["reads"], "Unpaired_R1_reads": u1["reads"],
                    "Unpaired_R2_reads": u2["reads"], "Unpaired_reads_retained": u1["reads"] + u2["reads"],
                    "Reads_retained_total": retained, "Reads_discarded": rc["reads"] - retained,
                    "Trimmomatic_dropped_pairs": summ.get("Dropped Reads", ""),
                    "Pct_reads_retained": _pct(retained, rc["reads"]),
                    "Pct_pairs_retained": _pct(pairs_t, pairs_raw),
                    "Trimmed_bases_total": allc["bases"], "Trimmed_bases_paired_or_SE": pc["bases"],
                    "Final_len_min": pc["min"], "Final_len_mean": pc["mean"], "Final_len_median": pc["median"],
                    "Final_len_max": pc["max"], "Final_pct_Q20": pc["q20"], "Final_pct_Q30": pc["q30"],
                    "Final_pct_GC": pc["gc"]})
        for lab, s in (("R1.paired", p[0]), ("R2.paired", p[1]), ("R1.unpaired", u1), ("R2.unpaired", u2)):
            for k, v in s.get("length_counts", {}).items():
                lengths.append({"Sample": name, "Stage": "trimmed", "Read": lab, "Length": int(k), "Count": v})
    else:
        se = tv.get("single", {})
        sc = _combine([se]) if se else _combine([])
        row.update({"Raw_read_pairs": "NA", "Trimmed_read_pairs": "NA", "Paired_reads_retained": "NA",
                    "Unpaired_R1_reads": "NA", "Unpaired_R2_reads": "NA", "Unpaired_reads_retained": "NA",
                    "Reads_retained_total": sc["reads"], "Reads_discarded": rc["reads"] - sc["reads"],
                    "Trimmomatic_dropped_pairs": "NA", "Pct_reads_retained": _pct(sc["reads"], rc["reads"]),
                    "Pct_pairs_retained": "NA", "Trimmed_bases_total": sc["bases"],
                    "Trimmed_bases_paired_or_SE": sc["bases"], "Final_len_min": sc["min"],
                    "Final_len_mean": sc["mean"], "Final_len_median": sc["median"], "Final_len_max": sc["max"],
                    "Final_pct_Q20": sc["q20"], "Final_pct_Q30": sc["q30"], "Final_pct_GC": sc["gc"]})
        for k, v in se.get("length_counts", {}).items():
            lengths.append({"Sample": name, "Stage": "trimmed", "Read": "SE", "Length": int(k), "Count": v})
    return row, lengths


# ------------------------------------------------------------------------------------------------
def collect_states(state_dir: Path, names: list[str]) -> dict[str, StateStore]:
    return {n: StateStore(state_dir / f"{n}.json") for n in names}


def write_project_reports(L, samples, states: dict, invalid: list[str], duplicates: list[str],
                          cfg: dict) -> dict:
    from .assays import ASSAYS
    assay = cfg["assay"]
    STAGES = ASSAYS[assay]["sample_stages"]
    rep = L.reports
    # ---------------- processing summary ----------------
    rows = []
    for s in samples:
        st = states[s.name]
        d = st.data
        r = {"Sample": s.name, "Accession": s.accession, "Assay": assay, "Library_type": d.get("layout", ""),
             "Status": d.get("status", "NOT_RUN"), "Failed_stage": d.get("failed_stage", ""),
             "Message": d.get("message", "")[:500], "Warnings": " | ".join(d.get("warnings", []))[:500],
             "Started": d.get("started", ""), "Finished": d.get("finished", "")}
        for stg in STAGES:
            r[f"stage_{stg}"] = st.stage(stg).get("status", "")
        rows.append(r)
    for a in invalid:
        rows.append({"Sample": a, "Accession": a, "Status": "FAILED", "Failed_stage": "accession_validation",
                     "Message": "invalid run accession format (expected SRR/ERR/DRR followed by >= 6 digits)"})
    for a in duplicates:
        rows.append({"Sample": a, "Accession": a, "Status": "DUPLICATE_SKIPPED",
                     "Failed_stage": "", "Message": "duplicate accession in input; processed once"})
    write_tsv(rep / "processing_summary.tsv", rows)

    # ---------------- read statistics + lengths ----------------
    stat_rows, len_rows = [], []
    for s in samples:
        st = states[s.name]
        if st.stage("statistics").get("status") == "done" and st.data.get("status") == "SUCCESS":
            ex = st.extra("statistics")
            stat_rows.append(ex.get("row", {}))
            len_rows += ex.get("length_distribution", [])
        elif st.stage("raw_validation").get("status") == "done":
            # raw-only statistics for samples that stopped later / skipped trimming
            raw = st.extra("raw_validation")
            rc = _combine(raw.get("stats", []))
            stat_rows.append({"Sample": s.name, "Accession": s.accession, "Library_type": raw.get("layout"),
                              "Raw_reads": rc["reads"], "Raw_read_pairs": raw["stats"][0]["reads"]
                              if raw.get("layout") == "PAIRED" else "NA", "Raw_bases": rc["bases"],
                              "Raw_len_min": rc["min"], "Raw_len_mean": rc["mean"], "Raw_len_median": rc["median"],
                              "Raw_len_max": rc["max"], "Raw_pct_Q20": rc["q20"], "Raw_pct_Q30": rc["q30"],
                              "Raw_pct_GC": rc["gc"]})
    write_tsv(rep / "read_statistics.tsv", stat_rows, READ_STAT_COLUMNS)
    write_tsv(rep / "read_length_distribution.tsv", len_rows, ["Sample", "Stage", "Read", "Length", "Count"])

    write_assay_reports(L, samples, states, cfg)
    # ---------------- Trinity manifest ----------------
    man, pe_lines, se_lines = [], [], []
    for s in samples:
        st = states[s.name]
        ok = st.data.get("status") == "SUCCESS" and st.stage("trinity_prep").get("status") == "done"
        tp = st.extra("trinity_prep") if ok else {}
        layout = st.data.get("layout", "")
        man.append({"Sample": s.name, "Library_type": layout or "UNKNOWN",
                    "Left_reads": tp.get("left", "") if layout == "PAIRED" else "",
                    "Right_reads": tp.get("right", "") if layout == "PAIRED" else "",
                    "Single_end_reads": tp.get("single", "") if layout == "SINGLE" else "",
                    "Status": "READY" if ok else st.data.get("status", "NOT_RUN"),
                    "Accession": s.accession,
                    "Condition": s.user_meta.get("condition", "") or s.name,
                    "Replicate": s.user_meta.get("replicate", "") or s.name})
        if ok:
            cond = s.user_meta.get("condition", "") or s.name
            if layout == "PAIRED":
                pe_lines.append(f"{cond}\t{s.name}\t{tp['left']}\t{tp['right']}")
            else:
                se_lines.append(f"{cond}\t{s.name}\t{tp['single']}")
    write_tsv(rep / "trinity_sample_manifest.tsv", man,
              ["Sample", "Library_type", "Left_reads", "Right_reads", "Single_end_reads", "Status",
               "Accession", "Condition", "Replicate"])
    # Trinity --samples_file format (paired and single-end kept apart: never mix library types)
    (rep / "trinity_samples_file.PE.txt").write_text("\n".join(pe_lines) + ("\n" if pe_lines else ""))
    (rep / "trinity_samples_file.SE.txt").write_text("\n".join(se_lines) + ("\n" if se_lines else ""))

    _fastqc_tables(L, samples, states)
    return {"n_success": sum(1 for s in samples if states[s.name].data.get("status") == "SUCCESS"),
            "n_failed": sum(1 for s in samples if states[s.name].data.get("status") == "FAILED") + len(invalid)}


def _fastqc_tables(L, samples, states) -> None:
    rep = L.reports
    # ---------------- FastQC status + raw/trimmed comparison ----------------
    fq_rows, cmp_rows = [], []
    for s in samples:
        st = states[s.name]
        raw_r = st.extra("raw_fastqc").get("reports", []) if st.stage("raw_fastqc").get("status") == "done" else []
        trm_r = st.extra("trimmed_fastqc").get("reports", []) if st.stage("trimmed_fastqc").get("status") == "done" else []
        for stage_lab, reps in (("raw", raw_r), ("trimmed", trm_r)):
            for r in reps:
                for mod, status in r["modules"].items():
                    fq_rows.append({"Sample": s.name, "Stage": stage_lab, "File": Path(r["file"]).name,
                                    "Module": mod, "Status": status})
        def key(r):
            n = Path(r["file"]).name
            for lab in ("R1", "R2", "SE"):
                if f"_{lab}." in n:
                    return lab
            return n
        trm_by = {key(r): r for r in trm_r if ".unpaired." not in Path(r["file"]).name}
        for r in raw_r:
            k = key(r)
            t = trm_by.get(k, {})
            row = {"Sample": s.name, "Read": k}
            for lab, src in (("raw", r), ("trimmed", t)):
                mods = src.get("modules", {})
                row.update({
                    f"{lab}_total_sequences": src.get("total_sequences", ""),
                    f"{lab}_sequence_length": src.get("sequence_length", ""),
                    f"{lab}_pct_GC": src.get("gc_pct", ""),
                    f"{lab}_max_adapter_pct": round(src["max_adapter_pct"], 3) if src else "",
                    f"{lab}_overrepresented_seqs": src.get("overrepresented_count", ""),
                    f"{lab}_per_base_quality": mods.get("Per base sequence quality", ""),
                    f"{lab}_adapter_content": mods.get("Adapter Content", ""),
                    f"{lab}_gc_content": mods.get("Per sequence GC content", ""),
                    f"{lab}_length_distribution": mods.get("Sequence Length Distribution", ""),
                    f"{lab}_overrepresented": mods.get("Overrepresented sequences", ""),
                    f"{lab}_n_WARN": sum(1 for v in mods.values() if v == "WARN") if src else "",
                    f"{lab}_n_FAIL": sum(1 for v in mods.values() if v == "FAIL") if src else "",
                })
            cmp_rows.append(row)
    write_tsv(rep / "fastqc_module_status.tsv", fq_rows, ["Sample", "Stage", "File", "Module", "Status"])
    write_tsv(rep / "qc_raw_vs_trimmed.tsv", cmp_rows)


def _done(st, stage):
    return st.stage(stage).get("status") == "done"


def write_assay_reports(L, samples, states: dict, cfg: dict) -> None:
    """RNA-seq extras: pre-assembly strandedness table."""
    rows = []
    for s in samples:
        st = states[s.name]
        if _done(st, "strandedness"):
            rows.append({"Sample": s.name, **st.extra("strandedness")})
    if rows:
        write_tsv(L.reports / "strandedness.tsv", rows)


def write_multiqc_custom_content(path: Path, stat_rows: list[dict]) -> None:
    """MultiQC custom-content table with the pipeline's own read accounting."""
    cols = ["Library_type", "Raw_reads", "Raw_read_pairs", "Raw_pct_Q30", "Trimmed_read_pairs",
            "Unpaired_reads_retained", "Reads_discarded", "Pct_reads_retained", "Pct_pairs_retained",
            "Final_len_mean", "Final_pct_Q30"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("# id: 'sra2trinity_read_stats'\n# section_name: 'sra2trinity read accounting'\n"
                 "# description: 'Reads/pairs before and after Trimmomatic, from full passes over the FASTQ files.'\n"
                 "# plot_type: 'table'\n")
        fh.write("Sample\t" + "\t".join(cols) + "\n")
        for r in stat_rows:
            fh.write(r.get("Sample", "") + "\t" + "\t".join(str(r.get(c, "")) for c in cols) + "\n")


def write_json(path: Path, obj) -> None:
    Path(path).write_text(json.dumps(obj, indent=2, default=str))
