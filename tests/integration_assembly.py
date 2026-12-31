#!/usr/bin/env python3
"""End-to-end test of the optional RNA-seq stages with real tools on a synthetic stranded library:

  strandedness (salmon -l A against reference transcripts) -> Trinity with --SS_lib_type -> TrinityStats
  -> bowtie2 back-mapping -> salmon on the assembly; plus resume of the assembly and rejection of a
  long-read (Nanopore) run before download.

NCBI is replaced by tests/fake_prefetch.sh (copies locally built .sra archives). Trinity and bowtie2
usually live in their own conda env: pass its bin directory with --trinity-bin.

  python tests/integration_assembly.py --work /tmp/s2t_asm --trinity-bin <sra2trinity-trinity env>/bin
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond), str(detail)))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def state(out, s):
    return json.loads((Path(out) / "logs" / "state" / f"{s}.json").read_text())


def run(args, env):
    p = subprocess.run([sys.executable, str(PROJ / "sra2trinity.py"), *map(str, args), "--quiet"],
                       env=env, capture_output=True, text=True)
    if p.returncode not in (0, 1):
        print(p.stdout[-2000:], p.stderr[-3000:])
    return p.returncode, p


def load_sra(store, acc, files):
    vdb = store.parent / "vdb" / acc
    if vdb.exists():
        shutil.rmtree(vdb)
    vdb.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["latf-load", "-p", "ILLUMINA", "--quality", "PHRED_33", "-o", vdb, *files], check=True,
                   capture_output=True)
    (store / acc).mkdir(parents=True, exist_ok=True)
    subprocess.run(["kar", "--create", store / acc / f"{acc}.sra", "-d", vdb, "-f"], check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, default=Path("/tmp/s2t_asm"))
    ap.add_argument("--trinity-bin", default="", help="bin directory holding Trinity, bowtie2, bowtie2-build")
    a = ap.parse_args()
    work = a.work.resolve()
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    env = dict(os.environ)
    env.pop("PYTHONSAFEPATH", None)
    store = work / "sra_store"
    store.mkdir()
    env["FAKE_SRA_STORE"] = str(store)
    os.chmod(HERE / "fake_prefetch.sh", 0o755)

    rna = work / "rna"
    subprocess.run([sys.executable, PROJ / "scripts" / "make_test_data.py", "--out", rna, "--pairs", "20000",
                    "--pe", "SRR9200001", "SRR9200002", "--se", "--stranded", "RF"], check=True)
    for acc in ("SRR9200001", "SRR9200002"):
        load_sra(store, acc, ["-1", rna / f"{acc}_1.fastq", "-2", rna / f"{acc}_2.fastq"])

    import yaml
    cfg = yaml.safe_load((PROJ / "config" / "config.yaml").read_text())
    cfg["tools"]["prefetch"] = str(HERE / "fake_prefetch.sh")
    tb = a.trinity_bin
    for key, exe in (("trinity", "Trinity"), ("bowtie2", "bowtie2"), ("bowtie2_build", "bowtie2-build")):
        cfg["tools"][key] = str(Path(tb) / exe) if tb else (shutil.which(exe) or "")
    cfg["disk"]["min_free_gb"] = 1
    cfg["download"]["retry_wait_s"] = 1
    cfg["resources"]["memory_gb"] = 6
    cfgp = work / "config.yaml"
    cfgp.write_text(yaml.safe_dump(cfg))
    common = ["--config", cfgp, "--threads", 2, "--no-metadata-fetch"]

    out = work / "P_rna"
    meta = work / "rna_meta.tsv"
    meta.write_text("sample_name\trun_accession\tcondition\nCtrl_1\tSRR9200001\tctrl\nHeat_1\tSRR9200002\theat\n")
    rc, p = run(["--metadata", meta, "--outdir", out, "--assemble", "--reference-transcripts",
                 rna / "transcripts.fa", *common], env)
    check("--assemble run exits 0", rc == 0, f"rc={rc}")
    sd = {r["Sample"]: r for r in tsv(out / "reports" / "strandedness.tsv")}
    check("pre-assembly strandedness = RF (salmon ISR) for the dUTP-like library",
          all(sd[s]["trinity_ss_lib_type"] == "RF" for s in sd),
          {s: (sd[s]["salmon_libtype"], sd[s]["strand_fraction"]) for s in sd})
    info = json.loads((out / "reports" / "run_info.json").read_text())
    tr = info["project_results"].get("trinity", {})
    check("Trinity ran with --SS_lib_type RF", tr.get("ss_lib_type") == "RF", tr.get("ss_lib_type"))
    check("TrinityStats parsed", tr.get("n_transcripts") and tr.get("contig_N50_all"),
          f"{tr.get('n_transcripts')} transcripts, {tr.get('n_genes')} genes, N50 {tr.get('contig_N50_all')}")
    bm = tr.get("backmapping", [])
    check("bowtie2 back-mapping > 90% for both samples",
          len(bm) == 2 and all(b["overall_alignment_pct"] > 90 for b in bm),
          [(b["Sample"], b["overall_alignment_pct"]) for b in bm])
    ps = {r["Sample"]: r for r in tsv(out / "reports" / "strandedness_post_assembly.tsv")}
    check("post-assembly salmon libtype ISR on the stranded assembly",
          all(ps[s]["salmon_libtype"] == "ISR" for s in ps), {s: ps[s]["salmon_libtype"] for s in ps})
    m = out / "quant" / "transcript_counts.matrix.tsv"
    hdr = m.read_text().splitlines()[0].split("\t") if m.exists() else []
    check("salmon count matrices written for both samples",
          hdr == ["Name", "Ctrl_1", "Heat_1"] and (out / "quant" / "gene_counts.matrix.tsv").exists(), hdr)
    check("Trinity_Input rescan skipped for hard links",
          "identical file (hard link)" in json.dumps(state(out, "Ctrl_1")["stages"]["trinity_prep"]))
    rc, p = run(["--metadata", meta, "--outdir", out, "--assemble", "--reference-transcripts",
                 rna / "transcripts.fa", "--resume", *common], env)
    mlog = (out / "logs" / "pipeline_master.log").read_text().split("sra2trinity v")[-1]
    check("--resume reuses the Trinity assembly when inputs are unchanged",
          rc == 0 and "Trinity assembly already complete" in mlog)

    # long-read run rejected before download
    meta2 = work / "ont.tsv"
    meta2.write_text("sample_name\trun_accession\tplatform\nONT\tSRR9200001\tOXFORD_NANOPORE\n")
    out2 = work / "P_ont"
    rc, p = run(["--metadata", meta2, "--outdir", out2, *common], env)
    st = state(out2, "ONT")
    check("Nanopore run rejected at assay_check before any download",
          rc == 1 and st["failed_stage"] == "assay_check" and not (out2 / "sra" / "SRR9200001").exists(),
          st.get("message", ""))

    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    (work / "assembly_results.tsv").write_text("check\tresult\tdetail\n" + "".join(
        f"{n}\t{'PASS' if ok else 'FAIL'}\t{d}\n" for n, ok, d in RESULTS))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
