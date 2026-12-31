#!/usr/bin/env python3
"""End-to-end tests with real sra-tools/FastQC/MultiQC/Trimmomatic on synthetic data.

NCBI is replaced by tests/fake_prefetch.sh (copies locally built .sra archives) so the test runs
offline; vdb-validate, fasterq-dump and every later stage are the real tools.

  python tests/integration_test.py --work /tmp/s2t_it        (needs: tools on PATH)
"""
import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond), detail))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)


def run(args, env=None, expect=None):
    t0 = time.time()
    p = subprocess.run([sys.executable, str(PROJ / "sra2trinity.py"), *map(str, args), "--quiet"],
                       env=env, capture_output=True, text=True)
    dt = time.time() - t0
    if expect is not None and p.returncode != expect:
        print(p.stdout[-3000:], p.stderr[-3000:])
    return p.returncode, dt, p


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def state(outdir, sample):
    return json.loads((Path(outdir) / "logs" / "state" / f"{sample}.json").read_text())


def build_sra_store(work: Path):
    fq = work / "fq"
    store = work / "sra_store"
    if store.exists():
        shutil.rmtree(store)
    subprocess.run([sys.executable, str(PROJ / "scripts" / "make_test_data.py"), "--out", fq,
                    "--pairs", "20000", "--pe", "SRR9000001", "SRR9000002", "--se", "SRR9000003"], check=True)
    for acc, files in (("SRR9000001", ["-1", fq / "SRR9000001_1.fastq", "-2", fq / "SRR9000001_2.fastq"]),
                       ("SRR9000002", ["-1", fq / "SRR9000002_1.fastq", "-2", fq / "SRR9000002_2.fastq"]),
                       ("SRR9000003", [fq / "SRR9000003.fastq"])):
        vdb = work / "vdb" / acc
        if vdb.exists():
            shutil.rmtree(vdb)
        vdb.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["latf-load", "-p", "ILLUMINA", "--quality", "PHRED_33", "-o", vdb, *files],
                       check=True, capture_output=True)
        (store / acc).mkdir(parents=True)
        subprocess.run(["kar", "--create", store / acc / f"{acc}.sra", "-d", vdb], check=True)
    return store


def write_test_config(work: Path, **over) -> Path:
    import yaml
    cfg = yaml.safe_load((PROJ / "config" / "config.yaml").read_text())
    cfg["tools"]["prefetch"] = str(HERE / "fake_prefetch.sh")
    cfg["disk"]["min_free_gb"] = 1
    cfg["download"]["retry_wait_s"] = 1
    cfg["metadata"]["retries"] = 1
    cfg["metadata"]["timeout_s"] = 10
    cfg["resources"]["memory_gb"] = 4
    for sec, vals in over.items():
        cfg[sec].update(vals)
    p = work / f"config_{abs(hash(json.dumps(over, sort_keys=True))) % 10**6}.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return p


def read_ids(path, n=3):
    with gzip.open(path, "rt") as fh:
        return [ln.strip() for i, ln in enumerate(fh) if i % 4 == 0][:n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, default=Path("/tmp/s2t_it"))
    a = ap.parse_args()
    work = a.work.resolve()
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    os.chmod(HERE / "fake_prefetch.sh", 0o755)
    store = build_sra_store(work)
    env = dict(os.environ, FAKE_SRA_STORE=str(store), FAKE_CORRUPT_ONCE="SRR9000001",
               FAKE_FAIL_ONCE="SRR9000002")
    cfg = write_test_config(work)

    acc = work / "accessions.txt"
    acc.write_text("SRR9000001\nSRR9000002\nSRR9000003\nSRR9000001\nSRR9999999\nBADACC12\n")
    meta = work / "metadata.tsv"
    meta.write_text("sample_name\trun_accession\tlayout\ttissue\tcondition\treplicate\n"
                    "Leaf_ctrl_1\tSRR9000001\tPAIRED\tleaf\tcontrol\trep1\n"
                    "Leaf_heat_1\tSRR9000002\tPAIRED\tleaf\theat\trep1\n"
                    "Root_ctrl_1\tSRR9000003\tSINGLE\troot\tcontrol\trep1\n")
    out = work / "Project_RNAseq"

    # ---- CLI validation ----
    rc, _, _ = run(["--accessions", acc, "--outdir", out, "--resume", "--force", "--config", cfg])
    check("incompatible options (--resume --force) rejected", rc == 2)
    rc, _, p = run(["--check-deps", "--config", cfg], env=env)
    check("--check-deps succeeds", rc == 0, p.stdout.strip().splitlines()[-1] if p.stdout else "")
    rc, _, _ = run(["--accessions", acc, "--metadata", meta, "--outdir", out, "--config", cfg, "--dry-run",
                    "--no-metadata-fetch"], env=env)
    check("--dry-run exits 0 and runs nothing", rc == 0 and not (out / "fastq").exists()
          and not (store / "calls.log").exists())

    # ---- 1. full run ----
    rc, dt, p = run(["--accessions", acc, "--metadata", meta, "--outdir", out, "--config", cfg,
                     "--threads", 2, "--jobs", 2, "--no-metadata-fetch"], env=env)
    check("full run exits 1 (one unresolvable + one invalid accession)", rc == 1, f"rc={rc}, {dt:.0f}s")
    summ = {r["Sample"]: r for r in tsv(out / "reports" / "processing_summary.tsv")}
    for s in ("Leaf_ctrl_1", "Leaf_heat_1", "Root_ctrl_1"):
        check(f"{s} SUCCESS", summ.get(s, {}).get("Status") == "SUCCESS", summ.get(s, {}).get("Message", ""))
    check("SRR9999999 failed at download (accession not resolvable)",
          summ.get("SRR9999999", {}).get("Status") == "FAILED"
          and summ["SRR9999999"]["Failed_stage"] == "download", summ.get("SRR9999999", {}).get("Message", "")[:120])
    check("invalid accession reported", summ.get("BADACC12", {}).get("Failed_stage") == "accession_validation")
    check("duplicate accession reported once", summ.get("SRR9000001", {}).get("Status") == "DUPLICATE_SKIPPED")
    calls = (store / "calls.log").read_text().split()
    n1 = sum(1 for c in calls if c == "SRR9000001")
    n2 = sum(1 for c in calls if c == "SRR9000002")
    check("corrupted download caught by vdb-validate and re-fetched", n1 == 2, f"prefetch calls={n1}")
    check("interrupted download retried", n2 == 2, f"prefetch calls={n2}")
    log1 = (out / "logs" / "samples" / "Leaf_ctrl_1.log").read_text()
    check("vdb-validate failure logged", "vdb-validate failed" in log1)

    st = state(out, "Leaf_ctrl_1")
    check("layout PAIRED detected for SRR9000001", st.get("layout") == "PAIRED")
    check("layout SINGLE detected for SRR9000003", state(out, "Root_ctrl_1").get("layout") == "SINGLE")
    raw = out / "fastq" / "raw"
    check("raw files named by sample", (raw / "Leaf_ctrl_1_R1.fastq.gz").exists()
          and (raw / "Leaf_ctrl_1_R2.fastq.gz").exists() and (raw / "Root_ctrl_1_SE.fastq.gz").exists())
    ids1, ids2 = read_ids(raw / "Leaf_ctrl_1_R1.fastq.gz"), read_ids(raw / "Leaf_ctrl_1_R2.fastq.gz")
    check("raw fasterq-dump headers kept unmodified and identical in R1/R2", ids1 == ids2, ids1[0])

    stats = {r["Sample"]: r for r in tsv(out / "reports" / "read_statistics.tsv")}
    s1 = stats["Leaf_ctrl_1"]
    check("raw reads = 2 x pairs", int(s1["Raw_reads"]) == 2 * int(s1["Raw_read_pairs"]) == 40000)
    acct = int(s1["Paired_reads_retained"]) + int(s1["Unpaired_reads_retained"]) + int(s1["Reads_discarded"])
    check("PE read accounting closes", acct == int(s1["Raw_reads"]))
    pr = state(out, "Leaf_ctrl_1")["stages"]["trimming"]["extra"]["summary"]
    check("Trimmomatic summary pairs == counted pairs", int(pr["Both Surviving Reads"]) == int(s1["Trimmed_read_pairs"]))
    s3 = stats["Root_ctrl_1"]
    check("SE read accounting closes", int(s3["Reads_retained_total"]) + int(s3["Reads_discarded"]) == int(s3["Raw_reads"]))
    check("adapters/low quality removed (some reads trimmed)", float(s1["Final_len_mean"]) < float(s1["Raw_len_mean"]))
    check("orphans and dropped pairs produced and counted separately",
          int(s1["Unpaired_R1_reads"]) > 0 and int(s1["Unpaired_R2_reads"]) > 0 and int(s1["Trimmomatic_dropped_pairs"]) > 0,
          f"pairs kept {s1['Trimmed_read_pairs']}, unpaired R1 {s1['Unpaired_R1_reads']}, R2 {s1['Unpaired_R2_reads']}, dropped pairs {s1['Trimmomatic_dropped_pairs']}")
    tr = state(out, "Leaf_ctrl_1")["stages"]["trimmed_validation"]["extra"]
    check("trimmed R1/R2 paired files ID-matched record by record", tr["pairs_checked"] == int(s1["Trimmed_read_pairs"]))

    T = out / "Trinity_Input"
    check("Trinity_Input contains only final clean reads", sorted(p.name for p in T.iterdir()) == sorted([
        "Leaf_ctrl_1_R1.paired.fastq.gz", "Leaf_ctrl_1_R2.paired.fastq.gz", "Leaf_heat_1_R1.paired.fastq.gz",
        "Leaf_heat_1_R2.paired.fastq.gz", "Root_ctrl_1_SE.trimmed.fastq.gz"]))
    man = {r["Sample"]: r for r in tsv(out / "reports" / "trinity_sample_manifest.tsv")}
    check("manifest PE row", man["Leaf_ctrl_1"]["Library_type"] == "PAIRED" and man["Leaf_ctrl_1"]["Left_reads"].endswith("Leaf_ctrl_1_R1.paired.fastq.gz")
          and man["Leaf_ctrl_1"]["Single_end_reads"] == "" and man["Leaf_ctrl_1"]["Status"] == "READY")
    check("manifest SE row", man["Root_ctrl_1"]["Library_type"] == "SINGLE" and man["Root_ctrl_1"]["Left_reads"] == ""
          and man["Root_ctrl_1"]["Single_end_reads"].endswith("Root_ctrl_1_SE.trimmed.fastq.gz"))
    pe_file = (out / "reports" / "trinity_samples_file.PE.txt").read_text().splitlines()
    se_file = (out / "reports" / "trinity_samples_file.SE.txt").read_text().splitlines()
    check("Trinity samples files keep PE and SE apart", len(pe_file) == 2 and len(se_file) == 1)
    for rel in ("QC/Raw/MultiQC/multiqc_raw.html", "QC/Trimmed/MultiQC/multiqc_trimmed.html",
                "QC/Raw/FastQC/Leaf_ctrl_1/Leaf_ctrl_1_R1_fastqc.html", "QC/Raw/FastQC/Leaf_ctrl_1/Leaf_ctrl_1_R2_fastqc.zip",
                "QC/Trimmed/FastQC/Leaf_ctrl_1/Leaf_ctrl_1_R1.paired_fastqc.html",
                "QC/Trimmed/FastQC/Leaf_ctrl_1/Leaf_ctrl_1_R1.unpaired_fastqc.zip",
                "fastq/trimmed/unpaired/Leaf_ctrl_1_R2.unpaired.fastq.gz",
                "reports/sample_metadata.tsv", "reports/qc_raw_vs_trimmed.tsv", "reports/fastqc_module_status.tsv",
                "reports/software_versions.tsv", "reports/run_info.json", "reports/read_length_distribution.tsv",
                "logs/pipeline_master.log", "logs/samples/Root_ctrl_1.log"):
        check(f"output exists: {rel}", (out / rel).exists())
    mq = (out / "QC/Trimmed/MultiQC/multiqc_trimmed_data")
    mq_files = [p.name for p in mq.iterdir()] if mq.exists() else []
    check("trimmed MultiQC parsed Trimmomatic logs", any("trimmomatic" in n for n in mq_files), ",".join(mq_files)[:200])
    check("temp cleaned after success", not (out / "temp" / "Leaf_ctrl_1").exists())
    check("SRA files kept by default", (out / "sra" / "SRR9000001" / "SRR9000001.sra").exists())

    # ---- 2. resume: nothing re-done ----
    before = len((store / "calls.log").read_text().splitlines())
    mt = (T / "Leaf_ctrl_1_R1.paired.fastq.gz").stat().st_mtime
    rc, dt, _ = run(["--accessions", acc, "--metadata", meta, "--outdir", out, "--config", cfg, "--resume",
                     "--no-metadata-fetch"], env=env)
    after = len((store / "calls.log").read_text().splitlines())
    st = state(out, "Leaf_ctrl_1")
    log1 = (out / "logs" / "samples" / "Leaf_ctrl_1.log").read_text().split("==== Sample")[-2]
    check("--resume: no re-download of completed accessions", after - before == 1,
          f"new prefetch calls={after - before} (only the previously failed SRR9999999)")
    check("--resume: completed stages skipped", log1.count("skipping (resume)") >= 8, f"{dt:.1f}s")
    check("--resume: outputs untouched", (T / "Leaf_ctrl_1_R1.paired.fastq.gz").stat().st_mtime == mt)

    # ---- 3. resume after partial loss: only affected stages re-run ----
    shutil.rmtree(out / "QC" / "Trimmed" / "FastQC" / "Leaf_heat_1")
    rc, dt, _ = run(["--accessions", acc, "--metadata", meta, "--outdir", out, "--config", cfg, "--resume",
                     "--no-metadata-fetch"], env=env)
    st = state(out, "Leaf_heat_1")
    seg = (out / "logs" / "samples" / "Leaf_heat_1.log").read_text().split("==== Sample")[-2]
    check("--resume re-runs a stage whose outputs vanished", "[trimmed_fastqc] started" in seg
          and "[trimming] already completed" in seg and st["status"] == "SUCCESS")

    # ---- 4. default re-run (no --resume) never re-downloads ----
    before = len((store / "calls.log").read_text().splitlines())
    rc, dt, _ = run(["--accession", "SRR9000003", "--metadata", meta, "--outdir", out, "--config", cfg,
                     "--no-metadata-fetch"], env=env)
    after = len((store / "calls.log").read_text().splitlines())
    check("re-run without --resume reuses download, re-runs processing", rc == 0 and after == before)

    # ---- 5. truncated raw file -> re-extracted from the SRA ----
    r2 = raw / "Leaf_heat_1_R2.fastq.gz"
    data = r2.read_bytes()
    r2.write_bytes(data[: len(data) // 2])
    rc, dt, _ = run(["--accession", "SRR9000002", "--metadata", meta, "--outdir", out, "--config", cfg,
                     "--resume", "--no-metadata-fetch"], env=env)
    seg = (out / "logs" / "samples" / "Leaf_heat_1.log").read_text().split("==== Sample")[-2]
    check("truncated raw FASTQ detected and re-extracted from SRA", rc == 0 and "[extract] started" in seg
          and state(out, "Leaf_heat_1")["status"] == "SUCCESS")

    # ---- 6. same-size corruption -> raw validation fails, sample not marked successful ----
    r2 = raw / "Leaf_heat_1_R2.fastq.gz"
    b = bytearray(r2.read_bytes())
    for i in range(len(b) // 2, len(b) // 2 + 2000):
        b[i] ^= 0x55
    r2.write_bytes(bytes(b))
    rc, dt, _ = run(["--accession", "SRR9000002", "--metadata", meta, "--outdir", out, "--config", cfg,
                     "--no-metadata-fetch"], env=env)
    st = state(out, "Leaf_heat_1")
    man = {r["Sample"]: r for r in tsv(out / "reports" / "trinity_sample_manifest.tsv")}
    check("corrupted gzip -> FAILED at raw_validation", rc == 1 and st["status"] == "FAILED"
          and st["failed_stage"] == "raw_validation", st.get("message", "")[:120])
    check("failed sample not READY in manifest", man["Leaf_heat_1"]["Status"] == "FAILED")
    rc, dt, _ = run(["--accession", "SRR9000002", "--metadata", meta, "--outdir", out, "--config", cfg,
                     "--force", "--no-metadata-fetch"], env=env)
    check("--force recovers the corrupted sample (re-download + re-extract)", rc == 0
          and state(out, "Leaf_heat_1")["status"] == "SUCCESS")

    # ---- 7. pre-existing raw FASTQ, mis-ordered R2 -> pairing failure ----
    out2 = work / "Project_badpairs"
    (out2 / "fastq" / "raw").mkdir(parents=True)
    src1 = (work / "fq" / "SRR9000001_1.fastq").read_text().splitlines(True)
    src2 = (work / "fq" / "SRR9000001_2.fastq").read_text().splitlines(True)
    recs2 = [src2[i:i + 4] for i in range(0, len(src2), 4)]
    recs2[100], recs2[101] = recs2[101], recs2[100]
    with gzip.open(out2 / "fastq" / "raw" / "Bad_R1.fastq.gz", "wt") as fh:
        fh.writelines(src1)
    with gzip.open(out2 / "fastq" / "raw" / "Bad_R2.fastq.gz", "wt") as fh:
        fh.writelines(l for r in recs2 for l in r)
    m2 = work / "meta_bad.tsv"
    m2.write_text("sample_name\trun_accession\nBad\tSRR9000001\n")
    rc, dt, _ = run(["--metadata", m2, "--outdir", out2, "--config", cfg, "--skip-download", "--no-metadata-fetch"], env=env)
    st = state(out2, "Bad")
    check("mis-paired R1/R2 detected (2 swapped records)", rc == 1 and st["failed_stage"] == "raw_validation"
          and "2 of 20,000" in st["message"], st["message"][:140])

    # ---- 8. header normalisation mode + metadata layout conflict ----
    out3 = work / "Project_suffix"
    (out3 / "fastq" / "raw").mkdir(parents=True)
    shutil.copy(raw / "Leaf_ctrl_1_R1.fastq.gz", out3 / "fastq" / "raw" / "Norm_R1.fastq.gz")
    shutil.copy(raw / "Leaf_ctrl_1_R2.fastq.gz", out3 / "fastq" / "raw" / "Norm_R2.fastq.gz")
    shutil.copy(raw / "Leaf_ctrl_1_R1.fastq.gz", out3 / "fastq" / "raw" / "Conflict_R1.fastq.gz")
    shutil.copy(raw / "Leaf_ctrl_1_R2.fastq.gz", out3 / "fastq" / "raw" / "Conflict_R2.fastq.gz")
    m3 = work / "meta_norm.tsv"
    m3.write_text("sample_name\trun_accession\tlayout\nNorm\tSRR9000001\tPAIRED\nConflict\tSRR9000002\tSINGLE\n")
    cfg3 = write_test_config(work, headers={"trinity_header_mode": "append_mate_suffix"})
    rc, dt, _ = run(["--metadata", m3, "--outdir", out3, "--config", cfg3, "--skip-download",
                     "--no-metadata-fetch", "--skip-raw-qc", "--skip-final-qc"], env=env)
    ids = read_ids(out3 / "Trinity_Input" / "Norm_R1.paired.fastq.gz", 2) + read_ids(out3 / "Trinity_Input" / "Norm_R2.paired.fastq.gz", 2)
    check("append_mate_suffix writes validated /1 and /2 headers in Trinity_Input only",
          ids[0].endswith("/1") and ids[2].endswith("/2") and ids[0][:-2] == ids[2][:-2]
          and not read_ids(out3 / "fastq/trimmed/paired/Norm_R1.paired.fastq.gz", 1)[0].endswith("/1"), " / ".join(ids[::2]))
    stc = state(out3, "Conflict")
    check("metadata/data layout conflict is a critical failure", stc["status"] == "FAILED"
          and "conflict" in stc["message"].lower(), stc["message"][:100])

    # ---- 9. --remove-sra, then raw FASTQ lost -> resume re-downloads ----
    out4 = work / "Project_removesra"
    rc, dt, _ = run(["--accession", "SRR9000003", "--outdir", out4, "--config", cfg, "--remove-sra",
                     "--no-metadata-fetch", "--skip-raw-qc", "--skip-final-qc"], env=env)
    check("--remove-sra deletes the SRA only after success", rc == 0 and not (out4 / "sra" / "SRR9000003").exists())
    (out4 / "fastq" / "raw" / "SRR9000003_SE.fastq.gz").unlink()
    before = len((store / "calls.log").read_text().splitlines())
    rc, dt, _ = run(["--accession", "SRR9000003", "--outdir", out4, "--config", cfg, "--resume",
                     "--no-metadata-fetch", "--skip-raw-qc", "--skip-final-qc"], env=env)
    after = len((store / "calls.log").read_text().splitlines())
    check("lost raw FASTQ with no SRA left -> re-downloaded and re-extracted", rc == 0 and after == before + 1
          and state(out4, "SRR9000003")["status"] == "SUCCESS")

    # ---- summary ----
    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    (work / "integration_results.tsv").write_text("check\tresult\tdetail\n" + "".join(
        f"{n}\t{'PASS' if ok else 'FAIL'}\t{d}\n" for n, ok, d in RESULTS))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
