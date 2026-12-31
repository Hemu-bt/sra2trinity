# sra2trinity: pipeline documentation

**Version 1.0.0** · Automated NCBI SRA download, quality control and RNA-seq read preprocessing for *de novo*
transcriptome assembly with Trinity.


---

## Contents
1. [Purpose and scope](#1-purpose-and-scope)
2. [Design principles](#2-design-principles)
3. [Requirements and installation](#3-requirements-and-installation)
4. [Input](#4-input)
5. [Workflow, stage by stage](#5-workflow-stage-by-stage)
6. [Validation and read accounting](#6-validation-and-read-accounting)
7. [FASTQ headers and Trinity compatibility](#7-fastq-headers-and-trinity-compatibility)
8. [Optional stages: strandedness and Trinity assembly](#8-optional-stages-strandedness-and-trinity-assembly)
9. [Outputs](#9-outputs)
10. [Configuration and command-line reference](#10-configuration-and-command-line-reference)
11. [Software and references](#11-software-and-references)
12. [Testing](#12-testing)
13. [Example run on public data](#13-example-run-on-public-data)
14. [Limitations and known issues](#14-limitations-and-known-issues)
15. [Version history](#15-version-history)

---

## 1. Purpose and scope

Public RNA-seq data in the NCBI Sequence Read Archive (SRA) has to be downloaded, converted to FASTQ, checked,
trimmed and organised before *de novo* assembly. Done by hand, these steps are slow and error-prone. The most
damaging errors are silent: R1 and R2 files that no longer correspond, reads lost without trace, single-end data
treated as paired, or FASTQ headers edited so that the assembler can no longer match mates.

`sra2trinity` automates these steps for any number of runs and checks the data at each one. It ends with reads that
Trinity accepts. Optionally it then runs Trinity and a set of assembly checks.

**In scope:** short-read RNA-seq runs from SRA, ENA or DDBJ (`SRR`, `ERR`, `DRR` accessions), paired-end or
single-end, on Ubuntu Linux.
**Out of scope:** long-read data (Oxford Nanopore and PacBio runs are rejected before download), DNA sequencing
assays, reference-based alignment and differential-expression statistics.

## 2. Design principles

| Principle | How it is implemented |
|---|---|
| Data integrity over speed | Each stage validates its output before the next one starts. A sample is marked successful only if every critical check passed. |
| No silent read loss | Read counts are reconciled across raw files, Trimmomatic's summary and the output files (§6). |
| Never treat all data as paired-end | The layout is detected from the files `fasterq-dump` writes and compared with the metadata. A conflict stops the sample. |
| Headers are never modified without validation | Headers are kept by default. Normalisation (`/1`, `/2`) is opt-in, writes copies, and aborts on any mismatch (§7). |
| Raw data is preserved | SRA files and raw FASTQ are kept by default. Temporary files are removed only after a sample succeeds. |
| Reproducibility | The resolved configuration, tool versions, commands, exit codes, MD5 checksums and per-stage state are all written to disk. |
| Resumability | Per-sample state files record each stage's outputs and sizes. Stages are skipped only when those outputs are intact. |
| Safe execution | External programs run from argument lists, never through a shell. Pipes are built from separate processes, and any non-zero exit in a pipe fails the stage. |

## 3. Requirements and installation

**Operating system:** Ubuntu 20.04, 22.04 or 24.04 (any recent x86-64 Linux with conda should work).
**Resources:** 2 or more CPU cores. Disk space of about 10 times the size of the SRA files (configurable; checked
before download and before extraction). For Trinity, roughly 1 GB of RAM per million read pairs is a common rule of
thumb.

| Tool | Version tested | Role | Environment |
|---|---|---|---|
| Python + PyYAML | 3.13 / 3.14, 6.0 | pipeline | `sra2trinity` |
| SRA Toolkit (`prefetch`, `vdb-validate`, `fasterq-dump`) | 3.4.1 | download, validation, extraction | `sra2trinity` |
| FastQC | 0.13.0 | per-file QC | `sra2trinity` |
| MultiQC | 1.35 | aggregated QC | `sra2trinity` |
| Trimmomatic (+ OpenJDK) | 0.40 / 0.42 | adapter and quality trimming | `sra2trinity` |
| pigz | 2.8 | parallel compression (optional; gzip is the fallback) | `sra2trinity` |
| SeqKit | 2.14.0 | optional fast validation engine | `sra2trinity` |
| Salmon | 2.14.0 | strandedness, post-assembly quantification (optional) | `sra2trinity` |
| Trinity, Bowtie 2 | 2.16.5 | assembly and back-mapping (optional) | `sra2trinity-trinity` |

```bash
bash scripts/install_ubuntu.sh          # creates both envs and records the Trinity paths in config/config.yaml
conda activate sra2trinity
python sra2trinity.py --check-deps     # status, version and path of every tool
```
Tools don't have to be on `PATH`. Each one is looked up in this order: the path set in `config.yaml → tools`, then
`PATH`, then the active conda environment, then the interpreter's own `bin/`. When a tool from another environment
runs (for example Trinity), that environment's `bin/` is put first on `PATH` for that process. This lets the tool
find its own helper programs (Jellyfish, Bowtie 2, Samtools).

## 4. Input

* `--accessions FILE`: one run accession per line. `#` comments and comma- or space-separated values are allowed.
* `--accession SRR…`: a single accession; can be repeated.
* `--metadata FILE`: a TSV or CSV file. Column names are matched case-insensitively, and several aliases are accepted:

| Field | Accepted column names |
|---|---|
| run (required) | `run_accession`, `run`, `srr`, `accession` |
| sample name | `sample_name`, `sample`, `name`, `sample_id` |
| layout | `layout`, `library_layout` (PAIRED/PE, SINGLE/SE) |
| organism, tissue | `organism`, `tissue` |
| condition, replicate | `condition`/`treatment`/`group`, `replicate`/`rep` |
| platform, model | `platform`, `instrument_platform` / `model`, `instrument_model` |

All other columns are kept. If no accession list is given, the runs listed in the metadata file are processed.

**Accession handling.**
* Accessions must match `^(SRR|ERR|DRR)\d{6,}$`. Invalid ones are skipped and reported. Duplicates are processed once.
* Sample names are made filesystem-safe (`[A-Za-z0-9._-]`). If two runs would get the same name, the second becomes
  `<name>_<accession>`. Runs are never merged.
* Run metadata is fetched from NCBI E-utilities (`esearch` and `efetch rettype=runinfo`), with the ENA Portal API as a
  fallback. It includes layout, platform, model, strategy, source, selection, spots, bases, size, BioSample and organism.
* Before any download, the platform is checked: long-read platforms are rejected. A library strategy or source that
  isn't RNA-seq (for example WGS) produces a warning.

## 5. Workflow, stage by stage

Each sample goes through the following stages in order. Several samples can run at the same time (`--jobs`). A global
limit caps how many downloads run at once.

| # | Stage | What it does | Critical checks |
|---|---|---|---|
| 1 | `download` | `prefetch <acc> --output-directory sra/ --max-size <N>`, retried with increasing back-off | free disk space; **`vdb-validate` after every attempt** (a corrupt file is deleted and fetched again with `--force all`); an accession NCBI cannot resolve fails at once; MD5 recorded |
| 2 | `extract` | `fasterq-dump <sra> --split-files` (or `--split-3`) `--threads --temp temp/ --skip-technical`; R1 and R2 are compressed concurrently with pigz, each to a `.partial` file that passes `pigz -t` before it is renamed | free disk space; layout detected (`_1` + `_2` = PAIRED, one file = SINGLE) and compared with the metadata; unmated or technical reads written to separate files; uncompressed files removed only after verification |
| 3 | `raw_validation` | full scan of the raw FASTQ | gzip CRC (decompression must succeed); 4-line records; `@`/`+` lines; sequence length = quality length; IUPAC bases; Phred+33 qualities; files not empty; **equal R1/R2 counts and identical base IDs for every pair**; consistent mate tags; Q20/Q30, GC and length histograms recorded |
| 4 | `raw_fastqc` | FastQC on each raw file (`QC/Raw/FastQC/<sample>/`) | reports exist; PASS/WARN/FAIL of each module recorded (optionally fatal) |
| 5 | `trimming` | Trimmomatic PE (or SE) with settings from the configuration (§10) | log ends with `Completed successfully`; summary parsed |
| 6 | `trimmed_validation` | full scan of the paired and unpaired outputs | everything in stage 3; **read accounting (§6)** |
| 7 | `trimmed_fastqc` | FastQC on the paired files and on non-empty unpaired files | as stage 4 |
| 8 | `statistics` | per-sample read statistics and length distributions | — |
| 9 | `strandedness` *(optional)* | `salmon quant -l A` on a read subset against reference transcripts | non-critical: a failure is recorded as a warning |
| 10 | `trinity_prep` | hard-links the paired files (or the single-end file) into `Trinity_Input/` | if the link is the validated file itself, its recorded counts are reused; copies, symbolic links and normalised headers are scanned again |
| 11 | `cleanup` | removes `temp/<sample>`; removes the SRA file only on request | runs only after every earlier stage succeeded |

Project-level steps follow: MultiQC on the raw and on the trimmed QC (with the Trimmomatic logs and a custom
read-accounting table), the reports and manifests, and optionally the Trinity assembly (§8).

**Adapter selection.**
* By default the pipeline uses `TruSeq3-PE-2.fa` (paired-end) or `TruSeq3-SE.fa` from the Trimmomatic installation.
* If the raw FastQC *Adapter Content* module shows Nextera transposase sequence at 1 % or more, and more than the
  Illumina Universal adapter, `NexteraPE-PE.fa` is used instead.
* For MGI/BGI (DNBSEQ) runs, the MGI adapter files in `adapters/` are used.
* A user-supplied FASTA always takes precedence.

**Default trimming parameters** (all configurable): `ILLUMINACLIP:<adapters>:2:30:10:2:True LEADING:3 TRAILING:3
SLIDINGWINDOW:4:15 MINLEN:36`. Step order: ILLUMINACLIP → LEADING → TRAILING → SLIDINGWINDOW → extra steps → MINLEN.
`keepBothReads=True` keeps the reverse read after palindrome clipping, which preserves pairs for Trinity.

## 6. Validation and read accounting

For a paired-end sample, all of the following must hold. If any fails, the sample is marked **FAILED** and is not
added to `Trinity_Input/`:

```
input pairs (Trimmomatic)                      = raw R1 reads = raw R2 reads
pairs in R1.paired file = pairs in R2.paired   = "Both Surviving" (Trimmomatic)
reads in R1.unpaired                           = "Forward Only Surviving"
reads in R2.unpaired                           = "Reverse Only Surviving"
both + forward only + reverse only + dropped   = input pairs
```

For a single-end sample: surviving reads (file) = Trimmomatic "Surviving Reads", and surviving + dropped = raw reads.

`read_statistics.tsv` counts **reads** (`Raw_reads` = R1 + R2) and **pairs** (`Raw_read_pairs`) separately. Reads
discarded = raw reads − (paired reads kept + unpaired reads kept).

**Validation engines.**
* `python` (the default) reads every record. It gives exact length histograms and compares the IDs of every pair.
  Throughput is about 130,000 pairs per second for 100 bp reads.
* `seqkit` is an option for very large runs. `seqkit stats` reads every record and fails on malformed FASTQ or a
  broken gzip, so counts, bases and Q20/Q30 stay exact. Pair IDs are then compared for the first
  `validation.pairing_sample_n` pairs.

## 7. FASTQ headers and Trinity compatibility

`fasterq-dump --split-files` writes the **same** identifier to R1 and R2, with no `/1` or `/2`, for example
`@SRR27420183.1 A00808:60:HL2CGDSXX:2:1101:2040:1016 length=150`. The pipeline:

1. Classifies the header style: SRA/fasterq-dump, `/1`-`/2` suffix, Casava 1.8 (`1:N:0:…`) or other.
2. Defines each record's **base ID** as the first whitespace-delimited token with only a trailing `/1` or `/2`
   removed. The `.1` in `SRR123.1` is the spot number and is never removed.
3. Requires identical base IDs for each R1/R2 pair, and consistent mate tags (R1 = 1, R2 = 2), before and after
   trimming. Trimmomatic keeps record order and headers unchanged.

By default (`headers.trinity_header_mode: preserve`), headers are not modified. Trinity 2.x converts its input reads
and adds `/1` and `/2` itself (`seqtk-trinity seq -A -R 1` / `-R 2`), so files with identical IDs are accepted. This
was confirmed with Trinity 2.16.5 (§12).

If a downstream tool needs explicit mate suffixes, `append_mate_suffix` writes **copies** to `Trinity_Input/` with IDs
`@<baseID>/1` and `@<baseID>/2`. Sequence and quality lines are copied unchanged. The copy is written only if every
pair's base IDs match, and partial output is deleted on any mismatch. Raw and trimmed files are never modified.

## 8. Optional stages: strandedness and Trinity assembly

**Strandedness before assembly** (`--reference-transcripts FASTA`). A subsample of trimmed reads
(`rnaseq.strandedness_reads`, default 500,000 pairs) is quantified with `salmon quant -l A` against transcripts of the
same or a related species. Salmon's library type is translated to Trinity's `--SS_lib_type`:

| Salmon library type | Trinity `--SS_lib_type` | Typical protocol |
|---|---|---|
| ISR | RF | dUTP / Illumina TruSeq Stranded |
| ISF | FR | ligation-based (e.g. ScriptSeq) |
| SR / SF (single-end) | R / F | — |
| IU / U | (unstranded) | non-stranded |

If fewer than 10 % of reads map, the call is marked unreliable and isn't used. Results go to `reports/strandedness.tsv`.

**Assembly** (`--assemble`).
1. Trinity runs on the READY **paired-end** samples through a samples file (`condition`, `replicate`, left, right).
   If there are no paired-end samples, the single-end samples are assembled instead. The two library types are never
   combined.
2. `--SS_lib_type` is set automatically when all reliable strandedness calls agree (`rnaseq.ss_lib_type: auto`), or
   explicitly.
3. `TrinityStats.pl` reports gene and transcript counts and contig N50.
4. **Read representation:** Bowtie 2 maps a read subset per sample back to the assembly (`-k 20`) and reports the
   overall and concordant alignment rates. A warning is given below `rnaseq.min_backmap_pct` (default 70 %).
5. **Quantification and confirmation of strandedness:** `salmon quant -l A` runs per sample on the assembly
   (`quant/<sample>/`), producing transcript- and gene-level count and TPM matrices. Salmon's library type on the
   assembly is written to `reports/strandedness_post_assembly.tsv`. If the reads look stranded but Trinity ran
   without `--SS_lib_type`, a warning is given.
6. The assembly is reused on later runs while its inputs and settings are unchanged (`logs/state/_project.json`).

## 9. Outputs

```
<outdir>/
├── input/                      copies of the accession and metadata files
├── sra/<ACC>/<ACC>.sra         downloaded runs (kept unless --remove-sra)
├── fastq/raw/                  <sample>_R1/_R2.fastq.gz | <sample>_SE.fastq.gz (+ _orphans with split-3)
├── fastq/trimmed/{paired,unpaired,single}/
├── QC/Raw/{FastQC,MultiQC}/    per-file reports; multiqc_raw.html
├── QC/Trimmed/{FastQC,MultiQC,Trimmomatic,custom_content}/
├── QC/Strandedness/, QC/Assembly/        (optional stages)
├── Trinity_Input/              ONLY the final reads Trinity should use
├── trinity_assembly.Trinity.fasta, quant/ (with --assemble)
├── reports/                    tables below
├── logs/                       master log, one log per sample, stdout/stderr of every command, state files
├── temp/                       work folders (removed after success)
└── config/config.resolved.yaml the configuration actually used
```

| Report | Content |
|---|---|
| `trinity_sample_manifest.tsv` | Sample, Library_type, Left_reads, Right_reads, Single_end_reads, Status (READY / FAILED / …), Accession, Condition, Replicate |
| `trinity_samples_file.PE.txt`, `.SE.txt` | Trinity `--samples_file` format, one file per library type |
| `read_statistics.tsv` | raw reads, pairs, bases; raw length min/mean/median/max; %Q20, %Q30, %GC; trimmed pairs; paired and unpaired reads kept; reads discarded; % reads and % pairs kept; bases after trimming; final length and quality |
| `read_length_distribution.tsv` | long format: sample, raw/trimmed, read, length, count |
| `processing_summary.tsv` | status, failed stage, message, warnings, and the status of every stage, per sample (also invalid and duplicate accessions) |
| `sample_metadata.tsv` | NCBI/ENA run metadata merged with your metadata |
| `qc_raw_vs_trimmed.tsv` | FastQC metrics and module statuses, raw versus trimmed, per read |
| `fastqc_module_status.tsv` | every FastQC module status (the WARN/FAIL record) |
| `strandedness.tsv`, `strandedness_post_assembly.tsv` | optional stages |
| `software_versions.tsv`, `run_info.json` | command, resolved configuration, tool versions, flags, MD5 checksums, stage statuses |

Exit codes: 0 = all samples succeeded; 1 = at least one sample failed or an accession was invalid; 2 = usage,
configuration or dependency error.

## 10. Configuration and command-line reference

**Command line.**

| Option | Meaning |
|---|---|
| `--accessions`, `--accession`, `--metadata`, `--outdir`, `--config` | input and output (§4) |
| `--threads`, `--jobs`, `--memory` | total threads, samples run concurrently, total memory in GB (divided across jobs) |
| `--resume` / `--force` | skip finished stages / redo everything including the download (mutually exclusive) |
| `--dry-run`, `--check-deps` | print the plan and commands / report tool versions |
| `--skip-download`, `--skip-raw-qc`, `--skip-trimming`, `--skip-final-qc` | skip stage groups (`--skip-download` uses existing SRA files or raw FASTQ) |
| `--keep-sra` / `--remove-sra`, `--keep-temp` | file retention |
| `--no-metadata-fetch` | don't query NCBI or ENA |
| `--reference-transcripts FASTA` | enables the strandedness stage |
| `--assemble` | Trinity assembly and its checks |

**Key settings in `config/config.yaml`** (every key is optional; defaults are in `sra2trinity/config.py`):

| Section.key | Default | Meaning |
|---|---|---|
| `extraction.split_mode` | `split-files` | or `split-3`, which puts unmated reads in a separate file |
| `disk.min_free_gb`, `disk.extract_multiplier` | 20, 10 | disk-space checks |
| `download.retries`, `download.retry_wait_s` | 3, 30 | retry policy |
| `trimmomatic.illuminaclip.*` | 2:30:10:2:True | seed mismatches : palindrome : simple : min adapter length : keepBothReads |
| `trimmomatic.leading`, `trailing` | 3, 3 | |
| `trimmomatic.slidingwindow` | 4 : 15 | window size : required quality |
| `trimmomatic.minlen` | 36 | consider ~50 % of read length for 100–150 bp reads |
| `trimmomatic.extra_steps` | `[]` | e.g. `["HEADCROP:10"]` |
| `trimmomatic.adapters` | `auto` | or a FASTA path |
| `headers.trinity_header_mode` | `preserve` | or `append_mate_suffix` |
| `validation.engine` | `auto` (python) | or `seqkit` |
| `validation.fail_on_fastqc_fail` | `false` | make FastQC FAIL modules fatal |
| `metadata.layout_conflict` | `fail` | or `trust_data` |
| `platform.mismatch`, `platform.strategy_mismatch` | `fail`, `warn` | run compatibility |
| `trinity_input.link_mode` | `hardlink` | or `symlink` / `copy` |
| `rnaseq.ss_lib_type` | `auto` | or `none`, `RF`, `FR`, `R`, `F` |
| `rnaseq.trinity_extra_args` | `[]` | extra Trinity options |
| `cleanup.remove_sra_after_extraction` | `false` | |

## 11. Software and references

Please cite the tools the pipeline runs:

* **Sequence Read Archive / SRA Toolkit:** Leinonen R, Sugawara H, Shumway M. The Sequence Read Archive.
  *Nucleic Acids Res.* 2011;39(Database issue):D19–D21. [doi:10.1093/nar/gkq1019](https://doi.org/10.1093/nar/gkq1019).
  SRA Toolkit: https://github.com/ncbi/sra-tools
* **FastQC:** Andrews S. FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics.
  https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
* **MultiQC:** Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and
  samples in a single report. *Bioinformatics.* 2016;32(19):3047–3048.
  [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354)
* **Trimmomatic:** Bolger AM, Lohse M, Usadel B. Trimmomatic: a flexible trimmer for Illumina sequence data.
  *Bioinformatics.* 2014;30(15):2114–2120. [doi:10.1093/bioinformatics/btu170](https://doi.org/10.1093/bioinformatics/btu170)
* **Trinity:** Grabherr MG, Haas BJ, Yassour M, et al. Full-length transcriptome assembly from RNA-Seq data without a
  reference genome. *Nat Biotechnol.* 2011;29(7):644–652. [doi:10.1038/nbt.1883](https://doi.org/10.1038/nbt.1883);
  Haas BJ, Papanicolaou A, Yassour M, et al. *De novo* transcript sequence reconstruction from RNA-seq using the
  Trinity platform for reference generation and analysis. *Nat Protoc.* 2013;8(8):1494–1512.
  [doi:10.1038/nprot.2013.084](https://doi.org/10.1038/nprot.2013.084)
* **Salmon:** Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification
  of transcript expression. *Nat Methods.* 2017;14(4):417–419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)
* **Bowtie 2:** Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. *Nat Methods.* 2012;9(4):357–359.
  [doi:10.1038/nmeth.1923](https://doi.org/10.1038/nmeth.1923)
* **SeqKit:** Shen W, Le S, Li Y, Hu F. SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation.
  *PLoS One.* 2016;11(10):e0163962. [doi:10.1371/journal.pone.0163962](https://doi.org/10.1371/journal.pone.0163962)
* **pigz:** Adler M. pigz: a parallel implementation of gzip. https://zlib.net/pigz/

## 12. Testing

| Suite | What it covers | Result (v1.1.0) |
|---|---|---|
| `tests/test_units.py` | accession parsing and de-duplication; metadata aliases; header parsing (fasterq-dump, `/1`-`/2`, Casava 1.8); pairing, swapped mates, unequal counts, mis-ordered records; malformed FASTQ; truncated gzip; validated header normalisation; Trimmomatic step construction; configuration validation; platform/strategy checks; SeqKit engine; CLI | 23/23 passed |
| `tests/integration_test.py` | end to end on synthetic paired-end and single-end runs packed into real `.sra` archives: interrupted and corrupted downloads, an unknown accession, invalid and duplicate accessions, layout detection, read accounting, Trimmomatic orphans and dropped pairs, FastQC/MultiQC outputs, manifest, `--resume`, re-extraction after truncation, gzip corruption, `--force` recovery, mis-paired reads, header normalisation, layout conflicts, `--remove-sra`, parallel jobs | 60/60 passed |
| `tests/integration_assembly.py` | a stranded (RF) synthetic library: strandedness detection, Trinity with `--SS_lib_type RF`, TrinityStats, back-mapping, salmon matrices, assembly reuse on `--resume`, rejection of a Nanopore run | 10/10 passed |
| `tests/trinity_smoke_test.sh` | Trinity 2.16.5 accepts the pipeline's output: paired-end with unmodified headers, with `/1`-`/2` headers, single-end, and via `--samples_file` | 4 of 4 assemblies; each recovered the 40 simulated transcripts |

In the tests, only `prefetch` is replaced, by `tests/fake_prefetch.sh`, which copies locally built archives. Every
other tool (`vdb-validate`, `fasterq-dump`, FastQC, MultiQC, Trimmomatic, pigz, salmon, Trinity, Bowtie 2) is the real
program.
