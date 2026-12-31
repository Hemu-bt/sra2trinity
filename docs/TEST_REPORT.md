# Test report: sra2trinity v1.1.0

Date: 2026-12-26. Platform: Linux x86-64, 2 CPU cores. Tools (bioconda): sra-tools 3.4.1, FastQC 0.13.0,
MultiQC 1.35, Trimmomatic 0.40, pigz 2.8, SeqKit 2.14.0, Salmon 2.14.0, Trinity 2.16.5, Bowtie 2 (Trinity env).

| Suite | Result |
|---|---|
| `python -m pytest tests/test_units.py` | **23/23 passed** |
| `tests/integration_test.py` (core pipeline, end to end) | **60/60 checks passed** ([integration_results.tsv](integration_results.tsv)) |
| `tests/integration_assembly.py` (strandedness and Trinity assembly) | **10/10 checks passed** ([integration_assembly_results.tsv](integration_assembly_results.tsv)) |
| `tests/trinity_smoke_test.sh` (v1.0.0 outputs) | 4/4 Trinity assemblies completed: paired-end with unmodified fasterq-dump headers, with `/1`-`/2` headers, single-end, and via `--samples_file`; each recovered all 40 simulated transcripts |

## Test design
* **Data:**
  * Synthetic RNA-seq runs simulated from 40 random transcripts (`scripts/make_test_data.py`): two paired-end runs of
    20,000 pairs and one single-end run of 20,000 reads, all 100 bp.
  * The simulation includes adapter read-through on short inserts, 3′ quality decay, and reads whose quality collapses
    early, which produce orphans and dropped pairs.
  * For the assembly test, a stranded (dUTP-like, RF) library.
  * The reads are packed into **real SRA archives** with `latf-load` and `kar`, so `vdb-validate` and `fasterq-dump`
    run on genuine `.sra` files.
* **Network:** only `prefetch` is replaced. `tests/fake_prefetch.sh` copies the archives and can simulate an
  interrupted download, a silently corrupted download and an unresolvable accession.

## Results
* **Core suite:**
  * Invalid and duplicate accessions are reported.
  * The interrupted download is retried, and the corrupted one is caught by `vdb-validate` and fetched again.
  * The unknown accession fails at download.
  * Paired-end and single-end layouts are detected from the data, and raw headers are left unchanged.
  * Reads and pairs are counted separately, and Trimmomatic's summary equals the counted pairs.
  * Read accounting balances: 17,864 pairs kept, 747 + 725 orphans, 664 dropped pairs out of 20,000. Trimmed R1/R2
    are ID-matched record by record.
  * `Trinity_Input/` holds only the final reads; the manifest and Trinity samples files keep paired-end and
    single-end apart; all FastQC and MultiQC outputs are present.
  * Temporary files are cleaned up and SRA files are kept.
  * `--resume` doesn't download again, and re-runs only the affected stages.
  * A truncated raw file is re-extracted from the SRA file. Same-size gzip corruption leads to FAILED (and not
    READY), and `--force` recovers it.
  * Two swapped records in R2 are detected.
  * Header normalisation, layout-conflict failure, `--remove-sra` with re-download, parallel jobs, `--dry-run`,
    `--check-deps` and rejection of incompatible options all behave as intended.
* **Assembly suite:**
  * Strandedness before assembly: salmon ISR → `RF` (strand fraction 1.0).
  * Trinity ran with `--SS_lib_type RF` and produced 40 transcripts / 40 genes (40 simulated), contig N50 1,673.
  * Bowtie 2 back-mapping was 100 % for both samples, and Salmon reported ISR on the assembly.
  * Transcript and gene count matrices were written.
  * `--resume` reused the assembly.
  * A Nanopore run was rejected before any download.

## Not tested in the development environment
* **Real downloads from NCBI and the NCBI E-utilities lookup:** the environment had no access to NCBI. The ENA
  fallback was tested live on real runs (SRR390728, SRR1553607). A user's run on the public run SRR27420183 completed
  successfully (see docs/PIPELINE_DOCUMENTATION.md §13).
* **`scripts/install_ubuntu.sh` and the GitHub Actions workflow:** not executed. The test environment had the
  same packages.
* **Large-scale performance:** not benchmarked beyond the example run.
