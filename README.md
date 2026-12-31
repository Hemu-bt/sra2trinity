# sra2trinity

**A validated, resumable pipeline from NCBI SRA accessions to Trinity-ready RNA-seq reads.**


`sra2trinity` downloads RNA-seq runs from the NCBI Sequence Read Archive and checks the data at every step. It then
trims adapters and low-quality bases and writes paired-end and single-end reads ready for Trinity, with QC reports, read
statistics and a sample manifest. It can also run the Trinity assembly.

```
prefetch → vdb-validate → fasterq-dump → FastQC → Trimmomatic → FastQC/MultiQC → Trinity_Input → [Trinity]
```

- **No silent read loss:** every read is accounted for, before and after trimming.
- **Verified pairing:** R1 and R2 are checked record by record, and headers are never changed silently.
- **Resumable:** finished stages are skipped, and finished downloads are never repeated.

## Installation (Ubuntu)

```bash
git clone https://github.com/<your-account>/sra2trinity.git
cd sra2trinity
bash scripts/install_ubuntu.sh
conda activate sra2trinity
python sra2trinity.py --check-deps
```

## Usage

```bash
# one run
python sra2trinity.py --accession SRR27420183 --outdir Project_RNAseq --threads 8

# many runs with sample names, resumable
python sra2trinity.py --accessions input/sra_accessions.txt --metadata input/sample_metadata.tsv \
                       --outdir Project_RNAseq --threads 16 --resume

# with strandedness detection and Trinity assembly
python sra2trinity.py --metadata input/sample_metadata.tsv --outdir Project_RNAseq --threads 16 --memory 100 \
                       --reference-transcripts related_transcripts.fa --assemble
```

Run `python sra2trinity.py --help` for all options.

## Main outputs

| Path | Content |
|---|---|
| `Trinity_Input/` | final clean reads for Trinity |
| `reports/trinity_sample_manifest.tsv` | samples, read files and status |
| `reports/read_statistics.tsv` | reads, pairs and quality before and after trimming |
| `QC/Raw/MultiQC/`, `QC/Trimmed/MultiQC/` | QC reports |

## Documentation

Full documentation: [docs/PIPELINE_DOCUMENTATION.md](docs/PIPELINE_DOCUMENTATION.md). Test results:
[docs/TEST_REPORT.md](docs/TEST_REPORT.md).

## Citation

Please cite this software using [`CITATION.cff`](CITATION.cff), and also cite the tools it runs (listed there).
