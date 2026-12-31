# MultiQC report structure

The pipeline writes two MultiQC reports. Sample names come from the file names, so each read file
appears separately.

## QC/Raw/MultiQC/multiqc_raw.html
Input: `QC/Raw/FastQC/<sample>/*_fastqc.zip`

```
General Statistics           one row per read file: <sample>_R1, <sample>_R2 (or <sample>_SE)
                             %Dups, %GC, read length, M seqs
FastQC
  ├─ Sequence Counts         unique vs duplicate reads per file
  ├─ Sequence Quality Histograms   mean Phred per position (R1 and R2 side by side)
  ├─ Per Sequence Quality Scores
  ├─ Per Base Sequence Content
  ├─ Per Sequence GC Content
  ├─ Per Base N Content
  ├─ Sequence Length Distribution
  ├─ Sequence Duplication Levels
  ├─ Overrepresented sequences
  ├─ Adapter Content         drives Nextera/TruSeq auto-selection
  └─ Status Checks           PASS/WARN/FAIL heatmap for every module x file
```
Data tables are in `QC/Raw/MultiQC/multiqc_raw_data/` (TSV).

## QC/Trimmed/MultiQC/multiqc_trimmed.html
Inputs: `QC/Trimmed/FastQC/<sample>/`, `QC/Trimmed/Trimmomatic/<sample>.trimmomatic.log`,
`QC/Trimmed/custom_content/read_accounting_mqc.tsv`

```
General Statistics           <sample>_R1.paired, <sample>_R2.paired, <sample>_R1.unpaired,
                             <sample>_R2.unpaired, <sample>_SE.trimmed + Trimmomatic % surviving
sra2trinity read accounting  pipeline table: raw reads/pairs, trimmed pairs, unpaired reads,
                             reads discarded, % reads and % pairs retained, mean final length, %Q30
Trimmomatic                  surviving pairs / forward only / reverse only / dropped, per sample
FastQC                       same sections as the raw report, for the trimmed files
```

Empty unpaired files (no orphans) are not given to FastQC, and the sample log records this.

For a numeric raw-vs-trimmed comparison per read, use `reports/qc_raw_vs_trimmed.tsv`. For every
FastQC module status (the WARN and FAIL records), use `reports/fastqc_module_status.tsv`.
