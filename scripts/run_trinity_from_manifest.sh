#!/usr/bin/env bash
# Run Trinity on the READY paired-end samples listed by the pipeline (paired-end and single-end are
# never mixed). Uses Trinity's --samples_file, which Trinity reads as: condition<TAB>replicate<TAB>left<TAB>right
#
#   bash scripts/run_trinity_from_manifest.sh Project_RNAseq 16 100G [PE|SE]
set -euo pipefail
PROJECT="${1:?project directory}"
CPU="${2:-8}"
MEM="${3:-50G}"
TYPE="${4:-PE}"
SAMPLES="$PROJECT/reports/trinity_samples_file.${TYPE}.txt"
[ -s "$SAMPLES" ] || { echo "No READY $TYPE samples in $SAMPLES" >&2; exit 1; }
OUT="$PROJECT/trinity_out_${TYPE}"
echo "Samples file: $SAMPLES"; cat "$SAMPLES"
# Trinity requires the output directory name to contain 'trinity'
exec Trinity --seqType fq --samples_file "$SAMPLES" --CPU "$CPU" --max_memory "$MEM" --output "$OUT"
