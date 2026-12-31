#!/usr/bin/env bash
# Assemble pipeline outputs with Trinity to confirm they are accepted (paired with fasterq-dump-style
# headers, paired with /1 /2 headers, and single-end). Run in an environment with Trinity installed.
#   bash tests/trinity_smoke_test.sh <integration work dir> <CPU> <max_memory>
set -euo pipefail
W="${1:-/tmp/s2t_it}"; CPU="${2:-2}"; MEM="${3:-4G}"
P="$W/Project_RNAseq"; N="$W/Project_suffix"
OUT="$W/trinity_tests"; mkdir -p "$OUT"
Trinity --version 2>/dev/null | head -1 || true

run() {  # name, args...
  local name="$1"; shift
  local t0=$(date +%s)
  if Trinity --seqType fq "$@" --CPU "$CPU" --max_memory "$MEM" --output "$OUT/trinity_$name" \
       --full_cleanup > "$OUT/$name.log" 2>&1; then
    local fa="$OUT/trinity_$name.Trinity.fasta"
    local n=$(grep -c '^>' "$fa" || true)
    echo -e "$name\tPASS\t$n transcripts\t$(( $(date +%s) - t0 )) s"
  else
    echo -e "$name\tFAIL\tsee $OUT/$name.log"; tail -20 "$OUT/$name.log"
  fi
}

run PE_preserved_headers --left "$P/Trinity_Input/Leaf_ctrl_1_R1.paired.fastq.gz" \
                         --right "$P/Trinity_Input/Leaf_ctrl_1_R2.paired.fastq.gz"
run PE_mate_suffix_headers --left "$N/Trinity_Input/Norm_R1.paired.fastq.gz" \
                           --right "$N/Trinity_Input/Norm_R2.paired.fastq.gz"
run SE --single "$P/Trinity_Input/Root_ctrl_1_SE.trimmed.fastq.gz"
run PE_samples_file --samples_file "$P/reports/trinity_samples_file.PE.txt"
