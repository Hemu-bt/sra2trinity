#!/usr/bin/env bash
# TEST SHIM ONLY - stands in for NCBI 'prefetch' when the network is unavailable.
# Copies <FAKE_SRA_STORE>/<ACC>/<ACC>.sra into --output-directory, using prefetch's layout.
#   FAKE_FAIL_ONCE="ACC1 ACC2"     first call exits 1 after writing a partial file (interrupted download)
#   FAKE_CORRUPT_ONCE="ACC"        first call writes a corrupted copy and exits 0 (caught by vdb-validate)
#   unknown accessions             'item not found', exit 3 (like an accession NCBI cannot resolve)
# Every call is appended to $FAKE_SRA_STORE/calls.log
set -u
ACC=""; OUT="."
while [ $# -gt 0 ]; do
  case "$1" in
    --output-directory|-O) OUT="$2"; shift 2;;
    --max-size|-X|--force|-f) shift 2;;
    --version) echo "prefetch : 3.4.1 (fake test shim)"; exit 0;;
    -*) shift;;
    *) ACC="$1"; shift;;
  esac
done
STORE="${FAKE_SRA_STORE:?set FAKE_SRA_STORE}"
echo "$(date +%s) $ACC" >> "$STORE/calls.log"
SRC="$STORE/$ACC/$ACC.sra"
if [ ! -f "$SRC" ]; then
  echo "$(date) prefetch.3.4.1 err: item not found while resolving query within virtual file system module - failed to resolve accession '$ACC'" >&2
  exit 3
fi
mkdir -p "$OUT/$ACC"
DST="$OUT/$ACC/$ACC.sra"
MARK="$STORE/.done_$ACC"
if [[ " ${FAKE_FAIL_ONCE:-} " == *" $ACC "* ]] && [ ! -f "$MARK.fail" ]; then
  touch "$MARK.fail"
  head -c 100000 "$SRC" > "$DST"
  echo "prefetch.3.4.1 err: connection reset by peer while reading $ACC" >&2
  exit 1
fi
if [[ " ${FAKE_CORRUPT_ONCE:-} " == *" $ACC "* ]] && [ ! -f "$MARK.corrupt" ]; then
  touch "$MARK.corrupt"
  python3 - "$SRC" "$DST" <<'EOF'
import sys
d = bytearray(open(sys.argv[1], 'rb').read())
mid = len(d) // 2
for i in range(mid, mid + 4096):
    d[i] ^= 0xFF
open(sys.argv[2], 'wb').write(d)
EOF
  echo "'$ACC' was downloaded successfully"
  exit 0
fi
cp "$SRC" "$DST"
echo "'$ACC' was downloaded successfully"
exit 0
