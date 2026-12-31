#!/usr/bin/env bash
# Install sra2trinity dependencies on Ubuntu (20.04/22.04/24.04) with Miniforge + mamba.
#
#   bash scripts/install_ubuntu.sh               # main env + Trinity env
#   bash scripts/install_ubuntu.sh --main-only   # main env only (everything except --assemble)
#
# Two environments are created because Trinity's dependencies conflict with a recent Python:
#   sra2trinity          sra-tools, FastQC, MultiQC, Trimmomatic, pigz, seqkit, salmon
#   sra2trinity-trinity  Trinity + bowtie2
# Trinity's absolute tool paths are written into config/config.yaml (tools: section) so the pipeline,
# run from the main env, finds them. Nothing needs root except the optional apt step.
set -euo pipefail

MAIN_ONLY=0
[ "${1:-}" = "--main-only" ] && MAIN_ONLY=1
PREFIX="${MINIFORGE_PREFIX:-$HOME/miniforge3}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if command -v sudo >/dev/null 2>&1 && sudo -n true 2>/dev/null; then
  echo "==> Installing basic system packages"
  sudo apt-get update -y
  sudo apt-get install -y --no-install-recommends curl bzip2 ca-certificates coreutils pigz
else
  echo "==> Skipping apt (no passwordless sudo). Make sure curl and bzip2 are available."
fi

CONDA_BIN=""
for c in mamba conda; do
  if command -v "$c" >/dev/null 2>&1; then CONDA_BIN="$(command -v "$c")"; break; fi
done
if [ -z "$CONDA_BIN" ] && [ -x "$PREFIX/bin/mamba" ]; then CONDA_BIN="$PREFIX/bin/mamba"; fi
if [ -z "$CONDA_BIN" ]; then
  echo "==> Installing Miniforge into $PREFIX"
  INSTALLER="Miniforge3-Linux-$(uname -m).sh"
  curl -fsSL -o "/tmp/$INSTALLER" "https://github.com/conda-forge/miniforge/releases/latest/download/$INSTALLER"
  bash "/tmp/$INSTALLER" -b -p "$PREFIX"
  rm -f "/tmp/$INSTALLER"
  CONDA_BIN="$PREFIX/bin/mamba"
fi
echo "==> Using $CONDA_BIN"

make_env() {  # name yml
  if "$CONDA_BIN" env list | awk '{print $1}' | grep -qx "$1"; then
    "$CONDA_BIN" env update -n "$1" -f "$2"
  else
    "$CONDA_BIN" env create -n "$1" -f "$2"
  fi
}

make_env sra2trinity "$HERE/environment.yml"
if [ "$MAIN_ONLY" = 0 ]; then
  make_env sra2trinity-trinity "$HERE/environment-trinity.yml"
  TRI_BIN="$("$CONDA_BIN" run -n sra2trinity-trinity sh -c 'dirname $(command -v Trinity)')"
  echo "==> Recording tool paths in config/config.yaml"
  "$CONDA_BIN" run -n sra2trinity python - "$HERE/config/config.yaml" "$TRI_BIN" <<'EOF'
import sys, re
cfg, tri = sys.argv[1:3]
txt = open(cfg).read()
def setp(key, val):
    global txt
    txt = re.sub(rf'^(  {key}:\s*)""', rf'\g<1>"{val}"', txt, count=1, flags=re.M)
setp("trinity", f"{tri}/Trinity"); setp("bowtie2", f"{tri}/bowtie2"); setp("bowtie2_build", f"{tri}/bowtie2-build")
open(cfg, "w").write(txt)
EOF
fi

echo "==> Checking dependencies"
"$CONDA_BIN" run -n sra2trinity python "$HERE/sra2trinity.py" --check-deps || true

cat <<EOF

Installation finished.
  conda activate sra2trinity
  python $HERE/sra2trinity.py --check-deps
  python $HERE/sra2trinity.py --accessions input/sra_accessions.txt --outdir Project_RNAseq --threads 8
EOF
