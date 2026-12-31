#!/usr/bin/env bash
# Report whether every tool the pipeline needs is installed, with versions and paths.
# Usage: bash scripts/check_dependencies.sh [--config config/config.yaml]
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
exec python3 "$HERE/sra2trinity.py" --check-deps "$@"
