#!/usr/bin/env python3
"""sra2trinity: NCBI SRA -> QC -> Trimmomatic -> Trinity-ready FASTQ preprocessing pipeline.

Run ``python sra2trinity.py --help`` for all options.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from sra2trinity.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
