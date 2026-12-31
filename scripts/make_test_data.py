#!/usr/bin/env python3
"""Generate a small synthetic RNA-seq dataset for testing (no network needed).

Writes fasterq-dump-style FASTQ (headers '@SRR9000001.1 1 length=100', identical in R1 and R2):
  <out>/transcripts.fa                  reference transcripts the reads were sampled from
  <out>/<ACC>_1.fastq / _2.fastq        paired-end runs (with TruSeq adapter read-through, 3' quality decay)
  <out>/<ACC>.fastq                     single-end run
Use --gzip to write .fastq.gz.
"""
import argparse
import gzip
import random
from pathlib import Path

AD_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"
AD_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def qual_string(rng, n, bad=0.0):
    """bad: fraction of the read (from the 5' end) after which quality collapses (0 = never)."""
    q = []
    for i in range(n):
        base = 36 - int(18 * (i / n) ** 3)          # 3' quality decay
        if bad and i > n * bad:
            base = 8
        q.append(chr(33 + max(2, min(41, int(rng.gauss(base, 3))))))
    return "".join(q)


def mutate(rng, s, qual):
    out = []
    for b, qc in zip(s, qual):
        err = 10 ** (-(ord(qc) - 33) / 10)
        out.append(rng.choice("ACGT") if rng.random() < err else b)
    return "".join(out)


def opener(path, gz):
    return gzip.open(path, "wt", compresslevel=1) if gz else open(path, "w")


def make_transcripts(rng, n, out):
    tx = []
    with open(out, "w") as fh:
        for i in range(n):
            L = rng.randint(600, 2500)
            gc = rng.uniform(0.4, 0.55)
            seq = "".join(rng.choices("ACGT", weights=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2], k=L))
            tx.append(seq)
            fh.write(f">tx{i + 1}\n")
            for j in range(0, L, 70):
                fh.write(seq[j:j + 70] + "\n")
    return tx


def simulate_pe(rng, tx, acc, n_pairs, rl, outdir, gz, stranded="none"):
    ext = ".fastq.gz" if gz else ".fastq"
    weights = [rng.paretovariate(1.2) for _ in tx]
    with opener(outdir / f"{acc}_1{ext}", gz) as f1, opener(outdir / f"{acc}_2{ext}", gz) as f2:
        for i in range(1, n_pairs + 1):
            t = rng.choices(tx, weights=weights)[0]
            ins = int(rng.gauss(280, 60)) if rng.random() > 0.15 else rng.randint(20, rl - 5)
            ins = max(20, min(ins, len(t)))
            st = rng.randint(0, len(t) - ins)
            frag = t[st:st + ins]
            # unstranded: random orientation; RF (dUTP): R1 antisense; FR: R1 sense
            if stranded == "RF" or (stranded == "none" and rng.random() < 0.5):
                frag = revcomp(frag)
            r1 = (frag + AD_R1)[:rl] if ins < rl else frag[:rl]
            r2 = (revcomp(frag) + AD_R2)[:rl] if ins < rl else revcomp(frag)[:rl]
            r1 = r1.ljust(rl, "A")
            r2 = r2.ljust(rl, "A")
            # ~4% of R1 and ~4% of R2 independently collapse early (-> orphans / dropped pairs),
            # ~5% degrade after 60% of the read (-> trimmed but kept)
            b1 = 0.15 if rng.random() < 0.04 else (0.6 if rng.random() < 0.05 else 0.0)
            b2 = 0.15 if rng.random() < 0.04 else (0.6 if rng.random() < 0.05 else 0.0)
            q1, q2 = qual_string(rng, rl, b1), qual_string(rng, rl, b2)
            r1, r2 = mutate(rng, r1, q1), mutate(rng, r2, q2)
            hdr = f"{acc}.{i} {i} length={rl}"
            f1.write(f"@{hdr}\n{r1}\n+{hdr}\n{q1}\n")
            f2.write(f"@{hdr}\n{r2}\n+{hdr}\n{q2}\n")


def simulate_se(rng, tx, acc, n, rl, outdir, gz):
    ext = ".fastq.gz" if gz else ".fastq"
    with opener(outdir / f"{acc}{ext}", gz) as fh:
        for i in range(1, n + 1):
            t = rng.choice(tx)
            ins = int(rng.gauss(250, 60)) if rng.random() > 0.1 else rng.randint(20, rl - 5)
            ins = max(20, min(ins, len(t)))
            st = rng.randint(0, len(t) - ins)
            frag = t[st:st + ins]
            r = ((frag + AD_R1)[:rl] if ins < rl else frag[:rl]).ljust(rl, "A")
            q = qual_string(rng, rl, 0.15 if rng.random() < 0.04 else (0.6 if rng.random() < 0.05 else 0.0))
            r = mutate(rng, r, q)
            hdr = f"{acc}.{i} {i} length={rl}"
            fh.write(f"@{hdr}\n{r}\n+{hdr}\n{q}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pe", nargs="*", default=["SRR9000001", "SRR9000002"])
    ap.add_argument("--se", nargs="*", default=["SRR9000003"])
    ap.add_argument("--pairs", type=int, default=20000)
    ap.add_argument("--read-length", type=int, default=100)
    ap.add_argument("--transcripts", type=int, default=40)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--gzip", action="store_true")
    ap.add_argument("--stranded", choices=["none", "RF", "FR"], default="none",
                    help="library strandedness of the simulated paired-end runs")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(a.seed)
    tx = make_transcripts(rng, a.transcripts, a.out / "transcripts.fa")
    for acc in a.pe:
        simulate_pe(rng, tx, acc, a.pairs, a.read_length, a.out, a.gzip, a.stranded)
    for acc in a.se:
        simulate_se(rng, tx, acc, a.pairs, a.read_length, a.out, a.gzip)
    print(f"wrote synthetic data to {a.out}")


if __name__ == "__main__":
    main()
