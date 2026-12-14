#!/usr/bin/env python3
"""
Simulate a small reverse-stranded (RF, dUTP-style) paired-end RNA-seq dataset
for testing the pipeline: 300 synthetic genes with complete ORFs, every fourth
gene with an alternative isoform, uneven expression, 0.4% sequencing errors,
low-quality read tails, adapter read-through and some low-complexity reads.

Usage:  python3 simulate_reads.py [OUTDIR]     (default: test_data)
Writes  OUTDIR/rep{1,2,3}_R{1,2}.fastq.gz  (~195,000 read pairs in total)
Needs   numpy (included in the pipeline's conda environment)
"""
import os
import sys
import numpy as np, gzip

outdir = sys.argv[1] if len(sys.argv) > 1 else "test_data"
os.makedirs(outdir, exist_ok=True)
rng = np.random.default_rng(7)
codons = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c not in ("TAA","TAG","TGA")]
def rseq(n, gc=0.42):
    p=[(1-gc)/2, gc/2, gc/2, (1-gc)/2]
    return "".join(rng.choice(list("ACGT"), size=n, p=p))
tx = []  # (name, seq, expression)
for g in range(300):
    n_cod = int(rng.integers(120, 900))
    cds = "ATG" + "".join(rng.choice(codons, size=n_cod)) + "TAA"
    u5, u3 = rseq(int(rng.integers(40, 250))), rseq(int(rng.integers(80, 600)))
    seq = u5 + cds + u3
    expr = float(rng.lognormal(2.0, 1.3))
    tx.append((f"g{g}_i1", seq, expr))
    if g % 4 == 0:   # alternative isoform: skip an in-frame internal block
        a = len(u5) + 3 * int(rng.integers(20, n_cod // 3))
        b = a + 3 * int(rng.integers(15, 60))
        tx.append((f"g{g}_i2", seq[:a] + seq[b:], expr * 0.5))
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
ADAPT1, ADAPT2 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
w = np.array([t[2] * len(t[1]) for t in tx]); w /= w.sum()
RL = 100
def mutate(s):
    a = np.frombuffer(s.encode(), dtype=np.uint8).copy()
    m = rng.random(len(a)) < 0.004
    a[m] = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), size=m.sum())
    return a.tobytes().decode()
def qual(n, bad_tail):
    q = rng.integers(30, 41, size=n)
    if bad_tail: q[-int(rng.integers(10, 40)):] = rng.integers(2, 15)
    return "".join(chr(33 + int(x)) for x in q)
for rep, npairs in ((1, 70000), (2, 60000), (3, 65000)):
    with gzip.open(os.path.join(outdir, f"rep{rep}_R1.fastq.gz"), "wt", compresslevel=1) as f1, gzip.open(os.path.join(outdir, f"rep{rep}_R2.fastq.gz"), "wt", compresslevel=1) as f2:
        idx = rng.choice(len(tx), size=npairs, p=w)
        for k, i in enumerate(idx):
            s = tx[i][1]
            fl = int(np.clip(rng.normal(260, 50), 70, len(s)))
            st = int(rng.integers(0, len(s) - fl + 1))
            frag = s[st:st+fl]
            # dUTP / RF library: read 1 is antisense, read 2 is sense
            r1 = (rc(frag) + ADAPT1)[:RL]; r2 = (frag + ADAPT2)[:RL]
            if rng.random() < 0.01: r1 = "A" * RL          # low-complexity junk
            bt = rng.random() < 0.08
            f1.write(f"@r{rep}_{k}/1\n{mutate(r1)}\n+\n{qual(RL, bt)}\n")
            f2.write(f"@r{rep}_{k}/2\n{mutate(r2)}\n+\n{qual(RL, bt)}\n")
print(f"{len(tx)} transcripts from 300 genes simulated; reads written to {outdir}/")
