#!/usr/bin/env python3
"""Make the decoy set: unspliced genomic windows as extra 'transcripts'.

Windows of `width` bases, `per_chrom` of them back to back on each of chr1..22,
starting at `start` (1-based), + strand: the same windows as novel.fa in the
earlier oarfish tests (500 x 1 kb from 1 Mb per autosome, 11,000 in all). Reads
that land on them are intronic or intergenic, so they measure leakage.

Writes a FASTA (decoy1, decoy2, ...) and a GTF with one transcript and one exon
per window (gene_id = transcript_id = decoyN).

usage: make_decoys.py --genome G.fa --samtools PATH --fasta out.fa --gtf out.gtf
                      [--per-chrom 500] [--width 1000] [--start 1000001]
"""
import argparse
import subprocess

p = argparse.ArgumentParser()
p.add_argument("--genome", required=True)
p.add_argument("--samtools", default="samtools")
p.add_argument("--fasta", required=True)
p.add_argument("--gtf", required=True)
p.add_argument("--per-chrom", type=int, default=500)
p.add_argument("--width", type=int, default=1000)
p.add_argument("--start", type=int, default=1000001)
a = p.parse_args()

windows = []
for c in range(1, 23):
    for i in range(a.per_chrom):
        s = a.start + i * a.width
        windows.append((f"chr{c}", s, s + a.width - 1))

regions = [f"{c}:{s}-{e}" for c, s, e in windows]
out = subprocess.run([a.samtools, "faidx", a.genome, *regions],
                     check=True, capture_output=True, text=True).stdout

n = 0
with open(a.fasta, "w") as fa:
    for line in out.splitlines():
        if line.startswith(">"):
            n += 1
            fa.write(f">decoy{n}\n")
        else:
            fa.write(line + "\n")
assert n == len(windows), f"expected {len(windows)} sequences, got {n}"

with open(a.gtf, "w") as gtf:
    for i, (c, s, e) in enumerate(windows, 1):
        attr = f'gene_id "decoy{i}"; transcript_id "decoy{i}"; gene_type "decoy"; transcript_type "decoy";'
        gtf.write(f"{c}\tdecoy\ttranscript\t{s}\t{e}\t.\t+\t.\t{attr}\n")
        gtf.write(f"{c}\tdecoy\texon\t{s}\t{e}\t.\t+\t.\t{attr} exon_number 1;\n")

print(f"{n} decoys written")
