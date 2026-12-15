#!/usr/bin/env python3
"""Collect snakemake benchmark files into one table of time and memory per job.

usage: python scripts/summarize_benchmarks.py [benchmarks_dir] > summary/resources.tsv
path layout: benchmarks/<rule>/v<rel>[/<set>]/<sample>.tsv
columns: rule, release, set, sample, wall (h:m:s), wall_s, max_rss_gb, cpu_time_s
(max_rss is the peak resident memory of the job's process tree as sampled by
snakemake; sacct MaxRSS is the scheduler's own number and is the one to size
SLURM requests from)
"""
import sys
from pathlib import Path

import pandas as pd

root = Path(sys.argv[1] if len(sys.argv) > 1 else "benchmarks")
rows = []
for f in sorted(root.rglob("*.tsv")):
    parts = f.relative_to(root).with_suffix("").parts
    rule, rest = parts[0], list(parts[1:])
    release = rest[0].lstrip("v") if rest and rest[0].startswith("v") else ""
    sample = rest[-1] if len(rest) > 1 else ""
    set_ = rest[1] if len(rest) > 2 else ""
    b = pd.read_csv(f, sep="\t")
    if b.empty:
        continue
    r = b.iloc[0]
    s = float(r["s"])
    h, rem = divmod(int(round(s)), 3600)
    rows.append({
        "rule": rule, "release": release, "set": set_, "sample": sample,
        "wall": f"{h}:{rem // 60:02d}:{rem % 60:02d}",
        "wall_s": round(s, 1),
        "max_rss_gb": round(float(r["max_rss"]) / 1024, 2),
        "cpu_time_s": round(float(r["cpu_time"]), 1),
    })
pd.DataFrame(rows).to_csv(sys.stdout, sep="\t", index=False)
