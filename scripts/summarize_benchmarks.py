#!/usr/bin/env python3
"""Collect snakemake benchmark files into one table of time and memory per job.

usage: python scripts/summarize_benchmarks.py > summary/resources.tsv
layout: benchmarks/<rule>/<ref>[/<run>/<sample>].tsv (bambu: <rule>/<aligner>/<ref>)
        logs/<same path>.log, whose first line (scripts/host.sh) gives the node,
        threads and CPU model; stats/reads/<sample>.tsv (seqkit) gives reads
columns: rule, ref, run, sample, threads, host, cpu_model, wall, wall_s,
         cpu_time_s, max_rss_gb, reads, reads_per_s, reads_per_s_per_thread
(max_rss is snakemake's sampled peak; sacct MaxRSS is the scheduler's number,
the one to size SLURM requests from)
"""
import re
import sys
from pathlib import Path

import pandas as pd

MAPPERS = {"rammap_quant", "spearfish_map", "map_spliced", "minimap2_align"}

nreads = {}
for f in Path("stats/reads").glob("*.tsv"):
    s = pd.read_csv(f, sep="\t")
    nreads[f.stem] = int(str(s["num_seqs"].iloc[0]).replace(",", ""))

rows = []
for f in sorted(Path("benchmarks").rglob("*.tsv")):
    parts = f.relative_to("benchmarks").with_suffix("").parts
    rule, rest = parts[0], list(parts[1:])
    ref, run, sample = "", "", ""
    if len(rest) == 3:
        ref, run, sample = rest
    elif len(rest) == 2:
        ref = f"{rest[0]}/{rest[1]}"
    elif rest:
        ref = rest[0]
    b = pd.read_csv(f, sep="\t")
    if b.empty:
        continue
    r = b.iloc[0]

    host = model = ""
    threads = None
    log = Path("logs", *parts[:-1], parts[-1] + ".log")
    if log.exists():
        first = log.open().readline()
        m = re.match(r"# host=(\S+) threads=(\d+) cpus=\d+ model=(.*)", first)
        if m:
            host, threads, model = m.group(1), int(m.group(2)), m.group(3).strip()

    s = float(r["s"])
    h, rem = divmod(int(round(s)), 3600)
    n = nreads.get(sample) if rule in MAPPERS else None
    rows.append({
        "rule": rule, "ref": ref, "run": run, "sample": sample,
        "threads": threads, "host": host, "cpu_model": model,
        "wall": f"{h}:{rem // 60:02d}:{rem % 60:02d}",
        "wall_s": round(s, 1),
        "cpu_time_s": round(float(r["cpu_time"]), 1),
        "max_rss_gb": round(float(r["max_rss"]) / 1024, 2),
        "reads": n,
        "reads_per_s": round(n / s) if n else None,
        "reads_per_s_per_thread": round(n / s / threads) if n and threads else None,
    })
pd.DataFrame(rows).to_csv(sys.stdout, sep="\t", index=False)
