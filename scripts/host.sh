#!/usr/bin/env bash
# First line of a job log: the node, the threads the job asked for, the node's
# CPUs and CPU model (read by scripts/summarize_benchmarks.py).
# usage: bash scripts/host.sh <threads> > <log>
model=$(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -n 1)
echo "# host=$(hostname) threads=$1 cpus=$(nproc) model=${model}"
