#!/usr/bin/env bash
# One-time: move the first run's v48 outputs into the per-release layout
# (spearfish/v48/, oarfish/v48/, logs/<rule>/v48/, benchmarks/<rule>/v48/).
# Run from the project directory. Safe to rerun; skips anything already moved.
set -euo pipefail

mv_glob() {  # mv_glob DEST_DIR PATTERN...
    local dest=$1; shift
    mkdir -p "$dest"
    for f in "$@"; do
        [[ -e $f ]] && mv -v "$f" "$dest"/
    done
    return 0
}

mv_glob spearfish/v48 spearfish/sgnex_*
mv_glob oarfish/v48   oarfish/sgnex_*
for r in spearfish_map oarfish_quant; do
    mv_glob logs/$r/v48 logs/$r/sgnex_*.log
    mv_glob benchmarks/$r/v48 benchmarks/$r/sgnex_*.tsv
done
mv_glob logs/spearfish_index logs/spearfish_index.v48.log
[[ -e logs/spearfish_index.v48.log ]] && mv -v logs/spearfish_index.v48.log logs/spearfish_index/v48.log
[[ -e benchmarks/spearfish_index/v48.tsv || ! -e logs/spearfish_index/v48.log ]] || true
echo "done. Then: snakemake -n --rerun-triggers mtime"
