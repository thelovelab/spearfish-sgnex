#set page(margin: 1.2cm)
#set text(size: 8.5pt)
#set par(justify: true, leading: 0.5em)
#show heading: set block(above: 0.8em, below: 0.4em)
#show heading.where(level: 2): set text(10pt)
#set table(inset: 3.5pt, stroke: 0.4pt + gray)

#align(center)[
  #text(14pt, weight: "bold")[Transcriptome vs spliced-to-genome mapping: proposed experiment plan] \
  #text(8.5pt)[spearfish / oarfish benchmark on SG-NEx and GTEx ONT data. Draft 2026-12-17; no default mapping path is proposed]
]

== Starting point
- *SG-NEx (Longleaf, Snakemake):* H9 ONT cDNA rep2–4 (about 21–24M reads each). spearfish transcriptome route (two-step RAD and one-step, which match byte for byte) done on GENCODE v48 and v49; spliced-to-genome route done on a 1M-read pilot only.
- *Older minimap2 runs:* oarfish 0.9.4 SG-NEx quants (v48/v49, rep2, with `time -v`), and a v48 run with 11k synthetic "novel" decoys (1 kb unspliced genomic windows on chr1–22), which can serve as an intronic/intergenic leakage probe.
- *GTEx v9 (AnVIL/Terra):* 11 PTBP1 knockdown/control fibroblast samples. oarfish 0.9.4 minimap2 quants (v48), plus `minimap2 -ax splice` BAMs → bambu (v48 GTF, Broad hg38).

== Confounds to fix first
+ *Threads:* the oarfish step used 8 threads, mapping and one-step jobs 32. Suggested settings:
  - *Main runs:* 32 threads for every step of every path (R, T map, T `oarfish -a`, G `map-spliced`, G `oarfish --genome-alignments`), SLURM `--cpus-per-task=32`. For the two-step routes, compare the sum of the two steps with R.
  - *Scaling series (rep2, v48, R/T/G):* 8, 16, 32 and 64 threads, to show how each mapper scales and where returns flatten.
  - *Timing runs:* request whole nodes (`--exclusive`) on one partition and node type, so other jobs and different hardware don't add noise.
  - *GTEx (AnVIL):* 16 vCPUs per VM to keep cloud cost down, plus a 32-vCPU run on one sample to tie the AnVIL and Longleaf timings together.
  - *Report:* wall time, CPU time, reads/s and reads/s per thread.
+ *Filters:* the genome route ran without `--filter-group no-filters` (likely why only 62% of pilot reads were quantified). Use the same filters on every path.
+ *Versions:* rerun the minimap2 baseline in the same environment with the same oarfish version; keep the 0.9.4 runs for history only.
+ *Genome:* GTEx used Broad hg38 (ALT contigs), SG-NEx the GENCODE primary assembly. Propose the GENCODE primary assembly for both.

== Matrix
#grid(columns: (1fr, 1fr), gutter: 10pt,
  table(columns: (auto, 1fr),
    table.header([*path*], [*description and role*]),
    [*R*], [`oarfish --mapper rammap` (RAM map): runtime baseline (Rob's request)],
    [*T*], [spearfish transcriptome, two-step RAD (one-step for timing only): candidate],
    [*G*], [spearfish `map-spliced` → `oarfish --genome-alignments`: candidate],
    [*B*], [genome BAM → bambu discovery + quant, with v48 and with v50 GTF, on both datasets: discovery reference],
  ),
  table(columns: (auto, 1fr),
    table.header([*reference*], [*purpose*]),
    [v48, v50], [release effect, especially the large lncRNA expansion after v48 (v49 skipped; existing v49 runs kept but not analysed)],
    [v48 / v50 + decoys], [leakage: reads absorbed by intronic/intergenic decoys (FASTA for R/T; single-exon GTF entries for G)],
    [ref + bambu novel], [novel-transcript test with data-driven additions; whether the novel set comes from the bambu run on v48 or on v50 is decided after comparing those runs],
  ),
)

#v(4pt)
#table(columns: (auto, auto, 1fr, auto),
  table.header([*phase*], [*dataset*], [*design*], [*runs*]),
  [1], [SG-NEx rep2–4], [{R, T, G} × {v48, v50}], [18],
  [1], [SG-NEx rep2–4], [{R, T, G} × {v48+decoy, v50+decoy}], [18],
  [1], [SG-NEx rep2], [timing and thread scaling: {R, T, G} × {8, 16, 32, 64} threads × 2 trials on v48, whole nodes], [24],
  [1], [SG-NEx rep2–4], [B × {v48 GTF, v50 GTF} on G BAMs and on new `minimap2 -ax splice` BAMs (3 alignments)], [4 joint jobs],
  [2], [GTEx, 11 samples], [{R, T, G} × {v48, v50}], [66],
  [2], [GTEx, 11 samples], [B × {v48 GTF, v50 GTF} on existing minimap2 BAMs (only bambu reruns)], [2 joint jobs],
)

*v50-only transcripts as candidates, not ground truth.* Many transcripts new in v50 (mostly lncRNAs) may not be real, so they are a set to test, not a benchmark. Score each against the data: full-length reads spanning all its junctions, independent rediscovery by bambu with the v48 GTF, support in both datasets and across replicates, and agreement between T and G. Then ask how adding them changes quantification: with v50, do R, T and G pull reads away from v48 isoforms, and does that happen equally for well-supported and poorly supported candidates? Poorly supported candidates that still absorb many reads are the most important cases for review.

*Recorded per run:* input reads (`seqkit stats`), threads, wall time, CPU time, peak RSS (Snakemake benchmark and `sacct` MaxRSS), mapped and quantified reads, node type.

*Report:* resource tables; T vs G agreement per transcript and per gene; reads on decoys and intronic reads by path; behaviour on v50-only transcripts; a short list of the most discordant genes (retained-intron, lncRNA overlap, PTBP1 targets in GTEx) for biological review.

*Repeatability:* a new dataset or reference is one row in `samples.tsv` or one entry under `releases:` / `novel_sets:` in the config. Over time this becomes a benchmark compendium of public long-read datasets (sample sheet: accession, platform, chemistry, source, access level, compute site).

== Missing inputs and decisions
+ GTEx is controlled access, so phase 2 runs on AnVIL: WDLs for R, T and G (spearfish/oarfish biocontainer), and a workspace to bill to.
+ Whether to switch GTEx to the GENCODE primary assembly (realign for B), or keep Broad hg38 filtered to chr1–22, X, Y, M.
+ Later: which bambu novel set (v48-based or v50-based) to add to the reference.
+ New conda envs on Longleaf: `longread-tools` (minimap2, samtools, seqkit) and `bambu`.

*Resolved 2026-12-17:* RAM map is `oarfish --mapper rammap`; v50 is the newest GENCODE release; per-read output via `--write-assignment-probs`; v48 genome pilot log clean (79.7% mapped, 77% spliced, no warnings).
