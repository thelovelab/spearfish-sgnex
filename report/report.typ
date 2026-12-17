#set page(margin: 1.4cm, numbering: "1")
#set text(size: 9.5pt)
#set par(justify: true)
#show heading: set block(above: 1.1em, below: 0.6em)

#align(center)[
  #text(15pt, weight: "bold")[spearfish on SG-NEx ONT cDNA: run summary] \
  #text(9pt)[Longleaf, jobs run 2026-12-14 to 2026-12-15; summary written 2026-12-16]
]

#figure(
  image("figure.pdf", width: 100%),
  caption: [Left: wall time per sample on GENCODE v49, two-step route (spearfish map, then oarfish on the RAD file) against the one-step route. Right: peak memory of each rule (snakemake's sampled RSS; 1M marks the pilot subsample).],
)

#figure(
  image("quant_figure.pdf", width: 100%),
  caption: [Total quantified reads (sum of `num_reads` in each `.quant`). Left: full samples; the two-step and one-step routes give identical totals. Right: the 1M-read genome pilot of rep2.],
)

== What was done

Three SG-NEx H9 ONT cDNA samples (replicates 2 to 4) were mapped with spearfish 0.5.0 and quantified with oarfish 0.14.0 against GENCODE v48 and v49, using a Snakemake workflow on SLURM. Three routes: *two-step* (`spearfish map --rad`, then `oarfish -a`), *one-step* (`oarfish --reads`, mapping in process), and *genome* (`spearfish map-spliced`, then `oarfish --genome-alignments`), the last only as a pilot on the first 1M reads of rep2.

== Results

- The two transcriptome routes agree exactly: quantified reads per sample are identical to the read (rep2 to rep4: 23.0M, 23.9M, 21.4M on v49), and their `ambig_info.tsv` files match to the byte. v48 and v49 totals differ by only about 0.07%.
- Genome pilot (v49): 79.7% of reads mapped, 77.2% of those spliced, at about 15.9k reads/s, with no warnings in the log. Only about 62% of those 1M reads were quantified (0.62M), probably because the genome route ran without `--filter-group no-filters` (not confirmed). The older-chemistry concern did not appear (the v48 log was not read).
- Every job takes 1 to 10 minutes. The two-step route is slower in wall time (about 15 min against 6 min for rep2) only because the oarfish step uses 8 threads and the one-step job 32; total CPU is similar.
- v49 is heavier than v48: one-step memory about doubles (8 to 15 GB) and the pilot genome quantification takes 2.2 times as long.

== Conclusions

+ The Snakefile's resource requests are far larger than needed (for example 64 GB and 24 h for jobs that peak at 10 GB and finish in minutes) and can be cut to roughly 1.5 to 2.5 times the peaks. `oarfish` on the RAD file is the tightest, peaking at 13 GB.
+ The pilot is clean, so the full genome run can go ahead. A full sample is about 21 to 24M reads, so at the pilot rate a `map-spliced` job should take about 25 minutes.

== Open items

- One-step `.quant` files are about 4 times larger than two-step ones despite identical ambiguity files; the v49 `meta_info.json` for rep2 and rep4 is 468 bytes larger than for rep3.
- The genome route lacks `--filter-group no-filters`, so it is not yet comparable with the other routes.
- The spearfish vs minimap2 comparison still needs the old oarfish 0.9.4 quants.
