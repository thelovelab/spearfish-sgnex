# spearfish-sgnex: spearfish mapping and oarfish quantification of SG-NEx ONT cDNA

<!-- version: 5 | date: 2026-12-14 -->

Snakemake workflow that maps three SG-NEx H9 ONT cDNA samples with
[spearfish](https://combine-lab.github.io/spearfish/) and quantifies the
mappings with oarfish, on UNC's Longleaf cluster. Layout and conventions follow
`goda-forbes-2025`.

## Data

Three samples, listed in `config/samples.tsv`. The FASTQs (~24 GB each) are
pre-staged in `reads/` (`reads_dir` in `config/config.yaml`); nothing is
downloaded for them.

| sample         | file (in `reads_dir`)                      |
|----------------|--------------------------------------------|
| sgnex_h9_rep2  | SGNex_H9_cDNA_replicate2_run4.fastq.gz     |
| sgnex_h9_rep3  | SGNex_H9_cDNA_replicate3_run4.fastq.gz     |
| sgnex_h9_rep4  | SGNex_H9_cDNA_replicate4_run4.fastq.gz     |

## What the workflow does

Two GENCODE releases (`releases: [48, 49]`), every output kept per release.

1. **Reference**: downloads GENCODE transcripts, plus the primary-assembly
   genome and GTF for the genome route, with MD5 checks.
2. **Transcriptome route**: `spearfish index`, `spearfish map --preset ont
   --rad`, then `oarfish -a` (`spearfish/v<rel>/`, `oarfish/v<rel>/`).
3. **One-step route**: `oarfish --reads --annotated` maps with spearfish in
   process (`oarfish_onestep/v<rel>/`); should agree with the RAD route.
4. **Genome route**: `spearfish index --genome`, `map-spliced -a <gtf>
   --secondary 4 --bam`, then `oarfish --genome-alignments`
   (`genome/`, `oarfish_genome/`). `snakemake all` runs it on a pilot, the
   first 1M reads of `pilot.sample`, only. Read the warnings in
   `logs/spearfish_map_spliced/` (spliced mapping is tuned for recent ONT
   chemistry and may complain about older, noisier data), then run all
   samples with `snakemake genome_full` (same command, as a target).

## Time and memory

Every compute rule writes `benchmarks/<rule>/v<rel>/[<set>/]<sample>.tsv`
(wall time `s`, peak `max_rss` in MB, `cpu_time`, ...). Collect them:

```bash
python scripts/summarize_benchmarks.py > summary/resources.tsv   # mkdir -p summary
sacct -u $USER -S 2026-12-14 --format=JobID,JobName%30,Elapsed,MaxRSS,AllocCPUS,State
```

The benchmark's `max_rss` is sampled by snakemake; use `sacct` `MaxRSS` to size
SLURM requests. The resource requests in the Snakefile are guesses until then.

## Software

- Snakemake + SLURM executor plugin: conda env `snakemake`
- spearfish 0.5.0 and oarfish 0.14.0: conda env `spearfish` (bioconda). The RAD
  route needs oarfish 0.11 or newer.

Both envs live in one directory, which you point to with an environment
variable (for example in `~/.bashrc`); it is not stored in the repo:

```bash
export CLUSTER_ENVS=/path/to/envs
```

The env names are set under `envs:` in `config/config.yaml`.

## Running

From a Longleaf login node, inside tmux (`tmux new -s sgnex`):

```bash
module load anaconda
conda activate "$CLUSTER_ENVS/snakemake"
snakemake -n                                         # dry run
snakemake --profile profiles/slurm --local-cores 4   # one SLURM job per rule
```

The GENCODE download runs on the login node; everything else is submitted to
SLURM. Rerunning the same command resumes where it stopped.

`run_workflow.sh` is a fallback that runs everything inside a single SLURM
allocation, without the plugin.

Network notes (Longleaf): compute nodes have no outbound internet, so run the
download from a login node. `https://ftp.ebi.ac.uk` is blocked from Longleaf,
so `gencode.base_url` uses plain `http` (the MD5SUMS check covers integrity),
and the download resumes and retries because connections drop mid-file.

Monitoring:

```bash
grep "steps" $(ls -t .snakemake/log/*.log | head -1) | tail -1   # x of N steps
squeue --me -o "%.10i %.3t %.9M %k"                               # jobs by rule
```

Per-job SLURM logs are in `.snakemake/slurm_logs/`, per-rule logs in `logs/`.

## Layout

```
Snakefile                  workflow rules
config/config.yaml         settings (GENCODE release, reads_dir, tool paths, options)
config/samples.tsv         sample sheet (sample, name)
profiles/slurm/            SLURM profile (partition, default resources)
run_workflow.sh            fallback single-allocation runner

scripts/                   fetch.sh (resumable download), summarize_benchmarks.py,
                           migrate_v48_layout.sh (one-time)

not in git (see .gitignore):
ref/gencode.v<rel>/        transcripts, genome, GTF; indexes (.sfi, .sfg)
reads_pilot/               pilot subsample
spearfish/v<rel>/          RAD mappings (+ .meta.json)
oarfish/v<rel>/            RAD-route quantifications (+ .meta_info.json)
oarfish_onestep/v<rel>/    one-step quantifications
genome/v<rel>/<set>/       spliced BAMs (set = pilot | full)
oarfish_genome/v<rel>/<set>/  genome-route quantifications
logs/  benchmarks/  .snakemake/
```
