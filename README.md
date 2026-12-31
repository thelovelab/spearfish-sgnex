# spearfish-sgnex: comparing long-read mapping paths for oarfish on SG-NEx ONT cDNA

<!-- version: 6 | date: 2026-12-17 -->

Snakemake workflow, on UNC's Longleaf cluster, that quantifies three SG-NEx H9
ONT cDNA samples with oarfish through three mapping paths, and runs bambu
transcript discovery. It collects the evidence (runtime, memory, quantification
differences) for eventual best-practice guidance; it does not pick a default
path. The plan is in `report/plan.pdf`. Layout and conventions follow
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

| path | steps | role |
|---|---|---|
| R | `oarfish --mapper rammap` (RAM map), index built separately | runtime baseline |
| T | `spearfish map --rad`, then `oarfish -a` | transcriptome mapping |
| G | `spearfish map-spliced -a <gtf> --bam`, then `oarfish --genome-alignments` | spliced-to-genome mapping |
| B | `minimap2 -ax splice` BAMs, and G BAMs, then bambu discovery + quant | discovery reference |

References (`ref`): GENCODE `v48` and `v50`, and `v48_decoy`, `v50_decoy`:
GENCODE plus 11,000 unspliced 1 kb genomic windows (500 per autosome from 1 Mb,
made by `scripts/make_decoys.py`). Reads assigned to decoys are intronic or
intergenic, so they measure leakage. Decoys go into the transcript FASTA for R
and T and into the GTF for G. The genome (GRCh38 primary assembly) and its
indexes come from `genome_release`.

Every path uses `--filter-group no-filters`, and every step of a run uses the
same thread count.

- `snakemake` (target `all`): every path, sample and reference at 32 threads
  (run `main`), with per-read assignment probabilities for R and G
  (`--write-assignment-probs`; not T, as RAD files carry no read names);
  minimap2 alignment; bambu with the v48 and with the v50 GTF, on minimap2 BAMs
  and on G BAMs; read counts (`seqkit stats`).
- `snakemake timing`: rep2 on v48, each path at 8, 16, 32 and 64 threads, twice
  (runs `t<threads>_r<trial>`), each job on a whole node (`--exclusive`).

All compute jobs ask for one node type (`slurm.constraint`, Intel avx512, 72
cores) so timings compare.

## Time and memory

Every compute rule writes `benchmarks/<rule>/<ref>/<run>/<sample>.tsv`, and its
log in `logs/` starts with the node, threads and CPU model. Collect them, with
read counts and reads/s per thread:

```bash
mkdir -p summary
python scripts/summarize_benchmarks.py > summary/resources.tsv
sacct -u $USER -S 2026-12-17 --format=JobID,JobName%30,NodeList,Elapsed,MaxRSS,AllocCPUS,State
```

The benchmark's `max_rss` is sampled by snakemake; use `sacct` `MaxRSS` to size
SLURM requests. The resource requests in the Snakefile are guesses until then.
For T and G, a path's time is the sum of its two steps.

## Software

Conda envs, all in one directory that you point to with an environment variable
(for example in `~/.bashrc`); the directory is not stored in the repo:

```bash
export CLUSTER_ENVS=/path/to/envs
```

| env (name in `config.yaml`) | contents |
|---|---|
| `snakemake` | Snakemake 9.27.1 + SLURM executor plugin |
| `spearfish` | spearfish 0.5.0, oarfish 0.14.0 |
| `longread-tools` | minimap2, samtools, seqkit |
| `bambu` | R + bioconductor-bambu |

Create the last two once:

```bash
mamba create -p "$CLUSTER_ENVS/longread-tools" -c conda-forge -c bioconda minimap2 samtools seqkit
mamba create -p "$CLUSTER_ENVS/bambu" -c conda-forge -c bioconda bioconductor-bambu
```

## Running

From a Longleaf login node, inside tmux (`tmux new -s sgnex`):

```bash
module load anaconda
conda activate "$CLUSTER_ENVS/snakemake"
snakemake -n                                         # dry run
snakemake --profile profiles/slurm --local-cores 4   # one SLURM job per rule
snakemake --profile profiles/slurm --local-cores 4 timing   # timing runs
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
config/config.yaml         settings (releases, decoys, threads, timing, envs, options)
config/samples.tsv         sample sheet (sample, name)
profiles/slurm/            SLURM profile (partition, default resources)
run_workflow.sh            fallback single-allocation runner
report/                    plan (plan.typ/.pdf) and run summaries

scripts/                   fetch.sh (resumable download), host.sh (node line in logs),
                           make_decoys.py, run_bambu.R, summarize_benchmarks.py,
                           migrate_v48_layout.sh (one-time, v3)

not in git (see .gitignore):
ref/gencode.v<rel>/        GENCODE downloads; genome, its .sfg and .mmi indexes
ref/<ref>/                 tx.fa, annotation.gtf, tx.sfi, tx.rammap.idx
ref/decoy/                 decoy.fa, decoy.gtf
map/T/<ref>/<run>/         RAD mappings
map/G/<ref>/<run>/         spliced BAMs (map-spliced order)
quant/{R,T,G}/<ref>/<run>/ oarfish quantifications (+ per-read probabilities in main)
bam/minimap2/  bam/G/<ref>/   sorted BAMs for bambu
bambu/{minimap2,G}/<ref>/  bambu outputs
stats/reads/               seqkit read counts
logs/  benchmarks/  summary/  .snakemake/
```
