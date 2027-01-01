# =============================================================================
# Snakefile: SG-NEx ONT cDNA -> three mapping paths -> oarfish, plus bambu
#
#   R  oarfish --mapper rammap (RAM map), reads -> quant         (baseline)
#   T  spearfish map --rad -> oarfish -a                          (transcriptome)
#   G  spearfish map-spliced --bam -> oarfish --genome-alignments (genome)
#   B  genome BAM (minimap2 -ax splice, or G) -> bambu discovery + quant
#
# References (`ref` wildcard): v<rel> (GENCODE) and v<rel>_decoy (GENCODE plus
# 11k unspliced 1 kb genomic windows, a probe for intronic/intergenic reads).
# Runs (`run` wildcard): `main` (32 threads, every sample and reference) or
# `t<threads>_r<trial>` (timing: one sample, one reference, whole node).
# Every job writes a benchmark file and a log whose first line names the node;
# collect them with: python scripts/summarize_benchmarks.py
#
# version: 4
# date:    2026-12-17
# changes: v4 paths R/T/G/B, v48 + v50 (v49 dropped), decoy references,
#          timing/scaling runs, one thread count for every step of a run,
#          same oarfish filters on every path, read counts (seqkit),
#          minimap2 + bambu; pilot and one-step routes retired (outputs deleted)
#          v3 releases list, one-step and genome routes, benchmarks
#          v2 reads pre-staged in reads_dir (no S3 download)
# =============================================================================

import os
import pandas as pd

configfile: "config/config.yaml"

# tool binaries live in conda envs under $CLUSTER_ENVS (see config.yaml: envs)
if "CLUSTER_ENVS" not in os.environ:
    raise WorkflowError("set CLUSTER_ENVS to the directory holding the conda envs")
def _bin(env):
    return f'{os.environ["CLUSTER_ENVS"]}/{config["envs"][env]}/bin'
T = {
    "spearfish": f'{_bin("spearfish")}/spearfish',
    "oarfish": f'{_bin("spearfish")}/oarfish',
    "minimap2": f'{_bin("tools")}/minimap2',
    "samtools": f'{_bin("tools")}/samtools',
    "seqkit": f'{_bin("tools")}/seqkit',
    "rscript": f'{_bin("bambu")}/Rscript',
}

# ---- samples -----------------------------------------------------------------
samples = pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#") \
            .set_index("sample", drop=False)
assert samples["sample"].is_unique, "sample names must be unique"
SAMPLES = samples["sample"].tolist()
READS_DIR = config["reads_dir"]

def reads(wc):
    return f"{READS_DIR}/{samples.loc[wc.sample, 'name']}.fastq.gz"

# ---- references --------------------------------------------------------------
RELEASES = [str(r) for r in config["releases"]]
DECOY_RELEASES = [str(r) for r in config["decoys"]["releases"]]
REFS = [f"v{r}" for r in RELEASES] + [f"v{r}_decoy" for r in DECOY_RELEASES]
GC_URL = config["gencode"]["base_url"]
GREL = str(config["genome_release"])   # the genome is the same in every release
GDIR = f"ref/gencode.v{GREL}"
GENOME_FA = f"{GDIR}/GRCh38.primary_assembly.genome.fa"
GENOME_SFG = f"{GDIR}/GRCh38.primary_assembly.sfg"
GENOME_MMI = f"{GDIR}/GRCh38.primary_assembly.splice.mmi"

def rel_of(ref):
    return ref[1:].split("_")[0]

def is_decoy(ref):
    return ref.endswith("_decoy")

# ---- runs: main, or timing t<threads>_r<trial> --------------------------------
TIMING = config["timing"]
TIMING_RUNS = [f"t{n}_r{k}" for n in TIMING["threads"]
               for k in range(1, int(TIMING["trials"]) + 1)]
MAIN_THREADS = int(config["main_threads"])

def nthreads(wc):
    return MAIN_THREADS if wc.run == "main" else int(wc.run.split("_")[0][1:])

def runtime(base):
    # minutes at MAIN_THREADS; fewer threads get proportionally longer
    return lambda wc: int(base * max(1.0, MAIN_THREADS / nthreads(wc)))

def slurm_extra(wc):
    return "--exclusive" if wc.run != "main" else ""

# per-read assignment probabilities (R and G) only in main runs (they would slow
# timing); not for T, whose RAD input carries no read names
def probs(wc):
    return config["oarfish"]["probs"] if wc.run == "main" else ""

CONSTRAINT = config["slurm"]["constraint"]
OFILT = config["oarfish"]["filters"]

wildcard_constraints:
    sample=r"[^/]+",
    rel=r"\d+",
    ref=r"v\d+(_decoy)?",
    run=r"main|t\d+_r\d+",
    aligner=r"minimap2|G",
    name=r"(gencode\.v\d+\.transcripts\.fa|GRCh38\.primary_assembly\.genome\.fa|gencode\.v\d+\.primary_assembly\.annotation\.gtf)",

if config.get("local_downloads", True):
    localrules: all, timing, download_ref
else:
    localrules: all, timing

# ---- targets -----------------------------------------------------------------
BAMBU_FILES = ["extended_annotations.gtf", "counts_transcript.txt"]

rule all:
    input:
        expand("stats/reads/{sample}.tsv", sample=SAMPLES),
        expand("quant/{route}/{ref}/main/{sample}.quant",
               route=["R", "T", "G"], ref=REFS, sample=SAMPLES),
        expand("bambu/{aligner}/v{rel}/{f}", aligner=config["bambu"]["aligners"],
               rel=config["bambu"]["releases"], f=BAMBU_FILES),

rule timing:
    input:
        expand("stats/reads/{sample}.tsv", sample=TIMING["sample"]),
        expand("quant/{route}/{ref}/{run}/{sample}.quant", route=["R", "T", "G"],
               ref=TIMING["ref"], run=TIMING_RUNS, sample=TIMING["sample"]),


# =============================================================================
# Reference
# =============================================================================

# one file at a time; resumable because connections drop mid-file
rule download_ref:
    output:
        "ref/gencode.v{rel}/{name}.gz",
    params:
        url=lambda wc: f"{GC_URL}/release_{wc.rel}",
    log:
        "logs/download_ref/v{rel}/{name}.log",
    shell:
        r"""
        bash scripts/fetch.sh {params.url}/{wildcards.name}.gz {output}
        md=$(mktemp)
        bash scripts/fetch.sh {params.url}/MD5SUMS $md
        ( cd $(dirname {output}) && \
          grep -F $(basename {output}) $md | md5sum -c - ) > {log} 2>&1
        rm -f $md
        """


rule genome_fasta:
    input:
        f"{GENOME_FA}.gz",
    output:
        fa=GENOME_FA,
        fai=f"{GENOME_FA}.fai",
    resources:
        constraint=CONSTRAINT,
    shell:
        "gzip -dc {input} > {output.fa} && {T[samtools]} faidx {output.fa}"


# 11k unspliced 1 kb windows, 500 per autosome from 1 Mb (as novel.fa in the
# earlier oarfish tests), as a transcript FASTA and a single-exon GTF
rule make_decoys:
    input:
        fa=GENOME_FA,
        fai=f"{GENOME_FA}.fai",
    output:
        fa="ref/decoy/decoy.fa",
        gtf="ref/decoy/decoy.gtf",
    params:
        n=config["decoys"]["per_chrom"],
        width=config["decoys"]["width"],
        start=config["decoys"]["start"],
    log:
        "logs/make_decoys.log",
    resources:
        constraint=CONSTRAINT,
    shell:
        r"""
        python scripts/make_decoys.py --genome {input.fa} --samtools {T[samtools]} \
            --per-chrom {params.n} --width {params.width} --start {params.start} \
            --fasta {output.fa} --gtf {output.gtf} > {log} 2>&1
        """


rule ref_tx:
    input:
        tx=lambda wc: f"ref/gencode.v{rel_of(wc.ref)}/gencode.v{rel_of(wc.ref)}.transcripts.fa.gz",
        decoy=lambda wc: ["ref/decoy/decoy.fa"] if is_decoy(wc.ref) else [],
    output:
        "ref/{ref}/tx.fa",
    shell:
        "{{ gzip -dc {input.tx}; cat {input.decoy} /dev/null; }} > {output}"


rule ref_gtf:
    input:
        gtf=lambda wc: f"ref/gencode.v{rel_of(wc.ref)}/gencode.v{rel_of(wc.ref)}.primary_assembly.annotation.gtf.gz",
        decoy=lambda wc: ["ref/decoy/decoy.gtf"] if is_decoy(wc.ref) else [],
    output:
        "ref/{ref}/annotation.gtf",
    shell:
        "{{ gzip -dc {input.gtf}; cat {input.decoy} /dev/null; }} > {output}"


rule read_stats:
    input:
        reads,
    output:
        "stats/reads/{sample}.tsv",
    threads: 8
    resources:
        mem_mb=4000,
        runtime=120,
        constraint=CONSTRAINT,
    shell:
        "{T[seqkit]} stats -T -j {threads} {input} > {output}"


# =============================================================================
# R: oarfish with its RAM map mapper (index built once, outside the timing)
# =============================================================================

rule rammap_index:
    input:
        "ref/{ref}/tx.fa",
    output:
        "ref/{ref}/tx.rammap.idx",
    params:
        seq_tech=config["oarfish"]["seq_tech"],
    threads: 16
    resources:
        mem_mb=32000,
        runtime=120,
        constraint=CONSTRAINT,
    log:
        "logs/rammap_index/{ref}.log",
    benchmark:
        "benchmarks/rammap_index/{ref}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[oarfish]} --only-index --mapper rammap --annotated {input} \
            --seq-tech {params.seq_tech} -j {threads} --index-out {output} >> {log} 2>&1
        """


rule rammap_quant:
    input:
        reads=reads,
        index="ref/{ref}/tx.rammap.idx",
    output:
        "quant/R/{ref}/{run}/{sample}.quant",
    params:
        prefix="quant/R/{ref}/{run}/{sample}",
        seq_tech=config["oarfish"]["seq_tech"],
        probs=probs,
    threads: nthreads
    resources:
        mem_mb=48000,
        runtime=runtime(720),
        constraint=CONSTRAINT,
        slurm_extra=slurm_extra,
    log:
        "logs/rammap_quant/{ref}/{run}/{sample}.log",
    benchmark:
        "benchmarks/rammap_quant/{ref}/{run}/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[oarfish]} --reads {input.reads} --index {input.index} --mapper rammap \
            --seq-tech {params.seq_tech} -j {threads} {OFILT} {params.probs} \
            -o {params.prefix} >> {log} 2>&1
        """


# =============================================================================
# T: spearfish transcriptome mapping (RAD) -> oarfish -a
# =============================================================================

rule spearfish_index:
    input:
        "ref/{ref}/tx.fa",
    output:
        "ref/{ref}/tx.sfi",
    params:
        extra=config["spearfish"]["index_extra"],
    threads: 16
    resources:
        mem_mb=16000,
        runtime=60,
        constraint=CONSTRAINT,
    log:
        "logs/spearfish_index/{ref}.log",
    benchmark:
        "benchmarks/spearfish_index/{ref}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[spearfish]} index {input} -o {output} -t {threads} \
            {params.extra} >> {log} 2>&1
        """


rule spearfish_map:
    input:
        reads=reads,
        index="ref/{ref}/tx.sfi",
    output:
        "map/T/{ref}/{run}/{sample}.rad",
    params:
        preset=config["spearfish"]["preset"],
        extra=config["spearfish"]["map_extra"],
    threads: nthreads
    resources:
        mem_mb=24000,
        runtime=runtime(720),
        constraint=CONSTRAINT,
        slurm_extra=slurm_extra,
    log:
        "logs/spearfish_map/{ref}/{run}/{sample}.log",
    benchmark:
        "benchmarks/spearfish_map/{ref}/{run}/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[spearfish]} map {input.index} {input.reads} \
            --preset {params.preset} -t {threads} {params.extra} \
            --rad {output} >> {log} 2>&1
        """


rule oarfish_rad:
    input:
        "map/T/{ref}/{run}/{sample}.rad",
    output:
        "quant/T/{ref}/{run}/{sample}.quant",
    params:
        prefix="quant/T/{ref}/{run}/{sample}",
        probs="",   # RAD has no read names: oarfish cannot write per-read probabilities
    threads: nthreads
    resources:
        # 16 GB was too little for v50 (about 23 alignments per read, 485M in all)
        mem_mb=lambda wc, attempt: 64000 * attempt,
        runtime=runtime(240),
        constraint=CONSTRAINT,
        slurm_extra=slurm_extra,
    log:
        "logs/oarfish_rad/{ref}/{run}/{sample}.log",
    benchmark:
        "benchmarks/oarfish_rad/{ref}/{run}/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[oarfish]} -a {input} -o {params.prefix} -j {threads} \
            {OFILT} {params.probs} >> {log} 2>&1
        """


# =============================================================================
# G: spearfish spliced mapping to the genome -> oarfish --genome-alignments
# map-spliced is guided by the reference's GTF (decoys included for _decoy)
# =============================================================================

rule spearfish_genome_index:
    input:
        f"{GENOME_FA}.gz",
    output:
        GENOME_SFG,
    params:
        extra=config["spearfish"]["genome_index_extra"],
    threads: 16
    resources:
        mem_mb=64000,
        runtime=180,
        constraint=CONSTRAINT,
    log:
        "logs/spearfish_genome_index.log",
    benchmark:
        "benchmarks/spearfish_genome_index/genome.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[spearfish]} index --genome {input} -o {output} -t {threads} \
            {params.extra} >> {log} 2>&1
        """


rule map_spliced:
    input:
        reads=reads,
        index=GENOME_SFG,
        gtf="ref/{ref}/annotation.gtf",
    output:
        "map/G/{ref}/{run}/{sample}.bam",
    params:
        preset=config["spearfish"]["genome_preset"],
        secondary=config["spearfish"]["genome_secondary"],
        extra=config["spearfish"]["genome_map_extra"],
    threads: nthreads
    resources:
        mem_mb=64000,
        runtime=runtime(720),
        constraint=CONSTRAINT,
        slurm_extra=slurm_extra,
    log:
        "logs/map_spliced/{ref}/{run}/{sample}.log",
    benchmark:
        "benchmarks/map_spliced/{ref}/{run}/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[spearfish]} map-spliced {input.index} {input.reads} \
            --preset {params.preset} -t {threads} -a {input.gtf} \
            --secondary {params.secondary} --no-qualities --no-unmapped \
            {params.extra} --bam {output} >> {log} 2>&1
        """


# the BAM goes in as map-spliced writes it (a read's records together), which
# oarfish needs (collated by read name)
rule oarfish_genome:
    input:
        bam="map/G/{ref}/{run}/{sample}.bam",
        gtf="ref/{ref}/annotation.gtf",
        fasta=GENOME_FA,
    output:
        "quant/G/{ref}/{run}/{sample}.quant",
    params:
        prefix="quant/G/{ref}/{run}/{sample}",
        extra=config["oarfish"]["genome_extra"],
        probs=probs,
    threads: nthreads
    resources:
        mem_mb=32000,
        runtime=runtime(240),
        constraint=CONSTRAINT,
        slurm_extra=slurm_extra,
    log:
        "logs/oarfish_genome/{ref}/{run}/{sample}.log",
    benchmark:
        "benchmarks/oarfish_genome/{ref}/{run}/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[oarfish]} --genome-alignments {input.bam} --annotation {input.gtf} \
            --genome-fasta {input.fasta} -j {threads} {OFILT} {params.extra} \
            {params.probs} -o {params.prefix} >> {log} 2>&1
        """


# =============================================================================
# B: genome BAMs -> bambu (discovery, then quantification on the extended set)
# minimap2 BAMs are unguided, as in the GTEx/AnVIL runs; G BAMs come from the
# main run on the same release as the bambu annotation
# =============================================================================

rule minimap2_index:
    input:
        GENOME_FA,
    output:
        GENOME_MMI,
    threads: 8
    resources:
        mem_mb=32000,
        runtime=120,
        constraint=CONSTRAINT,
    log:
        "logs/minimap2_index.log",
    shell:
        "{T[minimap2]} -x splice -t {threads} -d {output} {input} > {log} 2>&1"


rule minimap2_align:
    input:
        reads=reads,
        index=GENOME_MMI,
    output:
        bam="bam/minimap2/{sample}.bam",
        bai="bam/minimap2/{sample}.bam.bai",
    threads: 32
    resources:
        mem_mb=48000,
        runtime=720,
        constraint=CONSTRAINT,
    log:
        "logs/minimap2_align/{sample}.log",
    benchmark:
        "benchmarks/minimap2_align/genome/main/{sample}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[minimap2]} -ax splice -t {threads} {input.index} {input.reads} 2>> {log} \
            | {T[samtools]} sort -@ 8 -m 2G -o {output.bam} - 2>> {log}
        {T[samtools]} index {output.bam}
        """


rule sort_g_bam:
    input:
        "map/G/{ref}/main/{sample}.bam",
    output:
        bam="bam/G/{ref}/{sample}.bam",
        bai="bam/G/{ref}/{sample}.bam.bai",
    threads: 8
    resources:
        mem_mb=24000,
        runtime=120,
        constraint=CONSTRAINT,
    shell:
        r"""
        {T[samtools]} sort -@ {threads} -m 2G -o {output.bam} {input}
        {T[samtools]} index {output.bam}
        """


def bambu_bams(wc):
    if wc.aligner == "minimap2":
        return expand("bam/minimap2/{sample}.bam", sample=SAMPLES)
    return expand("bam/G/{ref}/{sample}.bam", ref=wc.ref, sample=SAMPLES)


# v48 fits in 128 GB; v50 (many more transcripts) ran out of it at the start of
# quantification, so it gets 256 GB, and 384 GB on the retry
def bambu_mem(wc, attempt):
    return 128000 if wc.ref == "v48" else 128000 * (attempt + 1)


rule bambu:
    input:
        bams=bambu_bams,
        genome=GENOME_FA,
        gtf="ref/{ref}/annotation.gtf",
    output:
        [f"bambu/{{aligner}}/{{ref}}/{f}" for f in BAMBU_FILES],
    params:
        outdir="bambu/{aligner}/{ref}",
        ndr=config["bambu"]["ndr"],
        bams=lambda wc, input: ",".join(input.bams),
    wildcard_constraints:
        ref=r"v\d+",
    threads: 16
    resources:
        mem_mb=bambu_mem,
        runtime=1440,
        constraint=CONSTRAINT,
    log:
        "logs/bambu/{aligner}/{ref}.log",
    benchmark:
        "benchmarks/bambu/{aligner}/{ref}.tsv"
    shell:
        r"""
        bash scripts/host.sh {threads} > {log}
        {T[rscript]} scripts/run_bambu.R {params.bams} {input.genome} {input.gtf} \
            {params.ndr} {threads} {params.outdir} >> {log} 2>&1
        """
