# =============================================================================
# Snakefile: SG-NEx ONT cDNA (pre-staged FASTQs) -> spearfish -> oarfish
#
#   transcriptome route : spearfish map --rad  -> oarfish -a            (RAD)
#   one-step route      : oarfish --reads --annotated (maps in process)
#   genome route        : spearfish map-spliced --bam -> oarfish --genome-alignments
#                         (pilot on a subsample of one sample first)
# Reference: GENCODE human, one or more releases (config: releases)
#
# Every compute rule writes a benchmark file (wall time, peak RSS, CPU time);
# collect them with: python scripts/summarize_benchmarks.py
#
# version: 3
# date:    2026-12-14
# changes: v3 releases list (v48, v49), release in output paths, one-step and
#          genome routes, pilot subsample, benchmarks on every compute rule
#          v2 reads pre-staged in reads_dir (no S3 download)
# =============================================================================

import os
import pandas as pd

configfile: "config/config.yaml"

# tool binaries live in the conda env <$CLUSTER_ENVS>/<envs.spearfish> (see config.yaml)
if "CLUSTER_ENVS" not in os.environ:
    raise WorkflowError("set CLUSTER_ENVS to the directory holding the conda envs")
_bin = f'{os.environ["CLUSTER_ENVS"]}/{config["envs"]["spearfish"]}/bin'
T = {"spearfish": f"{_bin}/spearfish", "oarfish": f"{_bin}/oarfish"}

# ---- sample sheet: sample (output name), name (SG-NEx run name) --------------
samples = pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#") \
            .set_index("sample", drop=False)
assert samples["sample"].is_unique, "sample names must be unique"
SAMPLES = samples["sample"].tolist()

PILOT_SAMPLE = config["pilot"]["sample"]
PILOT_READS = int(config["pilot"]["reads"])
assert PILOT_SAMPLE in SAMPLES, "pilot.sample must be a row of samples.tsv"

RELEASES = [str(r) for r in config["releases"]]
READS_DIR = config["reads_dir"]
GC_URL = config["gencode"]["base_url"]

# ---- reference paths (per release) -------------------------------------------
def ref(rel):
    d = f"ref/gencode.v{rel}"
    return {
        "dir": d,
        "tx": f"{d}/gencode.v{rel}.transcripts.fa.gz",
        "genome_gz": f"{d}/GRCh38.primary_assembly.genome.fa.gz",
        "genome": f"{d}/GRCh38.primary_assembly.genome.fa",
        "gtf": f"{d}/gencode.v{rel}.primary_assembly.annotation.gtf",
        "sfi": f"{d}/gencode.v{rel}.sfi",
        "sfg": f"{d}/GRCh38.primary_assembly.sfg",
    }

wildcard_constraints:
    sample=r"[^/]+",
    rel=r"\d+",
    set=r"full|pilot",
    name=r"(gencode\.v\d+\.transcripts\.fa|GRCh38\.primary_assembly\.genome\.fa|gencode\.v\d+\.primary_assembly\.annotation\.gtf)",

# network steps run on the host running snakemake (compute nodes have no
# outbound internet on Longleaf); subsampling is cheap and stays local too
if config.get("local_downloads", True):
    localrules: all, genome_full, download_ref, subsample_reads
else:
    localrules: all, genome_full, subsample_reads


def full_reads(sample):
    return f"{READS_DIR}/{samples.loc[sample, 'name']}.fastq.gz"


def genome_reads(wc):
    if wc.set == "pilot":
        return f"reads_pilot/{wc.sample}.fastq.gz"
    return full_reads(wc.sample)


# ---- targets -----------------------------------------------------------------
# all:          transcriptome (RAD) and one-step routes for every sample and
#               release, plus the genome route on the pilot subsample only
# genome_full:  the genome route on every sample (run after checking the pilot)
rule all:
    input:
        expand("oarfish/v{rel}/{sample}.quant", rel=RELEASES, sample=SAMPLES),
        expand("oarfish_onestep/v{rel}/{sample}.quant", rel=RELEASES, sample=SAMPLES),
        expand("oarfish_genome/v{rel}/pilot/{sample}.quant", rel=RELEASES,
               sample=[PILOT_SAMPLE]),


rule genome_full:
    input:
        expand("oarfish_genome/v{rel}/full/{sample}.quant", rel=RELEASES, sample=SAMPLES),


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


rule gunzip_ref:
    input:
        "{path}.gz",
    output:
        temp("{path}"),
    wildcard_constraints:
        path=r"ref/.*\.(fa|gtf)",
    shell:
        "gzip -dc {input} > {output}"


# first PILOT_READS reads of each sample (4 lines per read)
rule subsample_reads:
    input:
        lambda wc: full_reads(wc.sample),
    output:
        "reads_pilot/{sample}.fastq.gz",
    params:
        lines=PILOT_READS * 4,
    shell:
        r"""
        mkdir -p reads_pilot
        {{ gzip -dc {input} || true; }} | head -n {params.lines} | gzip > {output}
        """


# =============================================================================
# transcriptome route: spearfish index -> map --rad -> oarfish -a
# =============================================================================

rule spearfish_index:
    input:
        lambda wc: ref(wc.rel)["tx"],
    output:
        "ref/gencode.v{rel}/gencode.v{rel}.sfi",
    params:
        extra=config["spearfish"]["index_extra"],
    threads: 16
    resources:
        mem_mb=16000,
        runtime=60,
    log:
        "logs/spearfish_index/v{rel}.log",
    benchmark:
        "benchmarks/spearfish_index/v{rel}.tsv"
    shell:
        r"""
        {T[spearfish]} index {input} -o {output} -t {threads} \
            {params.extra} > {log} 2>&1
        """


rule spearfish_map:
    input:
        reads=lambda wc: full_reads(wc.sample),
        index="ref/gencode.v{rel}/gencode.v{rel}.sfi",
    output:
        rad="spearfish/v{rel}/{sample}.rad",
    params:
        preset=config["spearfish"]["preset"],
        extra=config["spearfish"]["map_extra"],
    threads: 32
    resources:
        mem_mb=24000,
        runtime=720,
    log:
        "logs/spearfish_map/v{rel}/{sample}.log",
    benchmark:
        "benchmarks/spearfish_map/v{rel}/{sample}.tsv"
    shell:
        r"""
        {T[spearfish]} map {input.index} {input.reads} \
            --preset {params.preset} -t {threads} {params.extra} \
            --rad {output.rad} > {log} 2>&1
        """


rule oarfish_quant:
    input:
        "spearfish/v{rel}/{sample}.rad",
    output:
        "oarfish/v{rel}/{sample}.quant",
    params:
        prefix="oarfish/v{rel}/{sample}",
        extra=config["oarfish"]["extra"],
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    log:
        "logs/oarfish_quant/v{rel}/{sample}.log",
    benchmark:
        "benchmarks/oarfish_quant/v{rel}/{sample}.tsv"
    shell:
        r"""
        {T[oarfish]} -a {input} -o {params.prefix} -j {threads} \
            {params.extra} > {log} 2>&1
        """


# =============================================================================
# one-step route: oarfish maps with spearfish in process (oarfish >= 0.14,
# where spearfish is the default mapper)
# =============================================================================

rule oarfish_onestep:
    input:
        reads=lambda wc: full_reads(wc.sample),
        tx="ref/gencode.v{rel}/gencode.v{rel}.transcripts.fa.gz",
    output:
        "oarfish_onestep/v{rel}/{sample}.quant",
    params:
        prefix="oarfish_onestep/v{rel}/{sample}",
        seq_tech=config["oarfish"]["seq_tech"],
        extra=config["oarfish"]["extra"],
    threads: 32
    resources:
        mem_mb=24000,
        runtime=720,
    log:
        "logs/oarfish_onestep/v{rel}/{sample}.log",
    benchmark:
        "benchmarks/oarfish_onestep/v{rel}/{sample}.tsv"
    shell:
        r"""
        {T[oarfish]} --reads {input.reads} --annotated {input.tx} \
            --seq-tech {params.seq_tech} -j {threads} -o {params.prefix} \
            {params.extra} > {log} 2>&1
        """


# =============================================================================
# genome route: spearfish map-spliced --bam -> oarfish --genome-alignments
# `set` is `pilot` (first reads of PILOT_SAMPLE) or `full`. Older ONT
# chemistry can make map-spliced warn: read logs/spearfish_map_spliced/
# =============================================================================

rule spearfish_genome_index:
    input:
        genome=lambda wc: ref(wc.rel)["genome_gz"],
    output:
        "ref/gencode.v{rel}/GRCh38.primary_assembly.sfg",
    params:
        extra=config["spearfish"]["genome_index_extra"],
    threads: 16
    resources:
        mem_mb=64000,
        runtime=180,
    log:
        "logs/spearfish_genome_index/v{rel}.log",
    benchmark:
        "benchmarks/spearfish_genome_index/v{rel}.tsv"
    shell:
        r"""
        {T[spearfish]} index --genome {input.genome} -o {output} -t {threads} \
            {params.extra} > {log} 2>&1
        """


def genome_runtime(wc):
    return 120 if wc.set == "pilot" else 1440


rule spearfish_map_spliced:
    input:
        reads=genome_reads,
        index="ref/gencode.v{rel}/GRCh38.primary_assembly.sfg",
        gtf="ref/gencode.v{rel}/gencode.v{rel}.primary_assembly.annotation.gtf",
    output:
        bam="genome/v{rel}/{set}/{sample}.bam",
    params:
        preset=config["spearfish"]["genome_preset"],
        secondary=config["spearfish"]["genome_secondary"],
        extra=config["spearfish"]["genome_map_extra"],
    threads: 32
    resources:
        mem_mb=64000,
        runtime=genome_runtime,
    log:
        "logs/spearfish_map_spliced/v{rel}/{set}/{sample}.log",
    benchmark:
        "benchmarks/spearfish_map_spliced/v{rel}/{set}/{sample}.tsv"
    shell:
        r"""
        {T[spearfish]} map-spliced {input.index} {input.reads} \
            --preset {params.preset} -t {threads} -a {input.gtf} \
            --secondary {params.secondary} --no-qualities --no-unmapped \
            {params.extra} --bam {output.bam} > {log} 2>&1
        """


rule oarfish_genome:
    input:
        bam="genome/v{rel}/{set}/{sample}.bam",
        gtf="ref/gencode.v{rel}/gencode.v{rel}.primary_assembly.annotation.gtf",
        fasta="ref/gencode.v{rel}/GRCh38.primary_assembly.genome.fa",
    output:
        "oarfish_genome/v{rel}/{set}/{sample}.quant",
    params:
        prefix="oarfish_genome/v{rel}/{set}/{sample}",
        extra=config["oarfish"]["genome_extra"],
    threads: 8
    resources:
        mem_mb=32000,
        runtime=240,
    log:
        "logs/oarfish_genome/v{rel}/{set}/{sample}.log",
    benchmark:
        "benchmarks/oarfish_genome/v{rel}/{set}/{sample}.tsv"
    shell:
        r"""
        {T[oarfish]} --genome-alignments {input.bam} --annotation {input.gtf} \
            --genome-fasta {input.fasta} -j {threads} -o {params.prefix} \
            {params.extra} > {log} 2>&1
        """
