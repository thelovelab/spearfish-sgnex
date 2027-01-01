# bambu discovery, then quantification on the extended annotation, jointly over
# all samples (as bambu.wdl in the AnVIL pipeline: same NDR, same two steps)
#
# usage: Rscript run_bambu.R <bam1,bam2,...> <genome.fa> <annotation.gtf> <NDR> <threads> <outdir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
bams <- strsplit(args[1], ",", fixed = TRUE)[[1]]
genome_fa <- args[2]; gtf <- args[3]
ndr <- as.numeric(args[4]); ncore <- as.integer(args[5]); outdir <- args[6]

Sys.setenv(BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS = "FALSE")
suppressPackageStartupMessages({
  library(bambu)
  library(SummarizedExperiment)
})
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
message("bambu ", packageVersion("bambu"), " over ", length(bams), " BAMs, NDR ", ndr)

# an FaFile, not a path: for a path bambu 3.12 first looks up BSgenome names
# online, which fails on compute nodes (needs BiocManager and internet)
genome <- Rsamtools::FaFile(genome_fa)

annotations <- prepareAnnotations(gtf)

# a rerun (e.g. after quantification ran out of memory) reuses the discovery
# result if it is newer than every input; delete the file to redo discovery,
# as is needed after changing the NDR or the bambu version
rds <- file.path(outdir, "bambu_discovery.rds")
if (file.exists(rds) &&
    all(file.mtime(rds) > file.mtime(c(bams, genome_fa, gtf)))) {
  message("reusing ", rds)
  grl <- readRDS(rds)
} else {
  grl <- bambu(reads = bams, annotations = annotations, genome = genome,
               quant = FALSE, NDR = ndr, ncore = ncore, verbose = TRUE)
  # renamed when complete, so a killed job leaves no partial file to reuse
  saveRDS(grl, paste0(rds, ".tmp"))
  stopifnot(file.rename(paste0(rds, ".tmp"), rds))
}
writeToGTF(grl, file.path(outdir, "extended_annotations.gtf"))
message("discovery: ", length(grl), " transcripts, ",
        sum(!names(grl) %in% names(annotations)), " novel")

se <- bambu(reads = bams, annotations = grl, genome = genome,
            discovery = FALSE, quant = TRUE, ncore = ncore, verbose = TRUE)
saveRDS(se, file.path(outdir, "bambu_quant_se.rds"))
writeBambuOutput(se, path = outdir, prefix = "")
message("quant: ", nrow(se), " transcripts x ", ncol(se), " samples")
