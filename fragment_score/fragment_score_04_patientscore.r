# 04_patientscore.R - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/R/04_patientscore.R
# Added --cram and --genome_ref arguments; rest of logic unchanged.
# Fragment length now sourced from a3:i: tag via functions.R

library(optparse)

option_list <- list(
  make_option(c("--id"),          type="character", help="sample id. Required"),
  make_option(c("--cram"),        type="character", help="Path to CRAM (or BAM) file. Required."),
  make_option(c("--ref"),         type="character", help="Path to Reference Set. Required."),
  make_option(c("--genome_ref"),  type="character", help="Path to hg38 FASTA (for CRAM decoding). Required."),
  make_option(c("--outdir"),      type="character", help="Path to output directory. Required."),
  make_option(c("--libdir"),      type="character", help="Path to scripts. Required.")
)
parseobj <- OptionParser(option_list=option_list)
opt <- parse_args(parseobj)
print(opt)
options(scipen=0, stringsAsFactors=F)

id      <- opt$id
bamfile <- opt$cram
ref     <- opt$ref
libdir  <- opt$libdir
outdir  <- opt$outdir

source(paste0(libdir, "/functions.R"))

# Set CRAM reference path for htslib
setGenomeRef(opt$genome_ref)

reference <- read.delim(ref, header=FALSE)
reference <- as.vector(reference$V1)

Patientscore <- GeneratePatientFS(reference, bamfile)
write.table(Patientscore, file.path(outdir, paste0(id, ".score.txt")), sep="\t", row.names=FALSE)
q(no)
