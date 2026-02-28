# 05_variantscore.R - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/R/05_variantscore.R
# Added --genome_ref argument; VCF logic unchanged; BAM reads via functions.R

library(optparse)
library(vcfR)
library(stringr)

option_list <- list(
  make_option(c("--id"),         type="character", help="sample id. Required"),
  make_option(c("--bam"),        type="character", help="Path to BAM file. Required."),
  make_option(c("--ref"),        type="character", help="Path to Reference Set. Required."),
  make_option(c("--vcf"),        type="character", help="Path to vcf. Required."),
  make_option(c("--type"),       type="character", help="germline or somatic. Required."),
  make_option(c("--genome_ref"), type="character", help="Path to hg38 FASTA (for CRAM decoding). Required."),
  make_option(c("--outdir"),     type="character", help="Path to output directory. Required."),
  make_option(c("--libdir"),     type="character", help="Path to scripts. Required.")
)
parseobj <- OptionParser(option_list=option_list)
opt <- parse_args(parseobj)
print(opt)
options(scipen=0, stringsAsFactors=F)

id      <- opt$id
bamfile <- opt$bam
reffile <- opt$ref
vcffile <- opt$vcf
libdir  <- opt$libdir
outdir  <- opt$outdir
type    <- opt$type

source(paste0(libdir, "/functions.R"))
setGenomeRef(opt$genome_ref)

ref <- read.delim(reffile, header=FALSE)
ref <- as.vector(ref$V1)

vcf <- read.vcfR(vcffile)
vcf <- cbind(as.data.frame(vcf@fix), as.data.frame(vcf@gt))
vcf$POS <- as.numeric(vcf$POS)
x <- strsplit(fixed(vcf[,10], ",", n=Inf), ",")
v1 <- as.numeric(sapply(strsplit(x, ",", n=Inf), "[[", 1))
v2 <- as.numeric(sapply(strsplit(x, ",", n=Inf), "[[", 2))
vcf$vaf <- v2 / (v1 + v2)
vcf$ALT_F1R2 <- strsplit(fixed(vcf[,10], ",", n=Inf), ",")[[4]]
vcf$ALT_F2R1 <- strsplit(fixed(vcf[,10], ",", n=Inf), ",")[[5]]
vcf <- vcf[vcf$ALT_F1R2 > 0 & vcf$ALT_F2R1 > 0, ]
if (type == "germline") {
  vcf <- vcf[vcf$vaf > 0.45 & vcf$vaf < 0.55, ]
}

variantscores <- GenerateVariantFS(ref, vcf, bamfile, id)
write.table(variantscores, file.path(outdir, paste0(id, ".", type, ".txt")), sep="\t", row.names=FALSE)
q(no)
