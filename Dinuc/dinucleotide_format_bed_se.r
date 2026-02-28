# dinucleotide_format_bed_se.R
# Single-end BED replacement for dinucleotide_format_bedpe.R
# Adapted for Ultima CRAM single-end pipeline
#
# ORIGINAL: dinucleotide_format_bedpe.R
#   - Read BEDPE, filter same chr, filter length==167, add ±50bp padding
#   - Write padded 3-col BED
#
# THIS SCRIPT:
#   - Read 3-col BED (chr, start, end)
#   - Filter: standard chromosomes, length == 167
#   - Add ±50bp padding → same output format
#   - Output file named ${id}_padded.bed (referenced by runners above)

library(optparse)

option_list <- list(
  make_option(c("--id"),     type = "character", help = "Sample id. Required"),
  make_option(c("--bed"),    type = "character", help = "Path to BED file. Required."),
  make_option(c("--outdir"), type = "character", help = "Path to output directory. Required.")
)
parseobj <- OptionParser(option_list = option_list)
opt      <- parse_args(parseobj)
options(scipen = 999, stringsAsFactors = FALSE)

library(tidyverse)

id      <- opt$id
bedfile <- opt$bed
outdir  <- opt$outdir

bed  <- read.delim(bedfile, header = FALSE, col.names = c("chr", "start", "end"))
chrs <- paste0("chr", c(1:22))
bed  <- bed[bed$chr %in% chrs, ]

bed$length <- bed$end - bed$start
bed <- bed[bed$length == 167, ]

bed <- bed[order(factor(bed$chr, levels = chrs), bed$start), ]

# Add ±50bp padding (same as original dinucleotide_format_bedpe.R)
bed$start <- bed$start - 50
bed$end   <- bed$end   + 50

write.table(bed[, c("chr", "start", "end")],
            file.path(outdir, paste0(id, "_padded.bed")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
