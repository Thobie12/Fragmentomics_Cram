# file: motif_format_bed.R
# author: Derek Wong, Ph.D (original motif_format_bedpe.R)
# CRAM/single-end adaptation: 2026
# Key changes from motif_format_bedpe.R:
#   - Input is single-end BED (6 cols) not BEDPE (12 cols)
#   - Fragment end is inferred from BED strand + a3 tag via runner pre-filtering
#   - For + strand reads: fragment start = col2, end = col3
#   - For - strand reads: fragment start = col2, end = col3 (bedtools bamtobed already uses alignment coords)
#   - Removed: paired-end orientation check (V9 == "-" filter)
#   - Removed: V1==V4 same-chromosome check (single read, no mate)
#   - Fragment length filter <=600bp retained

library(optparse)

option_list <- list(
  make_option(c("--id"),     type = "character", help = "Sample id. Required"),
  make_option(c("--bed"),    type = "character", help = "Path to single-end BED file. Required."),
  make_option(c("--outdir"), type = "character", help = "Path to output directory. Required.")
)
parseobj <- OptionParser(option_list = option_list)
opt       <- parse_args(parseobj)
print(opt)
options(scipen = 999, stringsAsFactors = FALSE)

library(tidyverse)
options(stringsAsFactors = FALSE)
options(bitmapType = 'cairo')

id      <- opt$id
bed_file <- opt$bed
outdir  <- opt$outdir

## Read single-end BED (6 cols: chr, start, end, name, score, strand)
bed <- read.delim(bed_file, header = FALSE,
                  col.names = c("chr", "start", "end", "name", "score", "strand"))

## Keep standard autosomes + sex chromosomes
chrs <- paste0("chr", c(1:22, "X", "Y"))
bed  <- bed[bed$chr %in% chrs, ]

## Fragment length from BED coords (end - start)
bed$length <- bed$end - bed$start
bed <- bed[bed$length <= 600 & bed$length >= 1, ]

## Sort by chromosome then start
bed <- bed[order(factor(bed$chr, levels = chrs), bed$start), ]

## 5' end: first 4 bases from fragment start
bed$front <- bed$start + 4

## 3' end: last 4 bases before fragment end
bed$back <- bed$end - 4

bed_5 <- bed[, c("chr", "start", "front")]
bed_3 <- bed[, c("chr", "back",  "end")]

write.table(bed_5, file.path(outdir, paste0(id, "_5.bed")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(bed_3, file.path(outdir, paste0(id, "_3.bed")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
