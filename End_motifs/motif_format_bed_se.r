# motif_format_bed_se.R
# Single-end BED replacement for motif_format_bedpe.R
# Adapted for Ultima CRAM single-end pipeline
#
# ORIGINAL: motif_format_bedpe.R
#   - Read BEDPE (paired-end: V1,V2,V3,V4,V5,V6,...)
#   - Filter: same chr (V1==V4), proper orientation (V9 != "-"), length <= 600
#   - Extract fragment start (V2) and end (V6)
#   - Write 5' 4-base window and 3' 4-base window
#
# THIS SCRIPT:
#   - Read single-end BED (3 cols: chr, start, end)
#   - Filter: standard chromosomes only, read length <= 600
#   - Extract read start and end
#   - Write same 5' and 3' 4-base windows → identical output format
#   - No paired-end orientation check needed (single-end)

library(optparse)

option_list <- list(
  make_option(c("--id"),     type = "character", help = "Sample id. Required"),
  make_option(c("--bed"),    type = "character", help = "Path to BED file. Required."),
  make_option(c("--outdir"), type = "character", help = "Path to output directory. Required.")
)
parseobj <- OptionParser(option_list = option_list)
opt <- parse_args(parseobj)
options(scipen = 999, stringsAsFactors = FALSE)

library(tidyverse)

id      <- opt$id
bedfile <- opt$bed
outdir  <- opt$outdir

bed <- read.delim(bedfile, header = FALSE, col.names = c("chr", "start", "end"))

chrs <- paste0("chr", c(1:22, "X", "Y"))
bed  <- bed[bed$chr %in% chrs, ]

# Fragment length filter (<=600bp — same threshold as original)
bed$length <- bed$end - bed$start
bed <- bed[bed$length <= 600, ]

# Ensure start < end (bedtools bamtobed always outputs start < end for single-end)
bed$frag_start <- pmin(bed$start, bed$end)
bed$frag_end   <- pmax(bed$start, bed$end)

bed <- bed[order(factor(bed$chr, levels = chrs), bed$frag_start), ]

# 5' window: first 4 bases from fragment start
bed_5 <- data.frame(
  chr   = bed$chr,
  start = bed$frag_start,
  end   = bed$frag_start + 4
)

# 3' window: last 4 bases before fragment end
bed_3 <- data.frame(
  chr   = bed$chr,
  start = bed$frag_end - 4,
  end   = bed$frag_end
)

write.table(bed_5, file.path(outdir, paste0(id, "_5.bed")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(bed_3, file.path(outdir, paste0(id, "_3.bed")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
