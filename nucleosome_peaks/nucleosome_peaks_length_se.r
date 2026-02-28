# nucleosome_peaks_length_se.R
# Single-end BED replacement for nucleosome_peaks_length.R
# Adapted for Ultima CRAM single-end pipeline
#
# ORIGINAL: nucleosome_peaks_length.R
#   - Read per-chr BEDPE, filter same chr, extract V2/V6, compute midpoint and length
#   - Roll-join to nucleosome peaks, separate proximal (<500bp) / distal (>=500bp)
#   - Count length frequencies separately for proximal and distal
#
# THIS SCRIPT:
#   - Read per-chr BED (3 cols: chr, start, end) from splitBed_se.sh
#   - Compute midpoint and length from start/end
#   - Same roll-join, proximal/distal split → identical output format

library(optparse)

option_list <- list(
  make_option(c("--id"),     type = "character", help = "Sample id. Required"),
  make_option(c("--path"),   type = "character", help = "Path to per-chr BED files. Required."),
  make_option(c("--peaks"),  type = "character", help = "Path to nucleosome peaks directory. Required"),
  make_option(c("--outdir"), type = "character", help = "Path to output directory. Required.")
)
parseobj <- OptionParser(option_list = option_list)
opt      <- parse_args(parseobj)
options(scipen = 999, stringsAsFactors = FALSE)

library(tidyverse)
library(data.table)

id         <- opt$id
path       <- opt$path
peaks_path <- opt$peaks
outdir     <- opt$outdir

files <- list.files(path,   id,    full.names = TRUE)
peaks <- list.files(peaks_path, "chr", full.names = TRUE)

chrs <- files[grep("chr", files)]
chrs <- sapply(strsplit(chrs, "_"), tail, 1)
chrs <- gsub("\\.bed$", "", chrs)

table_prox <- data.frame(length = c(1:600))
table_dist <- data.frame(length = c(1:600))

for (i in seq_along(chrs)) {
  chr  <- chrs[[i]]
  file <- files[grep(paste0(chr, "\\.bed"), files)]
  peak <- peaks[grep(paste0(chr, "\\.txt"), peaks)]

  data        <- read.delim(file, header = FALSE, col.names = c("chr", "start", "end"))
  nucleosomes <- read.delim(peak)

  data <- data[data$chr == chr, ]
  nucleosomes <- nucleosomes[nucleosomes$Chrom == chr, ]

  data$mid    <- round((data$start + data$end) / 2)
  data$length <- data$end - data$start
  data        <- data[data$length < 600, ]

  setDT(data);        setDT(nucleosomes)
  data[,        merge := mid]
  nucleosomes[, merge := peak]
  setkeyv(data,        "merge")
  setkeyv(nucleosomes, "merge")

  merged           <- nucleosomes[data, roll = "nearest"]
  merged$distance  <- abs(merged$mid - merged$peak)

  proximal <- merged[merged$distance <  500, ]
  distal   <- merged[merged$distance >= 500, ]

  lengths      <- data.frame(length = c(1:600))
  freq_prox    <- as.data.frame(table(proximal$length))
  freq_dist    <- as.data.frame(table(distal$length))
  lengths_prox <- merge(lengths, freq_prox, by.x = "length", by.y = "Var1", all = TRUE)
  lengths_dist <- merge(lengths, freq_dist, by.x = "length", by.y = "Var1", all = TRUE)
  lengths_prox[is.na(lengths_prox)] <- 0
  lengths_dist[is.na(lengths_dist)] <- 0

  table_prox <- merge(table_prox, lengths_prox, by = "length")
  table_dist <- merge(table_dist, lengths_dist, by = "length")
}

table_prox$count <- rowSums(table_prox[, -1])
table_prox       <- table_prox[, c("length", "count")]
table_dist$count <- rowSums(table_dist[, -1])
table_dist       <- table_dist[, c("length", "count")]

write.table(table_prox, file.path(outdir, paste0(id, "_length_proximal.txt")), sep = "\t", row.names = FALSE)
write.table(table_dist, file.path(outdir, paste0(id, "_length_distal.txt")),   sep = "\t", row.names = FALSE)
