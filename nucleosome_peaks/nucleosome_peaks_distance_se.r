# nucleosome_peaks_distance_se.R
# Single-end BED replacement for nucleosome_peaks_distance.R
# Adapted for Ultima CRAM single-end pipeline
#
# ORIGINAL: nucleosome_peaks_distance.R
#   - Read per-chromosome BEDPE files (V1..V9)
#   - Filter same chr (V1==V4), extract V2 (fwd start) and V6 (rev end)
#   - Roll-join to nucleosome peaks, compute distance, count ±1000bp
#
# THIS SCRIPT:
#   - Read per-chromosome BED files (3 cols: chr, start, end) from splitBed_se.sh
#   - Use col 2 (start) as fragment start and col 3 (end) as fragment end
#   - Same roll-join and distance logic → identical output format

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

# Identify which chromosomes have BED files for this sample
chrs <- files[grep("chr", files)]
chrs <- sapply(strsplit(chrs, "_"), tail, 1)
chrs <- gsub("\\.bed$", "", chrs)

table <- data.frame(distance = c(-1000:1000))

for (i in seq_along(chrs)) {
  chr  <- chrs[[i]]
  file <- files[grep(paste0(chr, "\\.bed"), files)]
  peak <- peaks[grep(paste0(chr, "\\.txt"), peaks)]

  data        <- read.delim(file, header = FALSE, col.names = c("chr", "start", "end"))
  nucleosomes <- read.delim(peak)

  data <- data[data$chr == chr, ]
  nucleosomes <- nucleosomes[nucleosomes$Chrom == chr, ]

  # Single-end: use read start and read end directly (no paired-end V2/V6 split)
  data_f <- data[, c("chr", "start")]
  data_r <- data[, c("chr", "end")]

  setDT(data_f);      setDT(data_r);      setDT(nucleosomes)
  data_f[, merge := start]
  data_r[, merge := end]
  nucleosomes[, merge := peak]
  setkeyv(data_f,     "merge")
  setkeyv(data_r,     "merge")
  setkeyv(nucleosomes,"merge")

  merged_f           <- nucleosomes[data_f, roll = "nearest"]
  merged_f$distance  <- merged_f$start - merged_f$peak
  merged_f           <- merged_f[abs(merged_f$distance) <= 1000, ]

  merged_r           <- nucleosomes[data_r, roll = "nearest"]
  merged_r$distance  <- merged_r$end - merged_r$peak
  merged_r           <- merged_r[abs(merged_r$distance) <= 1000, ]

  distances          <- data.frame(distance = c(-1000:1000))
  freq_f             <- as.data.frame(table(merged_f$distance))
  freq_r             <- as.data.frame(table(merged_r$distance))
  distances          <- merge(distances, freq_f, by.x = "distance", by.y = "Var1", all = TRUE)
  distances          <- merge(distances, freq_r, by.x = "distance", by.y = "Var1", all = TRUE)
  distances[is.na(distances)] <- 0
  distances$frequency <- rowSums(distances[, 2:3])
  distances           <- distances[, c(1, 4)]

  table <- merge(table, distances, by = "distance")
}

colnames(table) <- c("distance", chrs)
write.table(table, file.path(outdir, paste0(id, "_peak_distance.txt")),
            sep = "\t", row.names = FALSE)
