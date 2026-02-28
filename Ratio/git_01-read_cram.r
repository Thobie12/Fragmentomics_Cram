# file: git_01-read_cram.R
# author: Derek Wong, Ph.D (original)
# CRAM/single-end adaptation: 2026
# Changes: readGAlignments() replaces readGAlignmentPairs()
#          Fragment size from a3:i: tag (adapter distance)
#          Filter: only reads where tm:Z: tag contains 'Z' (adapter-reached)
#          Removed isPaired/isProperPair flags

library(Rsamtools)
library(GenomicAlignments)
library(BSgenome.Hsapiens.UCSC.hg38)

Hsapiens <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens

## Read GAlignments (single-end — CRAM pre-filtered to BAM by runner)
bamfile <- file.path(bamdir, paste0(id, ".bam"))
if (!file.exists(paste0(bamfile, ".bai"))) {
  indexBam(bamfile)
}

param <- ScanBamParam(
  flag = scanBamFlag(
    isDuplicate              = FALSE,
    isSecondaryAlignment     = FALSE,
    isUnmappedQuery          = FALSE,
    isSupplementaryAlignment = FALSE
  ),
  mapqFilter = 30,
  tag = c("a3", "tm")   # a3: adapter distance (fragment length proxy), tm: trim mode
)

ga <- readGAlignments(bamfile, param = param)

## Keep only adapter-reached reads: tm tag must contain 'Z'
tm_tags <- mcols(ga)$tm
keep_tm <- !is.na(tm_tags) & grepl("Z", tm_tags)
ga <- ga[keep_tm]

## Fragment length = a3:i: tag (distance to 3' adapter)
a3_tags <- mcols(ga)$a3
ga <- ga[!is.na(a3_tags)]
a3_tags <- mcols(ga)$a3

## Total read count (for mt fraction denominator)
length <- length(ga)

## Build GRanges using read start and a3 tag as fragment width
frags_gr <- GRanges(
  seqnames = seqnames(ga),
  ranges   = IRanges(start = start(ga), width = a3_tags),
  strand   = strand(ga)
)

## Autosomal fragments (chr1-22)
frags <- keepSeqlevels(frags_gr, paste0("chr", 1:22), pruning.mode = "coarse")

## Mitochondrial reads
mito_gr <- GRanges(
  seqnames = seqnames(ga),
  ranges   = IRanges(start = start(ga), width = a3_tags),
  strand   = strand(ga)
)
mito <- keepSeqlevels(mito_gr, "chrM", pruning.mode = "coarse")

## Filter autosomal frags to 90-220bp window
w.all <- width(frags)
frags <- frags[which(w.all >= 90 & w.all <= 220)]

## GC content
gcs <- GCcontent(Hsapiens, unstrand(frags))
frags$gc <- gcs

rm(ga, frags_gr, mito_gr, gcs, tm_tags, a3_tags, keep_tm, param)
