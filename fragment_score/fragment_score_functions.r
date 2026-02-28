# functions.R - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/R/functions.R
# Original method: Vessies et al 2022, doi:10.1002/1878-0261.13267
#
# KEY SINGLE-END CHANGES:
#   GetHealthyReads / GetPatientFS / GetTumourReads:
#     Original code uses scanBam with what='isize' (TLEN/insert size field).
#     For Ultima single-end reads, TLEN=0. Fragment length is stored in a3:i: tag.
#     We now use scanBam with what=scanBamWhat() to get all fields, then
#     extract the a3 custom tag via bamTag() / field extraction.
#
#   CRAM support:
#     Rsamtools BamFile() works for both BAM and CRAM when the reference
#     genome is set via Rsamtools::BamFileList or via the 'reference' slot.
#     Callers must pass --genome_ref to point to the hg38 FASTA.
#     We set the environment variable REF_PATH so Rsamtools/htslib finds it.
#
#   isPaired / isProperPair flags:
#     Removed from ScanBamParam. Single-end reads are never paired.
#     Filter is now: !isUnmapped, !isDuplicate, !isSecondaryAlignment,
#     !isSupplementaryAlignment, mapqFilter >= 30.
#
#   Fragment length source:
#     extractFragLen() helper reads a3:i: tag from each read.
#     Falls back to qwidth (read length) if a3 is absent.

library(Rsamtools)

# Set htslib reference path for CRAM decoding
# genome_ref must be set before calling any function
setGenomeRef <- function(genome_ref) {
  Sys.setenv(REF_PATH = dirname(genome_ref))
  Sys.setenv(REF_CACHE = file.path(dirname(genome_ref), ".cache"))
}

# ── Single-end ScanBamParam ──────────────────────────────────────────────────
# No isPaired / isProperPair flags - these are meaningless for single-end
seScanBamParam <- function(which = NULL) {
  flag <- scanBamFlag(
    isUnmappedQuery        = FALSE,
    isDuplicate            = FALSE,
    isSecondaryAlignment   = FALSE,
    isSupplementaryAlignment = FALSE
  )
  if (!is.null(which)) {
    ScanBamParam(what = scanBamWhat(), which = which, flag = flag, mapqFilter = 30)
  } else {
    ScanBamParam(what = scanBamWhat(), flag = flag, mapqFilter = 30)
  }
}

# ── Extract fragment length from a3:i: tag ───────────────────────────────────
# a3:i: = distance to adapter = true fragment length for adapter-reached reads
# Falls back to qwidth if a3 tag absent
extractFragLen <- function(bam_scan_result) {
  # bam_scan_result is a list from scanBam()[[1]]
  # Try to get a3 tag; if not present use qwidth
  if ("tag" %in% names(bam_scan_result) && "a3" %in% names(bam_scan_result$tag)) {
    a3 <- bam_scan_result$tag$a3
    a3[is.na(a3)] <- bam_scan_result$qwidth[is.na(a3)]
    return(as.integer(a3))
  } else {
    # Fallback: use read length (less accurate for fragment score)
    warning("a3:i: tag not found - using qwidth as fragment length proxy. 
             Ensure input reads were pre-filtered with tm:Z filter.")
    return(as.integer(bam_scan_result$qwidth))
  }
}

# ── Step 1: GetTumourReads ───────────────────────────────────────────────────
# Original: reads isize from paired-end BAM at variant positions
# Adapted:  reads a3:i: tag from single-end CRAM/BAM at variant positions
GetTumourReads <- function(patientID = patientID, VCF = TissueVCF, plasmaID = "Plasma sample identifier") {
  require(Rsamtools)
  if (nrow(VCF) == 0) {
    print(paste0("No variants in ", patientID))
  } else {
    bamfile <- list.files(pattern = "bam")
    bamfileP <- bamfile[grep(plasmaID, bamfile)]
    indexx <- list.files(pattern = "bai")
    indexx <- indexx[grep(plasmaID, indexx)]
    if (length(bamfileP) + length(indexx) != 2) {
      print(paste0("BAM file ", plasmaID, " not found, proceeding without."))
    } else {
      bamfile <- BamFile(bamfileP, yieldSize = 5e8)
      print(paste0("Processing ", plasmaID))

      param <- seScanBamParam(
        which = GRanges(VCF$V1, IRanges(start = VCF$V2, end = VCF$V2))
      )
      bam <- scanBam(bamfile, param = param)
      lengths <- extractFragLen(bam[[1]])
      # Keep only reads overlapping variant alleles
      base <- substring(as.character(bam[[1]]$seq), VCF$V2 - bam[[1]]$pos + 1, VCF$V2 - bam[[1]]$pos + 1)
      lengths <- lengths[base == VCF$V5]
      lengths <- lengths[lengths > 0 & lengths <= 900]
      lengths <- table(factor(lengths, levels = 1:900))
      return(lengths)
    }
  }
}

# ── Step 2: GetHealthyReads ──────────────────────────────────────────────────
# Original: reads isize genome-wide from paired-end BAM
# Adapted:  reads a3:i: tag genome-wide from single-end CRAM/BAM
GetHealthyReads <- function(ID = healthyID) {
  require(Rsamtools)
  bamfileP <- list.files(pattern = "bam")[grep(ID, list.files(pattern = "bam"))]
  bamfile <- BamFile(bamfileP, yieldSize = 5e8)
  param <- seScanBamParam()
  bam <- scanBam(bamfile, param = param)
  lengths <- extractFragLen(bam[[1]])
  lengths <- lengths[lengths > 0 & lengths <= 900]
  lengths <- table(factor(lengths, levels = 1:900))
  return(lengths)
}

# ── Step 3: GenerateReferenceSet ─────────────────────────────────────────────
# UNCHANGED from original - operates on frequency tables, no BAM logic
GenerateReferenceSet <- function(tlen = TumourLengths, hlen = HealthyLengths) {
  scores <- NULL
  for (i in 1:1000) {
    hdlen <- table(factor(sample(as.numeric(names(hlen)), size = 10000, prob = hlen, replace = TRUE), levels = 1:900))
    tumlen <- table(factor(sample(as.numeric(names(tlen)), size = 10000, prob = tlen, replace = TRUE), levels = 1:900))
    tumlen[(tumlen / hdlen) > 20 * 10000] <- 0
    hdlen[(tumlen / hdlen) > 20 * 10000] <- 0
    score <- log2(tumlen / hdlen)
    score[is.na(score)] <- 0
    score[score == Inf] <- 5
    score[score == -Inf] <- -5
    scores <- cbind(scores, score)
  }
  score <- rowMeans(scores)
  return(score)
}

# ── Step 4: GeneratePatientFS ─────────────────────────────────────────────────
# Original: uses isize from ScanBamParam(what='isize')
# Adapted:  uses a3:i: tag via seScanBamParam + extractFragLen
GeneratePatientFS <- function(ref, bamfile) {
  require(Rsamtools)
  indexx <- paste0(bamfile, ".bai")
  if (length(bamfile) + length(indexx) != 2) {
    print(paste0("BAM file ", bamfile, " not found, proceeding without."))
  } else {
    bamfile <- BamFile(bamfile)
    param <- seScanBamParam()
    reads <- scanBam(bamfile, param = param)
    lengths <- extractFragLen(reads[[1]])
    lengths[is.na(lengths)] <- 0
    lengths <- lengths[lengths <= 900 & lengths > 0]
    PatientFS <- mean(ref[lengths])
    return(PatientFS)
  }
}

# ── Step 5: GenerateVariantFS ─────────────────────────────────────────────────
# Original: uses isize + paired-end flags
# Adapted:  uses a3:i: tag, single-end flags, same statistical logic
FragmentsWithVariants2 <- function(Chr, Pos, Alt, i, Bam) {
  base <- substring(as.character(Bam[[i]]$seq), Pos - Bam[[i]]$pos + 1, Pos - Bam[[i]]$pos + 1)
  lengths <- extractFragLen(Bam[[i]])[base == Alt]
  res <- tibble(CHR = rep(Chr, length(lengths)), LEN = lengths, POS = rep(Pos, length(lengths)), ALT = rep(Alt, length(lengths)))
  return(res)
}

FragmentsWithoutVariants2 <- function(Chr, Pos, Ref, i, Bam) {
  base <- substring(as.character(Bam[[i]]$seq), Pos - Bam[[i]]$pos + 1, Pos - Bam[[i]]$pos + 1)
  lengths <- extractFragLen(Bam[[i]])[base == Ref]
  res <- tibble(CHR = rep(Chr, length(lengths)), LEN = lengths, POS = rep(Pos, length(lengths)), REF = rep(Ref, length(lengths)))
  return(res)
}

GenerateVariantFS <- function(ref, vcf, bamfile, id) {
  require(dplyr)
  require(Rsamtools)

  variants <- unique(data.frame(CHR = vcf$CHROM, POS = vcf$POS, ALT = vcf$ALT, REF = vcf$REF))
  if (nrow(variants) == 0) {
    print(paste0("No variants detected"))
  } else {
    alllengths <- data.frame(NULL)
    indexx <- paste0(bamfile, ".bai")
    if (length(bamfile) + length(indexx) != 2) {
      print(paste0("BAM file", bamfile, " not found, proceeding without."))
    } else {
      bamfile <- BamFile(bamfile)
      print(paste0("Processing ", bamfile))
      param <- seScanBamParam(
        which = GRanges(variants$CHR, IRanges(start = variants$POS, end = variants$POS))
      )
      bam <- scanBam(bamfile, param = param)

      varlengths <- as.data.frame(t(mapply(FragmentsWithVariants2,
        Chr = variants$CHR, Pos = as.numeric(variants$POS), Alt = variants$ALT,
        i = 1:nrow(variants), MoreArgs = list(Bam = bam))))
      varlengths <- data.frame(cbind(CHR = unlist(varlengths$CHR), POS = as.numeric(unlist(varlengths$POS)),
        ALT = unlist(varlengths$ALT), LEN = as.numeric(unlist(varlengths$LEN)), CNT = 1))
      rownames(varlengths) <- NULL
      varlengths$LEN <- as.numeric(varlengths$LEN)
      varlengths$FS <- ref[varlengths$LEN]
      alllengths <- rbind(alllengths, varlengths)

      wtlengths <- as.data.frame(t(mapply(FragmentsWithoutVariants2,
        Chr = variants$CHR, Pos = as.numeric(variants$POS), Ref = variants$REF,
        i = 1:nrow(variants), MoreArgs = list(Bam = bam))))
      wtlengths <- data.frame(cbind(CHR = unlist(wtlengths$CHR), POS = as.numeric(unlist(wtlengths$POS)),
        REF = unlist(wtlengths$REF), LEN = as.numeric(unlist(wtlengths$LEN)), CNT = 1))
      rownames(wtlengths) <- NULL
      wtlengths$LEN <- as.numeric(wtlengths$LEN)
      wtlengths$FS <- ref[wtlengths$LEN]

      temp <- alllengths %>% group_by(CHR, POS, ALT) %>%
        dplyr::summarize(VFS = mean(FS, na.rm = TRUE), COUNTVAR = n(),
          LENGTHVAR = mean(LEN, na.rm = TRUE), vars = sum(LEN) - mean(LEN)^2)
      temp2 <- wtlengths %>% group_by(CHR, POS, REF) %>%
        dplyr::summarize(WFS = mean(FS, na.rm = TRUE), COUNTWT = n(),
          LENGTHWT = mean(LEN, na.rm = TRUE), wts = sum(LEN) - mean(LEN)^2)
      varscores <- merge(temp, temp2, by = c("CHR", "POS"))
      varscores$s <- varscores$vars + varscores$wts
      varscores$t <- (varscores$LENGTHVAR - varscores$LENGTHWT) /
        sqrt(varscores$s * (1/varscores$COUNTVAR + 1/varscores$COUNTWT))
      varscores$ttest <- pt(varscores$t, varscores$COUNTVAR + varscores$COUNTWT - 2, lower.tail = TRUE)

      kstest <- c()
      for (i in c(1:nrow(varscores))) {
        variant <- varscores[i, c("CHR", "POS")]
        CHR <- variant$CHR
        POS <- variant$POS
        ks <- ks.test(alllengths$LEN[alllengths$CHR == CHR & alllengths$POS == POS],
          wtlengths$LEN[wtlengths$CHR == CHR & wtlengths$POS == POS],
          alternative = "less")$p.value
        kstest <- c(kstest, ks)
      }
      varscores$kstest <- kstest
      varscores <- varscores[, c("CHR", "POS", "ALT", "REF", "COUNTWT", "COUNTVAR",
        "LENGTHWT", "LENGTHVAR", "WFS", "VFS", "ttest", "kstest")]
      return(varscores)
    }
  }
}
