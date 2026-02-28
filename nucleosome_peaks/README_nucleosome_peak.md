# README: nucleosome_peak — Nucleosome Peak Distance/Length Pipeline
# Ultima Genomics CRAM Single-End Adaptation
# Original author: Derek Wong, Ph.D (pughlab/fragmentomics)
# CRAM adaptation: 2026

## Purpose
Calculates distances from fragment ends/midpoints to nearest nucleosome peaks
(from Snyder et al. 2016, GSE71378). Also computes fragment length distributions
for reads proximal vs distal to nucleosome peaks.

## Input
- Ultima Genomics CRAM files
- Reference FASTA: Homo_sapiens_assembly38.fasta
- Nucleosome peak files (per-chromosome .txt): hg38 peaks from Snyder et al. 2016

## Script Execution Order

### Choose ONE or MORE runners:

  bash nucleosome_peaks_167.sh     [NEW - CRAM VERSION]  <- 167bp fragments
  bash nucleosome_peaks_genome.sh  [NEW - CRAM VERSION]  <- All fragments genome-wide
  bash nucleosome_peaks_length.sh  [NEW - CRAM VERSION]  <- Fragment lengths vs peak proximity
  bash nucleosome_peaks_site.sh    [NEW - CRAM VERSION]  <- Site-specific regions (edit $site/$bed)

### Each runner internally calls (per sample):
  1. samtools view (CRAM -> BAM, tm:Z filter, downsample 300k)
  2. bedtools bamtobed (single-end BED)
  3. bash splitBed.sh              [NEW - CRAM VERSION]  <- replaces splitBedpe.sh
  4. Rscript nucleosome_peaks_distance.R  [NEW - CRAM VERSION]  (for 167/genome/site runners)
     OR
     Rscript nucleosome_peaks_length.R   [NEW - CRAM VERSION]  (for length runner)

## Files Changed vs Original
| File                          | Status         | Notes                                         |
|-------------------------------|----------------|-----------------------------------------------|
| nucleosome_peaks_167.sh       | NEW (CRAM)     | a3:i:167 filter, single-end BED, no Picard    |
| nucleosome_peaks_genome.sh    | NEW (CRAM)     | tm:Z filter, single-end BED, no Picard        |
| nucleosome_peaks_length.sh    | NEW (CRAM)     | tm:Z filter, single-end BED, no Picard        |
| nucleosome_peaks_site.sh      | NEW (CRAM)     | -L bed region, tm:Z, single-end BED           |
| splitBed.sh                   | NEW (CRAM)     | Replaces splitBedpe.sh; splits 6-col BED      |
| nucleosome_peaks_distance.R   | NEW (CRAM)     | Single-end BED input, midpoint-based distance |
| nucleosome_peaks_length.R     | NEW (CRAM)     | Single-end BED input, BED-coord fragment len  |

## Key Differences from BAM/Paired-End Version
- splitBedpe.sh replaced by splitBed.sh (6-col BED not 12-col BEDPE)
- nucleosome_peaks_distance.R: removed V1==V4 check and data_f/data_r paired split;
  uses single fragment midpoint for peak distance calculation
- nucleosome_peaks_length.R: fragment length from BED end-start, not paired TLEN
- No Picard MarkDuplicates
- -f 0x2 removed; -F 2308 used instead
- CRAM requires -T $REF for decoding
