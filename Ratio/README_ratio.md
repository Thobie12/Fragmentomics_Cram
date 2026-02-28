# README: ratio — Fragment Ratio / Coverage Pipeline
# Ultima Genomics CRAM Single-End Adaptation
# Original author: Derek Wong, Ph.D (pughlab/fragmentomics)
# CRAM adaptation: 2026

## Purpose
Computes genome-wide short/long fragment ratios and coverage across 100kb and 5Mb bins.
Used to generate fragmentation profiles, GC-corrected ratios, and healthy median comparisons.

## Input
- Ultima Genomics CRAM files
- Reference: Homo_sapiens_assembly38.fasta
- Precomputed reference R objects: gaps.hg38.rda, filters.hg38.rda, VNTRs.hg38.rda

## Script Execution Order

### Step 0 — Run ONCE to generate reference objects (unchanged from original)
  Rscript 00-filtered_regions.R
  >> Requires: GRCh38_centromeres.bed, GRCh38_unified_blacklist.bed, VNTRs.hg38.bed
  >> Outputs:  gaps.hg38.rda, filters.hg38.rda, VNTRs.hg38.rda

### Step 1 — Submit SLURM jobs per sample [NEW - CRAM VERSION]
  bash ratio_runner.sh
  >> Reads CRAMs from INPUTDIR
  >> Filters: tm:Z contains Z (adapter-reached), MAPQ>=30, -F 2308
  >> Downsamples to 300,000 reads
  >> Calls: ratio_fragment.R (which internally runs git_01 through git_05)

### Step 2 — Inside ratio_fragment.R (auto-called by runner):
  git_01-read_cram.R    [NEW - CRAM VERSION]
    >> Reads single-end alignments, fragment size from a3:i: tag
  git_03-mito_frag.R    [UNCHANGED - use original]
  git_04-100kb_bins.R   [UNCHANGED - use original]
  git_05-5Mb_bins.R     [UNCHANGED - use original]

### Step 3 — Generate healthy median profile (unchanged from original)
  Rscript healthy_median.R
  >> Run after all samples processed

## Files Changed vs Original
| File                  | Status         | Notes                                      |
|-----------------------|----------------|--------------------------------------------|
| ratio_runner.sh       | NEW (CRAM)     | Replaces BAM runner; CRAM + tm:Z filter    |
| git_01-read_cram.R    | NEW (CRAM)     | readGAlignments, a3:i: fragment size       |
| 00-filtered_regions.R | UNCHANGED      | Use original from pughlab/fragmentomics    |
| git_03-mito_frag.R    | UNCHANGED      | Use original from pughlab/fragmentomics    |
| git_04-100kb_bins.R   | UNCHANGED      | Use original from pughlab/fragmentomics    |
| git_05-5Mb_bins.R     | UNCHANGED      | Use original from pughlab/fragmentomics    |
| healthy_median.R      | UNCHANGED      | Use original from pughlab/fragmentomics    |

## Key Differences from BAM/Paired-End Version
- No Picard MarkDuplicates (Ultima demux ran with --mark-duplicates=false)
- Fragment size from a3:i: tag, not TLEN field (TLEN=0 for single-end)
- Only reads where tm:Z: tag contains 'Z' are used (adapter-reached = known fragment end)
- -f 0x2 (proper pair) and isPaired/isProperPair flags removed entirely
- readGAlignmentPairs() replaced with readGAlignments()
- samtools requires -T $REF flag for CRAM decoding
