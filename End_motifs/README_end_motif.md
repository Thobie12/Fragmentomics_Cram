# README: end_motif — Dinucleotide End Motif Pipeline
# Ultima Genomics CRAM Single-End Adaptation
# Original author: Derek Wong, Ph.D (pughlab/fragmentomics)
# CRAM adaptation: 2026

## Purpose
Computes dinucleotide context frequencies at 5' and 3' fragment ends.
Three analysis modes: 167bp fragments, all genome-wide fragments, site-specific regions.

## Input
- Ultima Genomics CRAM files
- Reference FASTA: Homo_sapiens_assembly38.fasta

## Script Execution Order

### Choose ONE runner depending on analysis mode:

  bash end_motifs_167.sh       [NEW - CRAM VERSION]  <- 167bp fragments only
  bash end_motifs_genome.sh    [NEW - CRAM VERSION]  <- All genome-wide fragments
  bash end_motifs_site.sh      [NEW - CRAM VERSION]  <- Site-specific (edit $site/$bed)

### Each runner internally calls (per sample):
  1. samtools view (CRAM -> BAM, tm:Z filter, downsample 300k)
  2. bedtools bamtobed (single-end BED, NOT bedpe)
  3. Rscript motif_format_bed.R      [NEW - CRAM VERSION]
  4. bedtools getfasta
  5. Rscript motif_get_contexts.R    [UNCHANGED - use original]

## Files Changed vs Original
| File                    | Status         | Notes                                        |
|-------------------------|----------------|----------------------------------------------|
| end_motifs_167.sh       | NEW (CRAM)     | a3:i:167 tag filter replaces TLEN==167       |
| end_motifs_genome.sh    | NEW (CRAM)     | tm:Z filter, no Picard, single-end BED       |
| end_motifs_site.sh      | NEW (CRAM)     | -L bed region filter, tm:Z, single-end BED   |
| motif_format_bed.R      | NEW (CRAM)     | Replaces motif_format_bedpe.R; 6-col BED in  |
| motif_get_contexts.R    | UNCHANGED      | Use original from pughlab/fragmentomics      |

## Key Differences from BAM/Paired-End Version
- TLEN field ($9==167) replaced by a3:i: tag match for 167bp filter
- bedtools bamtobed -bedpe replaced by bedtools bamtobed (standard BED)
- motif_format_bedpe.R replaced by motif_format_bed.R (no V1==V4, no V9 orientation check)
- No Picard MarkDuplicates
- -f 0x2 removed; -F 2308 used instead
- CRAM requires -T $REF for decoding
