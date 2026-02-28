# README: dinucleotide — Dinucleotide Context Frequency Pipeline
# Ultima Genomics CRAM Single-End Adaptation
# Original author: Derek Wong, Ph.D (pughlab/fragmentomics)
# Adapted from: Snyder et al. 2016 (github.com/shendurelab/cfDNA)
# CRAM adaptation: 2026

## Purpose
Computes positional dinucleotide context frequencies across fragments.
Three modes: 167bp genome-wide, short fragments (<150bp), site-specific (multi-site).

## Input
- Ultima Genomics CRAM files
- Reference FASTA: Homo_sapiens_assembly38.fasta
- For site mode: sites.txt config file (see format below)

## sites.txt Format (for dinucleotide_site.sh)
  Create at: $basedir/sites.txt
  Format (tab-separated, no header, # for comments):
    SITE_NAME<TAB>/full/path/to/SITE_NAME_regions.bed
  Example:
    TP53    /cluster/projects/.../TP53_regions.bed
    BRCA1   /cluster/projects/.../BRCA1_regions.bed

## Script Execution Order

### Choose ONE runner:

  bash dinucleotide_genome.sh   [NEW - CRAM VERSION]  <- 167bp fragments, genome-wide
  bash dinucleotide_short.sh    [NEW - CRAM VERSION]  <- Fragments 10-150bp
  bash dinucleotide_site.sh     [NEW - CRAM VERSION]  <- Multiple sites from sites.txt

### Each runner internally calls (per sample):
  1. samtools view (CRAM -> BAM, tm:Z filter, a3 size filter, downsample 300k)
  2. bedtools bamtobed (single-end BED)
  3. Rscript dinucleotide_format_bed.R   [NEW - CRAM VERSION]  (genome/site runners)
     OR inline awk filter                [NEW - CRAM VERSION]  (short runner)
  4. bedtools getfasta
  5. Rscript dinucleotide_get_contexts.R        [UNCHANGED - use original]  (genome/site)
     OR Rscript dinucleotide_get_contexts_short.R [UNCHANGED - use original] (short)

## Files Changed vs Original
| File                             | Status         | Notes                                         |
|----------------------------------|----------------|-----------------------------------------------|
| dinucleotide_genome.sh           | NEW (CRAM)     | a3:i:167 tag filter, single-end BED, no Picard|
| dinucleotide_short.sh            | NEW (CRAM)     | a3 range filter in awk, no BEDPE              |
| dinucleotide_site.sh             | NEW (CRAM)     | Multi-site via sites.txt, -L bed region filter|
| dinucleotide_format_bed.R        | NEW (CRAM)     | Replaces dinucleotide_format_bedpe.R          |
| dinucleotide_get_contexts.R      | UNCHANGED      | Use original from pughlab/fragmentomics       |
| dinucleotide_get_contexts_short.R| UNCHANGED      | Use original from pughlab/fragmentomics       |

## Key Differences from BAM/Paired-End Version
- TLEN-based size filters ($9==167, $9<=150) replaced by a3:i: tag matching in awk
- bedtools bamtobed -bedpe replaced by bedtools bamtobed (standard 6-col BED)
- dinucleotide_format_bedpe.R replaced by dinucleotide_format_bed.R
  (removed V1==V4 check; length from end-start not paired span)
- dinucleotide_site.sh now accepts a multi-site sites.txt config instead of single site= variable
  Each site gets its own output subdirectory and SLURM jobs
- No Picard MarkDuplicates
- -f 0x2 removed; -F 2308 used instead
- CRAM requires -T $REF for decoding
