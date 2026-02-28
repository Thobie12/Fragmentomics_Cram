# README: breakpoint — Ultima CRAM Single-End Adaptation
# pughlab/fragmentomics breakpoint adaptation: 2026

## Purpose
Extracts 25bp sequences at the 5' and 3' ends of cfDNA fragments
to characterise breakpoint context frequencies genome-wide.

## CRAM / Single-End Changes vs Original

### What was removed and why

| Original Step | Why Removed | Replacement |
|---|---|---|
| `ls *.bam` | No BAM files | `ls *.cram` |
| Picard MarkDuplicates | Ultima reads already deduped at basecalling (tp:B:S tag); Picard cannot read CRAM natively | Removed — upstream -F 2308 handles unmapped/secondary/supplementary |
| `samtools view -bf 0x2` | 0x2 = "proper pair" flag — always False for single-end reads | Replaced with `-F 2308` + tm:Z filter (applied before pseudo-BEDPE step) |
| `bedtools bamtobed -bedpe` | BEDPE requires paired-end reads (read1+read2 → one line). Single-end has no read2. | Replaced with `cram_to_pseudo_bedpe.py` |
| `awk` on field 9 (TLEN) | TLEN=0 for all Ultima single-end reads | Fragment length filter now uses `a3:i:` tag inside cram_to_pseudo_bedpe.py |

### cram_to_pseudo_bedpe.py
Reconstructs fragment coordinates from the `a3:i:` tag:
- Fragment start = `read.reference_start`
- Fragment end = `read.reference_start + a3`
- Outputs 9-column pseudo-BEDPE (chr, start, end × 2 + strand)
- Column 9 = strand ('+'/'-'), compatible with `breakpoint_formatbedpe.R` V9 filter

### R scripts: UNCHANGED
`breakpoint_formatbedpe.R` and `breakpoint_getcontexts.R` operate on the
BEDPE TSV and are fully compatible with the pseudo-BEDPE output.
They use V1 (chrom), V2 (frag_start), V6 (frag_end), V9 (strand) — all
correctly populated by `cram_to_pseudo_bedpe.py`.

### Memory note
Original runner used `--mem 120G` on superhimem partition (for Picard).
Without Picard, memory requirement drops significantly. Updated to `--mem 32G`.

## Execution Order

```
breakpoint.sh
  → samtools view (CRAM filter + tm:Z)     [CRAM adaptation]
  → cram_to_pseudo_bedpe.py (a3:i: → BEDPE) [NEW - replaces bedtools bamtobed]
  → breakpoint_formatbedpe.R               [UNCHANGED]
  → bedtools getfasta                      [UNCHANGED]
  → breakpoint_getcontexts.R              [UNCHANGED]
  → ${id}.count.txt
```

## Files Changed vs Original

| File | Status | Notes |
|---|---|---|
| runners/breakpoint.sh | MODIFIED | CRAM input, no Picard, no 0x2 flag, calls pseudo-BEDPE script |
| scripts/cram_to_pseudo_bedpe.py | NEW | Replaces bedtools bamtobed -bedpe for single-end |
| R/breakpoint_formatbedpe.R | UNCHANGED | Operates on BEDPE TSV |
| R/breakpoint_getcontexts.R | UNCHANGED | Operates on FASTA output |
