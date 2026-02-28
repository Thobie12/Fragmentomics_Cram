# README: repeat_masker — Ultima CRAM Single-End Adaptation
# pughlab/fragmentomics repeat_masker adaptation: 2026

## Purpose
Collects fragment length (insert size) metrics genome-wide and within
repeat masker element BED regions, to characterise cfDNA fragmentation
patterns at repetitive elements.

## CRAM / Single-End Changes vs Original

### What was removed and why

| Original Step | Why Removed | Replacement |
|---|---|---|
| `ls *.bam` | No BAM files | `ls *.cram` |
| `Picard CollectInsertSizeMetrics` | Reads TLEN field — always 0 for Ultima single-end | `a3_insert_size_metrics.py` using `a3:i:` tag |
| `samtools view -bh -L site.bed BAM → site.bam` | Wrote intermediate BAM | Replaced with direct CRAM pipe: `samtools view -L site.bed CRAM \| ... \| python a3_insert_size_metrics.py` |
| Picard PDF histogram | Not reproducible without Picard | `.hist` tab file produced instead — use R/ggplot for plots |

### a3_insert_size_metrics.py
Reads piped BAM from stdin and collects the `a3:i:` tag value per read.
- Only adapter-reached reads (those with `a3:i:`) are counted
- Produces a summary metrics file (same columns as Picard output)
- Produces a `.hist` histogram file (insert_size, count)
- If no reads have `a3:i:`, writes an empty-but-valid output with a warning

### No intermediate BAMs
Both the genome-wide and per-site steps pipe CRAM → filtered stream →
Python metrics directly. No temporary BAM files are written to disk.

### tm:Z filter
Applied to all steps to ensure only adapter-reached reads (where `a3:i:`
is meaningful) are included.

## Execution Flow

```
repeat_masker.sh
  ├── Genome-wide:
  │     samtools view (CRAM, -F 2308, -q 30) | tm:Z filter | a3_insert_size_metrics.py
  │     → ${name}.rmgenome.txt
  │     → ${name}.rmgenome.txt.hist
  │
  └── Per site (for each site.bed):
        samtools view (CRAM, -F 2308, -q 30, -L site.bed) | tm:Z filter | a3_insert_size_metrics.py
        → ${name}.rm${site}.txt
        → ${name}.rm${site}.txt.hist
```

## Output Files

| File | Description |
|---|---|
| `${name}.rmgenome.txt` | Genome-wide fragment metrics (Picard-compatible format) |
| `${name}.rmgenome.txt.hist` | Genome-wide fragment length histogram |
| `${name}.rm${site}.txt` | Per-site fragment metrics |
| `${name}.rm${site}.txt.hist` | Per-site fragment length histogram |

## Files Changed vs Original

| File | Status | Notes |
|---|---|---|
| runner/repeat_masker.sh | MODIFIED | CRAM input, no Picard, no intermediate BAMs |
| scripts/a3_insert_size_metrics.py | NEW | Replaces Picard CollectInsertSizeMetrics |
