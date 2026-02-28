# README: fragment_score — Ultima CRAM Single-End Adaptation
# Original method: Vessies et al. 2022, doi:10.1002/1878-0261.13267
# Original repo: https://github.com/DCLVessies/Fragmentomics
# pughlab/fragmentomics adaptation: 2026

## Purpose
Calculates fragment scores (FS) by comparing the fragment length distribution
of plasma cfDNA reads to a reference set of healthy donors. Shorter fragments
relative to the reference = higher (more cancer-like) fragment score.

## Three Runners

| Runner | Input | Purpose |
|---|---|---|
| patientscore.sh | Whole CRAM, no region subset | Genome-wide FS from sWGS |
| panelscore.sh | CRAM subset to TP53 locus | Gene-level FS from targeted panel |
| variantscore.sh | CRAM + VCF (germline/somatic/oicr) | Variant-level FS (VFS) |

## Key CRAM / Single-End Changes vs Original

### Fragment length source (CRITICAL)
The original code uses `isize` (TLEN field, i.e. `what='isize'` in `ScanBamParam`)
to get fragment lengths. For Ultima single-end reads, TLEN=0.
All functions in `functions.R` now use the `a3:i:` tag instead, which stores
the distance to the adapter = true fragment length for adapter-reached reads.
This is extracted via `scanBamWhat()` + `extractFragLen()` helper in functions.R.

### Paired-end flags removed
`isPaired=TRUE` and `isProperPair=TRUE` are meaningless for single-end.
Replaced with: `!isUnmapped`, `!isDuplicate`, `!isSecondaryAlignment`,
`!isSupplementaryAlignment`, `mapqFilter=30`.

### CRAM decoding
`setGenomeRef(genome_ref)` sets `REF_PATH` and `REF_CACHE` env vars so
Rsamtools/htslib can decode CRAM without BAM conversion.
For `patientscore.sh` (genome-wide), the CRAM is fed directly to R.
For `panelscore.sh` and `variantscore.sh`, a small region-subset BAM is
generated first (faster for Rsamtools random access on CRAM).

### ⚠️ a3:i: fallback warning
If `a3:i:` tag is absent, `extractFragLen()` falls back to `qwidth` (read length)
with a warning. This should NOT happen if the tm:Z pre-filter was applied
upstream. If you see this warning, check your input CRAM filtering.

## Script Execution Order

```
patientscore.sh   → ${id}.score.txt         (genome-wide FS)
panelscore.sh     → ${id}.score.txt         (panel FS - TP53 locus)
variantscore.sh   → ${id}.germline.txt      (germline VFS)
                  → ${id}.somatic.txt       (somatic VFS)
                  → ${id}.oicr.txt          (oicr VFS)
```

## Files Changed vs Original

| File | Status | Notes |
|---|---|---|
| runners/patientscore.sh | MODIFIED | CRAM input, no BAM conversion needed |
| runners/panelscore.sh | MODIFIED | CRAM → region-subset BAM → R |
| runners/variantscore.sh | MODIFIED | CRAM → region-subset BAM → R |
| R/functions.R | MODIFIED | a3:i: tag, single-end flags, setGenomeRef() |
| R/04_patientscore.R | MODIFIED | Added --cram, --genome_ref args |
| R/05_variantscore.R | MODIFIED | Added --genome_ref arg |
| R/01_tumourreads.R | UNCHANGED | Wraps GetTumourReads - user-defined cohort wrapper |
| R/02_healthyreads.R | UNCHANGED | Wraps GetHealthyReads - user-defined cohort wrapper |
| R/03_referenceset.R | UNCHANGED | GenerateReferenceSet - no BAM logic |
| ref/vessies_reference_set.txt | UNCHANGED | Pre-computed reference set |
