#!/bin/bash
# splitBed_se.sh - Single-end BED replacement for splitBedpe.sh
# Adapted from pughlab/fragmentomics splitBedpe.sh
#
# ORIGINAL splitBedpe.sh: splits BEDPE by chromosome using grep -w $chr
# THIS SCRIPT: splits 3-col BED by chromosome (same grep logic, BED not BEDPE)
#
# Usage: bash splitBed_se.sh input.bed

input=$1
name=${input%.bed}

for chr in chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
           chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 \
           chr20 chr21 chr22; do
    echo $chr
    grep -w "^${chr}" $input > ${name}_${chr}.bed
done
