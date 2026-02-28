#!/usr/bin/env python3
# cram_to_pseudo_bedpe.py - Ultima single-end CRAM adaptation
# 2026
#
# Replaces: samtools view -bf 0x2 | bedtools bamtobed -bedpe
#
# Original BEDPE pipeline assumed paired-end reads:
#   - Read1 + Read2 on same fragment → one BEDPE line with both end coordinates
#   - Fragment = (read1.start, read2.end)
#
# For Ultima single-end reads:
#   - Fragment start = read.reference_start
#   - Fragment end   = read.reference_start + a3:i: tag
#   - We synthesise a "pseudo-BEDPE" with the same 6-column format:
#       chr  frag_start  frag_end  chr  frag_start  frag_end
#     (columns 1-3 and 4-6 are identical since we have one read per fragment)
#   - This is compatible with the downstream R scripts (formatbedpe.R, getcontexts.R)
#     which only use V1 (chrom), V2 (start), V6 (end) from the BEDPE.
#
# Filters applied (equivalent to original pipeline):
#   - a3:i: tag present and > 0 (adapter-reached reads only)
#   - Fragment length (a3) <= max_length (default 600, matching original <600bp filter)
#   - MAPQ >= 30 (applied upstream in samtools view)
#   - Not unmapped / secondary / supplementary (applied upstream with -F 2308)
#   - Reads on autosomes + chrX + chrY only
#
# Usage:
#   python cram_to_pseudo_bedpe.py \
#     --bam <name_sorted.bam> \
#     --out <output.bedpe> \
#     --max_length 600

import pysam
import argparse

VALID_CHROMS = set([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])

def main():
    parser = argparse.ArgumentParser(description="CRAM single-end to pseudo-BEDPE via a3:i: tag")
    parser.add_argument("--bam",        required=True,  help="Name-sorted BAM (filtered for tm:Z reads)")
    parser.add_argument("--out",        required=True,  help="Output pseudo-BEDPE file")
    parser.add_argument("--max_length", type=int, default=600, help="Max fragment length (default 600)")
    args = parser.parse_args()

    written = 0
    skipped = 0

    with pysam.AlignmentFile(args.bam, "rb") as bam, \
         open(args.out, "w") as out:

        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                skipped += 1
                continue

            chrom = read.reference_name
            if chrom not in VALID_CHROMS:
                skipped += 1
                continue

            try:
                a3 = read.get_tag("a3")
            except KeyError:
                skipped += 1
                continue

            if not isinstance(a3, int) or a3 <= 0 or a3 > args.max_length:
                skipped += 1
                continue

            frag_start = read.reference_start
            frag_end   = frag_start + a3

            # Pseudo-BEDPE: 6 columns (chrom, start, end repeated)
            # Strand in col 9 = '+' for forward reads, '-' for reverse
            # Col 9 is used by breakpoint_formatbedpe.R to filter out '-' strand (V9 != '-')
            strand = "-" if read.is_reverse else "+"
            out.write(f"{chrom}\t{frag_start}\t{frag_end}\t"
                      f"{chrom}\t{frag_start}\t{frag_end}\t"
                      f".\t.\t{strand}\n")
            written += 1

    print(f"Done. Fragments written: {written}, Skipped: {skipped}")

if __name__ == "__main__":
    main()
