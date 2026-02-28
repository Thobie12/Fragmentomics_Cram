#!/bin/bash
# breakpoint.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics breakpoint/runners/breakpoint.sh
#
# CRAM/single-end changes vs original:
#   - Input is .cram (not .bam); samtools view uses -T $REF
#   - Picard MarkDuplicates removed: Ultima CRAM reads are already
#     duplicate-marked via the tp:B:S tag and optical dedup is handled
#     at basecalling. We filter with -F 2308 (unmapped, secondary, supplementary)
#     plus samtools markdup on CRAM directly if needed.
#   - samtools view -bf 0x2 REMOVED: 0x2 = "proper pair" flag - invalid for single-end
#   - bedtools bamtobed -bedpe REMOVED: BEDPE requires paired reads (read1+read2).
#     Replaced with cram_to_pseudo_bedpe.py which reconstructs fragment
#     coordinates from a3:i: tag (start, start+a3) for single-end reads.
#   - awk field 9 (TLEN) filtering REMOVED: TLEN=0 for single-end. Fragment
#     length filtering now done inside cram_to_pseudo_bedpe.py using a3:i: tag.
#   - Fragment length cutoff: original was <600bp on BEDPE (V6-V2).
#     Equivalent applied in cram_to_pseudo_bedpe.py as a3 < 600.
#   - Downstream R scripts (formatbedpe.R, getcontexts.R) are UNCHANGED:
#     they operate on the BEDPE-format TSV, which we now produce synthetically.

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/breakpoint
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta

frags=/cluster/projects/pughlab/bin/fragmentomics/v2/breakpoint/R
outdir=$basedir/output/genome
shdir=$basedir/sh_scripts/genome

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

echo -e "#!/bin/bash
module load samtools
module load bedtools/2.27.1
module load R/4.0.0" > $shdir/${cram}.sh

# Step 1: Filter CRAM (adapter-reached reads, MAPQ>=30, no secondary/supplementary/unmapped)
# then convert to synthetic BEDPE using a3:i: tag for fragment ends
echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram | \
  awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
  samtools view -b -T $REF | \
  samtools sort -n -o $outdir/${cram}.namesorted.bam -
python $basedir/scripts/cram_to_pseudo_bedpe.py \
  --bam $outdir/${cram}.namesorted.bam \
  --out $outdir/${cram}.bedpe \
  --max_length 600
rm $outdir/${cram}.namesorted.bam" >> $shdir/${cram}.sh

# Step 2: Format BEDPE to 5' and 3' BED files (R script UNCHANGED)
echo -e "Rscript $frags/breakpoint_formatbedpe.R \
  --id ${cram} \
  --bedpe $outdir/${cram}.bedpe \
  --outdir $outdir" >> $shdir/${cram}.sh

# Step 3: Get FASTA sequences at fragment ends
echo -e "bedtools getfasta -bedOut -fi $REF -bed $outdir/${cram}.5.bed > $outdir/${cram}.fasta5.bed
bedtools getfasta -bedOut -fi $REF -bed $outdir/${cram}.3.bed > $outdir/${cram}.fasta3.bed" >> $shdir/${cram}.sh

# Step 4: Convert FASTA to breakpoint context frequencies (R script UNCHANGED)
echo -e "Rscript $frags/breakpoint_getcontexts.R \
  --id ${cram} \
  --fasta5 $outdir/${cram}.fasta5.bed \
  --fasta3 $outdir/${cram}.fasta3.bed \
  --outdir $outdir" >> $shdir/${cram}.sh

# Step 5: Cleanup
echo -e "if [ -f $outdir/${cram}.count.txt ]; then
  echo 'Output completed successfully'
  rm $outdir/${cram}.bedpe
  rm $outdir/${cram}.fasta5.bed $outdir/${cram}.fasta3.bed
else
  echo 'Errors in run'
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
  sbatch -c 1 -t 10:00:00 -p all --mem 32G $file
done
