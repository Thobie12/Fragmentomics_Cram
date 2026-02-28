#!/bin/bash
# dinucleotide_genome.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics dinucleotide/runners/dinucleotide_genome.sh
#
# CHANGES vs original:
#   - Input: *.cram; samtools requires -T $REF
#   - Fragment size filter (167bp): a3:i: tag (not TLEN $9==167)
#   - No Picard MarkDuplicates
#   - No bedpe: single-end → plain BED
#   - dinucleotide_format_bed_se.R replaces dinucleotide_format_bedpe.R
#     (reads 3-col BED not BEDPE; adds same ±50bp padding)
#   - No intermediate BAM

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/dinucleotide
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics/dinucleotide
outdir=$basedir/output/genome
shdir=$basedir/sh_scripts/genome

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

echo -e "#!/bin/bash\n
module load samtools
module load bedtools
module load R/4.0.0\n" > $shdir/${cram}.sh

### Stream CRAM → tm:Z filter → a3==167 filter → BED
echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram | \
awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
awk 'substr(\$0,1,1)==\"@\" || (\$0 ~ /a3:i:167(\t|\$)/)' | \
samtools view -b -T $REF | \
bedtools bamtobed -i stdin > $outdir/${cram}.bed\n" >> $shdir/${cram}.sh

### Format BED with ±50bp padding (single-end)
echo -e "Rscript $frags/dinucleotide_format_bed_se.R \
--id $cram \
--bed $outdir/${cram}.bed \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Get FASTA sequences
echo -e "bedtools getfasta \
-bedOut \
-fi $REF \
-bed $outdir/${cram}_padded.bed > $outdir/${cram}_fasta.bed\n" >> $shdir/${cram}.sh

### Convert FASTA to dinucleotide context frequencies
echo -e "Rscript $frags/dinucleotide_get_contexts.R \
--id $cram \
--fasta $outdir/${cram}_fasta.bed \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Completion check and cleanup
echo -e "if [[ -f \"$outdir/${cram}_contexts.txt\" ]]
then
  echo \"Output completed successfully\"
  rm $outdir/${cram}.bed $outdir/${cram}_padded.bed $outdir/${cram}_fasta.bed
else
  echo \"Errors in run\"
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
    sbatch -c 1 -t 10:00:00 -p all --mem 24G $file
done
