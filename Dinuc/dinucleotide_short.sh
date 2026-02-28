#!/bin/bash
# dinucleotide_short.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics dinucleotide/runners/dinucleotide_short.sh
#
# CHANGES vs original:
#   - Input: *.cram; samtools requires -T $REF
#   - Fragment size filter (10-150bp): a3:i: tag value (not TLEN $9)
#   - No Picard MarkDuplicates
#   - No bedpe: single-end → plain BED
#   - Inline awk BED format (same as original short runner: col1,col2,col3)
#   - No intermediate BAM

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/dinucleotide
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics/dinucleotide
outdir=$basedir/output/short
shdir=$basedir/sh_scripts/short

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

### Stream CRAM → tm:Z filter → a3 10-150bp filter → BED
# a3:i: tag stores fragment length; filter for short fragments (10-150bp)
echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram | \
awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
awk 'BEGIN{OFS=\"\t\"} substr(\$0,1,1)==\"@\" {print; next} {
  match(\$0, /a3:i:([0-9]+)/, arr);
  if (arr[1]+0 >= 10 && arr[1]+0 <= 150) print
}' | \
samtools view -b -T $REF | \
bedtools bamtobed -i stdin | \
awk '! index(\$1, \"_\")' > $outdir/${cram}.bed\n" >> $shdir/${cram}.sh

### Get FASTA sequences (no padding for short fragments — same as original)
echo -e "bedtools getfasta \
-bedOut \
-fi $REF \
-bed $outdir/${cram}.bed > $outdir/${cram}_fasta.bed\n" >> $shdir/${cram}.sh

### Convert FASTA to dinucleotide context frequencies (short version)
echo -e "Rscript $frags/dinucleotide_get_contexts_short.R \
--id $cram \
--fasta $outdir/${cram}_fasta.bed \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Completion check and cleanup
echo -e "if [[ -f \"$outdir/${cram}_contexts.txt\" ]]
then
  echo \"Output completed successfully\"
  rm $outdir/${cram}.bed $outdir/${cram}_fasta.bed
else
  echo \"Errors in run\"
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
    sbatch -c 1 -t 10:00:00 -p all --mem 24G $file
done
