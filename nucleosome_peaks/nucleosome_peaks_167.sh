#!/bin/bash
# nucleosome_peaks_167.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics nucleosome_peak/runners/nucleosome_peaks_167.sh
#
# CHANGES vs original:
#   - Input: *.cram; samtools requires -T $REF
#   - Fragment size filter: a3:i: tag value == 167 (not TLEN $9==167)
#   - No Picard MarkDuplicates
#   - No bedpe: single-end → plain BED; splitBed_se.sh replaces splitBedpe.sh
#   - nucleosome_peaks_distance_se.R replaces nucleosome_peaks_distance.R
#     (reads 3-col BED not BEDPE; uses col 2 start and col 3 end)
#   - No intermediate BAM

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/nucleosome_peaks
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics
peaks=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/nucleosome_peaks/hg38
outdir=$basedir/output/fragments
shdir=$basedir/sh_scripts/fragments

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

### Split BED into chromosomes (replaces splitBedpe.sh)
echo -e "bash $frags/splitBed_se.sh $outdir/${cram}.bed\n" >> $shdir/${cram}.sh

### Calculate distance to closest nucleosome peak
echo -e "Rscript $frags/R/nucleosome_peaks_distance_se.R \
--id $cram \
--path $outdir \
--peaks $peaks \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Completion check and cleanup
echo -e "if [[ -f \"$outdir/${cram}_peak_distance.txt\" ]]
then
  echo \"Output completed successfully\"
  rm $outdir/${cram}.bed
  rm $outdir/${cram}_chr*.bed
else
  echo \"Errors in run\"
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
    sbatch -c 1 -t 10:00:00 -p all --mem 24G $file
done
