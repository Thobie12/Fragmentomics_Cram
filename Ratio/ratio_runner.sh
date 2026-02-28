#!/bin/bash
# ratio_runner.sh - Ultima CRAM single-end version
# Adapted from pughlab/fragmentomics (Derek Wong)
# CRAM adaptation: 2026

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/ratio
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics/R
outdir=$basedir/output
shdir=$basedir/sh_scripts

mkdir -p $shdir
mkdir -p $outdir

# List CRAMs by sample ID (strip .cram extension, skip index files)
cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams
cd $shdir

for cram in $(cat crams); do

echo -e "#!/bin/bash\n
module load samtools
module load R/4.0.0\n" > $shdir/${cram}.sh

### Filter: primary aligned only, MAPQ>=30, tm:Z tag contains 'Z' (adapter-reached reads)
### Then downsample to 300,000 reads for testing
echo -e "samtools view -h -T $REF \
  -F 2308 \
  -q 30 \
  $INPUTDIR/${cram}.cram | \
awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
samtools view -b -T $REF | \
samtools sort -n -o $outdir/${cram}_filtered_namesorted.bam -

samtools view -h $outdir/${cram}_filtered_namesorted.bam | \
awk 'substr(\$0,1,1)==\"@\" {print; next} {count++; if (count<=300000) print}' | \
samtools view -b > $outdir/${cram}_downsampled.bam
samtools index $outdir/${cram}_downsampled.bam\n" >> $shdir/${cram}.sh

### Run fragmentation analysis R script
echo -e "Rscript $frags/ratio_fragment.R \
--id $cram \
--bam $outdir/${cram}_downsampled.bam \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Cleanup intermediates
echo -e "if [[ -f \"$outdir/${cram}_100kb_bins.txt\" ]]
then
  echo \"Output completed successfully\"
  rm $outdir/${cram}_filtered_namesorted.bam*
  rm $outdir/${cram}_downsampled.bam*
else
  echo \"Errors in run\"
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
  sbatch -c 4 -t 12:00:00 -p all --mem 32G $file
done
