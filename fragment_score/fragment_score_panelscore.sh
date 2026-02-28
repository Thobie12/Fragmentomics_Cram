#!/bin/bash
# panelscore.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/runners/panelscore.sh
# Generates gene-level scores from targeted panel CRAM files
#
# CRAM changes:
#   - Input is .cram instead of .bam
#   - Region subset uses samtools view -T $REF for CRAM decoding
#   - Single-end flags: -F 2308, tm:Z filter for adapter-reached reads only
#   - Output is a temporary BAM for R/Rsamtools processing
#   - Temporary BAM is deleted after score generation

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
PDIR=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/fragment_score
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta

shdir=$PDIR/sh_scripts/panel
outdir=$PDIR/output/panel
scripts=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/R
ref=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/ref/vessies_reference_set.txt

# TP53 locus (same as original panelscore.sh)
REGION="chr17:7668000-7688000"

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

echo -e "#!/bin/bash
module load samtools
module load R/4.0.0" > $shdir/${cram}.sh

# Extract region from CRAM, filter to adapter-reached reads only (tm:Z)
echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram $REGION | \
  awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
  samtools view -b -T $REF | \
  samtools sort -o $outdir/${cram}.bam -
samtools index $outdir/${cram}.bam" >> $shdir/${cram}.sh

echo -e "Rscript $scripts/04_patientscore.R \
  --id ${cram} \
  --cram $outdir/${cram}.bam \
  --ref $ref \
  --genome_ref $REF \
  --outdir $outdir \
  --libdir $scripts" >> $shdir/${cram}.sh

echo -e "if [ -f $outdir/${cram}.score.txt ]; then
  echo 'Output completed successfully'
  rm $outdir/${cram}.bam $outdir/${cram}.bam.bai
else
  echo 'Errors in run'
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
  sbatch -c 1 -t 24:00:00 -p all --mem 16G $file
done
