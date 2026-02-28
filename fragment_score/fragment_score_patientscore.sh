#!/bin/bash
# patientscore.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/runners/patientscore.sh
# Original method: Vessies et al 2022, doi:10.1002/1878-0261.13267
# Generates genome-wide fragment scores from sWGS CRAM files
#
# CRAM changes:
#   - Input is .cram instead of .bam
#   - samtools view uses -T $REF for CRAM decoding
#   - samtools flagstat/view flags are single-end compatible:
#       -F 2308 removes unmapped, secondary, supplementary
#       No paired-end flags (-f 0x2) used
#   - Fragment length comes from a3:i: tag (not TLEN/isize)
#     The R script functions.R has been adapted accordingly (see functions.R)

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
PDIR=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/fragment_score
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta

shdir=$PDIR/sh_scripts/patient
outdir=$PDIR/output/patient
scripts=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/R
ref=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/ref/vessies_reference_set.txt

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

echo -e "#!/bin/bash
module load samtools
module load R/4.0.0" > $shdir/${cram}.sh

# No subsetting needed for patientscore (genome-wide)
# R script reads directly from CRAM via Rsamtools with reference
echo -e "Rscript $scripts/04_patientscore.R \
  --id ${cram} \
  --cram $INPUTDIR/${cram}.cram \
  --ref $ref \
  --genome_ref $REF \
  --outdir $outdir \
  --libdir $scripts" >> $shdir/${cram}.sh

echo -e "if [ -f $outdir/${cram}.score.txt ]; then
  echo 'Output completed successfully'
else
  echo 'Errors in run'
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
  sbatch -c 1 -t 24:00:00 -p all --mem 16G $file
done
