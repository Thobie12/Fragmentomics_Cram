#!/bin/bash
# variantscore.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics fragment_score/runners/variantscore.sh
# Generates mutation-level fragment scores from targeted panel CRAM files
#
# CRAM changes:
#   - Same CRAM -> temporary BAM approach as panelscore.sh
#   - VCF inputs unchanged (germline, somatic, oicr)
#   - Temporary BAM deleted after scoring

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
PDIR=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/fragment_score
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta

germline=/cluster/projects/pughlab/projects/myeloma/pipeline/output/HaplotypeCaller/cohort/germline_variants
somatic=/cluster/projects/pughlab/projects/myeloma/pipeline/output/MuTect2
oicr=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams/vcfs

shdir=$PDIR/sh_scripts/variant
outdir=$PDIR/output/variant
scripts=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/R
ref=/cluster/projects/pughlab/bin/fragmentomics/v2/fragment_score/ref/vessies_reference_set.txt

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

name=${cram:0:10}
id=$(echo $cram | sed 's/TS\./TS/')

gvcf=$(ls -t ${germline}/${name}*.vcf.gz 2>/dev/null | head -1)
svcf=$(ls -t ${somatic}/${name}${id}*.all.vcf.gz 2>/dev/null | head -1)
ovcf=$(ls -t ${oicr}/${id}*.all.unique.vcf.gz 2>/dev/null | head -1)

echo -e "#!/bin/bash
module load samtools
module load R/4.0.0" > $shdir/${cram}.sh

# Convert CRAM to filtered BAM for Rsamtools (variant loci only - extracted per VCF in R)
echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram | \
  awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
  samtools view -b -T $REF | \
  samtools sort -o $outdir/${cram}.bam -
samtools index $outdir/${cram}.bam" >> $shdir/${cram}.sh

echo -e "Rscript $scripts/05_variantscore.R \
  --id $id --bam $outdir/${cram}.bam \
  --ref $ref --vcf $gvcf --type germline \
  --outdir $outdir --libdir $scripts" >> $shdir/${cram}.sh

echo -e "Rscript $scripts/05_variantscore.R \
  --id $id --bam $outdir/${cram}.bam \
  --ref $ref --vcf $svcf --type somatic \
  --outdir $outdir --libdir $scripts" >> $shdir/${cram}.sh

echo -e "Rscript $scripts/05_variantscore.R \
  --id $id --bam $outdir/${cram}.bam \
  --ref $ref --vcf $ovcf --type oicr \
  --outdir $outdir --libdir $scripts" >> $shdir/${cram}.sh

echo -e "if [ -f $outdir/${id}.germline.txt ]; then
  rm $outdir/${cram}.bam $outdir/${cram}.bam.bai
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
  sbatch -c 1 -t 24:00:00 -p all --mem 8G $file
done
