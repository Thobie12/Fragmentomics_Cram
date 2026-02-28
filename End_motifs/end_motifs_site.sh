#!/bin/bash
# end_motifs_site.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics end_motif/runners/end_motifs_site.sh
#
# CHANGES vs original:
#   - Input: *.cram; samtools requires -T $REF
#   - Site subset: samtools view -L site.bed on CRAM directly (no intermediate BAM)
#   - No Picard MarkDuplicates
#   - No bedpe: single-end → plain BED
#   - motif_format_bed_se.R replaces motif_format_bedpe.R
#   - No intermediate BAM at any step

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/end_motifs
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics/R

site=TP53
bed=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/end_motifs/sites/${site}_regions.bed
outdir=$basedir/output/$site
shdir=$basedir/sh_scripts/$site

mkdir -p $shdir
mkdir -p $outdir

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

### Load modules
echo -e "#!/bin/bash\n
module load samtools
module load bedtools
module load R/4.0.0\n" > $shdir/${cram}.sh

### Stream CRAM → subset to site regions → tm:Z filter → BED
echo -e "samtools view -h -T $REF -F 2308 -q 30 -L $bed $INPUTDIR/${cram}.cram | \
awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
samtools view -b -T $REF | \
bedtools bamtobed -i stdin > $outdir/${cram}.bed\n" >> $shdir/${cram}.sh

### Format BED to 5' and 3' end windows
echo -e "Rscript $frags/motif_format_bed_se.R \
--id $cram \
--bed $outdir/${cram}.bed \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Get FASTA sequences
echo -e "bedtools getfasta \
-bedOut \
-fi $REF \
-bed $outdir/${cram}_5.bed > $outdir/${cram}_fasta_5.bed
bedtools getfasta \
-bedOut \
-fi $REF \
-bed $outdir/${cram}_3.bed > $outdir/${cram}_fasta_3.bed\n" >> $shdir/${cram}.sh

### Convert FASTA to end motif context frequencies
echo -e "Rscript $frags/motif_get_contexts.R \
--id $cram \
--fasta_5 $outdir/${cram}_fasta_5.bed \
--fasta_3 $outdir/${cram}_fasta_3.bed \
--outdir $outdir\n" >> $shdir/${cram}.sh

### Completion check and cleanup
echo -e "if [[ -f \"$outdir/${cram}_raw.txt\" ]]
then
  echo \"Output completed successfully\"
  rm $outdir/${cram}.bed
  rm $outdir/${cram}_5.bed $outdir/${cram}_3.bed
  rm $outdir/${cram}_fasta_5.bed $outdir/${cram}_fasta_3.bed
else
  echo \"Errors in run\"
fi" >> $shdir/${cram}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
    sbatch -c 1 -t 10:00:00 -p all --mem 24G $file
done
