#!/bin/bash
# dinucleotide_site.sh - Ultima CRAM single-end version - MULTI-SITE
# Adapted from pughlab/fragmentomics (Derek Wong)
# CRAM adaptation: 2026
#
# Runs dinucleotide analysis for MULTIPLE sites in one submission.
# Define sites in a tab-separated config file: sites.txt
# Format (no header):
#   SITE_NAME   /path/to/SITE_NAME_regions.bed
# Example:
#   TP53    /cluster/projects/pughlab/projects/CHARM/LFS/dinucleotide/TP53_regions.bed
#   BRCA1   /cluster/projects/pughlab/projects/CHARM/LFS/dinucleotide/BRCA1_regions.bed
#   MYC     /cluster/projects/pughlab/projects/CHARM/LFS/dinucleotide/MYC_regions.bed

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/dinucleotide
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
frags=/cluster/projects/pughlab/bin/fragmentomics/dinucleotide

## Path to sites config file
SITES_CONFIG=$basedir/sites.txt
## sites.txt format: SITE_NAME<TAB>/path/to/bed

if [[ ! -f "$SITES_CONFIG" ]]; then
  echo "ERROR: sites.txt not found at $SITES_CONFIG"
  echo "Create it with format: SITE_NAME<TAB>/path/to/bed"
  exit 1
fi

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > /tmp/crams_dinu
cd /tmp

while IFS=$'\t' read -r site bed; do

  [[ -z "$site" || "$site" == \#* ]] && continue  # skip empty lines and comments

  outdir=$basedir/output/$site
  shdir=$basedir/sh_scripts/$site
  mkdir -p $shdir
  mkdir -p $outdir

  for cram in $(cat /tmp/crams_dinu); do

  echo -e "#!/bin/bash\n
module load samtools
module load bedtools
module load R/4.0.0\n" > $shdir/${cram}_${site}.sh

  ### Extract site regions, filter adapter-reached 167bp reads, downsample 300k
  echo -e "samtools view -h -T $REF -F 2308 -q 30 -L $bed $INPUTDIR/${cram}.cram | \
awk 'substr(\$0,1,1)==\"@\" || (\$0 ~ /tm:Z:[^\t]*Z/ && \$0 ~ /a3:i:167\t/)' | \
samtools view -b -T $REF | \
samtools view -h | \
awk 'substr(\$0,1,1)==\"@\" {print; next} {count++; if (count<=300000) print}' | \
samtools view -b > $outdir/${cram}_${site}_167.bam
samtools index $outdir/${cram}_${site}_167.bam\n" >> $shdir/${cram}_${site}.sh

  ### Convert to single-end BED
  echo -e "bedtools bamtobed \
-i $outdir/${cram}_${site}_167.bam > $outdir/${cram}_${site}_raw.bed\n" >> $shdir/${cram}_${site}.sh

  ### Format BED: 50bp padding, autosome filter
  echo -e "Rscript $frags/dinucleotide_format_bed.R \
--id ${cram}_${site} \
--bed $outdir/${cram}_${site}_raw.bed \
--outdir $outdir\n" >> $shdir/${cram}_${site}.sh

  ### Get FASTA sequences
  echo -e "bedtools getfasta \
-bedOut \
-fi $REF \
-bed $outdir/${cram}_${site}.bed > $outdir/${cram}_${site}_fasta.bed\n" >> $shdir/${cram}_${site}.sh

  ### Convert FASTA to dinucleotide context frequencies
  echo -e "Rscript $frags/dinucleotide_get_contexts.R \
--id ${cram}_${site} \
--fasta $outdir/${cram}_${site}_fasta.bed \
--outdir $outdir\n" >> $shdir/${cram}_${site}.sh

  ### Cleanup
  echo -e "if [[ -f \"$outdir/${cram}_${site}_contexts.txt\" ]]
then
  echo \"Output completed successfully: $site - $cram\"
  rm $outdir/${cram}_${site}*.bam*
  rm $outdir/${cram}_${site}*.bed*
else
  echo \"Errors in run: $site - $cram\"
fi" >> $shdir/${cram}_${site}.sh

  done

  cd $shdir
  ls ${site}*.sh 2>/dev/null > files || ls *.sh > files
  for file in $(cat files); do
    sbatch -c 1 -t 10:00:00 -p all --mem 24G $file
  done
  cd /tmp

done < "$SITES_CONFIG"

echo "All sites submitted."
