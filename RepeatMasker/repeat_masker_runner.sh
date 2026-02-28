#!/bin/bash
# repeat_masker.sh - Ultima CRAM single-end adaptation
# Adapted from pughlab/fragmentomics repeat_masker/runner/repeat_masker.sh
#
# PURPOSE:
#   Collect insert size metrics genome-wide AND within repeat masker site BED
#   regions, using Picard CollectInsertSizeMetrics.
#
# ORIGINAL PIPELINE (paired-end BAM):
#   1. Picard CollectInsertSizeMetrics on full BAM → genome-wide insert sizes
#   2. For each site BED: samtools view -bh -L site.bed BAM → site BAM
#                         Picard CollectInsertSizeMetrics on site BAM
#   3. Remove site BAMs
#
# CRAM / SINGLE-END CHANGES:
#   - Input is .cram (not .bam); samtools view uses -T $REF for CRAM decoding
#   - Picard CollectInsertSizeMetrics CANNOT be used for single-end reads:
#       it requires paired-end reads to compute insert sizes (TLEN field).
#       For single-end Ultima reads TLEN=0, so Picard would produce an
#       empty or meaningless histogram.
#   - REPLACEMENT: samtools view piped through a3_insert_size_metrics.py
#       which collects the a3:i: tag (true fragment length for adapter-reached
#       reads) and produces equivalent output to Picard's insert size metrics
#       text file (mean, median, stdev, histogram of fragment lengths).
#   - tm:Z filter applied to keep only adapter-reached reads (a3 is meaningful
#       only for these reads).
#   - Filter flags: -F 2308 (remove unmapped, secondary, supplementary)
#                   -q 30 (MAPQ >= 30)
#   - No intermediate BAM written — CRAM is streamed directly to the Python
#       metrics script via pipe.
#   - The output text file format mirrors Picard's CollectInsertSizeMetrics
#       so downstream R/plotting scripts expecting that format still work.
#
# ⚠️  NOTE on Picard PDF histogram output:
#   The original produced a .pdf histogram via Picard. Our Python script
#   produces a tab-delimited histogram table instead (${name}.rmsite.hist.txt).
#   If you need a PDF plot, a simple R/ggplot wrapper can read this table.

INPUTDIR=/cluster/projects/pughlab/myeloma/external_data/ultimagen-oicr/Crams
basedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/repeat_masker
REF=/cluster/tools/data/genomes/human/GRCh38/iGenomes/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta

sitedir=/cluster/projects/pughlab/projects/myeloma/ultima/fragmentomics/repeat_masker/sites
scripts=$basedir/scripts
shdir=$basedir/sh_scripts
outdir=$basedir/output

mkdir -p $shdir
mkdir -p $outdir

# List site BED files and CRAM samples
cd $sitedir
ls *.bed | sed 's/\.bed$//' > $shdir/sites

cd $INPUTDIR
ls *.cram | grep -v ".crai" | sed 's/\.cram$//' > $shdir/crams

cd $shdir

for cram in $(cat crams); do

    name=$(echo $cram | sed 's/WG\./WG/')

    mkdir -p $outdir/$name

    echo -e "#!/bin/bash
module load samtools
module load python/3.9" > $shdir/${name}.sh

    # ── Step 1: Genome-wide fragment length metrics (replaces Picard genome-wide) ──
    # Stream full CRAM through tm:Z filter → a3_insert_size_metrics.py
    echo -e "samtools view -h -T $REF -F 2308 -q 30 $INPUTDIR/${cram}.cram | \
  awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
  samtools view -b -T $REF | \
  python $scripts/a3_insert_size_metrics.py \
    --out $outdir/$name/${name}.rmgenome.txt\n" >> $shdir/${name}.sh

    # ── Step 2: Per-site fragment length metrics (replaces Picard per-site) ──
    # For each repeat masker BED site: subset CRAM to site regions → metrics
    for site in $(cat sites); do

    echo -e "# Site: $site
samtools view -h -T $REF -F 2308 -q 30 -L $sitedir/${site}.bed $INPUTDIR/${cram}.cram | \
  awk 'substr(\$0,1,1)==\"@\" || \$0 ~ /tm:Z:[^\t]*Z/' | \
  samtools view -b -T $REF | \
  python $scripts/a3_insert_size_metrics.py \
    --out $outdir/$name/${name}.rm${site}.txt\n" >> $shdir/${name}.sh

    done

    # ── Completion check ──
    echo -e "if [ -f $outdir/$name/${name}.rmgenome.txt ]; then
  echo 'Output completed successfully'
else
  echo 'Errors in run'
fi" >> $shdir/${name}.sh

done

cd $shdir
ls *.sh > files
for file in $(cat files); do
    sbatch -c 1 -t 24:00:00 -p all --mem 16G $file
done
