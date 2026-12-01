#!/bin/bash
#SBATCH --job-name=04_featurecounts
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/04_featurecounts_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/04_featurecounts_%j.err

set -euo pipefail

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
cd ${BASE_DIR}
mkdir -p results/04_counts

eval "$(conda shell.bash hook)"
source activate /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/conda/featurecounts

echo "featureCounts"
# The command runs inside the alignment folder, so the sample names in the count matrix are the BAM file names without a path
# -p: paired-end reads
# -s 2: reversely stranded library  
# -T 12: threads
# -t gene -g ID: count reads overlapping "gene" features and name them by their ID 
# -F GTF -a : annotation file genomic_modified.gff 
cd ${BASE_DIR}/results/03_alignment
featureCounts \
  -p \
  -s 2 \
  -T 12 \
  -t gene \
  -g ID \
  -F GTF \
  -a ../../reference/genomic_modified.gff \
  -o ../04_counts/gene_counts.txt \
  *.Aligned.sortedByCoord.out.bam

cd ${BASE_DIR}
echo "MultiQC on the featureCounts summary"

eval "$(conda shell.bash hook)"
source activate snps
multiqc results/04_counts \
  -o results/04_counts \
  -n multiqc_featurecounts_report.html \
  --title "FeatureCounts assignment (PRJNA815365)" \
  --force

echo "Completed: $(date)"