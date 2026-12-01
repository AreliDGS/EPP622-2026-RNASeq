#!/bin/bash
#SBATCH --job-name=03c_samtools_stats
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03c_samtools_stats_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03c_samtools_stats_%j.err

set -euo pipefail

eval "$(conda shell.bash hook)"
source activate snps

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
OUT_DIR="results/03_alignment"
cd ${BASE_DIR}
mkdir -p ${OUT_DIR}/samtools_stats

echo "samtools stats and flagstat on each BAM file"
# -@ : additional threads for BAM decompression
for BAM in ${OUT_DIR}/*.Aligned.sortedByCoord.out.bam; do
  SAMPLE=$(basename ${BAM} .Aligned.sortedByCoord.out.bam)
  echo ${SAMPLE}

  samtools stats -@ 8 ${BAM} > ${OUT_DIR}/samtools_stats/${SAMPLE}.stats.txt
  samtools flagstat -@ 8 ${BAM} > ${OUT_DIR}/samtools_stats/${SAMPLE}.flagstat.txt
done

echo "MultiQC on STAR logs and samtools stats"
multiqc ${OUT_DIR} \
  -o ${OUT_DIR} \
  -n multiqc_alignment_report.html \
  --title "STAR alignment + samtools stats (PRJNA815365)" \
  --force

echo "Completed: $(date)"
