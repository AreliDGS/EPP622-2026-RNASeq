#!/bin/bash
#SBATCH --job-name=03b_star_align
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:59:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03b_star_align_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03b_star_align_%j.err

module load star/2.7.6a

set -euo pipefail

eval "$(conda shell.bash hook)"
source activate snps

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
OUT_DIR="results/03_alignment"
cd ${BASE_DIR}

echo "STAR alignment of the trimmed reads"
# --readFilesCommand zcat : for gzip files
# --outFileNamePrefix: sample name 
# --outSAMtype BAM SortedByCoordinate : write a BAM file
# --outTmpDir: temporary folder 

for R1 in results/02_trimmed/*_1.trimmed.fastq.gz; do
  SAMPLE=$(basename ${R1} _1.trimmed.fastq.gz)
  echo ${SAMPLE}

  STAR \
    --genomeDir ${OUT_DIR}/star_index \
    --readFilesIn results/02_trimmed/${SAMPLE}_1.trimmed.fastq.gz results/02_trimmed/${SAMPLE}_2.trimmed.fastq.gz \
    --runThreadN 16 \
    --readFilesCommand zcat \
    --outFileNamePrefix ${OUT_DIR}/${SAMPLE}. \
    --outSAMtype BAM SortedByCoordinate \
    --outTmpDir ${OUT_DIR}/tmp_${SAMPLE}/

  # Index the sorted BAM file 
  samtools index ${OUT_DIR}/${SAMPLE}.Aligned.sortedByCoord.out.bam
done

echo "Completed: $(date)"
