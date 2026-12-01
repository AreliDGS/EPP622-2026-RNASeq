#!/bin/bash
#SBATCH --job-name=02_fastp_trim
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/02_fastp_trim_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/02_fastp_trim_%j.err

set -euo pipefail

eval "$(conda shell.bash hook)"
source activate snps

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
OUT_DIR="results/02_trimmed"
cd ${BASE_DIR}
mkdir -p ${OUT_DIR}/fastqc_trimmed

echo "fastp trimming"
# --detect_adapter_for_pe : detect the adapter sequence from the overlap of each read pair
for R1 in raw_data/*_1.fastq.gz; do
  SAMPLE=$(basename ${R1} _1.fastq.gz)
  echo ${SAMPLE}

  fastp \
    --in1 raw_data/${SAMPLE}_1.fastq.gz \
    --out1 ${OUT_DIR}/${SAMPLE}_1.trimmed.fastq.gz \
    --in2 raw_data/${SAMPLE}_2.fastq.gz \
    --out2 ${OUT_DIR}/${SAMPLE}_2.trimmed.fastq.gz \
    --detect_adapter_for_pe \
    --thread 12 \
    --json ${OUT_DIR}/${SAMPLE}.fastp.json \
    --html ${OUT_DIR}/${SAMPLE}.fastp.html
done

echo "FastQC on trimmed reads"
fastqc -t 12 -o ${OUT_DIR}/fastqc_trimmed ${OUT_DIR}/*.trimmed.fastq.gz

echo "MultiQC on trimmed reads (fastp + FastQC)"
multiqc ${OUT_DIR} \
  -o ${OUT_DIR} \
  -n multiqc_trimmed_report.html \
  --title "Trimmed reads QC (PRJNA815365)" \
  --force

echo "MultiQC on raw and trimmed reads in one report"
# -d -dd 1 : add the folder name to each sample name, so raw and trimmed files are shown side by side
multiqc results/01_qc_raw/*_fastqc.zip ${OUT_DIR}/*.fastp.json ${OUT_DIR}/fastqc_trimmed \
  -d -dd 1 \
  -o ${OUT_DIR} \
  -n multiqc_raw_and_trimmed_report.html \
  --title "EPP622 RNA-Seq - Raw vs trimmed reads (PRJNA815365)" \
  --force

echo "Completed: $(date)"
