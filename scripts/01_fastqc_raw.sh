#!/bin/bash
#SBATCH --job-name=01_fastqc_raw
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/01_fastqc_raw_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/01_fastqc_raw_%j.err

set -euo pipefail

eval "$(conda shell.bash hook)"
source activate snps

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
cd ${BASE_DIR}

echo "FastQC on raw data"
# -t : number of threads to use
# -o : output directory
fastqc \
    -t 12 \
    -o results/01_qc_raw \
    raw_data/*.fastq.gz

echo "MultiQC on FastQC results"
# --force : overwrite
# -n : name of the output 
# --title : title of the output report
multiqc results/01_qc_raw \
  -o results/01_qc_raw \
  -n multiqc_raw_report.html \
  --title "Raw reads QC (PRJNA815365)" \
  --force

echo "Summary"
if [ -f results/01_qc_raw/multiqc_raw_report_data/multiqc_general_stats.txt ]; then
    column -t -s $'\t' results/01_qc_raw/multiqc_raw_report_data/multiqc_general_stats.txt
fi

echo "Completed: $(date)"
