#!/bin/bash
#SBATCH --job-name=03a_star_index
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=agonza84@utk.edu
#SBATCH --output=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03a_star_index_%j.out
#SBATCH --error=/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq/logs/03a_star_index_%j.err

module load star/2.7.6a

set -euo pipefail

BASE_DIR="/lustre/isaac24/proj/UTK0505/agonza84/EPP622-2026-RNASeq"
cd ${BASE_DIR}
mkdir -p results/03_alignment/star_index

echo "STAR genome index (TAIR10.1 genome + genomic_modified.gff)"
# --sjdbGTFfile : annotation used to add the known splice junctions to the index
# --sjdbGTFtagExonParentTranscript : in a GFF3 file, exons are linked to their transcript by the "Parent" attribute
# --sjdbOverhang 149 : read length - 1 (150 bp reads)
# --genomeSAindexNbases 12 : min(14, log2(genome length)/2 - 1) for the ~120 Mb genome
STAR --runMode genomeGenerate \
  --genomeDir results/03_alignment/star_index \
  --genomeFastaFiles reference/GCA_000001735.2_TAIR10.1_genomic.fna \
  --sjdbGTFfile reference/genomic_modified.gff \
  --runThreadN 16 \
  --genomeSAindexNbases 12 \
  --sjdbGTFtagExonParentTranscript Parent \
  --sjdbGTFtagExonParentGene gene \
  --sjdbGTFtagExonParentGeneName locus_tag \
  --sjdbOverhang 149 \
  --outFileNamePrefix results/03_alignment/star_index/

echo "Completed: $(date)"
