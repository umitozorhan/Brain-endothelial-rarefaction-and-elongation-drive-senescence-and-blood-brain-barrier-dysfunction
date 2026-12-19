#! /bin/bash

### Submit this Script with: sbatch <script.sh> ###

# Parameters for slurm (don't remove the # in front of #SBATCH!)
#SBATCH --partition=shortterm
#SBATCH --nodes=1
#SBATCH -c 1
#SBATCH --mem=20GB
#SBATCH --job-name="mkref"
#SBATCH --output "slurm-%x-%j.out"

# Move to scratch
cp ./genome.fa $SCRATCH/
cp ./genes.gtf $SCRATCH/
cd $SCRATCH

module load cellranger

cellranger_7.0.0.simg cellranger mkref \
    --genome=refdata-gex-mm10-2020-A_CreErt2_onlyExon-2023\
    --fasta=genome.fa \
    --genes=genes.gtf

# Remove the fasta and gtf files
rm genome.fa
rm genes.gtf
mkdir -p /data/humangen_mouse/refdata/custom_references_cell_ranger/
cp -ar * /data/humangen_mouse/refdata/custom_references_cell_ranger/
