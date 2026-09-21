#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=denstest
#-----------------------------Required resources-----------------------
#SBATCH --time=200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

conda activate VCFing

cd /Latvia_GWAS/Plink/Depth_test
vcftools --gzvcf VCF_GenoMafFiltered_noWB2.vcf.gz --SNPdensity 10000 --out VCF_GenoMafFiltered_noWB2
