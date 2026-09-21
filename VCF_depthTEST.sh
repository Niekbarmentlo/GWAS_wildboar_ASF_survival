#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=depthtest
#-----------------------------Required resources-----------------------
#SBATCH --time=200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

conda activate VCFing

cd /Latvia_GWAS/Plink/Depth_test
vcftools --remove-indv WB2 --gzvcf VCF_GenoMafFiltered.vcf.gz --recode --recode-INFO-all --stdout | bgzip -c > VCF_GenoMafFiltered_noWB2.vcf.gz
vcftools --gzvcf VCF_GenoMafFiltered_noWB2.vcf.gz --site-depth --out VCF_GenoMafFiltered_noWB2
