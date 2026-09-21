#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=windowPI
#-----------------------------Required resources-----------------------
#SBATCH --time=200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

indir=/Latvia_GWAS/Plink/WindowPI/
VCF=GWAS_40Latvia_SNPs_autosomal_filteredGenoMaf.vcf
PCR=Keep_PCR.txt
SERO=Keep_SERO.txt

conda activate VCFing

cd ${indir}

vcftools --vcf ${VCF} --window-pi 10000 --out WindowPI_maf_GenoMaf
vcftools --vcf ${VCF} --keep Keep_PCR.txt --window-pi 10000 --out WindowPI_PCR_maf_GenoMaf
vcftools --vcf ${VCF} --keep Keep_SERO.txt --window-pi 10000 --out WindowPI_SERO_maf_GenoMaf

