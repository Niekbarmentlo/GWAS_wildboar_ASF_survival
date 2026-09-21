#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=GWAS_plink
#-----------------------------Required resources-----------------------
#SBATCH --time=4-200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

bimbedfam="GWAS_40Latvia_SNPs_autosomal_filteredGenoMaf" 
phenotypeFile="PCA_39boar_phenotype_table.txt" # the phenotype file
covariateFile="PCA_39boar_covariate_table.txt" # the PCA score with 10 PCs, and age and sex

covariateCols=3-7,13
colName="Infection_status"

Indir=/Latvia_GWAS/Plink/GWAS/

conda activate VCFing

cd ${Indir}

plink \
    --bfile ${bimbedfam} \
    --allow-extra-chr \
    --fst \
    --within Within_file.txt \
    --threads ${SLURM_CPUS_PER_TASK} \
    --out Fst_results_39boar_MAF

