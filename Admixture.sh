#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=admixture
#-----------------------------Required resources-----------------------
#SBATCH --time=4-200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

bimbedfam="/Latvia_GWAS/Plink/GWAS/Phasing/GWAS_40Latvia_SNPs_autosomal_filteredGenoMaf"

Indir=/Latvia_GWAS/Plink/Admixture/
admixture=/Softwares/Admixture/dist/admixture_linux-1.3.0/admixture
conda activate VCFing

cd ${Indir}

for K in $(seq 1 5);
do
${admixture} --cv ${bimbedfam}.bed $K -j12 | tee log${K}.out
done



