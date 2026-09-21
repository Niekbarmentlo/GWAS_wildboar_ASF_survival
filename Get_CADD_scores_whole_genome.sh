#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=Get_CADD_Whole_genome
#-----------------------------Required resources-----------------------
#SBATCH --time=200:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100000
#-----------------------------Environment, Operations and Job steps----

Indir=/Latvia_GWAS/CADD/
Outdir=/Latvia_GWAS/CADD/Whole_Genome/Scores
VCFinput=Whole_Genome/GWAS_40Latvia_SNPs_autosomal_filteredGenoMaf

conda activate VCFing

cd ${Indir}

for i in {1..18}; do python pCADD_annotate_SNP.py -i ${VCFinput}_chr${i}.vcf -c 1,2,4,5 -p ${i}_pCADD-PHRED-scores.tsv.gz > ${Outdir}/CADD_scores_filteredGenoMaf_chr${i} ; done
