#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=Classify
#-----------------------------Required resources-----------------------
#SBATCH --time=160:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=15
#SBATCH --mem=100000

#-----------------------------Environment, Operations and Job steps----

conda activate VCFing

k2=/Software/kraken2/k2
DBNAME=/Microbiome/kraken2_pig_human_bacteria_fungal_database
outdir=/Microbiome/Contaminations_LatviaGWAS/Reports/

cd /Microbiome/Contaminations_LatviaGWAS

cat Bamlist_40Individuals.txt | while read line 
do
samtools view -b -F 4 --min-MQ 20 -L NCBIchrcodes_GWAS_Peaks_0_05_20k.BED $line | samtools collate -@ 15 -O -u -T ${line}_prefix - | samtools fastq -1 paired1.fq -2 paired2.fq -0 /dev/null -s /dev/null -n
krakenOut="${line##*/}"
$k2 classify --minimum-base-quality 10 --use-names --threads 15 --report ${outdir}${krakenOut}.mapq.report --db $DBNAME --output ${outdir}${krakenOut}.mapq.kraken --paired paired1.fq paired2.fq     
done
