#!/bin/bash --login
#-----------------------------Mail address-----------------------------
#SBATCH --mail-user=
#SBATCH --mail-type=ALL
#-----------------------------Output files-----------------------------
#SBATCH --output=/sbatch_scripts/Output_file/output_%j.txt
#SBATCH --error=/sbatch_scripts/Error_output/error_output_%j.txt
#-----------------------------Other information------------------------
#SBATCH --comment=12
#SBATCH --job-name=download_krakenDB
#-----------------------------Required resources-----------------------
#SBATCH --time=30:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=15
#SBATCH --mem=100000

#-----------------------------Environment, Operations and Job steps----


kraken2=/Software/kraken2/kraken2
kraken2build=/Software/kraken2/kraken2-build
kraken2inspect=/Software/kraken2/kraken2-inspect
k2=/Software/kraken2/k2

ref=/ncbi_dataset/data/GCF_000003025.6/GCF_000003025.6_Sscrofa11.1_genomic.fna
DBNAME=kraken2_pig_human_bacteria_fungal_database

cd /Microbiome

$k2 download-taxonomy --db $DBNAME

$k2 download-library --library bacteria --threads 15 --db $DBNAME
$k2 download-library --library fungi --threads 15 --db $DBNAME
$k2 download-library --library human --threads 15 --db $DBNAME
$k2 add-to-library --file $ref --threads 15 --db $DBNAME

$k2 build --threads 15 --db $DBNAME

$k2 clean --db ${DBNAME}

