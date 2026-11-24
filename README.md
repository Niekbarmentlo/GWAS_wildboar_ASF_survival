# GWAS wildboar ASF survival
This Github contains code to perform the analyses in Barmentlo et al., 2027 (doi:XX).

The entire pipeline uses a VCF to:
- assess population structure
- perform a GWAS
- identify GWAS peaks algorithmically
- identify SNPs with higher genetic differentiation and pCADD score
- identify genes of interest

The bulk of the analyses were performed using BASH scripts including SLURM scripts for High-performance computing. These scripts are identifiable by the '.sh' extension. The output of these main analyses were assessed using R, and bedtools. Sharing all bedtools code would make this repository incomphrensible and overwhelming, so I opted for including a general script showcasing the general logic behind the commands used (i.e. BED_code.txt). In addition, I can highly recommend this sandbox: https://sandbox.bio/tutorials/bedtools-intro/. Similarly, all PLINK code used for filtering is not included. Admittedly, this repository could have been documented more completely; please feel free to reach out to me (niekbarmentlo@gmail.com) when something is unclear.

### Description scripts
#### sbatch scripts
Script | Description 
:--- | :--- 
GWAS_plink_maf.sh | _Perform the main GWAS_
Fst_plink_maf.sh | _Calculate FST per site_
WindowPI_wholeGenome.sh | _Get Theta values for all sites_
VCF_SNPdensTEST.sh | _Get SNP density per window_  
VCF_depthTEST.sh | _Get depth per variant_  
Get_CADD_scores_whole_genome.sh | _Get CADD scores for variants_  
Kraken_make_database.sh | _Generate Library for kraken2_  
Kraken_classify.sh | _Use kraken2 to identify reads assigned as Sus scrofa_  
<br>

#### R scripts
Script | Description 
:--- | :--- 
R_script_get_GWAS_Peaks_SNP_cloud_Method.R | _Get GWAS peaks_
R_script_FSTvsGWAS.R | _Compare GWAS vs FST_
R_script_Modeling_FSTvsGWAS.R | _Get correlation between GWAS and FST_
R_script_FST_pCADD_GWASPEAKs_outliers.R | _Identify SNPs with high differentation and pCADD_
R_script_Get_BED_files_genes.R | _This script generates BED files based on the GWAS peaks and an autosomal gene list_
R_script_GO_TERM.R | _Perform GO term analyses_
R_script_length_bias.R | _Assess length bias_
R_script_windowPI.R | _Assess nucleotide diversity GWAS candidate genes_
R_script_plots_Genes_in_Peaks_Confirmed_impactSnps.R | _Plot Genes in GWAS peaks with SNPs present in the Ensembl reference_
<br>
