pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(tidyverse)
setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

### This script generates BED files based on the GWAS peaks and an autosomal gene list

genes<-read.table("Autosomal_Gene_list_Sus_scrofa_11.1.113.txt",header=T,sep="\t")
genes$gene_length<-genes$END-genes$START
genes$Ensmbl_GeneName<- paste0(genes$Ensmbl_ID,"_",genes$GENE_ID)
genesBED <- select(genes, CHR, START, END, Ensmbl_GeneName)

Ranges<-read.table("Filtered_peaks_0.05_dist20000_SNPs_GWAS.txt",header=T)
Ranges$SNP_index<-0
Ranges1<-Ranges[1,]

chromosomes<-1:18
for(chr in chromosomes){
  RangesSub <- subset(Ranges,CHR==chr)
  ran <- 1:nrow(RangesSub)
    for(i in ran){
      POS<-RangesSub[i,4]
      RangesSub[i,7] <- paste0("Chr_", chr,"_",POS, "__SNP_index_",i)
    }
  Ranges1<-rbind(Ranges1,RangesSub)
}
Ranges1<-Ranges1[-1,]
Ranges1<-na.omit(Ranges1)
RangesBED<- select(Ranges1,CHR,START,END,SNP_index)

setwd("/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Genes")

write.table(RangesBED,"GWAS_Peaks_0_05_20k.BED",quote=F,row.names = F,col.names = F,sep='\t')
write.table(genesBED,"Genes_113.BED",quote=F,row.names = F,col.names = F,sep='\t')
