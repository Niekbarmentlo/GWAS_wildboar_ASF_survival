pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(clusterProfiler)
library(org.Ss.eg.db)
library(org.Hs.eg.db)
library(GO.db)
library(tidyverse)
library(samplesizeCMH)
library(DescTools)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Genes")

geneNamesNAfiltered <- read.table("Genes_in_peaks.txt",header=F)
geneNamesNAfiltered <- geneNamesNAfiltered$V1

GeneEntrez <- bitr(geneNamesNAfiltered, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
head(GeneEntrez)

GeneEntrez<- GeneEntrez$ENTREZID

# Entrez gene ID
head(GeneEntrez)

gene.df <- bitr(GeneEntrez, fromType = "ENTREZID",
               toType = c("ENSEMBL", "SYMBOL"),
               OrgDb = org.Hs.eg.db)
gene.df <- gene.df[!duplicated(gene.df$ENTREZID),]
egoCC <- enrichGO(gene         = gene.df$ENSEMBL,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = 'ENSEMBL',
                  ont           = "CC",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.01,
                  qvalueCutoff  = 0.05)
egoCC_df <- egoCC@result
sign_cc<-subset(egoCC_df,p.adjust<0.05)
sign_noadj_cc<-subset(egoCC_df,pvalue<0.05)


egoBP <- enrichGO(gene         = gene.df$ENSEMBL,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = 'ENSEMBL',
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.01,
                  qvalueCutoff  = 0.05)
egoBP_df <- egoBP@result
sign_BP<-subset(egoBP_df,p.adjust<0.05)
sign_noadj_BP<-subset(egoBP_df,pvalue<0.05)

egoMF <- enrichGO(gene         = gene.df$ENSEMBL,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = 'ENSEMBL',
                  ont           = "MF",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.01,
                  qvalueCutoff  = 0.05)
egoMF_df <- egoMF@result
sign_MF<-subset(egoMF_df,p.adjust<0.05)
sign_noadj_MF<-subset(egoMF_df,pvalue<0.05)    

