pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp() 

library(tidyverse)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

GWASwhole<-read.table("GWAS_Pval_wholeGenome.txt", header=T)
GWASwhole$ORDER<-1:nrow(GWASwhole)

FStwhole<-read.table("Fst_results_39boar_MAF.updated.fst", header=T)
FStwhole$ORDER<-1:nrow(FStwhole)
FStwhole<-FStwhole[,-c(2,4)]
colnames(FStwhole)<-c("CHROM","POS","FST","ORDER")

##combined
GWASwhole$logP <- -log10(GWASwhole$P)

combined <- merge(FStwhole, GWASwhole[, c("ORDER", "logP")], by = "ORDER")
combined1 <- combined

combined <- within(combined,FST[FST<0]<-0)

combined<-combined[!is.na(combined$FST),]
combined<-combined[!is.na(combined$logP),]
combined1<-combined1[!is.na(combined1$FST),]
combined1<-combined1[!is.na(combined1$logP),]

cor(combined$FST,combined$logP) #0.676505
cor(combined1$FST,combined1$logP) #0.706421

