pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp() #takes about 3.5 min

library(tidyverse)
library(plotly)
library(GenomicRanges)

#######
FSTthresh  <- 0.01
CADDthresh <- 0.10 
#######
setwd("/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/CADD_scores_Whole_genome/")
CADD_ALL_snps<-read.table("CADD_scores_filteredGenoMaf_wholeGenome.txt",header=T)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")
GWASwhole<-read.table("GWAS_Pval_wholeGenome.txt", header=T)
GWASwhole$MERGE<-paste0(GWASwhole$CHROM, "_", GWASwhole$POS)

FStwhole<-read.table("Fst_results_39boar_MAF.updated.fst", header=T)
FStwhole$MERGE<-paste0(FStwhole$CHR, "_", FStwhole$POS)
FStwhole<-FStwhole[,-c(1,2,3,4)]
colnames(FStwhole)<-c("FST","MERGE")
FStwhole<-within(FStwhole,FST[FST<0]<-0)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/CADD_scores_0_05_20k")

CADDwhole<-read.table("CADD_scored_0_05_20k_wholeGenome.txt", header=T)
colnames(CADDwhole)<-c("CHROM","POS","REF","ALT","pCADD")
CADDwhole$MERGE<-paste0(CADDwhole$CHROM, "_", CADDwhole$POS)

##combined
GWASwhole$logP <- -log10(GWASwhole$P)

combined <- merge(CADDwhole, GWASwhole[, c("MERGE", "logP")], by = "MERGE")
combined <- merge(combined, FStwhole, by = "MERGE")
combined<-combined[!is.na(combined$pCADD),]
combined<-combined[!is.na(combined$logP),]
combined<-combined[!is.na(combined$FST),]

cor(combined$pCADD,combined$logP)
cor(combined$pCADD,combined$FST) 
cor(combined$logP,combined$FST) 
#[1] -0.06346301
#[1] -0.08346499
#[1] 0.7822707

mean(combined$logP)
mean(combined$FST) 
mean(combined$pCADD) 
#[1] 0.7616607
#[1] 0.04546587
#[1] 4.264992

ggplot(combined, aes(pCADD, logP))+geom_point()
ggplot(combined, aes(FST, pCADD))+geom_point()
ggplot(combined, aes(FST, logP))+geom_point()

quantile(CADD_ALL_snps$pCADD,probs = seq(0, 1, 0.05))
quantile(FStwhole$FST,probs = seq(0, 1, 0.005))


#for loop to get GWAS, CADD, FST per gene
FSTthreshold<- FStwhole %>% select(FST) %>% top_frac(FSTthresh) %>% min()
FStwhole %>% select(FST) %>% top_frac(FSTthresh) %>% nrow()
CADDthreshold<-CADD_ALL_snps %>% select(pCADD) %>% top_frac(CADDthresh) %>% min()
impactSNPsTot<-data.frame("MERGE"=0, "CHROM"=0, "POS"=0, "REF"=0,
                          "ALT"=0,"pCADD"=0,"logP"=0, "FST"=0, "PeakSNPindex"=0)

Peaks<-read.table("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Genes/GWAS_Peaks_0_05_20k.BED")
range<-1:nrow(Peaks)
for(i in range){
  CHR <- Peaks[i,1]
  START<- Peaks[i,2]
  END <- Peaks[i,3]
  peakCur <- subset(combined, CHROM==CHR & 
                      POS >= START & POS <= END)

  impactSNPsCur <- subset(peakCur,FST>=FSTthreshold & pCADD >= CADDthreshold) 
  if(nrow(impactSNPsCur)==0){} else{
  impactSNPsCur$PeakSNPindex<-Peaks[i,4]
  impactSNPsTot <- rbind(impactSNPsTot, impactSNPsCur)}
}

impactSNPsTot<-impactSNPsTot[-1,]
IntentionalError()

setwd("./FST_vs_pCADD/GWAS_peaks_approach/")
write.table(impactSNPsTot,"Impactful_SNPs_CADD_10perc.txt",col.names = T,row.names = F,quote = F)

IntentionalError()


