pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp() #takes about 3.5 min

library(tidyverse)
library(plotly)
library(GenomicRanges)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

GWASwhole<-read.table("GWAS_Pval_wholeGenome.txt", header=T)

peaks<-read.table("Filtered_peaks_0.05_dist20000_SNPs_GWAS_Ranges.txt",header=F)

head(peaks)
GWASinpeaks<-data.frame(CHROM=0,
                        POS=0,
                        P=0)
for(i in (1:nrow(peaks))){
  GWAScur<-subset(GWASwhole,CHROM==peaks[i,1] &
                    POS>=peaks[i,2] &
                    POS<=peaks[i,3])
  GWASinpeaks<-rbind(GWASinpeaks,GWAScur)
}
GWASinpeaks<-GWASinpeaks[-1,]

GWASinpeaks1<-subset(GWASinpeaks,P!="NaN")
GWASwhole1<-subset(GWASwhole,P!="NaN")
median(GWASinpeaks1$P)
sd(GWASinpeaks1$P)
median(GWASwhole1$P)
sd(GWASwhole1$P)

peaks$length<-peaks$V3-peaks$V2
autosomal_length<-2265774640
sum(peaks$length)
sum(peaks$length)/autosomal_length*100
