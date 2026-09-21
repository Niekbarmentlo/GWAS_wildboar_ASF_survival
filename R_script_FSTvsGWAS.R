pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()
library(tidyverse)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

chrRange <-c(1:18)
for(chr in chrRange){#Generate manhattanplots with x=genetic position and y=logPvalue
  GWASname <- paste0("GWAS_results_39boar_MAF.Infection_status.glm.firth.chr",chr)
  GWAScur <- read.table(GWASname,header=T)
  GWAScur$logP <- -log10(GWAScur$P)
  
  FSTname <- paste0("Fst_results_39boar_MAF.updated.fst.chr",chr)
  FSTcur <- read.table(FSTname,header=T)
  FSTcur<-FSTcur[,-c(2,4)]
  colnames(FSTcur)<-c("CHROM","POS","FST")
  
  combined <- merge(FSTcur, GWAScur[, c("POS", "logP")], by = "POS")
  combined <- within(combined,FST[FST<0]<-0)
  combined$FST<- combined$FST*-10
  
  titl <- paste0("GWAS_FST_Chromosome_", chr)
  plotcur <- ggplot(combined, aes(x = POS)) +
    geom_point(aes(y = FST)) +
    geom_point(aes(y = logP)) +  # scale logP to match FST range
    labs(x = "Genetic Position", color = "Chromosome")+
    geom_segment(x=0,xend=280000000,y=0,yend=0,color="Red")+
    labs(y = "FST / GWAS (-log10(p))",title = titl) + theme(legend.position="none")+
    xlim(0,280000000)+ylim(-5,5)
  
  ggsave(paste0(titl,".png"),plotcur)
}

IntentionalError()

#######################

pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()
library(tidyverse)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

chrRange <-c(1:18)

for(chr in chrRange){#Generate manhattanplots with x=genetic position and y=logPvalue
  GWASname <- paste0("GWAS_results_39boar_MAF.Infection_status.glm.firth.chr",chr)
  GWAScur <- read.table(GWASname,header=T)
  GWAScur$logP <- -log10(GWAScur$P)
  
  FSTname <- paste0("Fst_results_39boar_MAF.updated.fst.chr",chr)
  FSTcur <- read.table(FSTname,header=T)
  FSTcur<-FSTcur[,-c(2,4)]
  colnames(FSTcur)<-c("CHROM","POS","FST")
  
  combined <- merge(FSTcur, GWAScur[, c("POS", "logP")], by = "POS")
  combined <- within(combined,FST[FST<0]<-0)
  combined$FST<- combined$FST
  
  titl <- paste0("FST_VS_GWAS_Chromosome_", chr)
  plotcur <- ggplot(combined, aes(x = FST, y = logP)) +
    geom_point()+
    labs(x = "FST")+
    labs(y = "logP",title = titl) + theme(legend.position="none")+
    xlim(0,0.5)+ylim(0,5)
  
  ggsave(paste0(titl,".png"),plotcur,width=6,height=6,units="in")
}
IntentionalError()


##GWAS
GWASwhole<-read.table("GWAS_Pval_wholeGenome.txt", header=T)
GWASwhole$ORDER<-1:nrow(GWASwhole)
val<-c("grey36",rep(c("Grey","grey36"),4),"Grey",rep(c("Grey","grey36"),4))
PlotWholegenomeGWAS<-ggplot(GWASwhole, aes(ORDER, -log10(P), color=as.character(CHROM))) + geom_point()+
  scale_color_manual(values=val)
ggsave("GWAS_wholegenome.png",PlotWholegenomeGWAS,,width = 9, height = 5, units = "in",dpi=500)
