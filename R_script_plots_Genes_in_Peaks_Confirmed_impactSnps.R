pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(tidyverse)
library(vcfR)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

genes<-read.table("Genes/Genes_of_interest_0_05_20k.txt",header=F)

impactSNPs<-read.table("CADD_scores_0_05_20k/FST_vs_pCADD/GWAS_peaks_approach/Confirmed_SNPs_referenceSNPset/Impactful_SNPs_CADD_10perc_confirmed.txt",header=T)

chrRange <-c(unique(genes$V1))
for(chr in chrRange){#Generate manhattanplots with x=genetic position and y=logPvalue
  setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")
  GWASname <- paste0("GWAS_results_39boar_MAF.Infection_status.glm.firth.chr",chr)
  GWAScur <- read.table(GWASname,header=T)
  genesChr <- subset(genes,V1==chr)
  genesChrRange <- 1:nrow(genesChr)
  for(i in genesChrRange){
    titl <- paste0("GWAS_Chromosome_", chr,"__", genesChr[i,4])
    peakSTART <- genesChr[i,6]
    peakEND <- genesChr[i,7]
    geneSTART <- genesChr[i,2]
    geneEND <- genesChr[i,3]
    
    impactSNPsCur <- subset(impactSNPs, CHROM==chr & POS>=peakSTART & POS<=peakEND)
    GWAScur1<-subset(GWAScur, POS>(peakSTART-500000) & POS<(peakEND+500000))
    
    if(nrow(impactSNPsCur)==0){
      plotcur <- ggplot(GWAScur1, aes(POS, -log10(P))) + geom_point() +labs(title = titl)+
        geom_segment(x=peakSTART,xend=peakSTART,y=0,yend=4,color="red")+
        geom_segment(x=peakEND,xend=peakEND,y=0,yend=4,color="red")+
        geom_segment(x=geneSTART,xend=geneEND,y=4.1,yend=4.1,color="purple",linewidth=1)+
        ylim(0,4)
      setwd("~/Documents/To_backup/GWAS/Publication_figures/Plots_genes_pCADD_confirmed/Without_impact")
      ggsave(paste0(titl,".png"),plotcur)
    } else{
      plotcur <- ggplot(GWAScur1, aes(POS, -log10(P))) + geom_point() +labs(title = titl)+
        geom_segment(x=peakSTART,xend=peakSTART,y=0,yend=4,color="red")+
        geom_segment(x=peakEND,xend=peakEND,y=0,yend=4,color="red")+
        geom_segment(x=geneSTART,xend=geneEND,y=4.1,yend=4.1,color="purple",linewidth=1)+
        ylim(0,4) + geom_point(data = impactSNPsCur, aes(x = POS, y = logP), color = "blue")
      setwd("~/Documents/To_backup/GWAS/Publication_figures/Plots_genes_pCADD_confirmed/With_impact")
      ggsave(paste0(titl,".png"),plotcur)
    }
  }
}

IntentionalError()




#### get Genes with confirmed impactful snps
pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(tidyverse)
library(vcfR)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

genes<-read.table("Genes/Genes_of_interest_0_05_20k.txt",header=F)

impactSNPs<-read.table("CADD_scores_0_05_20k/FST_vs_pCADD/GWAS_peaks_approach/Confirmed_SNPs_referenceSNPset/Impactful_SNPs_CADD_10perc_confirmed.txt",header=T)

chrRange <-c(unique(genes$V1))
noImpactGene<-0
ImpactGene<-data.frame(gene=0,snpCount=0)

for(chr in chrRange){#Generate manhattanplots with x=genetic position and y=logPvalue
  setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")
  genesChr <- subset(genes,V1==chr)
  genesChrRange <- 1:nrow(genesChr)
  for(i in genesChrRange){
    peakSTART <- genesChr[i,6]
    peakEND <- genesChr[i,7]
    geneSTART <- genesChr[i,2]
    geneEND <- genesChr[i,3]
    
    impactSNPsCur <- subset(impactSNPs, CHROM==chr & POS>=geneSTART & POS<=geneEND)
    
    if(nrow(impactSNPsCur)==0){
      noImpactGene<-c(noImpactGene,genesChr[i,4])
    } else{
      impactCur<-data.frame(gene=genesChr[i,4],snpCount=nrow(impactSNPsCur))
      ImpactGene<-rbind(ImpactGene,impactCur)
    }
  }
}

ImpactGene<-ImpactGene[-1,]
sum(ImpactGene$snpCount)
setwd("~/Documents/To_backup/GWAS/Publication_figures/Plots_genes_pCADD_confirmed/With_impact")
write.table(ImpactGene, "Genes_with_confirmed_impact_SNP.txt",quote=F,row.names = F,col.names = T)





#trash
ggplot(GWAScur, aes(y=-log10(P)))+geom_boxplot()
nrow(subset(GWAScur,P<0.05))

impactSNPsCur<-rbind(impactSNPsCur,impactSNPsCur)
impactSNPsCur[1,3]<-58503500
impactSNPsCur[2,3]<-58184240



ggplot(GWAScur1, aes(POS, -log10(P))) + geom_point() +labs(title = titl)+
  geom_segment(x=peakSTART,xend=peakSTART,y=0,yend=4,color="red")+
  geom_segment(x=peakEND,xend=peakEND,y=0,yend=4,color="red")+
  geom_segment(x=geneSTART,xend=geneEND,y=4.1,yend=4.1,color="purple",linewidth=1)+
  ylim(0,4) + geom_point(data = impactSNPsCur, aes(x = POS, y = logP), color = "blue")

ggplot(GWAScur1, aes(POS, -log10(P))) +
  geom_point() +
  labs(title = titl) +
  geom_segment(x = peakSTART, xend = peakSTART, y = 0, yend = 4, color = "red") +
  geom_segment(x = peakEND, xend = peakEND, y = 0, yend = 4, color = "red") +
  geom_segment(x = geneSTART, xend = geneEND, y = 4.1, yend = 4.1,
               color = "purple", linewidth = 1) +
  ylim(0, 4) +
  geom_point(data = impactSNPsCur, aes(x = POS, y = logP), color = "blue")
