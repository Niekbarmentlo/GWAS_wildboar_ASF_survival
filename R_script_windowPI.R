pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(tidyverse)
library(ggpubr)

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Window_PI")

ALL_PI<-read.table("WindowPI_maf_GenoMaf.windowed.pi",header=T)
PCR_PI<-read.table("WindowPI_PCR_maf_GenoMaf.windowed.pi",header=T)
SERO_PI<-read.table("WindowPI_SERO_maf_GenoMaf.windowed.pi",header=T)

mergedPI<-merge(PCR_PI,SERO_PI,by=c("CHROM","BIN_START","BIN_END"))
colnames(mergedPI)<-c("CHROM","START","END","NvariantsPCR","PIpcr","NvariantsSERO","PIsero")
mergedPI$difPI<-log2(mergedPI$PIpcr/mergedPI$PIsero)
quantile(mergedPI$difPI)
hist(mergedPI$difPI)
median(mergedPI$PIsero)
median(mergedPI$PIpcr)

a<-ks.test(mergedPI$PIpcr,
           mergedPI$PIsero)
a

median(mergedPI$PIpcr)
median(mergedPI$PIsero)

mergedPI2<-data.frame(Population=c(rep("sero",nrow(mergedPI)),
                                   rep("pcr",nrow(mergedPI))),
                      PI=c(mergedPI$PIsero,mergedPI$PIpcr)
                      )
ggplot(mergedPI2, aes(x=PI,color=Population))+geom_density()+xlim(0,0.003)+
  theme_classic(base_size = 14)+theme(axis.text.x = element_text(colour = "black"),
                                      axis.text.y = element_text(colour = "black"))+
  labs(title="PCR vs SERO window PI")+ theme(plot.title = element_text(size=12))

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Genes")
write.table(mergedPI,"PI_values_PCRvsSero.BED",quote=F,row.names = F,col.names = T,sep="\t")


#PIratio comparison
setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Window_PI")
PIdif_allgenes<-read.table("WholeGenome_PI_differences.BED",header=F)
PIdif_allgenes$V12<-PIdif_allgenes$V9/PIdif_allgenes$V11
PIdif_gwaspeaks<-read.table("GWASpeak_genes_PI_differences.BED",header=F)
PIdif_gwaspeaks$V16<-PIdif_gwaspeaks$V13/PIdif_gwaspeaks$V15

PIautoCDF<-ecdf(PIdif_allgenes$V12)
plot(PIautoCDF,xlim=c(0,4))

range<-1:nrow(PIdif_gwaspeaks)
probPIratioTot<-data.frame("Genename"=0,"WindowPI_start"=0,"WindowPI_end"=0,"Prob"=0,
                                "PIratio"=0,"seroPI"=0,"pcrPI"=0)

for(i in range){
  prob<-PIautoCDF(PIdif_gwaspeaks[i,16])
  curProb<-data.frame("Genename"=PIdif_gwaspeaks[i,4],
                      "WindowPI_start"=PIdif_gwaspeaks[i,10],
                      "WindowPI_end"=PIdif_gwaspeaks[i,11],
                      "Prob"=prob,
                      "PIratio"=PIdif_gwaspeaks[i,16],
                      "seroPI"=PIdif_gwaspeaks[i,15],
                      "pcrPI"=PIdif_gwaspeaks[i,13])
  probPIratioTot<-rbind(probPIratioTot,curProb)
} 
probPIratioTot<-probPIratioTot[-1,]

probPIratioTot$P<-probPIratioTot$Prob
probPIratioTot1<-subset(probPIratioTot,Prob<0.5)
probPIratioTot2<-subset(probPIratioTot,Prob>=0.5)
probPIratioTot2$P<-1-probPIratioTot2$P
probPIratioTot<-rbind(probPIratioTot1,probPIratioTot2)

nrow(subset(probPIratioTot,P<=0.025))

#Significant genes all windows
significant_genes<-unique(subset(probPIratioTot,P<=0.025)$Genename)
subset(probPIratioTot,Prob>0.5 & P<=0.025)
subset(probPIratioTot,Prob<=0.5 & P<=0.025)

significant_genes

ks.test(PIdif_allgenes$V9,
        PIdif_allgenes$V11)

#Sigfificant genes condensed windows
PIdif_allgenes_condensed <- probPIratioTot
PIdif_allgenes_condensed$P <- PIdif_allgenes_condensed$P*2
PIdif_allgenes_condensed <- PIdif_allgenes_condensed %>% 
  group_by(Genename) %>% 
  summarise(Window_start = min(WindowPI_start),
            Window_end = max(WindowPI_end),
            medianP = median(P),
            medianProb = median(Prob),
            medianPIratio = median(PIratio)) %>% ungroup() 
significant_genes_condensed<-unique(subset(PIdif_allgenes_condensed,medianP<=0.05)$Genename)

#Calculate correction
probPIratioTot$Pcor<-probPIratioTot$P*2
probPIratioTot$windownum<-1
for(i in 1:(nrow(probPIratioTot)-1)){
  if(probPIratioTot[i+1,1]==probPIratioTot[i,1]){
    probPIratioTot[i+1,10]<-probPIratioTot[i,10]+1
  } else{}
}

for(i in (nrow(probPIratioTot)):2){
  if(probPIratioTot[i,1]==probPIratioTot[i-1,1]){
    probPIratioTot[i-1,10]<-probPIratioTot[i,10]
  } else{}
}

for(i in 1:(nrow(PIdif_allgenes)-1)){
  if(PIdif_allgenes[i+1,4]==PIdif_allgenes[i,4]){
    PIdif_allgenes[i+1,13]<-PIdif_allgenes[i,13]+1
  } else{}
}
PIdif_correction <- PIdif_allgenes %>% 
  group_by(V4) %>% 
  summarise(windownumber = max(windownum)) %>% ungroup() 
quantile(PIdif_correction$windownumber) #median=2

windowNumGWAS <- probPIratioTot %>% 
  group_by(Genename) %>% 
  summarise(windownumber = max(windownum)) %>% ungroup() 
quantile(windowNumGWAS$windownumber)

probPIratioTot$Pmultcor<-probPIratioTot$Pcor * (sqrt(probPIratioTot$windownum))

unique(subset(probPIratioTot,Pmultcor<=0.05)$Genename)
significant_genes_Pmultcor<-unique(subset(probPIratioTot,Pmultcor<=(0.05*sqrt(2)))$Genename)
significant_genes_Pmultcor


#Plot comparison SERO vs PCR
PIdif_allgenes2<-data.frame(Population=c(rep("sero",nrow(PIdif_allgenes)),
                                   rep("pcr",nrow(PIdif_allgenes))),
                      PI=c(PIdif_allgenes$V11,PIdif_allgenes$V9)
)

ggplot(PIdif_allgenes2, aes(x=PI,color=Population))+geom_density()+xlim(0,0.004)+
  theme_classic(base_size = 14)+theme(axis.text.x = element_text(colour = "black"),
                                      axis.text.y = element_text(colour = "black"))+
  labs(title="PCR vs SERO window PI")+ theme(plot.title = element_text(size=12))

ggplot(PIdif_allgenes2, aes(y=PI,color=Population))+geom_boxplot()+ylim(0,0.004)+
  theme_classic(base_size = 14)+theme(axis.text.x = element_text(colour = "black"),
                                      axis.text.y = element_text(colour = "black"))+
  labs(title="PCR vs SERO window PI")+ theme(plot.title = element_text(size=12))


for(i in 1:18){
  curPI<-subset(ALL_PI,CHROM==i)
  titl=paste0("ALL_PI__CHR",i)
  print(ggplot(curPI,aes(BIN_START,PI))+geom_line(size=0.5)+labs(title=titl)+
          xlim(0,2.8e08))
}


for(i in 1:18){
  curPIpcr<-subset(PCR_PI,CHROM==i)
  titlpcr<-paste0("PCR_PI__CHR",i)
  pcrPlot<-ggplot(curPIpcr,aes(BIN_START,PI))+geom_line(size=0.5)+labs(title=titlpcr)+ 
    xlim(0,2.8e08)
  
  curPIsero<-subset(SERO_PI,CHROM==i)
  titlsero<-paste0("SERO_PI__CHR",i)
  seroPlot<-ggplot(curPIsero,aes(BIN_START,PI))+geom_line(size=0.5)+labs(title=titlsero)+
    xlim(0,2.8e08)  
  
  print(ggarrange(pcrPlot,seroPlot,ncol=1,nrow=2))
}
