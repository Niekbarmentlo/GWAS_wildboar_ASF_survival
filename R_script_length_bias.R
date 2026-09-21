setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Window_PI")
PIdif_allgenes<-read.table("WholeGenome_PI_differences.BED",header=F)
PIdif_allgenes$lengthgene<-PIdif_allgenes$V3-PIdif_allgenes$V2

setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered/Window_PI")
PIdif_gwaspeaks<-read.table("GWASpeak_genes_PI_differences.BED",header=F)
PIdif_gwaspeaks$Genelength<-PIdif_gwaspeaks$V3-PIdif_gwaspeaks$V2

PIdif_allgenes_condensed <- PIdif_allgenes %>% group_by(V1,V2,V3,V4) %>% 
  summarise(Lengthsgenes = median(lengthgene)) %>% ungroup() 

lengths<-unique(PIdif_gwaspeaks$Genelength)
lengthcdf<-ecdf(PIdif_allgenes_condensed$Lengthsgenes)
lengthcdf(492372)

prob<-0
for(i in 1:length(lengths)){
  probcur<-lengthcdf(lengths[i])
  prob<-c(prob,probcur)
}
prob<-prob[-1]  
sort(prob)

quantile(prob,probs = seq(0, 1, 0.05))
