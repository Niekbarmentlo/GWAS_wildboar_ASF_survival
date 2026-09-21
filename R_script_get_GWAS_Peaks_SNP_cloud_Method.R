pacman::p_unload("Personalfunctions",negate = T, character.only = TRUE) #Unload all Packages
rm(list=ls())
starttime<-timestamp()

library(tidyverse)
setwd("~/Documents/69_sequences_Latvia/GWAS/GWAS_mafFiltered")

######################
SNPdistTreshold<-20000
PvalThreshold<-0.05
######################


GWASsignificant<-data.frame("CHROM"=0,"POS"=0,"ID"=0,"REF"=0,"ALT"=0,
                            "PROVISIONAL_REF."=0,"A1"=0,"OMITTED"=0,"A1_FREQ"=0,"TEST"=0,
                            "OBS_CT"=0,"OR"=0,"LOG.OR._SE"=0,"Z_STAT"=0,"P"=0,
                            "ERRCODE"=0)
chrRange <-c(1:18)
for(chr in chrRange){#Generate manhattanplots with x=genetic position and y=logPvalue
  GWASname <- paste0("GWAS_results_39boar_MAF.Infection_status.glm.firth.chr",chr)
  GWAScur <- read.table(GWASname,header=T)
  titl <- paste0("GWAS_Chromosome_", chr)
  GWAScur1<-subset(GWAScur, P<0.001)
  GWASsignificant<-rbind(GWASsignificant,GWAScur1)
  #plotcur<-ggplot(GWAScur, aes(POS, -log10(P))) + geom_point() +labs(title = titl)+xlim(0,280000000)
  #ggsave(paste0(titl,".png"),plotcur)
}

GWASsignificant<-GWASsignificant[-1,] #all SNPS above log10P 3
GWASsignificant<-GWASsignificant[!is.na(GWASsignificant$P),]

Peaks<-data.frame("CHR"=0, "START"=0, "END"=0,
                  "SNPpos"=0,"PVAL_focalSNP"=0)



chrRange <-c(unique(GWASsignificant$CHROM))
BADsnp<-0
for(chr in chrRange){
  GWASname <- paste0("GWAS_results_39boar_MAF.Infection_status.glm.firth.chr",chr)
  GWAScur <- read.table(GWASname,header=T)
  GWAScur <- subset(GWAScur,P<PvalThreshold)
  GWASsignificant_subset<-subset(GWASsignificant,CHROM==chr)
  snpRange<-1:nrow(GWASsignificant_subset) #All P<0.001 snps from chrom 'chr'
  for(i in snpRange){
    SNPupdateTest<-c("TRUE","TRUE")
    GWAScurSubset<-GWAScur
    GWAScurSubset<-na.omit(GWAScurSubset)
    GWAScurSubset$distance<-0
    peakRange <- 1:(nrow(GWAScurSubset)-1)
    for(d in peakRange){#set distance till the next snp 
      if(GWAScurSubset[d+1,1]==GWAScurSubset[d,1]){
        dist<-GWAScurSubset[d+1,2]-GWAScurSubset[d,2]
        GWAScurSubset[d,17]<-dist
      } else{}
    }
    
    #Intermezzo: GWAScurSubset currently entails all SNPs from a chrom with pval<0.05. Additionally
    #column 17 (i.e. $distance) is updated to include the distance to the next snp, except for the last
    #snp
    
    Index_SNP<-which(GWAScurSubset$POS == GWASsignificant_subset[i,2]) #index of focal SNP in GWAScurSubset
    repeat{
      if(GWAScurSubset[Index_SNP,17]==0){break} else{} #check if another snp is in peak using Dist=0
      if(GWAScurSubset[Index_SNP,17]>=SNPdistTreshold){
        break} else {Index_SNP <- Index_SNP+1} #update Index_snp one sided, if the SNP distance threshold
      #is not met, the repeating loop breaks
    }
    if(Index_SNP == which(GWAScurSubset$POS == GWASsignificant_subset[i,2])){ #check if Index_snp updated
      if(GWAScurSubset[Index_SNP,17]==0){} else{
        #If the Index_snp did not update, manually do so. afterwards all SNPs after Index_snp are removed
        SNPupdateTest[1]<-"FALSE"
        Index_SNP <- Index_SNP+1
        GWAScurSubset <- GWAScurSubset[-c(Index_SNP:nrow(GWAScurSubset)),]}
    } else {
      Index_SNP <- Index_SNP+1
      GWAScurSubset <- GWAScurSubset[-c(Index_SNP:nrow(GWAScurSubset)),]
    }
    
    #redo loop, but now the otherside
    Index_SNP<-which(GWAScurSubset$POS == GWASsignificant_subset[i,2])
    repeat{
      Index_SNP <- Index_SNP-1
      if(Index_SNP==0){break} else {} #If index is 0, loops break
      if(GWAScurSubset[Index_SNP,17]>=SNPdistTreshold){
        break} else {}
    }
    if((Index_SNP+1) == which(GWAScurSubset$POS == GWASsignificant_subset[i,2])){
      SNPupdateTest[2]<-"FALSE"} else {} #check if the leftside updated
    
    if(Index_SNP==0){} else { #check if index = 0, if so, snpset shouldn't be eroded
      GWAScurSubset <- GWAScurSubset[-c(1:Index_SNP),]
    }
    
    
    
    if(SNPupdateTest[1] == "FALSE" & SNPupdateTest[2] == "FALSE"){
      BADsnp<-c(BADsnp,paste0(chr, "_", GWASsignificant_subset[i,2]))
    } else{
    PeaksCur<-data.frame("CHR"=chr, "START"=min(GWAScurSubset$POS), "END"=max(GWAScurSubset$POS),
                         "SNPpos"=GWASsignificant_subset[i,2],
                         "PVAL_focalSNP"=GWASsignificant_subset[i,15])
    Peaks<-rbind(Peaks,PeaksCur)
    }
  }
}
Peaks<-Peaks[-1,]

IntentionalError()

Unfiltered_table_name<-paste0("Unfiltered_peaks_",PvalThreshold,"_",
                              "dist",SNPdistTreshold,"_SNPs_GWAS.txt")
write.table(Peaks, Unfiltered_table_name,quote=F,row.names = F,col.names = T)

Peaks <- read.table(Unfiltered_table_name,header=T)

peakRange<-1:(nrow(Peaks)-1)

Peaks$dist<-0

for(d in peakRange){
  if(Peaks[d+1,1]==Peaks[d,1]){
    dist<-Peaks[d+1,2]-Peaks[d,3]
    Peaks[d,6]<-dist
  } else{}
}

Peaks1<-Peaks

for(d in peakRange){
  
  if( Peaks[d,6]< 0){#if dist is negative, peaks overlap
    Pval<-c(Peaks[d,5],Peaks[d+1,5]) 
    
    if(Pval[1]<Pval[2]){#get SNPpos with lowest pval
      SNP<-Peaks[d,4] 
    } else{
      SNP<-Peaks[d+1,4]
    }
    
    START<-min(c(Peaks[d,2],Peaks[d+1,2]))
    END<-max(c(Peaks[d,3],Peaks[d+1,3]))
    
    Peaks[d+1,2]<-START
    Peaks[d+1,3]<-END
    Peaks[d+1,4]<-SNP
    Peaks[d+1,5]<-min(Pval)
    
    Peaks[d,1]<-"REMOVE" #The script updates the snp at d+1, so [d,] is obsolete. 
    #In the next cycle d+1 would be checked again (against d+2)
  } else{}
  
}
Peaks<-subset(Peaks,CHR!="REMOVE")
ranges<-Peaks[,c(1:4)]

Filtered_table_name<-paste0("Filtered_peaks_",PvalThreshold,"_",
                            "dist",SNPdistTreshold,"_SNPs_GWAS.txt")
Filtered_ranges_name<-paste0("Filtered_peaks_",PvalThreshold,"_",
                             "dist",SNPdistTreshold,"_SNPs_GWAS_Ranges.txt")

write.table(Peaks, Filtered_table_name, quote=F,row.names = F,col.names = T)
write.table(ranges, Filtered_ranges_name ,quote=F,row.names = F,col.names = F)
