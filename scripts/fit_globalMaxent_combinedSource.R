## This script first combines the at-sea and biologgign data by species and season globally,
## Then fits a model by species and season
## Finally it predicts globally.

## ATTENTION: here we do not optimize the metaparameters of the maxent model. We simply fit and shrink it, as it was usually the case in the past.
# Load the necessary libraries
libs<-c("plyr", "dplyr", "raster","sp","sf","rJava","kuenm2", "dismo","ggplot2","data.table")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

#basepth<-"/home/ubuntu/Workspace/ADPE_EMPE_regionalDifferences/"
#basepth<-"C:/Users/lsalas.INTEGRAL-CORP/git/ADPE_EMPE_regionalDifferences/"
basepth<-"/home/ubuntu/Workspace/ADPE_EMPE_regionalDifferences/"
#permresultspth<-"C:/Users/lsalas.INTEGRAL-CORP/OneDrive - Integral Consulting Inc/HTH/Documents/ADPE_EMPE_regionalDifferences/permutationResults/combined_Global/"
permresultspth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/permutationResults/"

source(paste0(basepth,"scripts/dataprep_utils.R"))

###############################################################################################
species<-c("ADPE","EMPE")
seasons<-c("Breakup","IceMinimum")
nperm<-2

## Let's do one example for one species and then we can loop through both seasons and species.
for(spp in species){
	permutationResults<-get_PermutationResults_combined(spp=spp, seasons=seasons, basepth=basepth, nperm=nperm)

	save(permutationResults, file=paste0(permresultspth,"combined_Global/", spp,"_permuted_PredictionsThresholds.RData"))
}
 
 
 
 
 
 
 