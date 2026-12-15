## The purpose of this script is to select the top models from the kuenm2 optimization results, 
#and then fit the final models for both species, seasons, regions, and survey methods.

# Load the necessary libraries
libs<-c("plyr", "dplyr", "raster","sp","sf","rJava","kuenm2", "dismo","ggplot2","data.table")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

basepth<-"/home/ubuntu/Workspace/ADPE_EMPE_regionalDifferences/"
#basepth<-"C:/Users/lsalas.INTEGRAL-CORP/git/ADPE_EMPE_regionalDifferences/"

source(paste0(basepth,"scripts/dataprep_utils.R"))
permresultspth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/permutationResults/"
#permresultspth<-"C:/Users/lsalas.INTEGRAL-CORP/OneDrive - Integral Consulting Inc/HTH/Documents/ADPE_EMPE_regionalDifferences/permutationResults/"

###############################################################################################
species<-c("ADPE","EMPE")
seasons<-c("Breakup","IceMinimum")
sources<-c("AtSea","Biologging")
extents<-c("RS","EA","NONE")

# Running all permutations will require a lot of memory. We should do this one species at the time, and keep the resulting data files separate.
sttm<- Sys.time()
nperm=1000
for(extent in extents){
	extval<-ifelse(extent=="NONE",NA,extent)
	for(spp in species){
		print(paste("Running permutations for species:",spp,"with extent:",extent))
		permutationResults<-get_PermutationResults(spp, seasons, sources, basepth, nperm, gridExtent=extval)
			
		save(permutationResults,
				file=paste0(permresultspth,
								spp,"_",extent,"_permuted_PredictionsThresholds.RData"))
	}
}
laptime<-Sys.time()-sttm
print(paste("Total time for all species:",round(as.numeric(laptime, units="hours"),2),"hrs"))

