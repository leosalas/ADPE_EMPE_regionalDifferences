## This script is used to summarize the results of permutations and return a data.frame with mean predictions per cell, 
## their standard deviations, 
## the mean and stdev of the threshold, and the thresholded cell value (either 0 or 1)

## ATTENTION: we tried fitting region-specific models for both species, but there are data problems for ADPE in the Ross Sea
##            So, here we use the models fit to the entire dataset and subset by region for visualizations

# Returning mean and std threshold, mean preds, and thresholded preds. Optionally also save the shapefile
# Get the predictions and thresholds from the permutations.
libs<-c("plyr", "dplyr", "raster","sp","sf","rJava","kuenm2", "dismo","ggplot2","data.table")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

basepth<-"/home/ubuntu/Workspace/ADPE_EMPE_regionalDifferences/"
source(paste0(basepth,"scripts/dataprep_utils.R"))

###################################################################################################################################################
permutationspth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/permutationResults/combined_Global/"
savepth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/post_hoc/"

seasons<-c("Breakup","IceMinimum")
sources<-c("AtSea","Biologging")
species<-c("ADPE","EMPE")
#region<-"_NONE"

stt<-Sys.time()
for(spp in species){
	print(paste("Summarizing permutation results for species:",spp))
	spppath<-paste0(permutationspth,spp,"_permuted_PredictionsThresholds.RData")
	summaryResults<-summarize_speciesPermutationResults(filepth=spppath)
	# Because this is by species, each summaryResults will include two tables: permutationSummaryPredsdf and permutationSummaryThresholdsdf
	# permutationSummaryPredsdf has the data for the 4 scenarios, so we must split among them
	# permutationSummaryThresholdsdf has 4 rows (or as many as scenarios modeled) - we extract from each the threshold, but we also shoud collate into a single table for the Appendix
	
	# Get the table of prediction means and stds, and the table of threshold means and stds
	spppredsdf<-summaryResults$permutationSummaryPredsdf
	sppthreshdf<-summaryResults$permutationSummaryThresholdsdf
	#thresholdsResults<-rbind(thresholdsResults,sppthreshdf)
	# We have results for 2-4 scenarions. Must split the spppredsdf into separate scenarios
	for(seasonVal in seasons){
		for(sourceVal in sources){
            sppScenariodf<-subset(spppredsdf, season==seasonVal & source==sourceVal)
            if(nrow(sppScenariodf)>0){
                # Apply threshold to the scenario
            	thrval<-sppthreshdf$meanThreshold[sppthreshdf$season==seasonVal & sppthreshdf$source==sourceVal]
            	sppScenariodf$Present<-ifelse(sppScenariodf$meanPred>=thrval,1,0)
            	save(sppScenariodf, file=paste0(savepth,"thresholdsPermuted/Same_Source_threshold_",spp,"_",seasonVal,"_",sourceVal,".RData"))
            	# Now we convert to a shapefile
                sf_preds<-st_as_sf(sppScenariodf, coords = c("Longitude", "Latitude"), crs = 4326)
                st_write(sf_preds, 
                    paste0(savepth,"shapefilesPermuted/Same_Source_threshold_",spp,"_",seasonVal,"_",sourceVal,"permuted.shp"), delete_layer = TRUE)
            }else{
				print(paste("No data for species:",spp,"season:",seasonVal,"source:",sourceVal))
			}
        }
	}
}
edt<-Sys.time()
print(paste("Total time to summarize permutation results:",round(difftime(edt,stt,units="mins"),2),"minutes"))

#################################################

# And for the appendix... (Did not include in the loop above because it crashed for lack of memory)
thresholdsResults<-data.frame()
stt<-Sys.time()
for(spp in species){
	print(paste("Getting threshold results for species:",spp))
	spppath<-paste0(permutationspth,spp,"_permuted_PredictionsThresholds.RData")
	summaryResults<-summarize_speciesPermutationResults(spppath)
	sppthreshdf<-summaryResults$permutationSummaryThresholdsdf
	thresholdsResults<-rbind(thresholdsResults,sppthreshdf)
	#rm(list=c("sppthreshdf","summaryResults"));gc()
}
edt<-Sys.time()
print(paste("Total time to summarize permutation results:",round(difftime(edt,stt,units="mins"),2),"minutes"))

write.csv(thresholdsResults, file=paste0(savepth,"results/thresholds/final/Appendix_PermutationThresholds.csv"), row.names=FALSE)
save(thresholdsResults, file=paste0(savepth,"results/thresholds/final/Appendix_PermutationThresholds.RData"))

############################################################################################################################################
# Plot the thresholds:
load(file=paste0(savepth,"results/thresholds/final/Appendix_PermutationThresholds.RData"))
thresholdsResults$uCI<-thresholdsResults$meanThreshold+(1.96*thresholdsResults$sdThreshold)
thresholdsResults$dCI<-thresholdsResults$meanThreshold-(1.96*thresholdsResults$sdThreshold)
# Need to chage LMSA to LMAL
thresholdsResults$species<-as.character(thresholdsResults$species)
thresholdsResults$species<-ifelse(thresholdsResults$species=="LMSA","LMAL",thresholdsResults$species)
# Need to change "AtSea" to "At Sea"
thresholdsResults$source<-as.character(thresholdsResults$source)
thresholdsResults$source<-ifelse(thresholdsResults$source=="AtSea","At Sea",thresholdsResults$source)
# Need to change "IceMinimum" to "Ice Minimum" and "Breakup" to "Ice Retreat"
thresholdsResults$season<-as.character(thresholdsResults$season)
thresholdsResults$season<-ifelse(thresholdsResults$season=="IceMinimum","Ice Minimum","Ice Retreat")
ggplot(subset(thresholdsResults, !species %in% c("WESE","ANFS")), aes(x=species,y=meanThreshold)) +  
		geom_errorbar(aes(ymin=dCI,ymax=uCI), color="steel blue", width=0.1, linewidth=1) + 
		geom_point(size=2.5, color="steel blue") +
		scale_y_continuous(limits=c(0, 0.5)) + 
		coord_flip() + 
		facet_grid(season~source) + theme_bw() + labs(x="",y="Mean Threshold (95% CI)")

position<-position_dodge(width=0.5)
# Swap the positions of the facets so that Ice Retreat is on the left of Ice Minimum.
thresholdsResults$season<-factor(thresholdsResults$season, levels=c("Ice Retreat","Ice Minimum"))
ggplot(subset(thresholdsResults, !species %in% c("WESE","ANFS")), aes(x=species,y=meanThreshold,group=source)) +  
		geom_errorbar(aes(ymin=dCI,ymax=uCI,color=source), width=0.1, linewidth=1, position=position) + 
		geom_point(size=2.5, aes(color=source), position=position) +
		scale_y_continuous(limits=c(0, 0.5)) + 
		scale_color_manual(values=c("#00AFBB","#E7B800")) +   #"#90529C","#2C792D"
		coord_flip() + 
		facet_wrap(~season) + theme_bw() + labs(x="",y="Mean Threshold (95% CI)", color="Data Source")
		
#################################################################################################################################
