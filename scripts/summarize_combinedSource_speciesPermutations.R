## This script summarizes the combined (at sea and bilogging) dataset permutations

## It summarizes the results of permutations and return a data.frame with mean predictions per cell, 
## their standard deviations, 
## the mean and stdev of the threshold, and the thresholded cell value (either 0 or 1)


# Returning mean and std threshold, mean preds, and thresholded preds. Optionally also save the shapefile
# Get the predictions and thresholds from the permutations.
libs<-c("plyr", "dplyr", "raster","sp","sf","ggplot2","data.table","rnaturalearth","rnaturalearthdata","viridis")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

basepth<-"C:/Users/lsalas.INTEGRAL-CORP/git/ADPE_EMPE_regionalDifferences/"

source(paste0(basepth,"scripts/dataprep_utils.R"))

######################################
# There are only 2 species, so 2 permutation results
permresultspth<-"C:/Users/lsalas.INTEGRAL-CORP/OneDrive - Integral Consulting Inc/HTH/Documents/ADPE_EMPE_regionalDifferences/permutationResults/combined_Global/"
savepth<-"C:/Users/lsalas.INTEGRAL-CORP/OneDrive - Integral Consulting Inc/HTH/Documents/ADPE_EMPE_regionalDifferences/"
#savepth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/"

seasons<-c("Breakup","IceMinimum")
species<-c("ADPE","EMPE")

# Will need the Antarctica coastline for plotting
antarctica<-ne_countries(country="Antarctica",returnclass="sf")

stt<-Sys.time()
for(spp in species){
	print(paste("Summarizing permutation results for species:",spp))
	spppath<-paste0(permresultspth,spp,"_permuted_PredictionsThresholds.RData")
	summaryResults<-summarize_speciesPermutationResults_combined(spppath)
	# Because this is by species, each summaryResults will include two tables: permutationSummaryPredsdf and permutationSummaryThresholdsdf
	# permutationSummaryPredsdf has the data for the 4 scenarios, so we must split among them
	# permutationSummaryThresholdsdf has 4 rows (or as many as scenarios modeled) - we extract from each the threshold, but we also shoud collate into a single table for the Appendix
	
	# Get the table of prediction means and stds and save it
	spppredsdf<-summaryResults$permutationSummaryPredsdf
	save(spppredsdf, file=paste0(savepth,"permutationResults/combinedSource/combinedSource_",spp,"_permuted_Predictions.RData"))
	
	#write the shapefile
	for(seasonVal in seasons){
		sppScenariodf<-subset(spppredsdf, season==seasonVal )
        if(nrow(sppScenariodf)>0){
			
			# bin the probabilities
			sppScenariodf$binPred <- cut(
				sppScenariodf$meanPred,
				breaks=c(-Inf, 0.6, 0.7, 0.8, 0.9, Inf),
				labels=c("0", "0.6-0.7", "0.7-0.8", "0.8-0.9", ">0.9"),
				right=FALSE
			)
			
			# Must subset the predictions to the Ross Sea and to East Antarctica separately
			RSsppScenariodf<-subset(sppScenariodf, Longitude >= 165 | Longitude <= -120)
			EAsppScenariodf<-subset(sppScenariodf, Longitude >= 50 & Longitude <= 130)
            
            # Now we convert to a shapefile
            # Ross Sea
            RSsf_preds<-st_as_sf(RSsppScenariodf, coords = c("Longitude", "Latitude"), crs = 4326)
            st_write(RSsf_preds, 
                paste0(savepth,"permutationResults/shapefilesPermuted_combined/RossSea_combinedSource_",spp,"_",seasonVal,"_permuted.shp"), delete_layer = TRUE)
                
            ggplot() + geom_sf(data = RSsf_preds, aes(color = binPred), size = 2) +
				geom_sf(data = antarctica,fill = NA,color = "black",linewidth = 0.5) +
				scale_color_manual(values = c("0" = "white","0.6-0.7" = "yellow","0.7-0.8" = "orange","0.8-0.9" = "red",">0.9" = "purple")) +
				coord_sf(crs = st_crs(3031))
        	ggsave(paste0(basepth,"results/visualizations/RossSea_combinedSource_probPresence_",spp,"_",seasonVal,".png"), width = 10, height = 6)
        	
        	# East Antarctica
            EAsf_preds<-st_as_sf(EAsppScenariodf, coords = c("Longitude", "Latitude"), crs = 4326)
            st_write(EAsf_preds, 
                paste0(savepth,"permutationResults/shapefilesPermuted_combined/EastAntarctica_combinedSource_",spp,"_",seasonVal,"_permuted.shp"), delete_layer = TRUE)
                
            ggplot() + geom_sf(data = EAsf_preds, aes(color = binPred), size = 2) +
				geom_sf(data = antarctica,fill = NA,color = "black",linewidth = 0.5) +
				scale_color_manual(values = c("0" = "white","0.6-0.7" = "yellow","0.7-0.8" = "orange","0.8-0.9" = "red",">0.9" = "purple")) +
				coord_sf(crs = st_crs(3031))
			ggsave(paste0(basepth,"results/visualizations/EastAntarctica_combinedSource_probPresence_",spp,"_",seasonVal,".png"), width = 10, height = 6)
        }else{
			print(paste("No data for species:",spp,"season:",seasonVal))
		}
        
	}
}
edt<-Sys.time()
print(paste("Total time to summarize permutation results:",round(difftime(edt,stt,units="mins"),2),"minutes"))
