## This script generates the partial dependence plots comparing (in the same plot) the two penguin species,
## Thus we have 9 plots for Ice Retreat in RS and 9 for Ice Retreat in EA
## and 8 plots for Ice minimum in RS and 8 for Ice Minimum in EA

# To generate the data, we will first create the variable prediction files - one per variable, region and period
# where we set the values of the target variable to vary between the min and max for the region and period
# and all others are held at the mean for the region and period - we put those in a list for the region and period

# We also generate the result matrices, where the first column is the values of the varying variable
# and 1,000 columns to the right are filled with NAs. We create one file per species, variable, region and period
# and store them in a list per species, region and period, where each element is the table for the variable

# We then loop through 1,000 permutations to:
# fit the MaxEnt model for the species, region, and period
# predict to each of the variable prediction files for the region and period
# and store the results in column n+1 of the result file for the species, variable, region and period

libs<-c("plyr", "dplyr", "raster","sp","sf","rJava","dismo","ggplot2","data.table")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

#basepth<-"C:/Users/lsalas.INTEGRAL-CORP/git/ADPE_EMPE_regionalDifferences/"
basepth<-"/home/ubuntu/Workspace/ADPE_EMPE_regionalDifferences/"
#permresultspth<-"C:/Users/lsalas.INTEGRAL-CORP/OneDrive - Integral Consulting Inc/HTH/Documents/ADPE_EMPE_regionalDifferences/permutationResults/combined_Global/"
permresultspth<-"/home/ubuntu/Workspace/results/ADPE_EMPE_regionalDifferences/permutationResults/"

source(paste0(basepth,"scripts/dataprep_utils.R"))

###
# Will need this function:
generate_prediction_file<-function(regionData,varVal){
	# We first find the min and max for the variable in the regionData
	minVal<-min(regionData[[varVal]],na.rm=TRUE)
	maxVal<-max(regionData[[varVal]],na.rm=TRUE)
	# Now we create a sequence of 100 values between min and max
	varVal_seq<-seq(minVal,maxVal,length.out=100)
	# We create a data.frame with the same columns as regionData, but with the variable of interest varying and all others held at their mean
	vardf<-data.frame(varVal=varVal_seq); names(vardf)<-varVal
	for(col in names(regionData)){
        if(col!=varVal){
            vardf[[col]]<-mean(regionData[[col]],na.rm=TRUE)
        }
    }
	return(vardf)
}


###############################################################################################
## Generate the permutation prediction files
seasons<-c("Breakup","IceMinimum")
RSlims<-c(165, -120); EAlims<-c(50, 130)
breakupVars<-c("Sbntrct","PlrFrnt","AntCrCr","cnyn_pr","shlf_pr","ShfBrkF","mendpth","plnya_prp","bkup_mean")
iceminVars<-c("Sbntrct","PlrFrnt","AntCrCr","cnyn_pr","shlf_pr","ShfBrkF","mendpth","min_mean")
nperm<-1000

# For each season, we load the environmental data, scale it, subset to each region
# Then generate the prediction files for each variable, region and season, and store them in a list
envDataList<-list()
predictionFiles<-list()
for(seasonVal in seasons){
	ee<-try(load(paste0(basepth,"data/EnvGrid_",seasonVal,".RData")),silent=T)
	if(inherits(ee,"try-error")){
		stop(paste("Error loading environmental grid for season:",seasonVal))
	}
	season_envdata<-envdata
	envDataList[[seasonVal]]<-season_envdata
	scaledData<-as.data.frame(scale(season_envdata[,which(!names(envdata) %in% c("PageNam","Longitude","Latitude"))]))
	scaledData$Longitude<-envdata$Longitude; scaledData$Latitude<-envdata$Latitude
	
	
	if(seasonVal=="Breakup"){vars<-breakupVars}else{vars<-iceminVars}
	
	# We now split the sccaled data into the two regions, and generate the prediction files for each variable, region and season
	regionPredFiles<-llply(c("RS","EA"),function(regionVal, scaledData, vars, seasonVal,RSlims,EAlims){
        if(regionVal=="RS"){regionData<-subset(scaledData,Longitude>=RSlims[1] | Longitude<=RSlims[2])}
        if(regionVal=="EA"){regionData<-subset(scaledData,Longitude>=EAlims[1] & Longitude<=EAlims[2])}
        varPredFiles<-llply(vars,function(varVal,regionData){
            predFile<-generate_prediction_file(regionData,varVal)
            return(predFile) 
        },regionData=regionData) # A list of prediction files, one for each variable, for the region and season
        names(varPredFiles)<-vars
        return(varPredFiles) 
    },scaledData=scaledData, vars=vars, seasonVal=seasonVal, RSlims=RSlims, EAlims=EAlims) # A list of lists, one for each region, containing the prediction files for each variable for the region and season
    names(regionPredFiles)<-c("RS","EA")
    predictionFiles[[seasonVal]]<-regionPredFiles
}

# Now we generate the result matrices for each species, variable, region and season
# We use predictionFiles above to get the first column of the result matrix, and then add 1,000 columns of NAs to the right
resultMatrices<-list()
for(seasonVal in seasons){
    if(seasonVal=="Breakup"){vars<-breakupVars}else{vars<-iceminVars}
    seasonResultMatrices<-llply(c("RS","EA"),function(regionVal, vars, seasonVal){
        regionResultMatrices<-llply(vars,function(varVal,regionVal,seasonVal){
            predFile<-predictionFiles[[seasonVal]][[regionVal]][[varVal]]
            resultMatrix<-data.frame(predFile)
            resultMatrix[,2:(nperm+1)]<-NA
            return(resultMatrix)
        },regionVal=regionVal,seasonVal=seasonVal)
        names(regionResultMatrices)<-vars
        return(regionResultMatrices)
    },vars=vars,seasonVal=seasonVal)
    names(seasonResultMatrices)<-c("RS","EA")
    resultMatrices[[seasonVal]]<-seasonResultMatrices
}
# Now we are ready for the permutations

###############################################################################################
species<-c("ADPE","EMPE")

## Let's do one example for one species and then we can loop through both seasons and species.
sttime<-Sys.time()
sppResList<-list()
for(spp in species){
	seasonResList<-list()
	for(seasonVal in seasons){
		if(seasonVal=="Breakup"){vars<-breakupVars}else{vars<-iceminVars}
		envdata<-envDataList[[seasonVal]]
		# Get the species presence data
		ppAtSea<-try(load(paste0(basepth,"data/Presence_AtSea_",seasonVal,".RData")),silent=T)
		if(inherits(ppAtSea,"try-error")){
		    stop(paste("Error loading At-Sea data for season:",seasonVal))
		}
		presenceAtSea<-subset(presence, !is.na(Longitude) & !is.na(Latitude))
		
		ppBiolg<-try(load(paste0(basepth,"data/Presence_Biologging_",seasonVal,".RData")),silent=T)
		if(inherits(ppBiolg,"try-error")){
		    stop(paste("Error loading Biologging data for season:",seasonVal))
		}
		presenceBiolg<-subset(presence, !is.na(Longitude) & !is.na(Latitude))
		
		# Get the presence data for the species
		presence<-unique(rbind(presenceAtSea[presenceAtSea$Species==spp,], presenceBiolg[presenceBiolg$Species==spp,]))
		
		
        
        for(perm in 1:nperm){
			# We permute the model fit for the maxent model for the species and period
			sppmodel<-fit_maxentModel_combined(envdata, presence)
			# Now we loop through the regions and variables to generate the prediction files for each variable, region and season
			for(regionVal in c("RS","EA")){
	            for(varVal in vars){
	                resultMatrix<-resultMatrices[[seasonVal]][[regionVal]][[varVal]]
	                predFile<-predictionFiles[[seasonVal]][[regionVal]][[varVal]]
	            	# Predict to each of the variable prediction files for the region and period
	            	# Store the results in column n+1 of the result file for the species, variable, region and period
	            	resultMatrix[,perm+1]<-predict(sppmodel, predFile)
	            	resultMatrices[[seasonVal]][[regionVal]][[varVal]]<-resultMatrix
        		}
            }
        }
 		# Every matrix in resultMatrices (one per season, region and variable) now has 1,000 columns of predictions for the species, region and season
        # We use the apply function to generate the mean and 95% confidence intervals for each row of the result matrices, and store them in a new list
        regionRes<-llply(c("RS","EA"),function(regionVal, vars, seasonVal){
            varRes<-llply(vars,function(varVal,regionVal,seasonVal){
                resultMatrix<-resultMatrices[[seasonVal]][[regionVal]][[varVal]]
                meanPred<-apply(resultMatrix[,2:(nperm+1)],1,mean,na.rm=TRUE)
                lowerCI<-apply(resultMatrix[,2:(nperm+1)],1,function(x) quantile(x,0.025,na.rm=TRUE))
                upperCI<-apply(resultMatrix[,2:(nperm+1)],1,function(x) quantile(x,0.975,na.rm=TRUE))
                # We use envDataList[[seasonVal]] to get the mean and sd values for the variable and
                # use them to back-transform the variable values in the prediction file
                evdf<-envDataList[[seasonVal]]
                meanVal<-mean(evdf[[varVal]],na.rm=TRUE); sdVal<-sd(evdf[[varVal]],na.rm=TRUE)
                btvalues<-resultMatrix[,1]*sdVal + meanVal
                resDF<-data.frame(btvalues,meanPred,lowerCI,upperCI)
                names(resDF)<-c(varVal,"meanPred","lowerCI","upperCI")
                return(resDF)
            },regionVal=regionVal,seasonVal=seasonVal)
            names(varRes)<-vars
            return(varRes)
        },vars=vars,seasonVal=seasonVal)
        names(regionRes)<-c("RS","EA")
        
        seasonResList[[seasonVal]]<-regionRes
	}

	sppResList[[spp]]<-seasonResList
}
endtime<-Sys.time()
elapsedtime<-endtime-sttime; print(paste("Elapsed time for generating partial influence plots for permuted models:",elapsedtime))

#save the results to a file
save(sppResList,file=paste0(basepth,"results/pdPlots/partialInfluence_permutedResults.RData"))

# Now we generate the partial influence plots for each season, region, and variable, combining both species per plot, 
# and using facet_wrap to plot the 8 or 9 plots per page for a region and season
# We first combine the results from both species into a single data frame for each season, region and variable, and then generate the plots
adpeResList<-sppResList[["ADPE"]]; empeResList<-sppResList[["EMPE"]]
# We will need this too:
varTranslation<-data.frame(Variable=c("ShfBrkF","Sbntrct","PlrFrnt","bkup_mean","mendpth","AntCrCr","shlf_pr","plnya_prp","cnyn_pr","min_mean"),
				VariableName=c("Distance to\nShelf Break Front (km)","Distance to\nSubantarctic Front (km)","Distance to\nAntarctic Polar Front (km)","Mean Ice Concentration (%)","Mean Depth (m)",
				"Distance to Southern\nBoundary ACC (km)","Shelf Proportion","Polynya Proportion","Canyon Proportion","Mean Ice\nConcentration (%)"))
				
for(seasonVal in seasons){
    for(regionVal in c("RS","EA")){
		vars<-names(adpeResList[[seasonVal]][[regionVal]])
        pdPlotdf<-ldply(vars,function(varVal, seasonVal, regionVal, adpeResList, empeResList){
			adpeRes<-adpeResList[[seasonVal]][[regionVal]][[varVal]]; adpeRes$Species<-"ADPE"
            empeRes<-empeResList[[seasonVal]][[regionVal]][[varVal]]; empeRes$Species<-"EMPE"
            speciesRes<-rbind(adpeRes,empeRes)
            speciesRes$Variable<-varVal
            names(speciesRes)[1]<-"VariableValue"
            return(speciesRes)
		},seasonVal=seasonVal, regionVal=regionVal, adpeResList=adpeResList, empeResList=empeResList)
		pdPlotdf<-merge(pdPlotdf,varTranslation, by="Variable",all.x=TRUE)
		seasonName<-ifelse(seasonVal=="Breakup","Ice Retreat","Ice Minimum")
		regionName<-ifelse(regionVal=="RS","the Ross Sea","East Antarctica")
		titleStr<-paste0("Partial Influence Plots for ",regionName," and the ",seasonName," Period")
        varplot<-ggplot(pdPlotdf,aes(x=VariableValue)) + 
					geom_ribbon(aes(ymin=lowerCI,ymax=upperCI,fill=Species),alpha=0.5) + 
					geom_line(aes(y=meanPred,color=Species),linewidth=1.2) +
					facet_wrap(~VariableName,scales="free_x") + theme_bw() + 
					scale_color_manual(name = "Species:", values=c("#00AFBB","#E7B800")) + 
					scale_fill_manual(name = "Species:", values=c("#00AFBB","#E7B800")) +
					theme(strip.text = element_text(size = 12)) +
					labs(x="Variable Value",y="Predicted Habitat Suitability", title=titleStr) + theme(legend.position="bottom")
		#dev.new();plot(varplot)
		ggsave(filename=paste0(basepth,"results/pdPlots/partialInfluence_",seasonVal,"_",regionVal,".png"), plot=varplot, width=8, height=8, dpi=300)
    }
}



