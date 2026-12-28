## This file contains functions to prepare the data to fit an optimized maxent model

## Function to add presence and pseudoabsence to the environmental data based on the presence data's lat-lon
# Arguments:
# df, env are the presence and environment data.frames, respectively
# Returns: the environment data.frame attributed with presence and pseudoabsence
addPresence_pseudoAbs<-function(df,env){
    ## Add presence to env dataframe:
    # 1) Find the rows in the environmental dataset that had presences:
    df$pb<-1
    pbenv<-merge(env, df[,c("Longitude","Latitude","pb")], by=c("Longitude","Latitude"), all.x=T)
    # set the others to pseudoabsence
    pbenv$pb[is.na(pbenv$pb)]<-0
    #did it work? Check and report
    if(sum(pbenv$pb)==nrow(df)){ #should be TRUE
        print("Environment data have been attributed with presence and pseudoabsence")
    }else{
		missdet<-nrow(df)-sum(pbenv$pb)
		print(paste("WARNING: number of presences in presence and environment data do not match. Dropping",
				missdet,"presence records from",nrow(df),"presence data"))
	}
    
    return(pbenv)
}

## Function to scale the enviornment data
# Assumes that all columns in envprep are covariates in the model, excepting the presence/background column ("pb")
# Arguments:
# envprep is the environment data.frame after adding presence and pseudoabsence
# Returns: the environment data.frame with scaled covariate values
scaleEnvData<-function(envprep){
    # Construct a data.frame of mean and sd for each variable in pbenv
    varnames<-names(envprep)[which(!names(envprep) %in% c("Longitude","Latitude","PageNam","pb"))]
    scaledf<-ldply(varnames, function(nn,envprep){
          meanVal<-mean(envprep[,nn], na.rm=T)
          sdVal<-sd(envprep[,nn], na.rm=T)
          tdf<-data.frame(var=nn, mean=meanVal, sd=sdVal)
          return(tdf)
    },envprep=envprep)
    # Use it to scale the data
    for(nn in varnames){
        meanVal<-scaledf$mean[which(scaledf$var==nn)]
        sdVal<-scaledf$sd[which(scaledf$var==nn)]
        envprep[,nn]<-scaleMyData(envprep[,nn], meanVal, sdVal)
    }
    return(list(envprep=envprep, scaledf=scaledf))
}

## We need this little function above in scaleEnvData
scaleMyData<-function(z, meanVal, sdVal){
  (z-meanVal)/sdVal
}

## This function returns a list of the species with enough data for a selected season and survey method
# Arguments:
# presdf is the data.frame of presences
# minSize is the minimum number of detections to filter for
list_speciesWellSampled<-function(presdf, minSize=100){
    aggdf<-aggregate(Longitude~Species,presdf,NROW); names(aggdf)<-c("Species","Count")
    sppToModel<-subset(aggdf,Count>=minSize)$Species
    return(sppToModel)
}

## This function finds the arguments for one set of search conditions (one species, one season, one survey method) and returns the best model's arguments
# Arguments:
# calibfilepth is the path to the calibration results file
get_OptimizationBestModelArgs<-function(calibfilepth){
	load(calibfilepth)
		
	# Construct the selection table and select the optimal models
	calresdf<-calres$calibration_results$Summary
	
	# Removing models that used the response variable left there by mistake
	calresdf$has_pb<-ifelse(grepl("I(pr_bg^2)",calresdf$Formulas,fixed=T),1,0)
	calresdf<-subset(calresdf, has_pb==0)
	
	# We set an order of preference for filtering results: concavity, omission rates, AICc, and regularization multiplier.
	selresCCVdf<-subset(calresdf, Is_concave==T) # Concavity
	if(nrow(selresCCVdf)==0){ 
		selresCCVdf<-calresdf 
	    print("No models with concave response curves, relaxing this criterion.")
	}
	selresORdf<-subset(selresCCVdf, Omission_rate_at_10.mean==0 & Omission_rate_at_10.sd==0) # Omission rates
	if(nrow(selresORdf)==0){
	    selresORdf<-selresCCVdf
	    print("No models with perfect omission rates, relaxing this criterion.")
	}
	selresAICcdf<-subset(selresORdf, AICc==min(selresORdf$AICc)) # AICc
	if(nrow(selresAICcdf)==0){
	    selresAICcdf<-selresORdf
	    print("No models with minimum AICc, relaxing this criterion.")
	}
	selresRMdf<-subset(selresAICcdf, R_multiplier==min(selresAICcdf$R_multiplier)) # Regularization multiplier
	
	# Let's use the model with the most parameters
	selresRMdf$fmlLength<-nchar(selresRMdf$Formulas)
	selresRMdf<-selresRMdf[order(selresRMdf$fmlLength, decreasing=T),]
	# Get the R_multiplier
	reg_multiplier<-selresRMdf$R_multiplier[1]
	# Get the feature classes
	feats<-selresRMdf$Features[1]
	feature_args<- switch(feats,
	    "l" = c("linear=true", "quadratic=false", "hinge=false", "product=false"),
	    "q" = c("linear=false", "quadratic=true", "hinge=false", "product=false"),
	    "h" = c("linear=false", "quadratic=false", "hinge=true", "product=false"),
	    "p" = c("linear=false", "quadratic=false", "hinge=false", "product=true"),
	    "lq" = c("linear=true", "quadratic=true", "hinge=false", "product=false"),
	    "lh" = c("linear=true", "quadratic=false", "hinge=true", "product=false"),
	    "lp" = c("linear=true", "quadratic=false", "hinge=false", "product=true"),
	    "qh" = c("linear=false", "quadratic=true", "hinge=true", "product=false"),
	    "qp" = c("linear=false", "quadratic=true", "hinge=false", "product=true"),
	    "hp" = c("linear=false", "quadratic=false", "hinge=true", "product=true"),
	    "lqh" = c("linear=true", "quadratic=true", "hinge=true", "product=false"),
	    "lqp" = c("linear=true", "quadratic=true", "hinge=false", "product=true"),
	    # Add more combinations as needed
	    stop(paste("Unknown feature combination:", feats))
	)
	
	# The 'beta multiplier' is how dismo handles the regularization multiplier
	maxent_arguments <- c(feature_args, paste0("betamultiplier=", reg_multiplier))
	return(maxent_arguments)

}


## This function takes as arguments a species, season, and survey method to return the maxent arguments for the best model based on the calibration results
# Arguments:
# basepth is the base path to the data and results
# species is the name of the species modeled
# season is the season modeled
# source is the survey method modeled
# Returns: a list of the maxent arguments for the best model
get_maxentBestModelArgs<-function(basepth,species,season,source){
	# load the calibration results for the season and survey method
	calibfilepth<-paste0(basepth,"results/calibrations/",species,"_",season,"_",source,"_calibrationResults.RData")
	if(!file.exists(calibfilepth)){
        maxent_arguments<-NULL
    }else{
		maxent_arguments<-get_OptimizationBestModelArgs(calibfilepth=calibfilepth)
	}
	return(maxent_arguments)
}

## This function uses the maxent arguments to fit a model for a species, season, and survey method
# Arguments:
# basepth is the base path to the data and results
# species is the name of the species modeled
# season is the season modeled
# source is the survey method modeled
# maxent_arguments is the list of arguments for the maxent model
# Returns: the fitted maxent model
fit_maxentModel<-function(basepth,species,season,source,maxent_arguments, gridExtent){
	# Load the data
	ee<-try(load(paste0(basepth,"data/EnvGrid_",season,".RData")),silent=T)
	pp<-try(load(paste0(basepth,"data/Presence_",source,"_",season,".RData")),silent=T)
	if(inherits(ee,"try-error") | inherits(pp,"try-error")){
	    print(paste(source, season))
	    stop("Error loading the data")
	}
	presence<-subset(presence, !is.na(Longitude) & !is.na(Latitude))
	# Get the presence data for the species
	sppPresence<-subset(presence, Species==species)
	
	# Scale the data
	scaledData<-as.data.frame(scale(envdata[,which(!names(envdata) %in% c("PageNam","Longitude","Latitude"))]))
	scaledData$Longitude<-envdata$Longitude; scaledData$Latitude<-envdata$Latitude
	# Subset by gridExtent if provided:
	if(!is.na(gridExtent) & gridExtent == "EA") {
		scaledData <- scaledData %>% filter(Longitude >= 50 & Longitude <= 130)
	}else if(!is.na(gridExtent) & gridExtent == "RS") {
		scaledData <- scaledData %>% filter(Longitude >= 165 | Longitude <= -120)
	}else{}
	
	# Must convert scaledData to a SpatialGridDataFrame for maxent
	sf_scaledData<-st_as_sf(scaledData, coords = c("Longitude", "Latitude"), crs = 4326)
	sp_scaledData<-as(sf_scaledData, "Spatial")
	sp_pixels <- SpatialPixelsDataFrame(sp_scaledData, 
	                                    tolerance = 0.483054, # Set slightly above 0.483053
	                                    data = sp_scaledData@data)
	sp_gridScaledData <- as(sp_pixels, "SpatialGridDataFrame")
	
	# Must also convert the presence data to a SpatialPointsDataFrame
	sf_presence<-st_as_sf(sppPresence, coords = c("Longitude", "Latitude"), crs = 4326)
	sp_presence<-as(sf_presence, "Spatial")
	
	# Fit the model
	sppmodel<-maxent(sp_gridScaledData, sp_presence, args = maxent_arguments)

	return(sppmodel)
}

## This function uses the evaluation function from dismo to calculate thresholds, either from the same data or from an alternate survey method
# Arguments:
# sppPresence is the presence data.frame for the species, season, and survey method
# envdata is the environmental data.frame for the season
# sppmodel is the fitted maxent model for the species, season, and survey method
# species is the name of the species modeled
# season is the season modeled
# source is the survey method modeled
findPlot_threshold<-function(sppPresence, envdata, sppmodel, species, season, source, plotit=TRUE, ...){
	# Get and report the number of presence records
	nPres<-nrow(sppPresence)
	
	# Add presence to the env data.frame
	pbenv<-addPresence_pseudoAbs(df=sppPresence,env=envdata)
		
	# Scale the data
	scaledata<-scaleEnvData(envprep=pbenv)
	
	presence_recs<-scaledata$envprep[scaledata$envprep$pb==1,]
	background_recs<-scaledata$envprep[scaledata$envprep$pb==0,]
	
	# Predict model values at presence locations
	pres_preds <- predict(sppmodel, presence_recs)
	
	# Predict model values at background locations
	bg_preds <- predict(sppmodel, background_recs)
	
	# Evaluate thresholds
	model_eval<-evaluate(p=pres_preds, a=bg_preds,model=sppmodel)
	
	thresh_eval <- threshold(model_eval)
	
	ttl<-paste0("Threshold:",species,", ",season,", ",source)
	
	presence_recs$source_preds<-pres_preds
	background_recs$source_preds<-bg_preds
	
	if(plotit==TRUE){
        presences_plot<-ggplot(presence_recs, aes(x=source_preds)) + geom_histogram(fill="dark blue") + 
                geom_vline(xintercept=thresh_eval$kappa, color="red") + geom_vline(xintercept=thresh_eval$spec_sens, color="green") + 
                theme_bw() + labs(x="Prediction probability",y="Number of records", title=paste0(ttl,", known presences"))
                
        absences_plot<-ggplot(background_recs, aes(x=source_preds)) + geom_histogram(fill="dark blue") + 
                geom_vline(xintercept=thresh_eval$kappa, color="red") + geom_vline(xintercept=thresh_eval$spec_sens, color="green") + 
                theme_bw() + labs(x="Prediction probability",y="Number of records", title=paste0(ttl,", pseudoabsences"))
        
        print(presences_plot)
        print(absences_plot)
    }else{
		presences_plot<-NULL
        absences_plot<-NULL
	}
	
	result<-list(presenceCount=nPres, thresh_eval=thresh_eval, scaledata=scaledata, presences_plot=presences_plot, absences_plot=absences_plot, sppmodel=sppmodel)
	return(result)
}

## This function makes predictions, calculates threhsold, and creates the shapefile of the hurdled predictions
# Arguments:
# basepth is the base path to the data and results
# species is the name of the species modeled
# season is the season modeled
# source is the survey method modeled
# sppmodel is the fitted maxent model for the species, season, and survey method
# altSource is a boolean indicating whether to use the alternate survey method for threshold calculation
# threshold is the thrseshold to use. Options include: spec_sens (default), kappa, no_omission, prevalence, equal_sens_spec, and sensitivity
# nosave is a boolean indicating whether to save the results or not; if not, we will not generate plots or shapefiles and return the threshold value and scaledEnvData instead
make_predsThresholdShapefile<-function(basepth, species, season, source, sppmodel, altSource=TRUE, threshold="spec_sens",
			nosave=FALSE, gridExtent){
	# use the requested source to load the presence data, or the alternate source if altSource==TRUE	
	if(altSource==TRUE){
        alt_source<-ifelse(source=="AtSea","Biologging","AtSea");
        pp<-try(load(paste0(basepth,"data/Presence_",alt_source,"_",season,".RData")),silent=T)
        print(paste("Finding thresholds for model fit with survey method",source,"but using data from",alt_source,"to find thresholds"))
        sameAlt<-"Alt"
    }else{
		pp<-try(load(paste0(basepth,"data/Presence_",source,"_",season,".RData")),silent=T)
		print(paste0("Finding thresholds for model fit with survey method ",source," and using the same data to find thresholds"))
		sameAlt<-"Same"
	}
	
	# also need the grid to attribute presence data
	ee<-try(load(paste0(basepth,"data/EnvGrid_",season,".RData")),silent=T)
	if(inherits(pp,"try-error") | inherits(ee,"try-error")){
		    errormsg<-paste0("Error loading the data for species ",species," in season ",season," for survey method ",source)
		    if(altSource){errormsg<-paste0(errormsg," and alternate survey method ")}
		    class(errormsg)<-"try-error"
		    return(errormsg)
	}else{
		presence<-subset(presence, !is.na(Longitude) & !is.na(Latitude))
		# Get the presence data for the species
		sppPresence<-subset(presence, Species==species)
		
		# Here we subset the environmental grid by the extent, if applicable
		if(!is.na(gridExtent) & gridExtent == "EA") {
			envdata <- envdata %>% filter(Longitude >= 50 & Longitude <= 130)
		}else if(!is.na(gridExtent) & gridExtent == "RS") {
			envdata <- envdata %>% filter(Longitude >= 165 | Longitude <= -120)
		}else{}
		
		# Check that there are presence points for the species in the alternate survey method - this can ony apply if altSource==TRUE
		if(nrow(sppPresence)==0 & altSource==TRUE){
			errormsg<-paste("Error: no presence points for species",species,"in season",season,"for survey method",
						source, "and alternate survey method")
			class(errormsg)<-"try-error"
		    return(errormsg)
		}else{
			plotit<-ifelse(nosave==TRUE,FALSE,TRUE) # If we are not saving the results, we will not generate plots or shapefiles, and we will return the threshold value and scaledEnvData instead
            results<-findPlot_threshold(sppPresence=sppPresence, envdata=envdata, sppmodel=sppmodel, species=species, season=season, source=source, plotit=plotit)
            if(inherits(results,"try-error")){
	            errormsg<-paste("Error: could not find threshold for species",species,"in season",season,"for survey method",source)
	            if(altSource){errormsg<-paste0(errormsg," and alternate survey method ")}
	            class(errormsg)<-"try-error"
		    	return(errormsg)
	        }else{
				# Retrieve the threshold value
				results$useAltSource<-altSource
				thresholdVal<-as.numeric(results$thresh_eval[threshold])
				
				## Now we predict to envdata, and threshold the predictions to get a binary map of suitable habitat
				scaledEnvdata<-results$scaledata$envprep
				scaledEnvdata$preds<-predict(sppmodel,scaledEnvdata)
				
				if(nosave==FALSE){
					scaledEnvdata$Present<-ifelse(scaledEnvdata$preds>=thresholdVal,1,0) # threshold the predictions to get a binary map of suitable habitat
					save(results, file=paste0(basepth,"results/thresholds/",sameAlt,"Source_thresholds_",species,"_",season,"_",source,".RData"))
					# Now we convert to a shapefile
					sf_preds<-st_as_sf(scaledEnvdata[,c("Longitude","Latitude","preds","Present")], coords = c("Longitude", "Latitude"), crs = 4326)
					st_write(sf_preds, 
	                    paste0(basepth,"results/shapefiles/",sameAlt,"Source_thresholds_",species,"_",season,"_",source,"_",threshold,".shp"), delete_layer = TRUE)
					
					# report success
					successmsg<-paste0("Successfully made predictions, calculated threshold, and created shapefile for ",
								species," in season ",season," for survey method ",source," using the ",sameAlt," survey method for threshold calculation,",
	                                  "and",threshold,"for thresholding.")
					return(successmsg)
				}else{
					scaledEnvdata<-scaledEnvdata[,c("Longitude","Latitude","preds")]; rownames(scaledEnvdata)<-NULL
					return(list(thresholdVal=thresholdVal, scaledEnvdata=scaledEnvdata))
				}
				
			}
		}	
	}
}


## Function to develop a list with a set of permutations of predictions from the best model for a specific species, as well as the threshold estimate for each permutation.
# spp is the species for which to run the permutations
# seasons is a vector of seasons for which to run the permutations
# sources is a vector of survey methods for which to run the permutations
# basepth is the base path to the data
# nperm is the number of permutations to run
# gridExtent is a named subsetting extent for the environmental grid, with values "RS" or "EA"
get_PermutationResults<-function(spp, seasons, sources, basepth, nperm, gridExtent=NA){
	permuted_PredictionsThresholds<-llply(1:nperm, function(i, spp, seasons, sources, basepth, get_maxentBestModelArgs, fit_maxentModel, make_predsThresholdShapefile){
		seasonsTSdf<-llply(seasons, function(season, spp, sources, basepth, get_maxentBestModelArgs, fit_maxentModel, make_predsThresholdShapefile){
			sourcesTSdf<-llply(sources, function(source, spp, season, basepth, get_maxentBestModelArgs, fit_maxentModel, make_predsThresholdShapefile){
			      	print(paste("Species:",spp,"Season:",season,"Source:",source))
			      	if(!is.na(gridExtent)){
                  		print(paste("Subsetting environmental grid by extent:",gridExtent))
                  	}
					# Get the best model arguments for the selected species, season, and source
					max_args<-get_maxentBestModelArgs(basepth=basepth,species=spp,season=season,source=source)
					if(is.null(max_args)){
			            return(NULL)
			        }else{
						sppmodel<-fit_maxentModel(basepth=basepth,species=spp,season=season,source=source,maxent_arguments=max_args, gridExtent=gridExtent)
						# ATTENTION: because we are limiting the model fit to each region, several presence points may fall
						#            outside of the environmental grid and thus be dropped from the model fit.
						
						## Find the threshold
						# To find the threshold with an ideal approach, we predict to the same species and season, and survey method. Set altSource=FALSE
						predres<-make_predsThresholdShapefile(basepth=basepth, species=spp, season=season, source=source, sppmodel=sppmodel, altSource=FALSE, 
																threshold="spec_sens",nosave=TRUE, gridExtent=gridExtent)
						# We get the threshold value and the scaledEnvdata data.frame with the prediction values
						threshold_value<-predres$threshold
						predsdf<-predres$scaledEnvdata
						predsdf$species<-spp; predsdf$season<-season; predsdf$source<-source
						predsdf$species<-as.factor(predsdf$species); predsdf$season<-as.factor(predsdf$season); predsdf$source<-as.factor(predsdf$source)
						return(list(threshold_value=threshold_value, predsdf=predsdf))
					}
			  }, spp=spp, season=season, basepth=basepth, get_maxentBestModelArgs=get_maxentBestModelArgs, fit_maxentModel=fit_maxentModel, 
			  	make_predsThresholdShapefile=make_predsThresholdShapefile)
			names(sourcesTSdf)<-sources
			return(sourcesTSdf)
		}, spp=spp, sources=sources, basepth=basepth, get_maxentBestModelArgs=get_maxentBestModelArgs, fit_maxentModel=fit_maxentModel, 
		make_predsThresholdShapefile=make_predsThresholdShapefile)
		names(seasonsTSdf)<-seasons
		return(seasonsTSdf)
	}, spp=spp, seasons=seasons, sources=sources, basepth=basepth, get_maxentBestModelArgs=get_maxentBestModelArgs, fit_maxentModel=fit_maxentModel, 
	make_predsThresholdShapefile=make_predsThresholdShapefile)
	return(permuted_PredictionsThresholds)
}

## Function to summarize permutation results
summarize_speciesPermutationResults<-function(filepth){
	load(filepth)
	permutationPredsdf<-ldply(permutationResults, function(permiter){
        seasondf<-ldply(permiter, function(seasonperm){ # There will b2 2 seasons
            sourcedf<-ldply(seasonperm, function(sourceperm){ # 2 survey methods
                pdf<-sourceperm$predsdf; pdf<-data.table(pdf)
                return(pdf)
            })
            return(sourcedf)
        })
        return(seasondf)
    })
    permutationSummaryPredsdf<-permutationPredsdf %>% dplyr::summarize(.by=c(Longitude,Latitude,species,season,source), meanPred=mean(preds, na.rm=T), sdPreds=sd(preds, na.rm=T))
    
    permutationThresholdsdf<-ldply(permutationResults, function(permiter){
        seasondf<-ldply(permiter, function(seasonperm){ # There will b2 2 seasons
            sourcedf<-ldply(seasonperm, function(sourceperm){ # 2 survey methods
                tdf<-data.frame(species=sourceperm$predsdf$species[1], season=sourceperm$predsdf$season[1], source=sourceperm$predsdf$source[1], threshold_value=sourceperm$threshold_value)
                return(tdf)
            })
            return(sourcedf)
        })
        return(seasondf)
    })
    permutationSummaryThresholdsdf<-permutationThresholdsdf %>% dplyr::summarize(.by=c(species,season,source), meanThreshold=mean(threshold_value, na.rm=T), sdThreshold=sd(threshold_value, na.rm=T))
    
    return(list(permutationSummaryPredsdf=permutationSummaryPredsdf, permutationSummaryThresholdsdf=permutationSummaryThresholdsdf))
}

#######################################################################################################
## The functions below are for data where at-sea and biologging have been combined in the same "presence" dataset a-priori
## This function uses the evaluation function from dismo to calculate thresholds, either from the same data or from an alternate survey method
# Arguments:
# sppPresence is the presence data.frame for the species, season, and survey method
# envdata is the environmental data.frame for the season
# sppmodel is the fitted maxent model for the species, season, and survey method
# species is the name of the species modeled
# season is the season modeled
findPlot_threshold_combined<-function(sppPresence, envdata, sppmodel, species, season, plotit=TRUE, ...){
	# Get and report the number of presence records
	nPres<-nrow(sppPresence)
	
	# Add presence to the env data.frame
	pbenv<-addPresence_pseudoAbs(df=sppPresence,env=envdata)
		
	# Scale the data
	scaledata<-scaleEnvData(envprep=pbenv)
	
	presence_recs<-scaledata$envprep[scaledata$envprep$pb==1,]
	background_recs<-scaledata$envprep[scaledata$envprep$pb==0,]
	
	# Predict model values at presence locations
	pres_preds <- predict(sppmodel, presence_recs)
	
	# Predict model values at background locations
	bg_preds <- predict(sppmodel, background_recs)
	
	# Evaluate thresholds
	model_eval<-evaluate(p=pres_preds, a=bg_preds,model=sppmodel)
	
	thresh_eval <- threshold(model_eval)
	
	ttl<-paste0("Threshold:",species,", ",season)
	
	presence_recs$source_preds<-pres_preds
	background_recs$source_preds<-bg_preds
	
	if(plotit==TRUE){
        presences_plot<-ggplot(presence_recs, aes(x=source_preds)) + geom_histogram(fill="dark blue") + 
                geom_vline(xintercept=thresh_eval$kappa, color="red") + geom_vline(xintercept=thresh_eval$spec_sens, color="green") + 
                theme_bw() + labs(x="Prediction probability",y="Number of records", title=paste0(ttl,", known presences"))
                
        absences_plot<-ggplot(background_recs, aes(x=source_preds)) + geom_histogram(fill="dark blue") + 
                geom_vline(xintercept=thresh_eval$kappa, color="red") + geom_vline(xintercept=thresh_eval$spec_sens, color="green") + 
                theme_bw() + labs(x="Prediction probability",y="Number of records", title=paste0(ttl,", pseudoabsences"))
        
        dev.new();print(presences_plot)
        dev.new();print(absences_plot)
    }else{
		presences_plot<-NULL
        absences_plot<-NULL
	}
	
	result<-list(presenceCount=nPres, thresh_eval=thresh_eval, scaledata=scaledata, presences_plot=presences_plot, absences_plot=absences_plot, sppmodel=sppmodel)
	return(result)
}

## This function makes predictions, calculates threhsold, and creates the shapefile of the hurdled predictions
# Arguments:
# sppPresence is the species presence data.frame for the species and season
# envdata is the environmental data.frame for the season
# species is the name of the species modeled
# season is the season modeled
# sppmodel is the fitted maxent model for the species, season, and survey method
# threshold is the thrseshold to use. Options include: spec_sens (default), kappa, no_omission, prevalence, equal_sens_spec, and sensitivity
# nosave is a boolean indicating whether to save the results or not; if not, we will not generate plots or shapefiles and return the threshold value and scaledEnvData instead
make_predsThresholdShapefile_combined<-function(sppPresence, envdata, species, season, sppmodel, basepth, threshold="spec_sens",nosave=FALSE, ...){
	
	plotit<-ifelse(nosave==TRUE,FALSE,TRUE) # If we are not saving the results, we will not generate plots or shapefiles, and we will return the threshold value and scaledEnvData instead
	
    results<-findPlot_threshold_combined(sppPresence=sppPresence, envdata=envdata, sppmodel=sppmodel, species=species, season=season, plotit=plotit)
    
    if(inherits(results,"try-error")){
        errormsg<-paste("Error: could not find threshold for species",species,"in season",season,"for survey method",source)
        if(altSource){errormsg<-paste0(errormsg," and alternate survey method ")}
        class(errormsg)<-"try-error"
    	return(errormsg)
    }else{
		# Retrieve the threshold value
		thresholdVal<-as.numeric(results$thresh_eval[threshold])
		
		## Now we predict to envdata, and threshold the predictions to get a binary map of suitable habitat
		scaledEnvdata<-results$scaledata$envprep
		scaledEnvdata$preds<-predict(sppmodel,scaledEnvdata)
		
		if(nosave==FALSE){
			scaledEnvdata$Present<-ifelse(scaledEnvdata$preds>=thresholdVal,1,0) # threshold the predictions to get a binary map of suitable habitat
			save(results, file=paste0(basepth,"results/thresholds/combinedData_",species,"_",season,".RData"))
			# Now we convert to a shapefile
			sf_preds<-st_as_sf(scaledEnvdata[,c("Longitude","Latitude","preds","Present")], coords = c("Longitude", "Latitude"), crs = 4326)
			st_write(sf_preds, 
                paste0(basepth,"results/shapefiles/combinedData_",species,"_",season,"_",threshold,".shp"), delete_layer = TRUE)
			
			# report success
			successmsg<-paste0("Successfully made predictions, calculated threshold, and created shapefile for ",
						species," in season ",season," using the ",threshold," for thresholding.")
			return(successmsg)
		}else{}
		
		scaledEnvdata<-scaledEnvdata[,c("Longitude","Latitude","preds")]; rownames(scaledEnvdata)<-NULL
		return(list(thresholdVal=thresholdVal, scaledEnvdata=scaledEnvdata))
	}
}


fit_maxentModel_combined<-function(envdata, presence){
	
	# Scale the data
	scaledData<-as.data.frame(scale(envdata[,which(!names(envdata) %in% c("PageNam","Longitude","Latitude"))]))
	scaledData$Longitude<-envdata$Longitude; scaledData$Latitude<-envdata$Latitude
		
	# Must convert scaledData to a SpatialGridDataFrame for maxent
	sf_scaledData<-st_as_sf(scaledData, coords = c("Longitude", "Latitude"), crs = 4326)
	sp_scaledData<-as(sf_scaledData, "Spatial")
	sp_pixels <- SpatialPixelsDataFrame(sp_scaledData, 
	                                    tolerance = 0.483054, # Set slightly above 0.483053
	                                    data = sp_scaledData@data)
	sp_gridScaledData <- as(sp_pixels, "SpatialGridDataFrame")
	
	# Must also convert the presence data to a SpatialPointsDataFrame
	sf_presence<-st_as_sf(presence, coords = c("Longitude", "Latitude"), crs = 4326)
	sp_presence<-as(sf_presence, "Spatial")
	
	# Fit the model This we permute 1,000 times
	sppmodel<-maxent(sp_gridScaledData, sp_presence)
	
	return(sppmodel)
}

## Function to develop a list with a set of permutations of predictions from the best model for a specific species, as well as the threshold estimate for each permutation.
# spp is the species for which to run the permutations
# seasons is a vector of seasons for which to run the permutations
# basepth is the base path to the data
# nperm is the number of permutations to run
# gridExtent is a named subsetting extent for the environmental grid, with values "RS" or "EA"
get_PermutationResults_combined<-function(spp, seasons, basepth, nperm){
	
	# Loop through each season
	permuted_PredictionsThresholds<-llply(seasons, function(seasonVal, nperm, spp, basepth, fit_maxentModel_combined, make_predsThresholdShapefile_combined,findPlot_threshold_combined){
		print(paste("Species:",spp,"Season:",seasonVal))
		ee<-try(load(paste0(basepth,"data/EnvGrid_",seasonVal,".RData")),silent=T)
		if(inherits(ee,"try-error")){
		    stop(paste("Error loading environmental grid for season:",seasonVal))
		}
		season_envdata<-envdata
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
				
		# Loop through permutations
		permutationFit<-llply(1:nperm, function(i, spp, seasonVal, basepth, envdata, presence, fit_maxentModel_combined, make_predsThresholdShapefile_combined){
			sppmodel<-fit_maxentModel_combined(envdata, presence)
			
			## Find the threshold
			# To find the threshold with an ideal approach, we predict to the same species and season. 
			predres<-make_predsThresholdShapefile_combined(sppPresence=presence, envdata=envdata, species=spp, season=seasonVal, sppmodel=sppmodel, basepth=basepth, 
													threshold="spec_sens",nosave=TRUE)
						#sppPresence, envdata, species, season, sppmodel, threshold="spec_sens",nosave=FALSE
			# We get the threshold value and the scaledEnvdata data.frame with the prediction values
			threshold_value<-predres$thresholdVal
			predsdf<-predres$scaledEnvdata
			predsdf$species<-spp; predsdf$season<-seasonVal
			predsdf$species<-as.factor(predsdf$species); predsdf$season<-as.factor(predsdf$season)
			return(list(threshold_value=threshold_value, predsdf=predsdf))
		}, spp=spp, season=seasonVal, basepth=basepth, envdata=season_envdata, presence=presence, 
				fit_maxentModel_combined=fit_maxentModel_combined, make_predsThresholdShapefile_combined=make_predsThresholdShapefile_combined)
		# PernutationFit is a list with nperm elements, each containing a list with threshold_value and predsdf for that permutation
	}, nperm=nperm, spp=spp, basepth=basepth, fit_maxentModel_combined=fit_maxentModel_combined, 
		make_predsThresholdShapefile_combined=make_predsThresholdShapefile_combined,findPlot_threshold_combined=findPlot_threshold_combined)
	#permuted_PredictionsThresholds is a list with length equal to the number of seasons, each element containing a list with nperm PernutationFit elements
	names(permuted_PredictionsThresholds)<-seasons
	return(permuted_PredictionsThresholds)
}

## Function to summarize permutation results
summarize_speciesPermutationResults_combined<-function(filepth){
	load(filepth)
	permutationPredsdf<-ldply(permutationResults, function(permseason){ # There will b2 2 seasons
        seasondf<-ldply(permseason, function(seasonpermiter){ #1,000 iterations per season
            pdf<-seasonpermiter$predsdf; pdf<-data.table(pdf)
            return(pdf)
        })
        return(seasondf)
    })
    permutationSummaryPredsdf<-permutationPredsdf %>% dplyr::summarize(.by=c(Longitude,Latitude,species,season), meanPred=mean(preds, na.rm=T), sdPreds=sd(preds, na.rm=T))
    sppVal<-unique(permutationSummaryPredsdf$species)
    
    permutationThresholdsdf<-ldply(permutationResults, function(permseason,sppVal){ # There will be 2 seasons
        seasondf<-ldply(permseason, function(seasonpermiter,sppVal){ # There will b2 2 seasons
        	pdf<-seasonpermiter$predsdf; seasonVal<-unique(pdf$season)
        	thresholdVal<-seasonpermiter$threshold_value
            tdf<-data.frame(species=sppVal, season=seasonVal, threshold_value=thresholdVal)
            return(tdf)
        }, sppVal=sppVal)
        return(seasondf)
    }, sppVal=sppVal)
    permutationSummaryThresholdsdf<-permutationThresholdsdf %>% dplyr::summarize(.by=c(species,season), 
    					meanThreshold=mean(threshold_value, na.rm=T), sdThreshold=sd(threshold_value, na.rm=T))
    
    # We have the thresholds by season and the predictions by season, so we apply the mean threshold to the mean predictions for each season to obtain a 0/1 prediction for each season
    permutationSummaryPredsdf$binaryPred<-ifelse(permutationSummaryPredsdf$meanPred>=permutationSummaryThresholdsdf$meanThreshold[match(paste0(permutationSummaryPredsdf$species,permutationSummaryPredsdf$season), paste0(permutationSummaryThresholdsdf$species,permutationSummaryThresholdsdf$season))],1,0)
    
    return(list(permutationSummaryPredsdf=permutationSummaryPredsdf, permutationSummaryThresholdsdf=permutationSummaryThresholdsdf))
}









