# Visualizing differences in the probability of presence around the continent between ADPE and EMPE in each season
libs<-c("plyr", "dplyr", "ggplot2","data.table","sf","viridis","rnaturalearth","rnaturalearthdata","rnaturalearthhires")
w<-suppressPackageStartupMessages(lapply(libs, require, character.only = TRUE)); names(w)<-libs
if(FALSE %in% w){print("***Missing libraries***"); print(paste("Missing:",names(subset(w,w==FALSE))))}

basepth<-"C:/users/lsalas.INTEGRAL-CORP/git/ADPE_EMPE_regionalDifferences/"

datapth<-paste0(basepth,"results/thresholds/")
pref<-"Same_Source_threshold_"
seasons<-c("Breakup","IceMinimum")
sources<-c("AtSea","Biologging")
species<-c("ADPE","EMPE") #

# Get Antarctica coastline
antarctica <- ne_countries(country = "Antarctica",scale = "medium",returnclass = "sf")

# For each species we average the prob. presence
sppSeasonMeans<-llply(species, function(spp,datapth,pref){
	seasonMeans<-llply(seasons, function(seasonVal,datapth,pref,spp){
        load(paste0(datapth,"post_hoc_combined/",pref,spp,"_",seasonVal,".RData"))
        meansdf<-sppScenariodf; meansdf<-meansdf[,c("Longitude","Latitude","meanPred")]
        return(meansdf)
    },datapth=datapth,pref=pref,spp=spp)
    names(seasonMeans)<-seasons
    return(seasonMeans)
},datapth=datapth,pref=pref)
names(sppSeasonMeans)<-species

# We have means by species and season. We plot, but using meanPred >= 0.6, bin the probabilities into 0.1 increments, 
# and plot the distribution of probabilities for ach species and season using the bins as the aesthetic
for(spp in species){
    for(seasonVal in seasons){
        meansdf<-sppSeasonMeans[[spp]][[seasonVal]]
        meansdf$meanPredFilt<-ifelse(meansdf$meanPred>=0.6,meansdf$meanPred,0)
        meansdf$binPred<-cut(meansdf$meanPredFilt, breaks=c(-Inf, 0.6, 0.7, 0.8, 0.9, 1), include.lowest=TRUE, right=FALSE,
                            labels = c("<0.6", "0.6-0.7", "0.7-0.8", "0.8-0.9", ">0.9"))
        
        # Ross Sea:
        RSmeansdf<- meansdf %>% filter(Longitude >= 165 | Longitude <= -120)
        RSpts<-st_as_sf(RSmeansdf,coords = c("Longitude", "Latitude"),crs = 4326)
        
        RSpts3031 <- st_transform(RSpts, 3031)
		antarctica3031 <- st_transform(antarctica, 3031)

		# Calculate map extent from Ross Sea points
		bbRS<-st_bbox(RSpts3031)

		# Add 100 km padding around the data
		pad<-100000

		ggplot() +
		    geom_sf(data = RSpts3031, aes(color = binPred)) +
		    geom_sf(data = antarctica3031,fill = NA,color = "black",linewidth = 0.8) +
		    scale_color_manual(values = c("white", "yellow", "orange", "red", "purple"),drop = FALSE) +
		    coord_sf(
		        crs = st_crs(3031),
		        xlim = c(bbRS["xmin"] - pad, bbRS["xmax"] + pad),
		        ylim = c(bbRS["ymin"] - pad, bbRS["ymax"] + pad),
		        expand = FALSE
		    ) +
		    labs(title = paste("Habitat Suitability for", spp,"during", seasonVal, "in the Ross Sea"),
		        x = "", y = "",color = "Suitability Index") +
		    theme_minimal()
        
        ggsave(paste0(basepth,"results/visualizations/RossSea_probPresence_",spp,"_",seasonVal,".png"), width = 10, height = 6)
        
        # East Antarctica:
        EAmeansdf<- meansdf %>% filter(Longitude >= 50 & Longitude <= 130)
        EApts<-st_as_sf(EAmeansdf,coords = c("Longitude", "Latitude"),crs = 4326)
        
        EApts3031 <- st_transform(EApts, 3031)
        bbEA<-st_bbox(EApts3031)
        
        ggplot() +
		    geom_sf(data = EApts3031, aes(color = binPred)) +
		    geom_sf(data = antarctica3031,fill = NA,color = "black",linewidth = 0.8) +
		    scale_color_manual(values = c("white", "yellow", "orange", "red", "purple"),drop = FALSE) +
		    coord_sf(
		        crs = st_crs(3031),
		        xlim = c(bbEA["xmin"] - pad, bbEA["xmax"] + pad),
		        ylim = c(bbEA["ymin"] - pad, bbEA["ymax"] + pad),
		        expand = FALSE
		    ) +
		    labs(title = paste("Habitat Suitability for", spp,"during", seasonVal, "in East Antarctica"),
		        x = "", y = "",color = "Suitability Index") +
		    theme_minimal()
        ggsave(paste0(basepth,"results/visualizations/EastAnt_probPresence_",spp,"_",seasonVal,".png"), width = 10, height = 6)
        
    }
}



thresholds<-seq(0.5,0.9,by=0.1)
for(thr in thresholds){
    for(spp in species){
        for(seasonVal in seasons){
            meansdf<-sppSeasonMeans[[spp]][[seasonVal]]
            pts <- st_as_sf(
                meansdf,
                coords = c("Longitude", "Latitude"),
                crs = 4326
            )
            ggplot(pts) +
                geom_sf(aes(color = meanPred > thr)) +
                coord_sf(crs = st_crs(3031)) +
                scale_color_manual(values = c("FALSE" = "lightgrey", "TRUE" = "blue")) +
                labs(title = paste("Probability of Presence for", spp, "during", seasonVal, "with threshold", thr),
                     x = "", y = "", color = paste("Prob. Presence >", thr)) +
                theme_minimal()
            ggsave(paste0("C:/users/lsalas.INTEGRAL-CORP/git/Truthing_Adult-Juvenile_Emperor/results/visualizations/probPresence_",spp,"_",seasonVal,"_thr",thr,".png"), width = 10, height = 6)
        }
    }
}

for(spp in species){
	for(seasonVal in seasons){
        meansdf<-sppSeasonMeans[[spp]][[seasonVal]]
        pts <- st_as_sf(
			meansdf,
			coords = c("Longitude", "Latitude"),
			crs = 4326
		)

        ggplot(pts) +
			geom_sf(aes(color = meanPred)) +
			coord_sf(crs = st_crs(3031)) +
            scale_color_viridis_c(option = "plasma") +
            labs(title = paste("Mean Probability of Presence for", spp, "during", seasonVal),
                 x = "", y = "", color = "Mean Prob. Presence") +
            theme_minimal()
        ggsave(paste0("C:/users/lsalas.INTEGRAL-CORP/git/Truthing_Adult-Juvenile_Emperor/results/visualizations/meanProbPresence_",spp,"_",seasonVal,".png"), width = 10, height = 6)
    }
}

