require(tidyverse)
library(raster)
library(rasterVis)
library(rJava)
library(usdm)
library(ENMeval)
library(maps)
library(mapdata)
library(dismo)  
library(maptools)
library(jsonlite)
library(rworldmap)
library(RColorBrewer)
library(doParallel)
library(readxl)
library(tmap)
library(ENMTools)
library(forcats)
library(hrbrthemes)
library(viridis)
library(multcompView)
library(visreg)
library(jtools)
library(caret)
library(CoordinateCleaner)

registerDoParallel()
getDoParWorkers() 

setwd("D:/PROJECTS/TEAMAP")

### TRUE SKILL STATISTIC TEST FUNCTION #####
#to be able to run this script you need to have told the Maxent model to produce background predictions. If you are running MaxEnt in R this means putting the argument (after "args") "writebackgroundpredictions=true" as true not false. 

#FUNCTION CODE
TSS_calculations <- function (sample_clog, prediction_clog, n, th) {
  
  xx <- sum(sample_clog > th)
  yy <- sum(prediction_clog > th)
  xxx <- sum(sample_clog < th)
  yyy <- sum(prediction_clog < th)
  
  ncount <- sum(xx,yy,xxx,yyy)
  
  overallaccuracy <- (xx + yyy)/ncount 
  sensitivity <- xx / (xx + xxx)
  specificity <- yyy / (yy + yyy)
  tss <- sensitivity + specificity - 1
  
  #kappa calculations
  a <- xx + xxx
  b <- xx + yy
  c <- yy + yyy
  d <- xxx + yyy
  e <- a * b
  f <- c * d
  g <- e + f
  h <- g / (ncount * ncount)
  hup <- overallaccuracy - h
  hdown <- 1 - h
  
  kappa <- hup/hdown
  Po <- (xx + yyy) / ncount
  Pe <- ((b/ncount) * (a/ncount)) + ((d/ncount) * (c/ncount))
  Px1 <- Po - Pe
  Px2 <- 1 - Pe
  Px3 <- Px1/Px2
  
  tx1 <- xx + yyy
  tx2 <- 2 * a * c
  tx3 <- a - c
  tx4 <- xx - yyy
  tx5 <- ncount * (( 2 * a ) - tx4)
  tx6 <- ncount * tx1
  
  kappamax <- (tx6 - tx2 - (tx3 * tx4)) / ((tx5 - tx3) - (tx3 * tx4))
  
  return(tss) #returns the TSS value alone to an object file
  
  #cat(" Maxent results for model with\n",a,"training sample predictions\n",c ,"background predictions\n\n TSS value:        ", tss,"\n Overall accuracy: ",overallaccuracy,"\n Sensitivity:      ",sensitivity,"\n Specificity:      ",specificity,"\n Kappa:            ",kappa,"\n Kappa max:        ",kappamax)
  
}


#### READ IN AND PROCESS INPUT FILES ####

#species points
teaspp <- read.csv("D:/PROJECTS/TEAMAP/DATA/TEA_30s_woody_successful_spp_occurrences_clean_noIAS_allsources_14062023.csv")
head(teaspp)
spnames <- data.frame(unique(teaspp$Species))

#

# Convert the occurrence data to a SpatialPoints object
coordinates(teaspp) <- c("longmid", "latmid")
proj4string(teaspp) <- CRS("+proj=longlat +datum=WGS84 +no_defs")

# Create a raster object with a specified extent and resolution
raster_template <- raster(extent(65.99986, 156.0082, -16.00014, 36.00819), resolution = 0.008333333, crs = "+proj=longlat +datum=WGS84 +no_defs")

# Convert the occurrence data to a raster using the template
species_raster <- rasterize(teaspp, raster_template, field = 1, fun = "count")

# Plot to check
plot(species_raster)

# Save the species raster as a TIFF file
writeRaster(species_raster, "TEA_allspecies_raster.tif", format = "GTiff", datatype = "INT2S")

# plot the points
par(mfrow=c(1,1))
wrld_simpl <- getMap(resolution = "low")
plot(wrld_simpl, xlim=c(65,160), ylim=c(-16, 38), axes=TRUE, col="light yellow")
points(teaspp$longmid, teaspp$latmid, col="maroon", pch=20, cex=0.5) #cleaned 

# count occurrences per species to determine which ones can be modeled
tally5min <- as.data.frame(table(teaspp$Species))
tally5min

sp15up <- filter(tally5min, Freq >=15) #3355 spp.
sp20up <- filter(tally5min, Freq >=20) #3193 spp
sp30up <- filter(tally5min, Freq >=30) #2899 spp.

#environmental layers
#bioclim
# Set the directory containing the tif files
dir_path <- "D:/DATA/GIS_Layers/CHELSA_BIOCLIM_v2/chelsa bio maps"

# Get a list of all the tif files in the directory
tif_files <- list.files(path = dir_path, pattern = ".tif$", full.names = TRUE)

# Read in all the tif files as a stack
bioclim <- stack(tif_files)

#rename 
names(bioclim) <- c("bio01", "bio02", "bio03", "bio04", "bio05","bio06","bio07","bio08","bio09","bio10","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")

#aridity
aridity <- raster("D:/DATA/GIS_Layers/Global_Aridity_PET/Global-AI_ET0_annual_v3/ai_v3_yr.tif")
plot(aridity)
mask1 <- bioclim$bio01 * 0
plot(mask1)
writeRaster(mask1, filename = "D:/DATA/GIS_Layers/Global_Aridity_PET/Bioclim_Mask1.tif")

aridity <- resample(aridity, mask1, method = "bilinear")
aridity <- mask(aridity, mask1)
aridity <- aridity * 0.0001
par(mfrow=c(1,2))
plot(aridity); plot(bioclim$bio01)

bioclim <- stack(bioclim, aridity)
names(bioclim)
names(bioclim)[20] <- "aridity"

#soils
dir_path <- "D:/DATA/GIS_Layers/Soil_GIS_Layers/SoilGrids/TEA ISRIC 1km"

# Get a list of all the tif files in the directory
tif_files <- list.files(path = dir_path, pattern = ".tif$", full.names = TRUE)

# Read in all the tif files as a stack
soils <- stack(tif_files)

#add Nitrogen
soilN <- raster("D:/DATA/GIS_Layers/Soil_GIS_Layers/SoilGrids/TEA ISRIC 1km/nitrogen_15-30cm_mean_1000_WGS84.tif")
plot(soilN) #to check

#stack soil layers together
soils <- stack(soils, soilN)
soils <- mask(soils, bioclim$bio01) #to remove NA values (oceans) in soils completely
plot(soils)

#rename
names(soils) <- c("bedrock_depth", "bulk_density", "cec_15cm", "cec_30cm", "clay_15cm", "clay_30cm", "orgC_15cm", "orgC_30cm", "soilpH_15cm", "soilpH_30cm", "silt_15cm", "silt_30cm", "sand_15cm", "sand_30cm", "soilN")

#save to disk for later
writeRaster(soils, filename="TEA_all_soils_stack_30s_WGS84.tif", overwrite=T)

#read back in processed soil stack
soils <- brick("TEA_all_soils_stack_30s_WGS84.tif")
names(soils) <- c("bedrock_depth", "bulk_density", "cec_15cm", "cec_30cm", "clay_15cm", "clay_30cm", "orgC_15cm", "orgC_30cm", "soilpH_15cm", "soilpH_30cm", "silt_15cm", "silt_30cm", "sand_15cm", "sand_30cm", "soilN")

soils <- dropLayer(soils, c("cec_15cm", "clay_15cm", "orgC_15cm", "soilpH_15cm", "silt_15cm", "sand_15cm", "soilN"))
soils <- resample(soils, mask1, method = "bilinear")
soils <- mask(soils, mask1)

# stack together

predictors <- stack(bioclim, soils)
names(predictors)

# align NAs across all layers
predictors <- mask(predictors, calc(predictors,fun = sum))
par(mfrow=c(1,1))
plot(predictors$sand_30cm)

writeRaster(predictors, filename = "D:/PROJECTS/TEAMAP/DATA/TEA_climsoil_all_predictors_30s_20102023.tif")

## Compute correlations to remove highly correlated layers

x3 <- sampleRandom(predictors$bio01, size=500000, na.rm=T, asRaster=T)
x3.xy <- as.data.frame(x3, xy = T, na.rm = T)
x3.df <- raster::extract(predictors, x3.xy[,1:2], method = "simple", fun = "mean", na.rm = T, df = T)
x3.df <- as.data.frame(x3, xy=F, na.rm=T)
x3.df2 <- x3.df[,-1]
x3.cor <- cor(x3.df2, method="spearman") 
write.csv(x3.cor, file = "TEA_climsoil_all_predictors_30s_20102023_cor.csv", row.names = F) # similar correlation results from previous run

#save this layer for the model training
tea500 <- x3
writeRaster(x3, filename = "TEA_500K_samplepts2.tif", overwrite= T)

#perform correlation on soils using the same sampling points 
samples <- x[,1]

x3 <- raster::extract(soils, samples)
x3.cor <- cor(x3, method="spearman", use = "pairwise.complete.obs")
write.csv(x3.cor, file = "x3_cor2.csv", row.names = T)

#Evaluate correlation, then choose which ones to retain 

# Remove the highly correlated layers from the raster stack
predictors <- dropLayer(predictors, c("bio02", "bio05", "bio06", "bio08", "bio09", "bio10", "bio11", "bio12", "bio14", "bio16", "bio17", "bio18", "bulk_density", "orgC_30cm", "silt_30cm"))
names(predictors) #to check
writeRaster(predictors, filename = "D:/PROJECTS/TEAMAP/DATA/TEA_climsoil_predictors_lean_30s_20102023.tif")

## Combine species_raster with the sampling raster for modeling
tea500 <- x3
tea500[!is.na(tea500)] <- 1
tea500[is.na(tea500)] <- 0
plot(tea500)

species_raster <- raster("TEA_allspecies_raster.tif")
species_raster[!is.na(species_raster)] <- 1
species_raster[is.na(species_raster)] <- 0
plot(species_raster)

predictors_mask <- species_raster + tea500
predictors_mask[predictors_mask==2] <- 1
plot(predictors_mask)
predictors_mask <- mask(predictors_mask, predictors$bio01)
writeRaster(predictors_mask, filename = "TEA500k_allspecies_sample_mask_20102023.tif", overwrite=T, datatype="INT2S")
predictors_mask[predictors_mask==0] <- NA

# Prepare layers for modeling
#mask out predictors for modeling only
predictors_model <- mask(predictors, predictors_mask)
predictors_model
plot(predictors_model$bio01)
writeRaster(predictors_model, filename = "D:/PROJECTS/TEAMAP/DATA/TEA_climsoil_predictors_lean_30s_masked_20102023.tif")

#read back in (if running again)
predictors <- brick("D:/PROJECTS/TEAMAP/DATA/TEA_climsoil_predictors_lean_30s_20102023.tif")
names(predictors) <- c("bio01"   ,      "bio03"    ,     "bio04"    ,     "bio07"    ,     "bio13"   ,      "bio15"      ,   "bio19"  ,       "aridity", "bedrock_depth" ,"cec_30cm"   ,   "clay_30cm"   ,  "soilpH_30cm" ,  "sand_30cm")

predictors_model <- brick("D:/PROJECTS/TEAMAP/DATA/TEA_climsoil_predictors_lean_30s_masked_20102023.tif")
names(predictors_model) <- c("bio01"   ,      "bio03"    ,     "bio04"    ,     "bio07"    ,     "bio13"   ,      "bio15"      ,   "bio19"  ,       "aridity", "bedrock_depth" ,"cec_30cm"   ,   "clay_30cm"   ,  "soilpH_30cm" ,  "sand_30cm" )

### MAXENT MODELING #### 
set.seed(123)
sp.name <- "Shorea albida"
sp.occ <- filter(teaspp, Species == sp.name)    
sp.occ <- as.data.frame(sp.occ)

head(sp.occ)
summary(sp.occ)

sp.occ <- clean_coordinates(sp.occ, lon = "longmid", lat = "latmid",
                             species = "Species", tests = "outliers", 
                             outliers_method = "quantile", outliers_mtp = 5, 
                             outliers_size = 7, value = "spatialvalid",
                             verbose = TRUE, report = FALSE)
summary(sp.occ)
sp.occ <- filter(sp.occ, .summary=="TRUE") #remove false coordinates based on CCtest
summary(sp.occ)

sp.occ <- dplyr::select(sp.occ, longmid, latmid)
head(sp.occ)


# MAXENT run 
setwd("D:/PROJECTS/TEAMAP/MAXENT_RESULTS")

sp.model <- maxent(
  x=predictors_model,
  p=sp.occ,
  J = TRUE,
  path=paste0(sp.name,"_2"),
  burnin=5000,
  nbg=10000,
  args=c(
    'betamultiplier=1',
    'noautofeature',
    'linear',
    'quadratic',
    'hinge',
    'noproduct',
    'nothreshold',
    'writebackgroundpredictions=true',
    'doclamp',
    'threads=3',
    'responsecurves=true',
    'jackknife=true',
    'askoverwrite=true',
    'removeduplicates=true',
    'replicatetype=bootstrap',
    'outputformat=Cloglog',
    'replicates=3',
    'maximumiterations=500000'
  )
)

# Compile AUC and TSS results

for (i in 0:2) { 
  
  #read in the background predictions
  backgroundpredictions <- read.csv(paste0(sp.name, "/species_", i,"_backgroundPredictions.csv"))
  
  #we need the last column so will set the number as x
  x <- length(backgroundpredictions)
  
  #extract the cloglog/logistic results
  backgroundclog <- backgroundpredictions[,x]
  
  #now read in the sample predictions for testing
  samplepredictions <- read.csv(paste0(sp.name,"/species_",i,"_samplePredictions.csv"))
  
  #we need the last column again of logistic or cloglog predictions so set a second x
  x2 <- length(samplepredictions)
  
  #extract the cloglog/logistic results for sample
  sampleclog <- samplepredictions[,x2]
  
  #set n the number of pseudoabsences used for background predictions by MaxEnt
  n <- 10000
  
  #read in maxent results
  maxres <- read.csv(paste0(sp.name,"/maxentResults.csv"))
  
  
  ### Set the threshold rule here
  th <- maxres[i+1,"Minimum.training.presence.Cloglog.threshold"]
  
  #run the function, the input values are the sampleclog values, then the background clog values, the sample number for the pseudo absences and then threshold value
  ts <- TSS_calculations(sampleclog,backgroundclog,n,th)
  
  if (i==0) {
    tss.df <- ts
  } else {
    tss.df <- rbind(tss.df, ts)
  }
  
}

tss.df <- as.data.frame(tss.df)
tss.df[4,1] <- summarise(tss.df, avg = mean(V1))

results.df <- cbind(maxres[,1], maxres[,6], tss.df)
colnames(results.df) <- c("Replicate", "Training.AUC", "TSS")
results.df

#setwd("D:/PROJECTS/Rafflesia_SDM")
write.csv(results.df, file = paste0(sp.name,"/",sp.name,"_Maxent_AUC_TSS_results.csv"), row.names = F)


getwd()
# predict to entire dataset
sp.pred.map <- predict(object=sp.model,
                       x=predictors,
                       #filename=paste0(sp.name,"/",sp.name,"_R"), #maybe you don't need to write the replicates?
                       na.rm=TRUE,
                       #format='GTiff',
                       #overwrite=TRUE,
                       doclamp= TRUE)

sp.pred.map.ave <- calc(sp.pred.map,
                        fun = mean,
                        na.rm = T)
                        #filename=paste0(sp.name,"/",sp.name,"_ave"),
                        #format='GTiff',
                        #overwrite=T)

sp.pred.map2 <- sp.pred.map * 10000
sp.pred.map.ave2 <- sp.pred.map.ave * 10000


plot(sp.pred.map.ave); plot(sp.pred.map.ave2)
writeRaster(sp.pred.map2, filename = paste0(sp.name,"/",sp.name,"_R_int.tif"), datatype = "INT2U", overwrite=T)
writeRaster(sp.pred.map.ave2, filename = paste0(sp.name,"/",sp.name,"_R_int_ave.tif"), datatype = "INT2U")

#create binary maps
#extract the minimum training presence threshold
d <- as.data.frame(sp.model@results)
a <- d["Minimum.training.presence.Cloglog.threshold", "species (average)"] * 10000
a <- d["X10.percentile.training.presence.Cloglog.threshold", "species (average)"] * 10000

a <- 5000

#create matrix for reclassification
#n <- c(0,a,0,a,1,1)
n <- c(0,a,0,a,10000,1)
binmat <- matrix(n, ncol=3, byrow=T)
binmat

#reclassify current map
sp.pred.map.bin <- reclassify(x=sp.pred.map.ave2, 
                              rcl=binmat) 
                              #filename=paste0(sp.name,"/",sp.name,"_currentEnv_bin_ave_int"), 
                              #format="GTiff",
                              #overwrite=T)


windows()
par(mfrow=c(1,2))
plot(sp.pred.map.ave2, main="Predicted Suitability")
points(sp.occ$longmid, sp.occ$latmid, pch="+", cex=0.5)
plot(sp.pred.map.bin, main="Binary", legend=F)
#points(sp.occ$lon, sp.occ$lat, pch="+", cex=0.5)















#################################

# ENMEval 

rm <- seq(from =1, to = 5, by = 0.5)
tune.args <- list(fc=c("L", "LQ", "LQH", "LQHP", "LQHPT", "H"), rm=rm)

#if occurrence points are more than 25 (see ENMEval vignette)
enmeval_results <- ENMevaluate(occs = sp.occ, 
                               envs = predictors, 
                               method = "block", 
                               n.bg=10000,  
                               algorithm ='maxent.jar',
                               tune.args = tune.args, 
                               parallel = T, 
                               numCores = 6,
                               taxon.name = sp.name)

#if occurrence points are less than or equal to 25
enmeval_results <- ENMevaluate(occs = sp.occ, 
                               envs = predictors, 
                               method="jackknife", 
                               n.bg = 10000,  
                               algorithm ='maxent.jar',
                               tune.args = tune.args,
                               parallel = T, 
                               numCores = 6,
                               taxon.name = sp.name)
#?ENMeval

#enmeval_results@results 
#find the model that has the lowest delta AICc

write.csv(enmeval_results@results, paste0(sp.name,"_6reps_enmeval_results_30s.csv"), row.names = F)

