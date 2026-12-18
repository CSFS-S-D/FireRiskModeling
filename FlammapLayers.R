# Program     FlammapLayers.R
# Purpose     Create raster layer stack for Flammap
# Person      Andy Whelan 
# Date        November 16, 2026
# Modified    December 15, 2026
################################################################################


# Setup
# Libraries
library(terra)
library(rlandfire)
library(firebehavioR)

# Working directory
setwd("C:/Users/csfsuser/Colostate/Science & Data - GIS Team Server/PROJECTS/Drone/Frisco_GRFO")

# Data
# The layers we need are: elevation (DTM), slope, aspect, fuel model, canopy cover (%), 
# canopy height, crown base height, and crown bulk density

# Load raster layers we need from drone data and reproject
elevation = rast("OUTPUTS_drone/Products/Cloud2Trees_products/point_cloud_processing_delivery/dtm_1m.tif")
chm = rast("OUTPUTS_drone/Products/Cloud2Trees_products/point_cloud_processing_delivery/chm_0.25m.tif")
trees = vect("OUTPUTS_drone/Products/Vector/ttops_c.gpkg")

# Directory for landfire stuff
setwd("C:/Users/csfsuser/Colostate/Science & Data - GIS Team Server/PROJECTS/Drone/Github/FireRiskModeling/")
# Get landfire canopy cover and fuel model rasters.
  # Fuel model raster from landfire
  rlandfire::viewProducts()
  products = c("LF2025_FBFM13")
  aoi = as.polygons(ext(elevation), crs=crs(elevation)) |> project("epsg:4326") |> ext()
  email = "andrew.whelan@colostate.edu"
  projection = 26913
  resolution = 30
  save_file = "Landfire/Data/FriscoFM_26913.zip"
  
  resp = landfireAPIv2(products, aoi[c(1,3,2,4)], email, projection, resolution, path=save_file)
  unzip(save_file, exdir="Landfire/Data/")  
  rastFile = dir("Landfire/Data/", pattern="tif$", full.names=T)

  # Canopy cover from landfire
  products = c("LF2025_CC")
  save_file = "Landfire/Data/FriscoCC_26913.zip"
  resp = landfireAPIv2(products, aoi[c(1,3,2,4)], email, projection, resolution, path=save_file)
  unzip(save_file, exdir="Landfire/Data/")  
  rastFile = dir("Landfire/Data/", pattern="tif$", full.names=T)
  
  # Load data and increase resolution to 10x10 to make better use of our drone raster data.
  landfire_FM = rast(rastFile[3]) |> disagg(3)
  landfire_CC = rast(rastFile[4]) |> disagg(3)


# Calculate slope and aspect and reproject
slope = terrain(elevation, v="slope")  |> project(landfire_CC)
aspect = terrain(elevation, v="aspect") |> project(landfire_CC)
elevation = project(elevation, landfire_CC)  

  # Make canopy cover layer
  chm = classify(chm, matrix(c(NA,2,0,2,50,1), ncol=3, byrow=T))

  canopyCover = project(chm, landfire_CC, method="sum")/16 # (scale to match landfire)
  # canopyCover = aggregate(chm, fact=40, fun="sum")/16 # (scale to match landfire)
  canopyCover = classify(canopyCover, matrix(c(0,10,0,
                                                10,20,15,
                                                20,30,25,
                                                30,40,35,
                                                40,50,45,
                                                50,60,55,
                                                60,70,65,
                                                70,80,75,
                                                80,90,85,
                                                90,100,95), byrow=T, ncol=3))
  
  thing = as.data.frame(cats(landfire_CC))
  thing[10,] = data.frame(value=95, CC_PERCENT="Tree Cover >= 90 and < 100%", 
                          Count=NA, R=20, G=50, B=13, RED=20, GREEN=50, BLUE=13)
  
  thing$Count =unlist(lapply(c(0,10,20,30,40,50,60,70,80,90), function(x) {
    length(canopyCover[canopyCover>=x & canopyCover<x+10])
  }))
  
  
  levels(canopyCover) = thing
  coltab(canopyCover) = thing[,c(1,7,8,9)]
  

# treetops from Cloud2Trees to extract crown base height, and crown bulk density

canopyHeight = rasterize(trees, canopyCover, field="tree_height_m", fun="mean")*10 # (scale to match landfire)
canopyBaseHeight = rasterize(trees, canopyCover, field="tree_cbh_m", fun="mean")*10 # (scale to match landfire)
  ba = subst(rasterize(trees, canopyCover, field="basal_area_m2", fun="sum")*100, NA, 0) # basal area/ha
  height_mean = subst(rasterize(trees, canopyCover, field="tree_height_m", fun="mean"), NA, 0) # Mean tree height
  tph = subst(rasterize(trees, canopyCover, field="treeID", fun="count")*100, NA, 0) # trees per hectare
  type = rep("lp", length(values(ba)))
  snerf = canFuel(values(ba), values(height_mean), values(tph), type)
  canopyBulkDensity = ba
  values(canopyBulkDensity) = snerf$cbd*100


# Put the layers together  -----------------------------------------------------------------------------------------
flamStack = c(elevation, slope, aspect, canopyHeight, canopyBaseHeight, canopyBulkDensity, canopyCover, landfire_FM)
names(flamStack) = c("elevation","slope","aspect","CH","CBH","CBD","CC", "landfire_FM")

# round and make sure these are all integers
for(i in 1:7) {
  values(flamStack[[i]]) = as.integer(round(values(flamStack[[i]])))
}

flamStack = flamStack[[c(1,2,3,8,7,4,5,6)]]
flamStack = mask(flamStack, flamStack$CBH)


writeRaster(flamStack, "Landfire/Outputs/flamStack_nad83_goodRes_ints.tif", overwrite=T, gdal="TFW=YES")


################################################################################
###########         Fire risk modeling with firebehavioR    ####################
################################################################################
# calculate canopy base height
cbh_mean = subst(canopyBaseHeight, NA, 0)/10
cbd_mean = subst(canopyBulkDensity, NA, 0)/100
cfl_mean = cbd_mean
values(cfl_mean) = snerf$cfl

# Use data included with the package to estimate surface fuel. We'll assume all of it gets burned.
names(fuelModels)
surfaceSums = rowSums(fuelModels[,2:7])

initSpread = cfis(fsg=values(cbh_mean), u10=10, effm=10, sfc=surfaceSums[["TL7"]]/50, cbd=values(cbd_mean), id=1)

crownFireProb = cbh_mean
values(crownFireProb) = as.integer(round(initSpread$mean.1))
crownFireProb = mask(crownFireProb, flamStack$elevation)
plot(crownFireProb, col=map.pal("bgyr", 100), main="Crown Fire Probability (%) - Lodgepole")





rothStack = c(cbh_mean, cbd_mean, cfl_mean, slope)
names(rothStack) = c("cbh","cbd","cfl", "slope")
rothStack = mask(rothStack, canopyHeight)
#goodOnes = which(!is.na(values(rothStack$slope)))

# Get non-NA values in a dataframe.
fire_data = values(rothStack, na.rm=T, dataframe=T)

# Get a list of all values from one raster in the stack so we can map fire risk estimates
# back to it later.
vs = values(rothStack$cbh)

# Standard fuel data from the package. Ultimately probably from Anderson and Scott and Burgan.
# The fuel model makes a huge difference
surfaceFuels = fuelModels["TU5",]
fMoisture = fuelMoisture["D1L1",] # Very dry, dead FM and fully cured herb.
crownFuel = data.frame(
  CBD = fire_data$cbd,
  FMC = 100,
  CBH = fire_data$cbh,
  CFL = fire_data$cfl
)
enviro = data.frame(
  slope = fire_data$slope, #na.omit(values(rothStack$slope)),
  windspeed = 80,
  direction = 0,
  waf = 0.2
)

fireB = rothermel(sapply(surfaceFuels, rep, nrow(enviro)), sapply(fMoisture, rep, nrow(enviro)), crownFuel, enviro,
                  rosMult=1.7, cfbForm="sr", folMoist="y")

vs = replace(vs, as.numeric(rownames(fire_data)), fireB$fireBehavior$`Rate of Spread [m/min]`)
ros = rothStack$cbh
values(ros) = vs
plot(ros, main="Rate of Spread [m/min]", col=map.pal("bgyr", 100))
summary(fireB$fireBehavior$`Rate of Spread [m/min]`)

