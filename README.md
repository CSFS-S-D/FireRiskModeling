FlammapLayers
================
Andy Whelan
2026-12-10

## Creating raster layers for Flammap

We can use lidar and structure from motion (sfm) point clouds from UAV
data collected over forests to estimate fire risk using USFS Flammap.
Flammap needs elevation (digital terrain model \[dtm\]), slope, aspect,
fuel model, canopy cover, canopy height, canopy base height, and canopy
bulk density rasters to estimate a number of fire risk metrics. With a
little extra processing we can create all these layers except fuel model
from point clouds. I’ll load raster and vector layers that are the
primary products of cloud2trees. The fire modeling takes only a few more
steps. I’ll work with the Frisco Backyard data.

``` r
setwd("C:/Users/csfsuser/Colostate/Science & Data - GIS Team Server/PROJECTS/Drone/Frisco_GRFO/")


# Load raster layers we need from drone data and reproject
elevation = rast("OUTPUTS_drone/Products/Cloud2Trees_products/point_cloud_processing_delivery/dtm_1m.tif")
chm = rast("OUTPUTS_drone/Products/Cloud2Trees_products/point_cloud_processing_delivery/chm_0.25m.tif")
trees = vect("OUTPUTS_drone/Products/Vector/ttops_c.gpkg")
```

<br>

We need to download the fuel model data from the Landfire database. The
rlandfire package can help us do that. We’ll also download the landfire
canopy cover data to provide an example to follow for categorization and
display. We found that Flammap is pretty particular about the input
data, so I all the numeric raster data and made sure the canopy cover
raster from our drone data is categorized the same as the landfire
canopy cover data.

``` r
setwd("C:/Users/csfsuser/Colostate/Science & Data - GIS Team Server/PROJECTS/Drone/Github/FireRiskModeling/")
# Get landfire canopy cover and fuel model rasters.  Fuel
# model raster from landfire
rlandfire::viewProducts()
products = c("LF2025_FBFM13")
aoi = as.polygons(ext(elevation), crs = crs(elevation)) |>
    project("epsg:4326") |>
    ext()
email = "andrew.whelan@colostate.edu"
projection = 26913
resolution = 30
save_file = "Landfire/Data/FriscoFM_26913.zip"

resp = landfireAPIv2(products, aoi[c(1, 3, 2, 4)], email, projection,
    resolution, path = save_file)
unzip(save_file, exdir = "Landfire/Data/")
rastFile = dir("Landfire/Data/", pattern = "tif$", full.names = T)

# Canopy cover from landfire
products = c("LF2025_CC")
save_file = "Landfire/Data/FriscoCC_26913.zip"
resp = landfireAPIv2(products, aoi[c(1, 3, 2, 4)], email, projection,
    resolution, path = save_file)
unzip(save_file, exdir = "Landfire/Data/")
```

<br>

I created the canopy cover raster from a canopy height model (chm). One
of cloud2trees standard outputs is a chm, and we typically run
cloud2trees on all our forest management drone mapping data. I copied
some of categories and meta data from the Landfire canopy cover data we
downloaded before.

``` r
rastFile = dir("Landfire/Data/", pattern = "tif$", full.names = T)

# Load data and increase resolution to 10x10 to make better
# use of our drone raster data.
landfire_FM = rast(rastFile[3]) |>
    disagg(3)
landfire_CC = rast(rastFile[4]) |>
    disagg(3)

# Calculate slope and aspect and reproject
slope = terrain(elevation, v = "slope") |>
    project(landfire_CC)
aspect = terrain(elevation, v = "aspect") |>
    project(landfire_CC)
elevation = project(elevation, landfire_CC)

# Make canopy cover layer
chm = classify(chm, matrix(c(NA, 2, 0, 2, 50, 1), ncol = 3, byrow = T))

canopyCover = project(chm, landfire_CC, method = "sum")/16  # (scale to match landfire)
# canopyCover = aggregate(chm, fact=40, fun='sum')/16 #
# (scale to match landfire)
canopyCover = classify(canopyCover, matrix(c(0, 10, 0, 10, 20,
    15, 20, 30, 25, 30, 40, 35, 40, 50, 45, 50, 60, 55, 60, 70,
    65, 70, 80, 75, 80, 90, 85, 90, 100, 95), byrow = T, ncol = 3))

thing = as.data.frame(cats(landfire_CC))
thing[10, ] = data.frame(value = 95, CC_PERCENT = "Tree Cover >= 90 and < 100%",
    Count = NA, R = 20, G = 50, B = 13, RED = 20, GREEN = 50,
    BLUE = 13)

thing$Count = unlist(lapply(c(0, 10, 20, 30, 40, 50, 60, 70,
    80, 90), function(x) {
    length(canopyCover[canopyCover >= x & canopyCover < x + 10])
}))


levels(canopyCover) = thing
coltab(canopyCover) = thing[, c(1, 7, 8, 9)]
```

<br> I created the last three layers, canopy height, canopy base height
(cbh), and canopy bulk density (cbd), using the tree tops vector file
from cloud2trees. It has height and base height information for each
tree that was detected by cloud2trees, and that information can be used
to calculate cbd with a function in the firebehavioR package. Landfire
wants heights in decimeters and crown bulk density in kg/m3 \* 100. I
don’t know what that unit is called. AI says it’s a quintal. Anyway,
that’s why I’m multiplying things. The last thing we need to do is make
sure all the layers are using the same datum and projection and put all
the layers in a stack.

``` r
# treetops from Cloud2Trees to extract crown base height,
# and crown bulk density
canopyHeight = rasterize(trees, canopyCover, field = "tree_height_m",
    fun = "mean") * 10  # (scale to match landfire)
canopyBaseHeight = rasterize(trees, canopyCover, field = "tree_cbh_m",
    fun = "mean") * 10  # (scale to match landfire)
ba = subst(rasterize(trees, canopyCover, field = "basal_area_m2",
    fun = "sum") * 100, NA, 0)  # basal area/ha
height_mean = subst(rasterize(trees, canopyCover, field = "tree_height_m",
    fun = "mean"), NA, 0)  # Mean tree height
tph = subst(rasterize(trees, canopyCover, field = "treeID", fun = "length") *
    100, NA, 0)  # trees per hectare
type = rep("lp", length(values(ba)))
snerf = canFuel(values(ba), values(height_mean), values(tph),
    type)
canopyBulkDensity = ba
values(canopyBulkDensity) = snerf$cbd * 100


# Make a raster stack with all 7 layers
# -----------------------------------------------------------------------------------------
flamStack = c(elevation, slope, aspect, canopyHeight, canopyBaseHeight,
    canopyBulkDensity, canopyCover, landfire_FM)
names(flamStack) = c("elevation", "slope", "aspect", "CH", "CBH",
    "CBD", "CC", "landfire_FM")

# round and make sure these are all integers
for (i in 1:7) {
    values(flamStack[[i]]) = as.integer(round(values(flamStack[[i]])))
}

# get the layer order right and mask.
flamStack = flamStack[[c(1, 2, 3, 8, 7, 4, 5, 6)]] |>
    mask(flamStack$CBH)
writeRaster(flamStack, "Landfire/Outputs/flamStack_nad83_goodRes_ints.tif",
    overwrite = T, gdal = "TFW=YES")
```

<br> <br> <br>

### Modeling with firebehavioR

The firebehavioR package in R allows can model crown fire initiation and
spread, and it turns out all the canopy fuel data it needs are in
flamStack. We need to get the NAs out of canopyBaseHeight and divide by
10 and divide canopyBulk Density by 100 to unscale them from what
Flammap needed. The rest of the inputs we can estimate or get from data
included with the package. Here are the arguments to the model function:

- fsg - a numeric vector of fuel stratum gaps (m)
- u10 - a numeric vector of 10-m open wind speeds (km/hr)
- effm - a numeric vector of effective fine fuel moistures (%)
- sfc - a numeric vector of surface fuel consumed (Mg/ha)
- cbd - a numeric vector of canopy bulk densities (kg/m3)
- id - a numeric vector of spot ignition delays, the time during which a
  given firebrand generates, is transported aloft, and ignites a
  receptive fuelbed (min)

<br>

The package includes surface fuel models data from Anderson (1982),
Scott (1999), and Scott and Burgan (2005). We can add up the surface
fuels from those data to estimate sfc for our model. Mature lodgepole
pine is often fuel model A10 from Anderson, Timber (litter and
understory). For the Scott and Burgan models, it sounds to me like TU5
might be a good fit because of previous heavy MPB activity. Surface
fuels consist of litter, herbaceous fuels, and shrubs, so We’ll just add
all those up for our sfc argument.

``` r
# calculate canopy base height
cbh_mean = subst(canopyBaseHeight, NA, 0)/10
cbd_mean = subst(canopyBulkDensity, NA, 0)/100
cfl_mean = cbd_mean
values(cfl_mean) = snerf$cfl

# Use data included with the package to estimate surface
# fuel. We'll assume all of it gets burned.
surfaceSums = rowSums(fuelModels[, 2:7])

# run the model
initSpread = cfis(fsg = values(cbh_mean), u10 = 10, effm = 10,
    sfc = surfaceSums[["TU5"]], cbd = values(cbd_mean), id = 1)

crownFireProb = replace(cbh_mean, 1:ncell(cbh_mean), as.integer(round(initSpread$mean.1))) |>
    mask(flamStack$CC)
plot(crownFireProb, col = map.pal("bgyr", 100), main = "Crown Fire Probability (%) - Lodgepole")
```

![](README_files/figure-gfm/crown%20fire%20intiation%20and%20spread-1.png)<!-- -->

<br> There are also some aspen stands in the Frisco Backyard. Let’s see
how Crown fire probability looks if we code the fuels for aspen, “low
load broadleaf litter,” model TL2.

``` r
initSpread = cfis(fsg = values(cbh_mean), u10 = 10, effm = 10,
    sfc = surfaceSums[["TL2"]], cbd = values(canopyBulkDensity),
    id = 1)
crownFireProb = replace(cbh_mean, 1:ncell(cbh_mean), as.integer(round(initSpread$mean.1))) |>
    mask(flamStack$CC)
plot(crownFireProb, col = map.pal("bgyr", 100), main = "Crown Fire Probability (%) Aspen")
```

![](README_files/figure-gfm/tl2-1.png)<!-- -->

<br> Not surprisingly, crown fire potential is much lower for the aspen
fuel model. Let’s look at crown rate of spread. I’m going to stick with
Scott and Burgan’s models because they offer more categories thus
flexibility. I’ve set the fuel model to TU5.

``` r
initSpread = cfis(fsg = values(cbh_mean)/10, u10 = 10, effm = 10,
    sfc = surfaceSums[["TU5"]], cbd = values(canopyBulkDensity)/100,
    id = 1)
crownROS = replace(cbh_mean, 1:ncell(cbh_mean), as.integer(round(initSpread$mean.1))) |>
    mask(flamStack$CC)
plot(crownROS, col = map.pal("bgyr", 100), main = "Crown Fire ROS (meters/min) Lodgepole")
```

![](README_files/figure-gfm/cROS-1.png)<!-- -->

<br> \### Rothermel Model

Okay, that was interesting, but firebehavior also has the Rothermel fire
behavior model which takes slope and aspect into consideration, which is
important in mountainous terrain. It’s a more complex model and it needs
a lot more data. The canopy fuels data is mostly drone data. I’ll use
standard fuel models from Anderson (1982) or Scott and Burgan (2005) to
get the rest. I also needed to do some work to map the results back into
a raster layer.

``` r
# make a raster stack 
slope = classify(slope, matrix(c(NA,0), byrow=T, ncol=2))
rothStack = c(cbh_mean, cbd_mean, cfl_mean, slope) |> `names<-`(c("cbh","cbd","cfl", "slope")) |> mask(canopyHeight)

# Get non-NA values in a dataframe.
fire_data = values(rothStack, na.rm=T, dataframe=T)

# Get a list of all values from one raster in the stack so we can map fire risk estimates back to it later.
vs = values(rothStack$slope)

# The surface fuel model has a strong effect on many fire behavior metrics. 
surfaceFuels = fuelModels["TL7",]
fMoisture = fuelMoisture["D1L1",] # Very dry, dead FM and fully cured herb.
crownFuel = data.frame(
  CBD = fire_data$cbd,
  FMC = 100,
  CBH = fire_data$cbh,
  CFL = fire_data$cfl
)
enviro = data.frame(
  slope = fire_data$slope, #na.omit(values(rothStack$slope)),
  windspeed = 60,
  direction = 0,
  waf = 0.2
)

fireB = rothermel(sapply(surfaceFuels, rep, nrow(enviro)), sapply(fMoisture, rep, nrow(enviro)), crownFuel, enviro,
                  rosMult=1.7, cfbForm="sr", folMoist="y")

metric = replace(vs, as.numeric(rownames(fire_data)), fireB$fireBehavior$`Rate of Spread [m/min]`)
ros = rothStack$cbh
values(ros) = metric
plot(ros, main="Rate of Spread [m/min]", col=map.pal("bgyr", 100))
```

![](README_files/figure-gfm/rothermel-1.png)<!-- -->
