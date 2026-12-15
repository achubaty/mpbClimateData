---
title: "mpbClimate"
author:
  - "Alex M. Chubaty"
  - "Barry J. Cooke"
  - "Eliot J. B. McIntire"
date: "June 3, 2021"
output:
  html_document:
    keep_md: yes
    toc: true
    toc_depth: 3
    toc_float: true
bibliography:
  - bibliography.bib
editor_options:
  chunk_output_type: console
---

# Overview

Get MPB climatic suitability and wind layers.

## Climatic suitability indices

Over the last 20 years, and using four indices of MPB climatic suitability, there appears to be a long-term trend in enhanced MPB survival throughout BC and Alberta (Cooke and Carroll 2017), fuelled by accelerating warmth through the last 20 years.
The effects of temperature on seasonal biology in the US Rocky Mountains have been modelled by Logan et al. (1992).
The Logan suitability index (L) is based on summer temperatures (Logan et al. 2003).
The effects of temperature on winter mortality in the US Rocky Mountains have been modelled by Régnière and Bentz (2007).
In the Canadian context, the many effects of temperature on MPB recruitment in British Columbia have been modelled by Safranyik et al. (1975).
The Safranyik index (S) was subsequently extended to Alberta by Carroll et al. (2004).
Once the MPB had come into Alberta in large numbers in 2006 the Régnière index (R) was field validated in Alberta (Cooke 2009).
The North America-wide outputs of these models under standard climate change scenarios were first presented in Nealis and Peter (2008), and later received peer-review validation through Bentz et al. (2010) and Safranyik et al. (2010).
A composite SLR index (G, the default) takes the geometric mean of these three models. These are described in further detail in Nealis and Peter (2008) and Nealis and Cooke (2014).

![](figures/fig4_Cooke&Carroll_climate_indices.png)

Our simulation models explore 7 MPB climate scenarios (using each of the four indices: S, L, R, G) used as model drivers.
We use the `BioSIM` R package (Fortin et al. 2021) to get MPB SLR data from BioSim software (Régnière et al. 1995) to generate the climate suitability maps \[see Bentz et al. (2010); Logan et al. (2003); Safranyik et al. (2010)).
The values of each of these indices are bound between 0 and 1, and this value is used to scale the vertical shift of the red-top recruitment curve.
All climate maps are projected using a Lambert Conformal Conic projection and cover all of Canada.
Where possible, all data downloads and preprocessing were scripted for reproducibility from raw, original sources.

## Wind speed and direction

We use the `BioSIM` R package (Fortin et al. 2021) to get historical and projected wind data from BioSim software (Régnière et al. 1995), and use these to produce maps of wind speed direction for the month of July for each simulation year.

# Usage

``` r
library(SpaDES.core)

setPaths(modulePath = file.path(".."))
getPaths() # shows where the 4 relevant paths are

times <- list(start = 0, end = 10)

parameters <- list(
  #.progress = list(type = "text", interval = 1), # for a progress bar
  ## If there are further modules, each can have its own set of parameters:
  #module1 = list(param1 = value1, param2 = value2),
  #module2 = list(param1 = value1, param2 = value2)
)
modules <- list("mpbClimateData")
objects <- list()
inputs <- list()
outputs <- list()

mySim <- simInit(times = times, params = parameters, modules = modules,
                 objects = objects)

mySimOut <- spades(mySim)
```

# Parameters

Provide a summary of user-visible parameters.

| paramName | paramClass | default | min | max | paramDesc | cacheKey |
|:---|:---|:---|:---|:---|:---|:---|
| climateScenario | character | RCP45 | NA | NA | The climate scenario to use. One of RCP45 or RCP85. | TRUE |
| cloudCacheFolderID | character | 1225VXvt.... | NA | NA | Google Drive folder ID where cached BioSim windmaps can be retrieved. | TRUE |
| cloudCacheFileIDs | character | 08cbf5d4.... | NA | NA | BioSim windmap cache ids to retrieve from `cloudCacheFolderID`. | TRUE |
| growthCovariates | character | NA | NA | NA | Covariates of MPB growth to make from BioSIM, per year: 'cold_tolerance' (MPB_Cold_Tolerance_Annual, Psurv: % of larvae surviving the winter; Kevan Rastello's coldTolerance), 'smi' (Soil_Moisture_Index_Annual, SMImean). NA: none. See sim\$growthCovariateStacks. | TRUE |
| growthCovariateResolution | numeric | 5000 | 500 | NA | Resolution (m) of the grid the growthCovariates are computed on, with each cell's mean elevation; then interpolated (bilinear) to rasterToMatch. | TRUE |
| growthCovariateYears | integer | NA | 1981 | 2100 | Years of the growthCovariates. NA: start(sim) to end(sim), not past last year. | TRUE |
| suitabilityIndex | character | R | NA | NA | The MPB climatic suitabilty index to use. One of 'S', 'L', 'R', or 'G'. | TRUE |
| usePrerun | logical | TRUE | NA | NA | Should cached or pre-run calls to BioSIM functions be used? | TRUE |
| windMonths | integer | 7 | 1 | 12 | A vector of length 1 or more, indicating the month(s) of the year from which to extract wind data. This should correspond to the months of dispersal | TRUE |
| .maxMemory | numeric | 6e+10 | NA | NA | Used to set the 'maxmemory' raster option. See '?rasterOptions'. | TRUE |
| .plots | character | screen | NA | NA | This describes the simulation time at which the first plot event should occur | TRUE |
| .plotInitialTime | numeric | 0 | 1981 | 2100 | This describes the simulation time at which the first plot event should occur | TRUE |
| .plotInterval | numeric | NA | NA | NA | This describes the simulation time interval between plot events | TRUE |
| .saveInitialTime | numeric | NA | NA | NA | This describes the simulation time at which the first save event should occur | TRUE |
| .saveInterval | numeric | NA | NA | NA | This describes the simulation time interval between save events | TRUE |
| .tempdir | character |  | NA | NA | Temporary (scratch) directory to use for transient files (e.g., GIS intermediates). | TRUE |
| .useCache | logical | FALSE | NA | NA | Should this entire module be run with caching activated? | TRUE |

# Events

Describe what happens for each event type.

## Plotting

Write what is plotted.

## Saving

Write what is saved.

# Data dependencies

## Input data

How to obtain input data, and a description of the data required by the module.
If `sourceURL` is specified, `downloadData("mpbClimateData", "..")` may be sufficient.

| objectName | objectClass | desc | sourceURL |
|:---|:---|:---|:---|
| climateMapRandomize | list | List with 2 elements: srcYears, rmYears. Each of these should be a numeric vector of years (sim$`climateSuitabilityMaps must have layer names that contain the full 4-digit numeric year, e.g., X2010), with 'scrYears' being the pool of years to take data from to use in 'rmYears'. This is intended for cases where future projected climate data is unavailable or corrupt. If TRUE, then it will currently select 2021 as the final year of 'data' and every year beyond that will be randomized |https://drive.google.com/file/d/1u4TpfkVonGk9FEw5ygShY1xiuk3FqKo3/view?usp=sharing                                                                                                          |
|climateMapRandomize |logical         |List with 2 elements: srcYears, rmYears. Each of these should be a numeric vector of years (sim`$climateSuitabilityMaps must have layer names that contain the full 4-digit numeric year, e.g., X2010), with 'scrYears' being the pool of years to take data from to use in 'rmYears'. This is intended for cases where future projected climate data is unavailable or corrupt. If TRUE, then it will currently select 2021 as the final year of 'data' and every year beyond that will be randomized | https://drive.google.com/file/d/1u4TpfkVonGk9FEw5ygShY1xiuk3FqKo3/view?usp=sharing |
| climateMapFiles | character | Vector of filenames correspoding to climate suitablity map layers | https://drive.google.com/file/d/1u4TpfkVonGk9FEw5ygShY1xiuk3FqKo3/view?usp=sharing |
| rasterToMatch | RasterLayer | if not supplied, will default to standAgeMap | NA |
| standAgeMap | RasterLayer | stand age map in study area, default is Canada national stand age map | http://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/canada-forests-attributes_attributs-forests-canada/2001-attributes_attributs-2001/NFI_MODIS250m_2001_kNN_Structure_Stand_Age_v1.tif |
| studyArea | SpatialPolygons | The study area to which all maps will be cropped and reprojected. | NA |

## Output data

Description of the module outputs.

| objectName | objectClass | desc |
|:---|:---|:---|
| climateSuitabilityMaps | RasterStack | A time series of climatic suitablity RasterLayers, each with previx 'X' and the year, e.g., 'X2010' |
| windDirStack | RasterStack | RasterStack of dominant wind direction maps for every location and year in the study area |
| growthCovariateStacks | list | Named list, one SpatRaster per growthCovariates parameter value, layers 'X<year>' (BioSIM's year), aligned with rasterToMatch. NULL without growthCovariates. |
| windSpeedStack | RasterStack | RasterStack of wind speed maps (km/h) for every location and year in the study area |

# Links to other modules

Part of the `LandR_MPB` Mountain Pine Beetle Red Top Model, which evaluates short-run potential for MPB establishment, eruption, and spread.

- `mpbClimateData`
- `mpbMassAttacksData`
- `mpbPine`
- `mpbRedTopSpread`

Future linkages include the `LandR` Biomass suite of modules to simulate/forecast forest vegetation dynamics, and the `fireSense` wildfire simulation model.

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Bentz:2010bs" class="csl-entry">

Bentz, Barbara J, Jacques Régnière, Christopher J Fettig, et al. 2010. “<span class="nocase">Climate Change and Bark Beetles of the Western United States and Canada: Direct and Indirect Effects</span>.” *BioScience* 60 (8): 602–13. <https://doi.org/10.1525/bio.2010.60.8.6>.

</div>

<div id="ref-Carroll:2004rm" class="csl-entry">

Carroll, Allan L, Stephen W Taylor, Jacques Régnière, and Les Safranyik. 2004. “<span class="nocase">Effects of Climate Change on Range Expansion by the Mountain Pine Beetle in British Columbia</span>.” In *Mountain Pine Beetle Symposium: Challenges and Solutions. October 30-31, 2003, Kelowna, British Columbia.*, edited by Terry L Shore, J E Brooks, and J E Stone. Natural Resources Canada.

</div>

<div id="ref-Cooke:2009ow" class="csl-entry">

Cooke, Barry J. 2009. *<span class="nocase">Forecasting mountain pine beetle-overwintering mortality in a variable environment</span>*. Canadian Forest Service, Pacific Forestry Centre.

</div>

<div id="ref-Cooke:2017fem" class="csl-entry">

Cooke, Barry J, and Allan L Carroll. 2017. “<span class="nocase">Predicting the risk of mountain pine beetle spread to eastern pine forests: Considering uncertainty in uncertain times</span>.” *Forest Ecology and Management* 396: 11–25.

</div>

<div id="ref-Fortin:2021" class="csl-entry">

Fortin, Mathieu, Remi Saint-Amant, and Canadian Forest Service. 2021. *BioSIM: ’BioSIM’ Client for Climate Variables*. <https://sourceforge.net/p/mrnfforesttools/biosimclient/wiki/BioSIM-R/>.

</div>

<div id="ref-Logan:2003fr" class="csl-entry">

Logan, Jesse A, Jacques Régnière, and James A Powell. 2003. “<span class="nocase">Assessing the impacts of global warming on forest pest dynamics</span>.” *Frontiers in Ecology and the Environment* 1 (3): 130–37. [https://doi.org/10.1890/1540-9295(2003)001\[0130:ATIOGW\]2.0.CO;2](https://doi.org/10.1890/1540-9295(2003)001[0130:ATIOGW]2.0.CO;2).

</div>

<div id="ref-Nealis:2014re" class="csl-entry">

Nealis, Vince G, and Barry J Cooke. 2014. *<span class="nocase">Risk assessment of the threat of mountain pine beetle to Canada’s boreal and eastern pine forests</span>*. Canadian Council of Forest Ministers. <http://cfs.nrcan.gc.ca/publications?id=35406>.

</div>

<div id="ref-Nealis:2008gc" class="csl-entry">

Nealis, Vince G, and Brian Peter. 2008. *<span class="nocase">Risk assessment of the threat of mountain pine beetle to Canada’s boreal and eastern pine forests</span>*. Information Report. Natural Resources Canada, Canadian Forest Service, Pacific Forestry Centre.

</div>

<div id="ref-Regniere:2007ip" class="csl-entry">

Régnière, Jacques, and Barbara Bentz. 2007. “<span class="nocase">Modeling cold tolerance in the mountain pine beetle, Dendroctonus ponderosae</span>.” *Journal of Insect Physiology* 53 (6): 559–72. <https://doi.org/10.1016/j.jinsphys.2007.02.007>.

</div>

<div id="ref-Regniere:1995BioSim" class="csl-entry">

Régnière, Jacques, Barry J Cooke, and V Bergeron. 1995. *<span class="nocase">BioSIM: a computer-based decision support tool for seasonal planning of pest management activities. User’s manual.</span>* Natural Resources Canada, Canadian Forest Service, Laurentian Forestry Centre.

</div>

<div id="ref-Safranyik:2010ce" class="csl-entry">

Safranyik, Les, Allan L Carroll, Jacques Régnière, et al. 2010. “<span class="nocase">Potential for range expansion of mountain pine beetle into the boreal forest of North America</span>.” *The Canadian Entomologist* 142 (5): 415–42. <https://doi.org/10.4039/n08-CPA01>.

</div>

<div id="ref-Safranyik:1975bk" class="csl-entry">

Safranyik, Les, D M Shrimpton, and H S Whitney. 1975. “<span class="nocase">An interpretation of the interaction between lodgepole pine, the mountain pine beetle, and its associated blue stain fungi in western Canada</span>.” In *Management of Lodgepole Pine Ecosystems Symposium Proceedings*, edited by D M Baumgartner. Washington State University Coop. Extension Service. <http://wfiwc.org/sites/default/files/Safranyik_Shrimpton_Whitney_1975.pdf>.

</div>

</div>
