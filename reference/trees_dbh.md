# Estimate DBH for a tree list based on height

`trees_dbh()` uses the input tree list (e.g. as exported by
[`raster2trees()`](https://georgewoolsey.github.io/cloud2trees/reference/raster2trees.md))
with the columns `treeID`, `tree_x`, `tree_y`, and `tree_height_m` to
estimate tree DBH.

A regional model of height estimating DBH is determined by the process:

- Use the TreeMap
  ([`get_treemap()`](https://georgewoolsey.github.io/cloud2trees/reference/get_treemap.md))
  FIA plot data in the area of the tree list to estimate a regional
  height-DBH allometry relationship

- Use the height predicting DBH model built from the FIA data to predict
  DBH based on tree height in the tree list

If training data is provided in `dbh_training_data` (e.g.,
field-measured trees):

- The training data is used to estimate the height-DBH allometry
  relationship and then to predict DBH based on tree height in the tree
  list.

- The data must contain paired tree height (`tree_height_m` or
  `tree_height_ft`) and diameter at breast height (`dbh_cm` or `dbh_in`)
  measurements.

- The data can optionally contain a weighting variable `exp_factor`
  (must be \>=1) which specifies the number of trees per hectare (or per
  acre) that a given tree represents.

- The regional model using FIA plot data is not used.

- The training data provided in `treels_dbh_locations` is not used.

If training data is provided in `treels_dbh_locations` as returned from
[`treels_stem_dbh()`](https://georgewoolsey.github.io/cloud2trees/reference/treels_stem_dbh.md):

- The regional model using FIA plot data is used to filter the DBH
  training data estimated from the point cloud

- The training data is used to estimate the height-DBH allometry
  relationship

- Use the height predicting DBH model built from the point cloud
  training data to predict DBH based on tree height in the tree list

## Usage

``` r
trees_dbh(
  tree_list,
  crs = NA,
  study_boundary = NA,
  dbh_model_regional = "cr",
  dbh_model_local = "cr",
  dbh_training_data = NA,
  treels_dbh_locations = NA,
  boundary_buffer = 50,
  input_treemap_dir = NULL,
  outfolder = tempdir()
)
```

## Arguments

- tree_list:

  data.frame. A data frame with the columns `treeID`, `tree_x`,
  `tree_y`, and `tree_height_m`. If an `sf` class object with POINT
  geometry (see
  [`sf::st_geometry_type()`](https://r-spatial.github.io/sf/reference/st_geometry_type.html)),
  the program will use the data "as-is" and only require the `treeID`
  and `tree_height_m` columns.

- crs:

  character. A crs string as returned from
  [`sf::st_crs()`](https://r-spatial.github.io/sf/reference/st_crs.html)
  or the EPSG code of the x,y coordinates. Defaults to the crs of the
  `tree_list` data if of class "sf".

- study_boundary:

  sf. The boundary of the study are to define the area of the regional
  model. If no boundary given, regional model will be built from
  location of trees in the tree list.

- dbh_model_regional:

  character. The model form used for regional DBH-height allometry based
  on TreeMap FIA training data. Can be `"cr"` for the Chapman-Richards
  formula (default), `"lin"` for a linear function, or `"power"` for a
  power function.

- dbh_model_local:

  character. The model form used for local DBH-height allometry based on
  user-supplied training data in `dbh_training_data` or
  `treels_dbh_locations`. Can be `"cr"` for the Chapman-Richards formula
  (default), `"lin"` for a linear function, or `"rf"` for random forest.

- dbh_training_data:

  data.frame. Optional user-supplied training data (e.g., field-measured
  trees) containing paired tree height (`tree_height_m`) and diameter at
  breast height (`dbh_cm`) measurements. The training data can
  optionally contain a weighting variable `exp_factor` (must be \>=1)
  which specifies the number of trees per hectare (or per acre) that a
  given tree represents. If this training data is provided, local
  DBH-height allometric models will be fit using these observations to
  predict DBH for data in `tree_list`. The local predictions will be
  used instead of the regional FIA model (or the data provided in
  `treels_dbh_locations`).

- treels_dbh_locations:

  sf. Optional return from
  [`treels_stem_dbh()`](https://georgewoolsey.github.io/cloud2trees/reference/treels_stem_dbh.md).
  Must also provide crown polygons (as returned from
  [`raster2trees()`](https://georgewoolsey.github.io/cloud2trees/reference/raster2trees.md))
  in the `tree_list` data as an `sf` class object with POLYGON geometry
  (see
  [`sf::st_geometry_type()`](https://r-spatial.github.io/sf/reference/st_geometry_type.html))
  If a valid file is provided, will make DBH predictions based on this
  training data instead of from the regional model from the FIA data.
  Data in `dbh_training_data` takes precedence over the
  `treels_dbh_locations` data.

- boundary_buffer:

  numeric. The buffer distance (m) applied to `study_boundary` when
  filtering regional FIA plot data from TreeMap.

- input_treemap_dir:

  character. Directory path where the TreeMap raster dataset is stored.
  Run
  [`get_treemap()`](https://georgewoolsey.github.io/cloud2trees/reference/get_treemap.md)
  first if not already downloaded.

- outfolder:

  character. The directory path where the fitted model objects and
  diagnostic outputs will be written.

- dbh_model:

  **\[deprecated\]** Use the `dbh_model_regional` or `dbh_model_local`
  argument instead.

## Value

Returns a spatial data frame of individual trees.

## References

- <https://doi.org/10.2737/RDS-2025-0032> Houtman, Rachel M.;
  Leatherman, Lila S. T.; Zimmer, Scott N.; Housman, Ian W.; Shrestha,
  Abhinav; Shaw, John D.; Riley, Karin L. 2025. TreeMap 2022 CONUS: A
  tree-level model of the forests of the conterminous United States
  circa 2022. Fort Collins, CO: Forest Service Research Data Archive.

- <https://doi.org/10.3390/f13122077> Tinkham et al. (2022). Modeling
  the missing DBHs: Influence of model form on UAV DBH characterization.
  Forests, 13(12), 2077.

## Examples

``` r
 if (FALSE) { # \dontrun{
 library(tidyverse)
 library(tidyverse)
 # example tree list
 tl <- dplyr::tibble(
     treeID = c(1:21)
     , tree_x = rnorm(n=21, mean = 458064, sd = 11)
     , tree_y = rnorm(n=21, mean = 4450074, sd = 11)
     , tree_height_m = seq(3, 34, length.out=21)
   )
 # save our output somewhere (not required)
 outdir <- tempdir()
 # call the function
 tl_dbh <- trees_dbh(tree_list = tl, crs = "32613", outfolder = outdir)
 # what?
 tl_dbh %>% class()
 tl_dbh %>% dplyr::select(dplyr::contains("dbh_cm")) %>% dplyr::glimpse()
 # this is spatial data
 tl_dbh %>% ggplot2::ggplot() + ggplot2::geom_sf(ggplot2::aes(color=dbh_cm))
 # what outputs did we get?
 list.files(outdir)
 # trees_dbh() saved the FIA-measured trees used to train the allometric model
 read.csv(file.path(outdir, "regional_dbh_height_model_training_data.csv")) %>%
   summary()
 # cloud2trees::trees_dbh() saved the actual allometric model
 # let's load and review
 dbh_mod_temp <- readRDS(file.path(outdir, "regional_dbh_height_model.rds"))
 # what is this?
 dbh_mod_temp %>% class()
 # we can draw fit curves with probability bands using the tidybayes package
 library(tidybayes)
 # define our height range to predict and plot over
 dplyr::tibble(
     tree_height_m = seq(from = 0, to = max(tl$tree_height_m), by = 1)
   ) %>%
   tidybayes::add_epred_draws(dbh_mod_temp, ndraws = 2000) %>%
   ggplot2::ggplot(ggplot2::aes(x = tree_height_m)) +
     tidybayes::stat_lineribbon(
       ggplot2::aes(y = .epred, color = "estimate")
       , .width = c(0.5,0.95)
     ) +
     ggplot2::scale_fill_brewer(palette = "Oranges") +
     ggplot2::scale_color_manual(values = c("gray33")) +
     ggplot2::labs(x = "tree ht. (m)", y = "est. tree DBH (cm)", color = "") +
     ggplot2::scale_x_continuous(limits = c(0,NA)) +
     ggplot2::scale_y_continuous(limits = c(0,NA)) +
     ggplot2::theme_light()
 # trees_dbh() can also user-supplied training data (e.g., field-measured trees)
 # to build the DBH-height allometric model
 # fake some training data
 my_dbh_training_data <- dplyr::tibble(
   tree_height_m = seq(3, 33, length.out=44)
   , dbh_cm = seq(8, 66, length.out=44)
 )
 # let's also make our example tree list spatial first
 tl <- tl %>% sf::st_as_sf(coords = c("tree_x", "tree_y"), crs = 32613)
 # trees_dbh() with user-supplied training data to build a local model
 tl_dbh_local <- trees_dbh(
   tree_list = tl
   , dbh_training_data = my_dbh_training_data
   , outfolder = outdir
 )
 # let's check out the DBH-height relationship based on this local data
 ggplot2::ggplot(data = tl_dbh_local) +
   ggplot2::geom_point(
     mapping = ggplot2::aes(x = tree_height_m, y = dbh_cm), size = 3
   )
 # the local model is also saved to the output directory
 local_dbh_mod_temp <- readRDS(file.path(outdir, "local_dbh_height_model.rds"))
 # what is this?
 local_dbh_mod_temp %>% class()
 # define our height range to predict and plot over
 dplyr::tibble(
     tree_height_m = seq(from = 0, to = max(tl$tree_height_m), by = 1)
   ) %>%
   tidybayes::add_epred_draws(local_dbh_mod_temp, ndraws = 2000) %>%
   ggplot2::ggplot(ggplot2::aes(x = tree_height_m)) +
     tidybayes::stat_lineribbon(
       ggplot2::aes(y = .epred, color = "estimate")
       , .width = c(0.5,0.95)
       , lwd = 0.6
     ) +
     ggplot2::scale_fill_brewer(palette = "Blues") +
     ggplot2::scale_color_manual(values = c("gray33")) +
     ggplot2::labs(x = "tree ht. (m)", y = "est. tree DBH (cm)", color = "") +
     ggplot2::scale_x_continuous(limits = c(0,NA)) +
     ggplot2::scale_y_continuous(limits = c(0,NA)) +
     ggplot2::theme_light()
 } # }
```
