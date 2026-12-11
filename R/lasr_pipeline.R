#' @title Create `lasR` package pipeline to process a las grid tile created via [chunk_las_catalog()]
#'
#' @description
#' Create `lasR` package pipeline to process a las grid tile created via [chunk_las_catalog()]
#'
#' @param processing_grid_num numeric. processing_grid column in the data.frame created via [chunk_las_catalog()]
#' @param process_data data.frame. data.frame created via [chunk_las_catalog()]
#' @param keep_intrmdt logical. this process writes intermediate data to the disk, keep those intermediate files (classfied, normalized, stem las files)?
#' @param dtm_res_m numeric. The desired resolution of the DTM produced in meters.
#' @param chm_res_m numeric. The desired resolution of the CHM produced in meters.
#' @param min_height numeric. Set the minimum height (m) for individual tree detection
#' @param max_height numeric. Set the maximum height (m) for the canopy height model
#' @param noise_level numeric. Choose point cloud noise reduction level 1, 2, or 3. Use a higher noise level for point clouds with more noise
#'    which tend to produce raster outputs with pits or spikes that are too severe to be filled with standard post-processing.
#'    The default level of 2 has similar processing time compared to level to 1
#'    but uses a more broadly applicable noise detection algorithm. Level 3 takes 10-40% longer to process.
#'   * noise_level = 1 uses isolated voxel filter (IVF) with a resolution of 5 voxels and 9 other points to identify noise
#'   * noise_level = 2 uses a single-pass, fine-scale statistical outlier removal (SOR) that primarily targets local noise
#'   * noise_level = 3 uses a muli-pass statistical outlier removal (SOR) that first applies a coarse-scale filter
#'    to find points/clusters far from the main cloud mass and then applies a fine-scale filter to identify local noise
#' @param classify_ground_alg character. The ground classification algorithm
#' to use. Can be "csf" (default) for the Cloth Simulation Filter (see [lasR::classify_with_csf()])
#' or "ptd" for the Progressive TIN densification method (see [lasR::classify_with_ptd()]).
#' @param dtm_dir string. The path of a folder to write the tiled DTM files to.
#' @param chm_dir string. The path of a folder to write the tiled CHM files to.
#' @param classify_dir string. The path of a folder to write the classified .las files to.
#' @param normalize_dir string. The path of a folder to write the normalized .las files to.
#'
#' @references
#' [https://r-lidar.github.io/lasR/index.html](https://r-lidar.github.io/lasR/index.html)
#'
#' @return A `lasR` pipeline answer list
#'
#' @keywords internal
#'
lasr_pipeline <- function(
  processing_grid_num = 1 # will map over this
  # these parameters are meant to be set once
  , process_data
  , keep_intrmdt = F
  , dtm_res_m = 1
  , chm_res_m = 0.25
  , min_height = 2
  , max_height = 70
  , noise_level = 2
  , classify_ground_alg = "csf"
  , dtm_dir = getwd()
  , chm_dir = getwd()
  , classify_dir = getwd()
  , normalize_dir = getwd()
){
  # lasR required
  if(!requireNamespace("lasR", quietly = TRUE)) {
    stop(paste0(
      "Package \"lasR\" must be installed to use this function."
      , "\n"
      , "try `install.packages(\"lasR\", repos = \"https://r-lidar.r-universe.dev\")`"
    ))
  }
  #################################################
  # setup to pass to lasR functions
  #################################################
    # output files
    dtm_file_name <- file.path( dtm_dir, paste0(processing_grid_num,"_dtm_", dtm_res_m, "m.tif") )
    chm_file_name <- file.path( chm_dir, paste0(processing_grid_num,"_chm_", chm_res_m, "m.tif") )
    # files to process
    flist <- process_data %>%
      dplyr::filter(processing_grid == processing_grid_num) %>%
      dplyr::pull(filename)
    # set up catalog
    tile_las_ctg <- lidR::readLAScatalog(flist)
    lidR::opt_chunk_buffer(tile_las_ctg) <- 10
    lidR::opt_chunk_size(tile_las_ctg) <- 0
    # fraction for triangulation
    frac_for_tri <- process_data %>%
      dplyr::filter(processing_grid == processing_grid_num) %>%
      dplyr::pull(pts_m2_factor_ctg) %>%
      .[1]
    # pull accuracy info from data.frame
    normalization_accuracy <- process_data %>%
      dplyr::filter(processing_grid == processing_grid_num) %>%
      dplyr::pull(normalization_accuracy) %>%
      .[1]
    # !!! testing with low point density lidar data revealed that the default pit_fill algorithm was too aggressive
    # ... decrease the lasR::pit_fill Size of the Laplacian filter kernel (integer value, in pixels) for low density point clouds
    lap_size_pts <- process_data %>%
      dplyr::filter(processing_grid == processing_grid_num) %>%
      dplyr::pull(pts_m2) %>%
      .[1]
  #################################################
  # DEFINE ALL lasR pipeline steps
  #################################################
    ###################
    # read with filter
    ###################
      lasr_read_filter <- c(
        lasR::drop_duplicates()
        , lasR::drop_noise()
        # https://www.usgs.gov/ngp-standards-and-specifications/lidar-base-specification-tables
        # filter other noise not represented in lasR::drop_noise()
        # 7 = low-noise
        # 18 = high-noise
        # 20 = ignored ground (typically breakline proximity)
        # 22 = Temporal exclusion (typically nonfavored data in intertidal zones)
        , lasR::drop_class(c(7,18,20,22))
      )
      lasr_read <- lasR::reader( filter =  lasr_read_filter )
    ###################
    # classify
    ###################
      # Classify ground points
      if(tolower(stringr::str_remove_all(classify_ground_alg, "\\s"))[1]=="ptd"){
        # a modified version of the Progressive TIN densification method by Axelsson (2000)
        lasr_classify <- lasR::classify_with_ptd(
          res = 10
          , angle = 30
          , distance = 2
          , filter = lasR::drop_noise()
          , spacing = 0.25
          , class = 2L
        )
      }else{
        # library(RCSF) # for the Cloth simulation filtering (CSF)
        # (Zhang et al 2016) algorithm to classify points
        lasr_classify <- lasR::classify_with_csf(
          slope_smooth = FALSE
          , class_threshold = 0.5
          , cloth_resolution = 0.5
          , rigidness = 2L
          , iterations = 500L
          , time_step = 0.65
          , class = 2L
        )
      }
    ###################
    # denoise
    ###################
      if(as.numeric(noise_level)==1){
        # classify isolated points
        lasr_denoise <-
          lasR::classify_with_ivf(res = 5, n = 9L) +
          lasR::delete_noise()
      }else if(as.numeric(noise_level)==3){
        # classify isolated points
        lasr_denoise <-
          # # coarse-scale filter with 50 neighbors to find points/clusters
          # # statistically far from the main cloud mass
          lasR::classify_with_sor(k =  50, m = 4) +
          lasR::delete_noise() +
          # # fine-scale filter with 15 neighbors and a tighter threshold of 3 sd's
          # # (3-sigma rule) to find outlier points based on local neighborhood
          lasR::classify_with_sor(k =  15, m = 3) +
          lasR::delete_noise()
      }else{
        # classify isolated points
        lasr_denoise <-
          # # fine-scale filter with 15 neighbors and a tighter threshold of 3 sd's
          # # (3-sigma rule) to find outlier points based on local neighborhood
          lasR::classify_with_sor(k =  15, m = 3) +
          lasR::delete_noise()
      }
    ###################
    # write
    ###################
      # write class
      lasr_write_classify <- lasR::write_las(
        ofile = file.path(classify_dir, "*_classify.las")
        , filter = lasR::drop_noise()
        , keep_buffer = F
      )
      # write norm
      lasr_write_normalize <- lasR::write_las(
        filter = lasR::drop_noise()+lasR::drop_z_below(0)  # "-drop_z_below 0 -drop_class 18"
        , ofile = file.path(normalize_dir, "*_normalize.las")
        , keep_buffer = F
      )
  #################################################
  # build lasR pipeline
  #################################################
  if(keep_intrmdt == T){
    # pipeline
      lasr_pipeline_temp <- lasr_read +
        lasr_denoise +
        lasr_classify +
        lasr_write_classify +
        lasr_dtm_norm(
          dtm_file_name = dtm_file_name
          , frac_for_tri = frac_for_tri
          , dtm_res = dtm_res_m
          , norm_accuracy = normalization_accuracy
        ) +
        lasr_write_normalize +
        lasr_chm(
          chm_file_name = chm_file_name
          , chm_res = chm_res_m
          , min_height_m = min_height
          , max_height_m = max_height
          , lap_sz = ifelse(lap_size_pts<20,2,3)
        )
  }else{
    # pipeline
      lasr_pipeline_temp <- lasr_read +
        lasr_denoise +
        lasr_classify +
        lasr_dtm_norm(
          dtm_file_name = dtm_file_name
          , frac_for_tri = frac_for_tri
          , dtm_res = dtm_res_m
          , norm_accuracy = normalization_accuracy
        ) +
        lasr_write_normalize +
        lasr_chm(
          chm_file_name = chm_file_name
          , chm_res = chm_res_m
          , min_height_m = min_height
          , max_height_m = max_height
          , lap_sz = ifelse(lap_size_pts<20,2,3)
        )
  }
  # message
  message(
    "starting point cloud processing to CHM of grid "
    , processing_grid_num
    , " ("
    , process_data %>%
      dplyr::filter(processing_grid == processing_grid_num) %>%
      dplyr::pull(processing_grid_tot_pts) %>%
      .[1] %>%
      scales::comma(accuracy = 1)
    , " pts) at ..."
    , Sys.time()
  )
  # lasR execute
  lasr_ans <- lasR::exec(
    lasr_pipeline_temp
    , on = tile_las_ctg
    , with = list(
      progress = T
    )
  )
  # sleep
  Sys.sleep(3) # sleep to give c++ stuff time to reset
  return(lasr_ans)
}
