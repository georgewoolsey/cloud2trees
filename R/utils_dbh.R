# internal utility functions
# not exported and no .rd documentation generated

################################################################################################################################################
# fn to read any data
################################################################################################################################################
read_any_data <- function(file_path) {
  if(!file.exists(file_path)){
    if(file.exists(file.path(getwd(), file_path))){
      file_path <- file.path(getwd(), file_path)
    }else{
      stop(paste("could not locate file at:\n   ", normalizePath(file_path, mustWork = F)))
    }
  }

  ext <- base::tolower(tools::file_ext(file_path))

  base::switch(
    ext
    , "csv" = suppressWarnings(suppressMessages( readr::read_csv(file_path) ))
    , "tsv" = suppressWarnings(suppressMessages( readr::read_tsv(file_path) ))
    , "txt" = suppressWarnings(suppressMessages( readr::read_delim(file_path) ))
    , "xlsx" = suppressWarnings(suppressMessages( readxl::read_excel(file_path) ))
    , "xls" = suppressWarnings(suppressMessages( readxl::read_excel(file_path) ))
    , "gpkg" = suppressWarnings(suppressMessages( sf::st_read(file_path) ))
    , "shp" = suppressWarnings(suppressMessages( sf::st_read(file_path) ))
    , stop(paste("Unsupported file type:", ext, "\n   either read in data first or use a different file type"))
  )
}
################################################################################################################################################
# fn to set dbh_cm
################################################################################################################################################
cols_set_dbh <- function(df) {
  # diameter check
  if(any(stringr::str_equal(names(df), "dbh_cm"))){
    df <- df %>% dplyr::mutate(dbh_cm = as.numeric(dbh_cm))
  }else if(any(stringr::str_equal(names(df), "dbh_in"))){
    df <- df %>% dplyr::mutate(dbh_cm = as.numeric(dbh_in)*2.54)
  }else if(any(stringr::str_equal(names(df), "DBH_CM"))){
    df <- df %>% dplyr::mutate(dbh_cm = as.numeric(DBH_CM))
  }else if(any(stringr::str_equal(names(df), "DBH_IN"))){
    df <- df %>% dplyr::mutate(dbh_cm = as.numeric(DBH_IN)*2.54)
  }else{
    stop(paste0(
      "the input tree data does not contain the column `dbh_cm` or `dbh_in`"
      , "\n .... at least one of these columns must be present and have data"
    ))
  }

  check_df_cols_all_missing(df = df, col_names = "dbh_cm", all_numeric = T)

  return(df)
}
################################################################################################################################################
# fn to set tree_height_m
################################################################################################################################################
cols_set_height <- function(df) {
  # height check: ACTUALHT
  if(any(stringr::str_equal(names(df), "tree_height_m"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(tree_height_m))
  }else if(any(stringr::str_equal(names(df), "height_m"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(height_m))
  }else if(any(stringr::str_equal(names(df), "ht_m"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(ht_m))
  }else if(any(stringr::str_equal(names(df), "tree_height_ft"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(tree_height_ft)/3.28084)
  }else if(any(stringr::str_equal(names(df), "height_ft"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(height_ft)/3.28084)
  }else if(any(stringr::str_equal(names(df), "ht_ft"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(ht_ft)/3.28084)
  }else if(any(stringr::str_equal(names(df), "TREE_HEIGHT_M"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(TREE_HEIGHT_M))
  }else if(any(stringr::str_equal(names(df), "TREE_HEIGHT_FT"))){
    df <- df %>% dplyr::mutate(tree_height_m = as.numeric(TREE_HEIGHT_FT)/3.28084)
  }else{
    stop(paste0(
      "the input tree data does not contain the column `tree_height_m` or `tree_height_ft`"
      , "\n .... at least one of these columns must be present and have data"
    ))
  }
  check_df_cols_all_missing(df = df, col_names = "tree_height_m", all_numeric = T)

  return(df)
}
################################################################################################################################################
# fn to check exp_factor
# and then expand the data by exp_factor
################################################################################################################################################
cols_check_exp_factor <- function(df) {
  # set it if it exists
  if(any(stringr::str_equal(names(df), "exp_factor"))){
    df <- df %>% dplyr::mutate(exp_factor = as.numeric(exp_factor))
  }else if(any(stringr::str_equal(names(df), "EXP_FACTOR"))){
    df <- df %>% dplyr::mutate(exp_factor = as.numeric(EXP_FACTOR))
  }else{
    return(df)
  }

  # Check for NA ---------------------------------------------------------------
  if(any(is.na(df$exp_factor))) {
    stop(
      "There are missing expansion factors in the provided dataframe.\n"
      , "Use a value >=1 for all tree records if going to provide an `exp_factor` column.\n"
      , "Alternatively, just drop the `exp_factor` column."
    )
  }

  # Check for negative ef ------------------------------------------------------
  if(min(df$exp_factor) < 1) {
      stop("There are `exp_factor` values <1 in the provided data. All expansion factors must be >=1.")
  }

  # expand it by factor
  df <- tidyr::uncount(df, exp_factor)

  return(df)
}


################################################################################################################################################
# fn to prep return data
################################################################################################################################################
get_blank_trees_dbh_return <- function() {
  dplyr::tibble(
    fia_est_dbh_cm = numeric()
    , fia_est_dbh_cm_lower = numeric()
    , fia_est_dbh_cm_upper = numeric()
    , dbh_cm = numeric()
    , is_training_data = logical()
    , dbh_m = numeric()
    , radius_m = numeric()
    , basal_area_m2 = numeric()
    , basal_area_ft2 = numeric()
    , ptcld_extracted_dbh_cm = numeric()
    , ptcld_predicted_dbh_cm = numeric()
  )
}
# get_blank_trees_dbh_return() %>% dplyr::glimpse()
prep_trees_dbh_return <- function(df, local_only = F) {
  if(!any(stringr::str_equal(names(df), "dbh_cm"))){stop("must have `dbh_cm` at a minimum")}
  # fill in missing data if didn't use treels data
  if(!any(stringr::str_equal(names(df), "stem_dbh_cm"))){
    df <- df %>%
      dplyr::mutate(
        stem_dbh_cm = as.numeric(NA)
      )
  }
  if(!any(stringr::str_equal(names(df), "predicted_dbh_cm"))){
    df <- df %>%
      dplyr::mutate(
        predicted_dbh_cm = as.numeric(NA)
      )
  }
  # do all the cleaning
  df <- df %>%
    # bind_rows() lines up columns by name and fills missing fields with NAs without adding any extra rows if the binded data has 0 rows
    dplyr::bind_rows(
      get_blank_trees_dbh_return() %>%
        dplyr::select(dplyr::all_of(
          base::setdiff(
            names(get_blank_trees_dbh_return())
            , names(df)
          )
        ))
    ) %>%
    # now do the cleaning
    dplyr::mutate(
      is_training_data = dplyr::coalesce(is_training_data,FALSE)
      , dbh_m = dbh_cm/100
      , radius_m = dbh_m/2
      , basal_area_m2 = pi * (radius_m)^2
      , basal_area_ft2 = basal_area_m2 * 10.764
      , ptcld_extracted_dbh_cm = stem_dbh_cm
      , ptcld_predicted_dbh_cm = predicted_dbh_cm
    ) %>%
    dplyr::select(-c(stem_dbh_cm, predicted_dbh_cm))
  if(local_only){
    df <- df %>%
      dplyr::select( -dplyr::any_of(c(
        "hey_xxxxxxxxxx"
        , "fia_est_dbh_cm"
        , "fia_est_dbh_cm_lower"
        , "fia_est_dbh_cm_upper"
        , "is_training_data"
        , "ptcld_extracted_dbh_cm"
        , "ptcld_predicted_dbh_cm"
      )))
  }
  return(df)
}


