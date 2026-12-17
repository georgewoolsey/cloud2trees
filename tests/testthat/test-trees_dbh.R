testthat::test_that("trees_dbh() works pretty well", {
  ## test error message
  testthat::expect_error(
    object = suppressWarnings({
      trees_dbh(
        tree_list = dplyr::tibble(
          treeID = c(1:21)
          , tree_x = rnorm(n=21, mean = 458064, sd = 11)
          , tree_y = rnorm(n=21, mean = 4450074, sd = 11)
          , tree_height_m = seq(3, 34, length.out=21)
        )
        ## , crs = "32613" # took out crs
      )
    })
  )
  ## test error message
  testthat::expect_error(
    object = suppressWarnings({
      trees_dbh(
        tree_list = dplyr::tibble(
          treeID = c(1:21)
          , tree_x = rnorm(n=21, mean = 458064, sd = 11)
          , tree_y = rnorm(n=21, mean = 4450074, sd = 11)
          ## took out tree_height_m
        )
        , crs = "32613"
      )
    })
  )

  # fake tree list
  tree_list <- dplyr::tibble(
      treeID = c(1:21)
      , tree_x = rnorm(n=21, mean = 458064, sd = 11)
      , tree_y = rnorm(n=21, mean = 4450074, sd = 11)
      , tree_height_m = seq(3, 34, length.out=21)
    ) %>%
    sf::st_as_sf(coords = c("tree_x", "tree_y"), crs = 32613)

  # fake training data
  my_dbh_training_data <- dplyr::tibble(
    tree_height_m = seq(3, 33, length.out=44)
    , dbh_cm = seq(8, 66, length.out=44)
  )

  # test local model, no warning
  testthat::expect_no_warning({
    trees_dbh(
      , tree_list = dplyr::filter(
        tree_list
        , tree_height_m>=min(my_dbh_training_data$tree_height_m)
        , tree_height_m<=min(my_dbh_training_data$tree_height_m)
      )
      , dbh_model_local = "rf"
      , dbh_training_data = my_dbh_training_data
    )
  })
  # test local model warning
  testthat::expect_warning({
    local_test <- trees_dbh(
      , tree_list = tree_list # trees outside of prediction range
      , dbh_model_local = "rf"
      , dbh_training_data = my_dbh_training_data
    )
  })
  # test local model fail
  testthat::expect_error({
    trees_dbh(
      , tree_list = tree_list # trees outside of prediction range
      , dbh_model_local = "rf"
      , dbh_training_data = dplyr::rename(my_dbh_training_data,dbh=dbh_cm)
    )
  })
  # test local model fail
  testthat::expect_error({
    trees_dbh(
      , tree_list = tree_list # trees outside of prediction range
      , dbh_model_local = "rf"
      , dbh_training_data = dplyr::rename(my_dbh_training_data,ht=tree_height_m)
    )
  })

  testthat::expect_true("dbh_cm" %in% names(local_test))
  testthat::expect_equal(nrow(local_test), nrow(tree_list))
  testthat::expect_false(any(is.na(local_test$dbh_cm)))

})
