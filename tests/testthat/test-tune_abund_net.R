require(dplyr)
data("sppabund")
some_sp <- sppabund %>%
  dplyr::filter(species == "Species two") %>%
  dplyr::select(-.part2, -.part3)
# Neural networks need predictors on a similar scale
for (v in c("bio12", "elevation", "sand")) {
  some_sp[[v]] <- as.numeric(scale(some_sp[[v]]))
}
net_grid <- expand.grid(
  size = c(4, 8, 12),
  decay = seq(from = 0, to = 0.4, by = 0.1)
)

test_that("tune_abund_net", {
  skip_on_cran()
  set.seed(123)
  tuned_ <- tune_abund_net(
    data = some_sp,
    response = "ind_ha",
    predictors = c("bio12", "elevation", "sand"),
    predictors_f = c("eco"),
    partition = ".part",
    predict_part = TRUE,
    metrics = c("corr_pear", "mae"),
    grid = net_grid,
    n_cores = 1
  )

  dim(tuned_$optimal_combination) %>% expect_equal(c(1, 16))
  expect_true("corr_spear_mean" %in% names(tuned_$performance))
})

test_that("test errors", {
  expect_error(tune_abund_net(
    data = some_sp,
    response = "ind_ha",
    predictors = c("bio12", "elevation", "sand"),
    predictors_f = c("eco"),
    partition = ".part",
    predict_part = TRUE,
    # metrics = c("corr_pear", "mae"),
    grid = grid_0,
    n_cores = 1
  ))

  expect_error(tune_abund_net(
    data = some_sp,
    response = "ind_ha",
    predictors = c("bio12", "elevation", "sand"),
    predictors_f = c("eco"),
    partition = ".part",
    predict_part = TRUE,
    metrics = c("corr_pear", "mae"),
    grid = expand.grid(
      mtryE = seq(from = 2, to = 3, by = 1),
      ntreeE = c(100, 500)
    ),
    n_cores = 1
  ))
})

test_that("incomplete grid", {
  skip_on_cran()
  tuned_ <- tune_abund_net(
    data = some_sp,
    response = "ind_ha",
    predictors = c("bio12", "elevation", "sand"),
    predictors_f = c("eco"),
    partition = ".part",
    predict_part = TRUE,
    metrics = c("corr_pear", "mae"),
    grid = expand.grid(
      # size = c(4, 8, 12),
      decay = seq(from = 0, to = 0.4, by = 0.1)
    ),
    n_cores = 1
  )

  expect_true("size" %in% names(tuned_$optimal_combination))
})
