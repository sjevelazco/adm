# Fit and validate Extreme Gradient Boosting models

Fit and validate Extreme Gradient Boosting models

## Usage

``` r
fit_abund_xgb(
  data,
  response,
  predictors,
  predictors_f = NULL,
  partition,
  hold_out_set = NULL,
  predict_part = FALSE,
  nrounds = 1000,
  max_depth = 5,
  learning_rate = 0.1,
  min_split_loss = 1,
  colsample_bytree = 1,
  min_child_weight = 1,
  subsample = 0.5,
  objective = "reg:squarederror",
  early_stopping = list(cv_strategy = 10, fm_strategy = "median"),
  verbose = TRUE
)
```

## Arguments

- data:

  tibble or data.frame. Database with response, predictors, and
  partition values

- response:

  character. Column name with species abundance.

- predictors:

  character. Vector with the column names of quantitative predictor
  variables (i.e. continuous variables). Usage predictors = c("temp",
  "precipt", "sand")

- predictors_f:

  character. Vector with the column names of qualitative predictor
  variables (i.e. ordinal or nominal variables type). Usage predictors_f
  = c("landform")

- partition:

  character. Column name with training and validation partition groups.

- hold_out_set:

  tibble or data.frame. A hold-out dataset used for evaluation and early
  stopping. This data is never used during the training phase.

- predict_part:

  logical. Save predicted abundance for testing data. Default = FALSE.

- nrounds:

  integer. Max number of boosting iterations. Default is 100.

- max_depth:

  integer. The maximum depth of each tree. Default 5

- learning_rate:

  numeric. The learning rate of the algorithm. Default 0.1

- min_split_loss:

  numeric. Minimum loss reduction required to make a further partition
  on a leaf node of the tree. Default is 1.

- colsample_bytree:

  numeric. Subsample ratio of columns when constructing each tree.
  Default is 1.

- min_child_weight:

  numeric. Minimum sum of instance weight needed in a child. Default is
  1.

- subsample:

  numeric. Subsample ratio of the training instance. Default is 0.5.

- objective:

  character. The learning task and the corresponding learning objective.
  Default is "reg:squarederror", regression with squared loss.

- early_stopping:

  A list containing two elements:

  - `cv_strategy`: Numerical. Specifies the number of rounds without
    improvement before training stops during the cross-validation stage.

  - `fm_strategy`: A vector defining the strategy for the final model:

    - `c("hold_out", n)`: Stops training after `n` rounds without
      improvement, using the `hold_out_set` as the evaluation set.

    - `c("mean")`: Trains the final model using the average number of
      rounds reached across all cross-validation folds.

    - `c("median")`: Uses the median number of rounds from the
      cross-validation stage.

    - `c("max")`: Uses the maximum number of rounds reached in any fold.

    - `c("min")`: Uses the minimum number of rounds reached in any fold.

  if partition = NULL, no early stopping is performed.

- verbose:

  logical. If FALSE, disables all console messages. Default TRUE.

## Value

A list object with:

- model: A "xgb.Booster" class object from xgboost package. This object
  can be used for predicting.

- predictors: A tibble with quantitative (c column names) and
  qualitative (f column names) variables use for modeling.

- performance: Averaged performance metrics (see
  [`adm_eval`](https://sjevelazco.github.io/adm/reference/adm_eval.md)).

- performance_part: Performance metrics for each replica and partition.

- predicted_part: Observed and predicted abundance for each test
  partition.

## Examples

``` r
# \donttest{
require(terra)
require(dplyr)

# Database with species abundance and x and y coordinates
data("sppabund")

# Extract data for a single species
some_sp <- sppabund %>%
  dplyr::filter(species == "Species one") %>%
  dplyr::select(-.part2, -.part3)

# Explore reponse variables
some_sp$ind_ha %>% range()
#> [1]   0.0000 285.2941
some_sp$ind_ha %>% hist()


# Here we balance number of absences
some_sp <-
  balance_dataset(some_sp, response = "ind_ha", absence_ratio = 0.2)

# Fit a XGB model
mxgb <- fit_abund_xgb(
  data = some_sp,
  response = "ind_ha",
  predictors = c("bio12", "elevation", "sand"),
  predictors_f = NULL,
  partition = ".part1",
  nrounds = 200,
  max_depth = 5,
  learning_rate = 0.1,
  min_split_loss = 1,
  colsample_bytree = 0.7,
  min_child_weight = 2,
  subsample = 0.3,
  objective = "reg:squarederror",
  predict_part = TRUE
)
#> Replica number: 1/1
#> -- Partition number 1/3
#> -- Partition number 2/3
#> -- Partition number 3/3

mxgb
#> $model
#> ##### xgb.Booster
#> call:
#>   xgboost::xgb.train(params = list(objective = objective, max_depth = max_depth, 
#>     learning_rate = learning_rate, min_child_weight = min_child_weight, 
#>     subsample = subsample, colsample_bytree = colsample_bytree, 
#>     min_split_loss = min_split_loss, seed = 13), data = dfull, 
#>     nrounds = ifelse(early_stopping$fm_strategy[[1]] == "hold_out", 
#>         yes = nrounds, no = early_stop_interpreter(early_stopping, 
#>             train_observer, nrounds)), evals = fm_evals, verbose = 0, 
#>     early_stopping_rounds = fm_early_stopping)
#> # of features: 3 
#> # of rounds:  20 
#> 
#> $predictors
#> # A tibble: 1 × 5
#>   model response c1    c2        c3   
#>   <chr> <chr>    <chr> <chr>     <chr>
#> 1 xgb   ind_ha   bio12 elevation sand 
#> 
#> $performance
#> # A tibble: 1 × 13
#>   model mae_mean mae_sd corr_spear_mean corr_spear_sd corr_pear_mean
#>   <chr>    <dbl>  <dbl>           <dbl>         <dbl>          <dbl>
#> 1 xgb       22.5  0.806           0.442         0.100          0.347
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear  inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl>  <dbl> <dbl> <dbl>
#> 1 1       1         xgb    21.8      0.447     0.381   3.87 0.827 0.461
#> 2 1       2         xgb    22.3      0.340     0.243 -10.4  1.25  0.195
#> 3 1       3         xgb    23.4      0.540     0.416  -4.32 1.32  0.314
#> 
#> $predicted_part
#> # A tibble: 562 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             13.3     16.8 
#>  2 1       1             20       16.1 
#>  3 1       1             10       13.5 
#>  4 1       1             23.3     16.9 
#>  5 1       1             10       28.0 
#>  6 1       1             10       28.6 
#>  7 1       1             20       14.7 
#>  8 1       1             10        8.38
#>  9 1       1             15       13.8 
#> 10 1       1             10       12.7 
#> # ℹ 552 more rows
#> 
#> $metadata
#> $metadata$plataform
#> [1] "aarch64-apple-darwin23"
#> 
#> $metadata$R_version
#> [1] "R version 4.6.1 (2026-06-24)"
#> 
#> $metadata$run_date
#> [1] "2026-12-01 11:11:55 PST"
#> 
#> $metadata$evals
#> NULL
#> 
#> $metadata$early_stopping_rounds
#> NULL
#> 
#> $metadata$boosted_rounds
#> [1] 20
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$objective
#> [1] "reg:squarederror"
#> 
#> $metadata$hyperparameters$max_depth
#> [1] 5
#> 
#> $metadata$hyperparameters$learning_rate
#> [1] 0.1
#> 
#> $metadata$hyperparameters$min_child_weight
#> [1] 2
#> 
#> $metadata$hyperparameters$subsample
#> [1] 0.3
#> 
#> $metadata$hyperparameters$colsample_bytree
#> [1] 0.7
#> 
#> $metadata$hyperparameters$min_split_loss
#> [1] 1
#> 
#> 
#> $metadata$source_function
#> [1] "fit_abund_xgb"
#> 
#> 
# }
```
