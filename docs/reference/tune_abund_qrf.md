# Fit and validate Random Forest models with exploration of hyper-parameters that optimize performance

Fit and validate Random Forest models with exploration of
hyper-parameters that optimize performance

## Usage

``` r
tune_abund_qrf(
  data,
  response,
  predictors,
  predictors_f = NULL,
  fit_formula = NULL,
  partition,
  predict_part = FALSE,
  framework = "quantregForest",
  train_quantiles = c(0.5),
  eval_quantile = 0.5,
  grid = NULL,
  metrics = NULL,
  n_cores = 1,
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

- fit_formula:

  formula. A formula object with response and predictor variables (e.g.
  formula(abund ~ temp + precipt + sand + landform)). Note that the
  variables used here must be consistent with those used in response,
  predictors, and predictors_f arguments. Default NULL

- partition:

  character. Column name with training and validation partition groups.

- predict_part:

  logical. Save predicted abundance for testing data. Default = FALSE

- framework:

  character. Package used to fit the quantile random forest, either
  "quantregForest" (default) or "grf"

- train_quantiles:

  numeric. Vector of quantiles estimated during training. Default 0.5

- eval_quantile:

  numeric. Quantile used to evaluate the model. It is added to
  `train_quantiles` if absent. Default 0.5

- grid:

  tibble or data.frame. A dataframe with "mtry" and "ntree" as columns
  and its values combinations as rows. If no grid is provided, function
  will create a default grid combining the next hyperparameters: mtry =
  seq(2, length(predictors), by = 1), ntree = seq(500, 1000, by = 100).
  In case one or more hyperparameters are provided, the function will
  complete the grid with the default values.

- metrics:

  character. Vector with one or more metrics from
  c("corr_spear","corr_pear","mae","pdisp","inter","slope").

- n_cores:

  numeric. Number of cores used in parallel processing.

- verbose:

  logical. If FALSE, disables all console messages. Default TRUE

## Value

A list object with:

- model: A "randomForest" class object from randomForest package. This
  object can be used for predicting.

- predictors: A tibble with quantitative (c column names) and
  qualitative (f column names) variables use for modeling.

- performance: A tibble with selected model's performance metrics
  calculated in adm_eval.

- performance_part: A tibble with performance metrics for each test
  partition.

- predicted_part: A tibble with predicted abundance for each test
  partition.

- optimal_combination: A tibble with the selected hyperparameter
  combination and its performance.

- all_combinations: A tibble with all hyperparameters combinations and
  its performance.

## Examples

``` r
# \donttest{
require(dplyr)

# Database with species abundance and x and y coordinates
data("sppabund")

# Select data for a single species
some_sp <- sppabund %>%
  dplyr::filter(species == "Species two") %>%
  dplyr::select(-.part2, -.part3)

# Explore response variables
some_sp$ind_ha %>% range()
#> [1]   0.0000 186.8627
some_sp$ind_ha %>% hist()


# Here we balance number of absences
some_sp <-
  balance_dataset(some_sp, response = "ind_ha", absence_ratio = 0.2)

# A small subset keeps this example fast
set.seed(1)
some_sp <- some_sp[sort(sample(nrow(some_sp), 200)), ]

# Create a grid
raf_grid <- expand.grid(
  mtry = 2:3,
  ntree = c(50, 100),
  stringsAsFactors = FALSE
)

# Tune a RAF model
tuned_raf <- tune_abund_raf(
  data = some_sp,
  response = "ind_ha",
  predictors = c("bio12", "elevation", "sand"),
  predictors_f = c("eco"),
  partition = ".part1",
  predict_part = TRUE,
  metrics = c("corr_pear", "mae"),
  grid = raf_grid,
  n_cores = 1
)
#> Using provided grid.
#> Searching for optimal hyperparameters...
#> 
#> Fitting the best model...
#> Formula used for model fitting:
#> ind_ha ~ bio12 + elevation + sand + eco
#> Replica number: 1/1
#> -- Partition number 1/3
#> -- Partition number 2/3
#> -- Partition number 3/3
#> The best model was achieved with: 
#>  mtry = 2 and ntree = 100

tuned_raf
#> $model
#> 
#> Call:
#>  randomForest(formula = formula1, data = data, mtry = mtry, ntree = ntree,      importance = FALSE) 
#>                Type of random forest: regression
#>                      Number of trees: 100
#> No. of variables tried at each split: 2
#> 
#>           Mean of squared residuals: 707.0375
#>                     % Var explained: 7.23
#> 
#> $predictors
#> # A tibble: 1 × 6
#>   model response c1    c2        c3    f    
#>   <chr> <chr>    <chr> <chr>     <chr> <chr>
#> 1 raf   ind_ha   bio12 elevation sand  eco  
#> 
#> $performance
#> # A tibble: 1 × 13
#>   model mae_mean mae_sd corr_spear_mean corr_spear_sd corr_pear_mean
#>   <chr>    <dbl>  <dbl>           <dbl>         <dbl>          <dbl>
#> 1 raf       19.6  0.809           0.321         0.169          0.243
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear  inter  slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl>  <dbl>  <dbl> <dbl>
#> 1 1       1         raf    19.2      0.398    0.336   9.25  0.384  0.875
#> 2 1       2         raf    20.5      0.127    0.0180 26.7   0.0500 0.360
#> 3 1       3         raf    19.0      0.437    0.375   0.325 1.13   0.333
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1               50      39.8
#>  2 1       1               30      33.3
#>  3 1       1               10      13.5
#>  4 1       1               10      13.6
#>  5 1       1               10      18.9
#>  6 1       1               10      33.7
#>  7 1       1               40      36.9
#>  8 1       1               10      27.7
#>  9 1       1               50      44.9
#> 10 1       1               20      31.4
#> # ℹ 190 more rows
#> 
#> $metadata
#> $metadata$plataform
#> [1] "aarch64-apple-darwin23"
#> 
#> $metadata$R_version
#> [1] "R version 4.6.1 (2026-06-24)"
#> 
#> $metadata$run_date
#> [1] "2026-12-01 11:13:24 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12 + elevation + sand + eco
#> <environment: 0x79704a82e0>
#> 
#> $metadata$importance
#> [1] FALSE
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$mtry
#> [1] 2
#> 
#> $metadata$hyperparameters$ntree
#> [1] 100
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_raf"
#> 
#> 
#> $optimal_combination
#>   comb_id mtry ntree model mae_mean    mae_sd corr_spear_mean corr_spear_sd
#> 3  comb_3    2   100   raf 19.13268 0.5864715       0.3619128      0.144915
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 3      0.2808362    0.1739881   9.009066  13.4935  0.6524305 0.5907098
#>   pdisp_mean  pdisp_sd
#> 3  0.5120321 0.2978987
#> 
#> $all_combinations
#>   comb_id mtry ntree model mae_mean    mae_sd corr_spear_mean corr_spear_sd
#> 1  comb_1    2    50   raf 19.71475 1.1647002       0.3066429     0.1227777
#> 2  comb_2    3    50   raf 20.12145 0.9845544       0.2776492     0.1637781
#> 3  comb_3    2   100   raf 19.13268 0.5864715       0.3619128     0.1449150
#> 4  comb_4    3   100   raf 19.38091 1.3802609       0.3331617     0.1508366
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 1      0.2182751    0.1663740  12.692807 12.14811  0.4902388 0.4712930
#> 2      0.2130042    0.2066355  13.839941 13.44106  0.4240080 0.4836241
#> 3      0.2808362    0.1739881   9.009066 13.49350  0.6524305 0.5907098
#> 4      0.2541784    0.2068606  10.821579 14.79209  0.5621626 0.5944748
#>   pdisp_mean  pdisp_sd
#> 1  0.4863182 0.2171073
#> 2  0.5359699 0.2531615
#> 3  0.5120321 0.2978987
#> 4  0.5159222 0.2610838
#> 
# }
```
