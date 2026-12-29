# Fit and validate Random Forest models with exploration of hyper-parameters that optimize performance

Fit and validate Random Forest models with exploration of
hyper-parameters that optimize performance

## Usage

``` r
tune_abund_raf(
  data,
  response,
  predictors,
  predictors_f = NULL,
  fit_formula = NULL,
  partition,
  predict_part = FALSE,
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
#>  mtry = 2 and ntree = 50

tuned_raf
#> $model
#> 
#> Call:
#>  randomForest(formula = formula1, data = data, mtry = mtry, ntree = ntree,      importance = FALSE) 
#>                Type of random forest: regression
#>                      Number of trees: 50
#> No. of variables tried at each split: 2
#> 
#>           Mean of squared residuals: 760.7041
#>                     % Var explained: 0.19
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
#> 1 raf       19.4  0.770           0.316         0.122          0.284
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl> <dbl> <dbl> <dbl>
#> 1 1       1         raf    18.6      0.454     0.415  1.30 0.605 0.687
#> 2 1       2         raf    19.5      0.272     0.156 17.5  0.418 0.374
#> 3 1       3         raf    20.1      0.222     0.280  7.56 0.870 0.322
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1               50      38.8
#>  2 1       1               30      45.8
#>  3 1       1               10      18.0
#>  4 1       1               10      20.2
#>  5 1       1               10      21.6
#>  6 1       1               10      31.0
#>  7 1       1               40      28.9
#>  8 1       1               10      27.2
#>  9 1       1               50      51.1
#> 10 1       1               20      32.4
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
#> [1] "2026-12-29 12:31:29 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12 + elevation + sand + eco
#> <environment: 0x78f0b4ccb8>
#> 
#> $metadata$importance
#> [1] FALSE
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$mtry
#> [1] 2
#> 
#> $metadata$hyperparameters$ntree
#> [1] 50
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_raf"
#> 
#> 
#> $optimal_combination
#>   comb_id mtry ntree model mae_mean    mae_sd corr_spear_mean corr_spear_sd
#> 1  comb_1    2    50   raf 19.43815 0.7450915       0.3118066    0.08163776
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 1      0.3076332    0.0739777   7.272535 5.011927  0.6985193 0.2048592
#>   pdisp_mean  pdisp_sd
#> 1  0.4638368 0.1797956
#> 
#> $all_combinations
#>   comb_id mtry ntree model mae_mean    mae_sd corr_spear_mean corr_spear_sd
#> 1  comb_1    2    50   raf 19.43815 0.7450915       0.3118066    0.08163776
#> 2  comb_2    3    50   raf 20.02471 0.5058856       0.2851196    0.12332619
#> 3  comb_3    2   100   raf 19.54164 0.3909418       0.3197845    0.07320867
#> 4  comb_4    3   100   raf 19.94935 0.5388869       0.3005228    0.08550736
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 1      0.3076332    0.0739777   7.272535 5.011927  0.6985193 0.2048592
#> 2      0.2498147    0.1180546  11.420733 7.266585  0.5137730 0.1567633
#> 3      0.2828297    0.1004277   8.919527 6.775677  0.6241466 0.2863131
#> 4      0.2599456    0.1117606  10.535507 7.658502  0.5525709 0.2932558
#>   pdisp_mean  pdisp_sd
#> 1  0.4638368 0.1797956
#> 2  0.4929852 0.2278816
#> 3  0.4826872 0.1967660
#> 4  0.4986538 0.1994949
#> 
# }
```
