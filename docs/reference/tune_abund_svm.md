# Fit and validate Support Vector Machine models with exploration of hyper-parameters that optimize performance

Fit and validate Support Vector Machine models with exploration of
hyper-parameters that optimize performance

## Usage

``` r
tune_abund_svm(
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

  logical. Save predicted abundance for testing data. Default is FALSE.

- grid:

  tibble or data.frame. A dataframe with "kernel", "sigma", "C" as
  columns and its values combinations as rows. If now grid is provided,
  funcion will create a default grid combining the next hyperparameters:
  C = seq(0.2, 1, by = 0.2), sigma = "automatic", kernel = c("rbfdot",
  "laplacedot"). In case one or more hyperparameters are provided, the
  function will complete the grid with the default values.

- metrics:

  character. Vector with one or more metrics from
  c("corr_spear","corr_pear","mae","pdisp","inter","slope").

- n_cores:

  numeric. Number of cores used in parallel processing.

- verbose:

  logical. If FALSE, disables all console messages. Default TRUE

## Value

A list object with:

- model: A "ksvm" class object from kernlab package. This object can be
  used for predicting.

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
  dplyr::filter(species == "Species one") %>%
  dplyr::select(-.part2, -.part3)

# Explore response variables
some_sp$ind_ha %>% range()
#> [1]   0.0000 285.2941
some_sp$ind_ha %>% hist()


# Here we balance number of absences
some_sp <-
  balance_dataset(some_sp, response = "ind_ha", absence_ratio = 0.2)

# A small subset keeps this example fast
set.seed(1)
some_sp <- some_sp[sort(sample(nrow(some_sp), 200)), ]

# Create a grid
svm_grid <- expand.grid(
  sigma = "automatic",
  C = c(0.5, 1),
  kernel = c("rbfdot", "laplacedot"),
  stringsAsFactors = FALSE
)

# Tune a SVM model
tuned_svm <- tune_abund_svm(
  data = some_sp,
  response = "ind_ha",
  predictors = c("bio12", "elevation", "sand"),
  predictors_f = c("eco"),
  partition = ".part1",
  predict_part = TRUE,
  metrics = c("corr_pear", "mae"),
  grid = svm_grid,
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
#>  sigma = automatic, kernel = laplacedot and C = 0.5

tuned_svm
#> $model
#> Support Vector Machine object of class "ksvm" 
#> 
#> SV type: eps-svr  (regression) 
#>  parameter : epsilon = 0.1  cost C = 0.5 
#> 
#> Laplace kernel function. 
#>  Hyperparameter : sigma =  1.30609823837314 
#> 
#> Number of Support Vectors : 162 
#> 
#> Objective Function Value : -37.828 
#> Training error : 0.769517 
#> 
#> $predictors
#> # A tibble: 1 × 6
#>   model response c1    c2        c3    f    
#>   <chr> <chr>    <chr> <chr>     <chr> <chr>
#> 1 svm   ind_ha   bio12 elevation sand  eco  
#> 
#> $performance
#> # A tibble: 1 × 13
#>   model mae_mean mae_sd corr_spear_mean corr_spear_sd corr_pear_mean
#>   <chr>    <dbl>  <dbl>           <dbl>         <dbl>          <dbl>
#> 1 svm       21.2   1.97           0.529         0.220          0.370
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear  inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl>  <dbl> <dbl> <dbl>
#> 1 1       1         svm    19.0      0.513     0.404   3.78 1.16  0.348
#> 2 1       2         svm    22.5      0.317     0.190  13.1  0.672 0.282
#> 3 1       3         svm    22.2      0.756     0.516 -17.5  3.05  0.169
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             10       15.3 
#>  2 1       1             10        9.48
#>  3 1       1             10       12.5 
#>  4 1       1             15       24.7 
#>  5 1       1             13.3     24.5 
#>  6 1       1             40       16.2 
#>  7 1       1             10       18.4 
#>  8 1       1             80       25.6 
#>  9 1       1             30       24.5 
#> 10 1       1             30       25.3 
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
#> [1] "2026-12-01 11:13:31 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12 + elevation + sand + eco
#> <environment: 0x798a7b07e8>
#> 
#> $metadata$type
#> [1] "eps-svr"
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$kernel
#> [1] "laplacedot"
#> 
#> $metadata$hyperparameters$sigma
#> [1] "automatic"
#> 
#> $metadata$hyperparameters$C
#> [1] 0.5
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_svm"
#> 
#> 
#> $optimal_combination
#>   comb_id     sigma   C     kernel model mae_mean   mae_sd corr_spear_mean
#> 3  comb_3 automatic 0.5 laplacedot   svm 21.24092 2.012474       0.5258672
#>   corr_spear_sd corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean
#> 3     0.2081234      0.3600149    0.1530703  0.6875918 14.63239   1.528023
#>   slope_sd pdisp_mean   pdisp_sd
#> 3 1.085488  0.2691323 0.08696532
#> 
#> $all_combinations
#>   comb_id     sigma   C     kernel model mae_mean   mae_sd corr_spear_mean
#> 1  comb_1 automatic 0.5     rbfdot   svm 21.35822 1.946605       0.5102444
#> 2  comb_2 automatic 1.0     rbfdot   svm 21.63836 2.232934       0.4998201
#> 3  comb_3 automatic 0.5 laplacedot   svm 21.24092 2.012474       0.5258672
#> 4  comb_4 automatic 1.0 laplacedot   svm 22.26435 2.813838       0.4693966
#>   corr_spear_sd corr_pear_mean corr_pear_sd inter_mean  inter_sd slope_mean
#> 1     0.2209590      0.3588111    0.1593231  2.1764145 14.120054   1.507546
#> 2     0.1967557      0.3441281    0.1451426  4.9227835 11.015137   1.284440
#> 3     0.2081234      0.3600149    0.1530703  0.6875918 14.632394   1.528023
#> 4     0.1212534      0.3015869    0.1009871  3.4672785  9.523458   1.142490
#>    slope_sd pdisp_mean   pdisp_sd
#> 1 1.1868295  0.2816366 0.09791855
#> 2 0.9708331  0.3150224 0.10747295
#> 3 1.0854875  0.2691323 0.08696532
#> 4 0.5512775  0.2889910 0.10016089
#> 
# }
```
