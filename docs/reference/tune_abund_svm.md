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
#>  sigma = automatic, kernel = laplacedot and C = 1

tuned_svm
#> $model
#> Support Vector Machine object of class "ksvm" 
#> 
#> SV type: eps-svr  (regression) 
#>  parameter : epsilon = 0.1  cost C = 1 
#> 
#> Laplace kernel function. 
#>  Hyperparameter : sigma =  1.90078774787301 
#> 
#> Number of Support Vectors : 165 
#> 
#> Objective Function Value : -65.2277 
#> Training error : 0.584239 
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
#> 1 svm       21.7   1.74           0.486         0.138          0.387
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear  inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl>  <dbl> <dbl> <dbl>
#> 1 1       1         svm    19.8      0.441     0.411   2.31 1.01  0.407
#> 2 1       2         svm    22.4      0.376     0.275   4.76 0.999 0.275
#> 3 1       3         svm    23.0      0.641     0.475 -17.2  2.76  0.172
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             10        18.9
#>  2 1       1             10        11.6
#>  3 1       1             10        12.3
#>  4 1       1             15        29.9
#>  5 1       1             13.3      18.5
#>  6 1       1             40        13.1
#>  7 1       1             10        17.8
#>  8 1       1             80        26.0
#>  9 1       1             30        21.7
#> 10 1       1             30        22.2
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
#> [1] "2026-12-29 12:31:32 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12 + elevation + sand + eco
#> <environment: 0x78fd310dd0>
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
#> [1] 1
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_svm"
#> 
#> 
#> $optimal_combination
#>   comb_id     sigma C     kernel model mae_mean   mae_sd corr_spear_mean
#> 4  comb_4 automatic 1 laplacedot   svm 21.31824 1.971757       0.5003194
#>   corr_spear_sd corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean
#> 4     0.1476755       0.402139   0.08892568  -5.358961 11.66492   1.818305
#>   slope_sd pdisp_mean  pdisp_sd
#> 4 1.044856  0.2593036 0.1226067
#> 
#> $all_combinations
#>   comb_id     sigma   C     kernel model mae_mean   mae_sd corr_spear_mean
#> 1  comb_1 automatic 0.5     rbfdot   svm 21.51063 2.117407       0.4649168
#> 2  comb_2 automatic 1.0     rbfdot   svm 21.77788 2.176361       0.4709046
#> 3  comb_3 automatic 0.5 laplacedot   svm 21.35619 2.263105       0.4957357
#> 4  comb_4 automatic 1.0 laplacedot   svm 21.31824 1.971757       0.5003194
#>   corr_spear_sd corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean
#> 1     0.1660479      0.3671635   0.08270218 -0.9323554 10.75370   1.655790
#> 2     0.1500252      0.3785025   0.07866566 -0.7308938 10.93628   1.581471
#> 3     0.1440499      0.3780748   0.11254581 -3.2102186 12.86657   1.794178
#> 4     0.1476755      0.4021390   0.08892568 -5.3589612 11.66492   1.818305
#>    slope_sd pdisp_mean  pdisp_sd
#> 1 0.9883704  0.2589520 0.1098636
#> 2 1.0783246  0.2899160 0.1184619
#> 3 1.0503642  0.2398658 0.1035941
#> 4 1.0448564  0.2593036 0.1226067
#> 
# }
```
