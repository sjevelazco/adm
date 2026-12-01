# Fit and validate Generalized Boosted Regression models with exploration of hyper-parameters that optimize performance

Fit and validate Generalized Boosted Regression models with exploration
of hyper-parameters that optimize performance

## Usage

``` r
tune_abund_gbm(
  data,
  response,
  predictors,
  predictors_f = NULL,
  fit_formula = NULL,
  partition,
  predict_part = FALSE,
  grid = NULL,
  distribution,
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

  tibble or data.frame. A dataframe with "n.trees", "interaction.depth",
  "n.minobsinnode" and "shrinkage" as columns and its values as rows. If
  no grid is provided, function will create a default grid combining the
  next hyperparameters: n.trees = c(100, 200, 300), interaction.depth =
  c(1, 2, 3), n.minobsinnode = c(5, 10, 15), shrinkage = seq(0.001, 0.1,
  by = 0.05). In case one or more hyperparameters are provided, the
  function will complete the grid with the default values.

- distribution:

  character. A string specifying the distribution to be used. See
  gbm::gbm documentation for details.

- metrics:

  character. Vector with one or more metrics from
  c("corr_spear","corr_pear","mae","pdisp","inter","slope").

- n_cores:

  numeric. Number of cores used in parallel processing.

- verbose:

  logical. If FALSE, disables all console messages. Default TRUE

## Value

A list object with:

- model: A "gbm" object from gbm package. This object can be used to
  predicting.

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

- selected_arch: A numeric vector describing the selected architecture
  layers.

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
gbm_grid <- expand.grid(
  interaction.depth = c(2, 4),
  n.trees = c(50, 100),
  n.minobsinnode = 5,
  shrinkage = c(0.1, 0.5),
  stringsAsFactors = FALSE
)

tuned_gbm <- tune_abund_gbm(
  data = some_sp,
  response = "ind_ha",
  predictors = c("bio12", "elevation", "sand"),
  predictors_f = c("eco"),
  partition = ".part1",
  predict_part = TRUE,
  metrics = c("corr_pear", "mae"),
  grid = gbm_grid,
  distribution = "gaussian",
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
#> Using 100 trees...
#> -- Partition number 2/3
#> Using 100 trees...
#> -- Partition number 3/3
#> Using 100 trees...
#> The best model was achieved with: 
#>  n.trees = 100, interaction.depth = 4, n.minobsinnode = 5 and shrinkage = 0.1

tuned_gbm
#> $model
#> gbm::gbm(formula = formula1, distribution = distribution, data = data, 
#>     n.trees = n.trees, interaction.depth = interaction.depth, 
#>     n.minobsinnode = n.minobsinnode, shrinkage = shrinkage, bag.fraction = 0.9)
#> A gradient boosted model with gaussian loss function.
#> 100 iterations were performed.
#> There were 4 predictors of which 4 had non-zero influence.
#> 
#> $predictors
#> # A tibble: 1 × 6
#>   model response c1    c2        c3    f    
#>   <chr> <chr>    <chr> <chr>     <chr> <chr>
#> 1 gbm   ind_ha   bio12 elevation sand  eco  
#> 
#> $performance
#> # A tibble: 1 × 13
#>   model mae_mean mae_sd corr_spear_mean corr_spear_sd corr_pear_mean
#>   <chr>    <dbl>  <dbl>           <dbl>         <dbl>          <dbl>
#> 1 gbm       25.7  0.937           0.390         0.108          0.281
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl> <dbl> <dbl> <dbl>
#> 1 1       1         gbm    25.0      0.391     0.256 14.9  0.315 0.813
#> 2 1       2         gbm    26.7      0.282     0.243 14.8  0.459 0.531
#> 3 1       3         gbm    25.2      0.498     0.342  8.32 1.04  0.329
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             10       28.3 
#>  2 1       1             10        8.62
#>  3 1       1             10       21.1 
#>  4 1       1             15       24.6 
#>  5 1       1             13.3     23.9 
#>  6 1       1             40       37.7 
#>  7 1       1             10       33.6 
#>  8 1       1             80       26.6 
#>  9 1       1             30       61.5 
#> 10 1       1             30       37.2 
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
#> [1] "2026-12-01 11:13:11 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12 + elevation + sand + eco
#> <environment: 0x79739a34d0>
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$distribution
#> [1] "gaussian"
#> 
#> $metadata$hyperparameters$n.trees
#> [1] 100
#> 
#> $metadata$hyperparameters$interaction.depth
#> [1] 4
#> 
#> $metadata$hyperparameters$n.minobsinnode
#> [1] 5
#> 
#> $metadata$hyperparameters$shrinkage
#> [1] 0.1
#> 
#> $metadata$hyperparameters$bag.fraction
#> [1] 0.9
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_gbm"
#> 
#> 
#> $optimal_combination
#>   comb_id interaction.depth n.trees n.minobsinnode shrinkage model mae_mean
#> 4  comb_4                 4     100              5       0.1   gbm 24.79348
#>     mae_sd corr_spear_mean corr_spear_sd corr_pear_mean corr_pear_sd inter_mean
#> 4 1.684843        0.408885    0.07077491      0.3156204    0.0269122   12.45417
#>    inter_sd slope_mean  slope_sd pdisp_mean  pdisp_sd
#> 4 0.6074553  0.6272268 0.2648865   0.557406 0.2093071
#> 
#> $all_combinations
#>   comb_id interaction.depth n.trees n.minobsinnode shrinkage model mae_mean
#> 1  comb_1                 2      50              5       0.1   gbm 25.06050
#> 2  comb_2                 4      50              5       0.1   gbm 25.15395
#> 3  comb_3                 2     100              5       0.1   gbm 25.59932
#> 4  comb_4                 4     100              5       0.1   gbm 24.79348
#> 5  comb_5                 2      50              5       0.5   gbm 27.10627
#> 6  comb_6                 4      50              5       0.5   gbm 27.08278
#> 7  comb_7                 2     100              5       0.5   gbm 27.15149
#> 8  comb_8                 4     100              5       0.5   gbm 28.85214
#>      mae_sd corr_spear_mean corr_spear_sd corr_pear_mean corr_pear_sd
#> 1 1.1926283       0.4050658    0.08235608      0.3026424   0.03381330
#> 2 1.9528016       0.4115158    0.08997321      0.2968622   0.05514226
#> 3 1.9118329       0.3875312    0.10191861      0.2915077   0.04458926
#> 4 1.6848432       0.4088850    0.07077491      0.3156204   0.02691220
#> 5 0.5640023       0.3234630    0.06620702      0.2362604   0.03194981
#> 6 1.4898512       0.3427877    0.15290930      0.2471655   0.08982647
#> 7 0.9273882       0.3407237    0.05775960      0.2543420   0.05524573
#> 8 0.6531462       0.2718803    0.07241816      0.2144454   0.05180741
#>   inter_mean  inter_sd slope_mean  slope_sd pdisp_mean  pdisp_sd
#> 1    7.80021 0.3123357  0.7735283 0.3240948  0.4435961 0.2023653
#> 2   11.16582 2.4734315  0.6608329 0.3373552  0.5122771 0.2194198
#> 3   11.48108 1.6888745  0.6489225 0.3287156  0.5060558 0.1896832
#> 4   12.45417 0.6074553  0.6272268 0.2648865  0.5574060 0.2093071
#> 5   16.90802 1.7351542  0.4343230 0.2198836  0.6305271 0.2637066
#> 6   17.68549 1.6954153  0.4223849 0.2802072  0.6706178 0.2258374
#> 7   18.23788 2.9341885  0.4196073 0.1824412  0.6773741 0.2509991
#> 8   19.89639 0.9040068  0.3503260 0.2023018  0.7098637 0.2627607
#> 
# }
```
