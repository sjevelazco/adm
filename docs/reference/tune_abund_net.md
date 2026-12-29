# Fit and validate Shallow Neural Networks models with exploration of hyper-parameters that optimize performance

Fit and validate Shallow Neural Networks models with exploration of
hyper-parameters that optimize performance

## Usage

``` r
tune_abund_net(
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

  tibble or data.frame. A dataframe with "size" and "decay" as columns
  and its values combinations as rows. If no grid is provided, function
  will create a default grid combining the next hyperparameters: size =
  seq(from = length(c(predictors, predictors_f)), to = 50, by = 2),
  decay = seq(from = 0, to = 0.9, by = 0.1). In case one or more
  hyperparameters are provided, the function will complete the grid with
  the default values.

- metrics:

  character. Vector with one or more metrics from
  c("corr_spear","corr_pear","mae","pdisp","inter","slope").

- n_cores:

  numeric. Number of cores used in parallel processing.

- verbose:

  logical. If FALSE, disables all console messages. Default TRUE

## Value

A list object with:

- model: A "nnet" class object from nnet package. This object can be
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

# Neural networks need predictors on a similar scale
for (v in c("bio12", "elevation", "sand")) {
  some_sp <- adm_transform(some_sp, variable = v, method = "zscore")
}

# Create a grid
net_grid <- expand.grid(
  size = c(4, 8),
  decay = c(0, 0.1),
  stringsAsFactors = FALSE
)

# Tune a NET model
tuned_net <- tune_abund_net(
  data = some_sp,
  response = "ind_ha",
  predictors = c("bio12_zscore", "elevation_zscore", "sand_zscore"),
  predictors_f = c("eco"),
  partition = ".part1",
  predict_part = TRUE,
  metrics = c("corr_pear", "mae"),
  grid = net_grid,
  n_cores = 1
)
#> Using provided grid.
#> Searching for optimal hyperparameters...
#> 
#> Fitting the best model...
#> Formula used for model fitting:
#> ind_ha ~ bio12_zscore + elevation_zscore + sand_zscore + eco
#> Replica number: 1/1
#> -- Partition number 1/3
#> -- Partition number 2/3
#> -- Partition number 3/3
#> The best model was achieved with: 
#>  size = 8 and decay = 0

tuned_net
#> $model
#> a 28-8-1 network with 241 weights
#> inputs: bio12_zscore elevation_zscore sand_zscore ecoAD ecoAMF ecoAPAF ecoBMDF ecoBY ecoC ecoCADP ecoCAP ecoCDF ecoCM ecoDC ecoE ecoHC ecoHM ecoHP ecoLM ecoP ecoPFS ecoPS ecoSABM ecoSAS ecoSAY ecoSCMS ecoSDMCF ecoUS 
#> output(s): ind_ha 
#> options were - linear output units 
#> 
#> $predictors
#> # A tibble: 1 × 6
#>   model response c1           c2               c3          f    
#>   <chr> <chr>    <chr>        <chr>            <chr>       <chr>
#> 1 net   ind_ha   bio12_zscore elevation_zscore sand_zscore eco  
#> 
#> $performance
#> # A tibble: 1 × 13
#>   model mae_mean mae_sd corr_spear_mean corr_spear_sd corr_pear_mean
#>   <chr>    <dbl>  <dbl>           <dbl>         <dbl>          <dbl>
#> 1 net       29.6   2.62           0.318        0.0935          0.357
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl> <dbl> <dbl> <dbl>
#> 1 1       1         net    30.8      0.384     0.158  22.8 0.118 1.35 
#> 2 1       2         net    31.4      0.211     0.378  12.6 0.454 0.831
#> 3 1       3         net    26.6      0.360     0.535  14.7 0.805 0.664
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             10        13.3
#>  2 1       1             10        10.4
#>  3 1       1             10       -30.3
#>  4 1       1             15        32.4
#>  5 1       1             13.3     -79.6
#>  6 1       1             40        26.0
#>  7 1       1             10        13.4
#>  8 1       1             80        31.7
#>  9 1       1             30        32.4
#> 10 1       1             30        32.4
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
#> [1] "2026-12-29 12:31:22 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12_zscore + elevation_zscore + sand_zscore + eco
#> <environment: 0x79065544d8>
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$size
#> [1] 8
#> 
#> $metadata$hyperparameters$decay
#> [1] 0
#> 
#> $metadata$hyperparameters$rang
#> [1] 0.1
#> 
#> $metadata$hyperparameters$maxit
#> [1] 1000
#> 
#> $metadata$hyperparameters$reltol
#> [1] 1e-05
#> 
#> $metadata$hyperparameters$linout
#> [1] TRUE
#> 
#> $metadata$hyperparameters$trace
#> [1] FALSE
#> 
#> 
#> $metadata$source_function
#> [1] "tune_abund_net"
#> 
#> 
#> $optimal_combination
#>   comb_id size decay model mae_mean   mae_sd corr_spear_mean corr_spear_sd
#> 2  comb_2    8     0   net 31.64136 4.582804       0.3815483     0.0597955
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 2      0.4034172     0.216839   19.98179 5.197604  0.2760333 0.2260776
#>   pdisp_mean pdisp_sd
#> 2   1.834532  1.01758
#> 
#> $all_combinations
#>   comb_id size decay model mae_mean   mae_sd corr_spear_mean corr_spear_sd
#> 1  comb_1    4   0.0   net 23.81810 1.611724       0.4127797    0.09002675
#> 2  comb_2    8   0.0   net 31.64136 4.582804       0.3815483    0.05979550
#> 3  comb_3    4   0.1   net 25.08231 1.300855       0.4519418    0.08215275
#> 4  comb_4    8   0.1   net 28.01864 4.267005       0.3603485    0.09868867
#>   corr_pear_mean corr_pear_sd inter_mean  inter_sd slope_mean  slope_sd
#> 1      0.2855594    0.1071150   13.23612  4.748047  0.5566517 0.2492952
#> 2      0.4034172    0.2168390   19.98179  5.197604  0.2760333 0.2260776
#> 3      0.2389387    0.1232390   16.30079  5.630677  0.4471309 0.3112523
#> 4      0.2595685    0.2385731   18.91787 12.232988  0.3250837 0.3044204
#>   pdisp_mean  pdisp_sd
#> 1  0.5497691 0.2469736
#> 2  1.8345317 1.0175799
#> 3  0.7236275 0.4299348
#> 4  0.8978161 0.1905390
#> 
# }
```
