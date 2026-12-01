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
#>  size = 8 and decay = 0.1

tuned_net
#> $model
#> a 28-8-1 network with 241 weights
#> inputs: bio12_zscore elevation_zscore sand_zscore ecoAD ecoAMF ecoAPAF ecoBMDF ecoBY ecoC ecoCADP ecoCAP ecoCDF ecoCM ecoDC ecoE ecoHC ecoHM ecoHP ecoLM ecoP ecoPFS ecoPS ecoSABM ecoSAS ecoSAY ecoSCMS ecoSDMCF ecoUS 
#> output(s): ind_ha 
#> options were - linear output units  decay=0.1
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
#> 1 net       29.7   4.46           0.329        0.0215          0.301
#> # ℹ 7 more variables: corr_pear_sd <dbl>, inter_mean <dbl>, inter_sd <dbl>,
#> #   slope_mean <dbl>, slope_sd <dbl>, pdisp_mean <dbl>, pdisp_sd <dbl>
#> 
#> $performance_part
#> # A tibble: 3 × 9
#>   replica partition model   mae corr_spear corr_pear inter slope pdisp
#>   <chr>   <chr>     <chr> <dbl>      <dbl>     <dbl> <dbl> <dbl> <dbl>
#> 1 1       1         net    27.2      0.353     0.218  20.4 0.186 1.18 
#> 2 1       2         net    27.0      0.319     0.399  11.1 0.608 0.656
#> 3 1       3         net    34.9      0.314     0.285  24.1 0.325 0.878
#> 
#> $predicted_part
#> # A tibble: 200 × 4
#>    replica partition observed predicted
#>    <chr>   <chr>        <dbl>     <dbl>
#>  1 1       1             10       65.2 
#>  2 1       1             10        3.62
#>  3 1       1             10       21.2 
#>  4 1       1             15       37.6 
#>  5 1       1             13.3     32.9 
#>  6 1       1             40       34.3 
#>  7 1       1             10       15.1 
#>  8 1       1             80       39.1 
#>  9 1       1             30       37.0 
#> 10 1       1             30       36.2 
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
#> [1] "2026-12-01 11:13:20 PST"
#> 
#> $metadata$formula
#> ind_ha ~ bio12_zscore + elevation_zscore + sand_zscore + eco
#> <environment: 0x797232c970>
#> 
#> $metadata$hyperparameters
#> $metadata$hyperparameters$size
#> [1] 8
#> 
#> $metadata$hyperparameters$decay
#> [1] 0.1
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
#>   comb_id size decay model mae_mean  mae_sd corr_spear_mean corr_spear_sd
#> 4  comb_4    8   0.1   net 25.78766 1.15497       0.3490316    0.06087636
#>   corr_pear_mean corr_pear_sd inter_mean inter_sd slope_mean  slope_sd
#> 4      0.3645828    0.2203709   12.58486 9.749188  0.5335227 0.4183934
#>   pdisp_mean  pdisp_sd
#> 4  0.7688055 0.2678892
#> 
#> $all_combinations
#>   comb_id size decay model mae_mean     mae_sd corr_spear_mean corr_spear_sd
#> 1  comb_1    4   0.0   net 28.47117  3.1925422       0.3954511    0.02147957
#> 2  comb_2    8   0.0   net 59.19043 51.0681898       0.3619892    0.01549031
#> 3  comb_3    4   0.1   net 23.57883  0.9898981       0.4721507    0.02813892
#> 4  comb_4    8   0.1   net 25.78766  1.1549697       0.3490316    0.06087636
#>   corr_pear_mean corr_pear_sd inter_mean  inter_sd slope_mean  slope_sd
#> 1      0.2542656   0.06940363   17.67904  5.517736  0.4053535 0.2764742
#> 2      0.2130907   0.26361121   19.32295 11.429385  0.3482075 0.5685610
#> 3      0.3242116   0.08681485   10.84997  8.592003  0.6847432 0.4300323
#> 4      0.3645828   0.22037085   12.58486  9.749188  0.5335227 0.4183934
#>   pdisp_mean  pdisp_sd
#> 1  1.0190067 0.8620308
#> 2  6.8222811 9.5982850
#> 3  0.6072300 0.3278349
#> 4  0.7688055 0.2678892
#> 
# }
```
