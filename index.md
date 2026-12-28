# `autoSTK`

`autoSTK` provides automatic spatio-temporal Kriging inspired by
`automap` (Hiemstra et al. 2010). It extends the `automap` workflow to
spatio-temporal variogram fitting, Kriging prediction, and
cross-validation for common R spatio-temporal data classes.

## Installation

``` r

remotes::install_github("sigmafelix/autoSTK")
```

Before installing, make sure the core spatial dependencies are
available: `gstat`, `spacetime`, `sp`, `sf`, `sftime`, and `automap`.
The package also imports `cubble` for station data.

## Main Features

- Automatic spatio-temporal variogram fitting with
  [`autofitVariogramST()`](https://sigmafelix.github.io/autoSTK/reference/autofitVariogramST.md).
- Automatic spatio-temporal Kriging with
  [`autoKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.md).
- Explicit fit/predict workflow with
  [`fitVariogramST()`](https://sigmafelix.github.io/autoSTK/reference/fitVariogramST.md)
  and
  [`predictKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/predictKrigeST.md).
- Cross-validation with
  [`autoKrigeST.cv()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.cv.md)
  using spatial, temporal, spatio-temporal, or random folds.
- Support for `STFDF`, `STSDF`, `STIDF`, `sftime`, and `cubble` inputs
  in the main fitting and prediction workflow.
- Conversion helper
  [`cubble_to_sftime()`](https://sigmafelix.github.io/autoSTK/reference/cubble_to_sftime.md)
  for nested or temporal `cubble` objects.
- Multiple spatio-temporal variogram structures, including `sumMetric`,
  `metric`, `productSum`, and `separable`.
- Multiple optimizers, including `lbfgsb`, `grid`, `sa`, and `ga`.

## Supported Functions

- [`autofitVariogramST()`](https://sigmafelix.github.io/autoSTK/reference/autofitVariogramST.md):
  automatically fits a spatio-temporal variogram.
- [`fitVariogramST()`](https://sigmafelix.github.io/autoSTK/reference/fitVariogramST.md):
  fits a variogram and returns a reusable `STVariogramFit` object.
- [`predictKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/predictKrigeST.md):
  predicts from a fitted `STVariogramFit` object.
- [`autoKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.md):
  fits the variogram and predicts in one call.
- [`autoKrigeST.cv()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.cv.md):
  cross-validates spatio-temporal Kriging results.
- [`cubble_to_sftime()`](https://sigmafelix.github.io/autoSTK/reference/cubble_to_sftime.md):
  converts `cubble_df` objects to `sftime`.

## Data Classes

The main Kriging workflow accepts both legacy `spacetime` classes and
modern simple-feature classes:

| Input class | Typical use |
|----|----|
| `STFDF` | Full space-time grids, such as all stations observed at all dates. |
| `STSDF` | Sparse space-time grids, such as missing station-date observations. |
| `STIDF` | Irregular space-time observations. |
| `data.frame` | Numeric x and y with a Date or POSIXct time column. |
| `sf` | Points with one Date or POSIXct column, or one named time. |
| `sftime` | Simple-feature workflows with one geometry and one time column. |
| `cubble_df` | Tidy spatio-temporal data stored in spatial and temporal faces. |

Internally, `autoSTK` converts modern inputs to the `spacetime` classes
used by the fitting and prediction wrappers.

## Compare prediction engines

The default is `engine = "gstat"`. For a common example, predict the
first ten days of January 1961 at Birr from the other eleven Irish wind
stations. Coordinates are in kilometres in the Irish Transverse Mercator
projection. Each row of the prediction grid needs only a location and a
date.

``` r

library(autoSTK)
set.seed(42)
data(wind, package = "gstat")
degrees <- function(x) as.numeric(sp::char2dms(as.character(x)))
sites <- sf::st_as_sf(data.frame(lon = degrees(wind.loc$Longitude),
                                 lat = degrees(wind.loc$Latitude)),
                      coords = c("lon", "lat"), crs = 4326)
xy <- sf::st_coordinates(sf::st_transform(sites, 2157)) / 1000
days <- 1:10
obs <- data.frame(x = xy[, 1], y = xy[, 2],
                  time = rep(as.Date("1961-01-01") + days - 1, each = nrow(xy)),
                  speed = as.vector(t(as.matrix(wind[days, as.character(wind.loc$Code)]))))
hold <- obs$x == xy[6, 1]
train <- obs[!hold, ]
grid <- obs[hold, c("x", "y", "time")]
```

``` r

fit <- autoKrigeST(speed ~ 1, train, grid, type_stv = "metric",
                   model = c("Sph", "Gau", "Exp"), aniso_method = "linear",
                   tlags = 0:4, cutoff = 350, width = 40, verbose = FALSE,
                   optimizer_control = list(maxit = 60))
head(fit$krige_output@data, 3)
```

``` R
##   var1.pred var1.var
## 1 10.552780 7.467733
## 2  9.098628 7.183245
## 3  7.768625 7.131863
```

Install the optional package with the same name as the requested engine.

``` r

fit <- autoKrigeST(speed ~ 1, train, grid, engine = "DiceKriging")
fit <- autoKrigeST(speed ~ 1, train, grid, engine = "TMB")
fit <- autoKrigeST(speed ~ 1, train, grid, engine = "sdmTMB")
```

| Engine | Model and use | Worked example |
|----|----|----|
| gstat | Variogram selection, covariates and chunked prediction | [gstat](https://sigmafelix.github.io/autoSTK/vignettes/gstat.Rmd) |
| DiceKriging | Dense Matérn GP with estimated nugget | [DiceKriging](https://sigmafelix.github.io/autoSTK/vignettes/DiceKriging.Rmd) |
| TMB | Dense exponential GP with an estimated noise variance. A C++ compiler is required on first use in each session. | [TMB](https://sigmafelix.github.io/autoSTK/vignettes/TMB.Rmd) |
| sdmTMB | Gaussian spatial mesh with AR(1) time effects at observed time steps | [sdmTMB](https://sigmafelix.github.io/autoSTK/vignettes/sdmTMB.Rmd) |

The three optional engines accept `response ~ 1` with Cartesian point
coordinates. Use a complete site-by-time prediction grid. The output is
an `STFDF` with sites varying fastest within each time. Inspect
`fit$var_model` for the fitted model or TMB optimizer result. `var1.var`
has engine-specific meaning. TMB reports conditional latent variance,
DiceKriging reports squared UK standard errors and sdmTMB reports
squared standard errors of the fitted mean. Variogram and optimizer
arguments, `nmax` and `predict_chunk` apply to gstat.

## Parallel model selection

Install `future`, `future.mirai`, `parallelly` and `furrr` to run this
example. The caller chooses and restores the future plan. Leave one core
available and use at most one worker per candidate. With a single
available core, the plan can run sequentially. Without furrr, selection
uses [`lapply()`](https://rdrr.io/r/base/lapply.html).

``` r

candidates <- c("metric", "separable")
workers <- min(length(candidates), parallelly::availableCores(omit = 1L))
old <- future::plan(future.mirai::mirai_multisession, workers = workers)
scores <- tryCatch(
  selectModelST(train, speed ~ 1, candidates = candidates, parallel = TRUE,
                candidate_model = c("Sph", "Gau", "Exp"), aniso_method = "linear",
                tlags = 0:4, cutoff = 350, width = 40),
  finally = future::plan(old)
)
scores$comparison
```

## Use Cases

### Forecast Air Quality From Station Networks

Use
[`autoKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.md)
when you have repeated measurements at monitoring stations and want
predictions on a future spatio-temporal grid. This is the classic
`STFDF`/`STSDF` workflow.

``` r

library(autoSTK)
library(gstat)
library(sp)
library(spacetime)
library(stars)

data(air)

deair <- STFDF(stations, dates, data.frame(PM10 = as.vector(air)))
deair_sf <- st_as_stars(deair) |>
  st_transform("+proj=longlat +ellps=sphere") |>
  st_transform(3857)

deair_r <- as(deair_sf, "STFDF")
deair_r@sp@proj4string <- CRS(
  "+proj=merc +a=6378137 +b=6378137 +lat_ts=0 +lon_0=0 +x_0=0 +y_0=0 +k=1 +units=m +nadgrids=@null +wktext +no_defs +type=crs"
)

deair_rs <- deair_r[, 3701:3800]
deair_rss <- as(deair_rs, "STSDF")

akst_stk <- autoKrigeST(
  formula = PM10 ~ 1,
  input_data = deair_rss,
  cutoff = 300000,
  width = 30000,
  type_stv = "sumMetric",
  model = c("Exc", "Mat", "Ste", "Exp", "Wav"),
  tlags = 0:7,
  cores = 8,
  optimizer = "sa",
  verbose = TRUE
)

akst_stk_stars <- st_as_stars(akst_stk$krige_output)
plot(akst_stk_stars[1, ])
```

![](https://i.imgur.com/xDadzlJ.png)

### Work Directly With `sftime`

Use `sftime` when your data already lives in an `sf`-style workflow with
one geometry column and one time column.
[`autoKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.md)
accepts `sftime` for both training data and prediction data.

``` r

library(autoSTK)
library(sf)
library(sftime)

# station_long has columns:
#   id, time, PM10, geometry
# where geometry is an sfc_POINT column and time is Date/POSIXct.
station_sf <- st_as_sf(
  station_long,
  sf_column_name = "geometry",
  crs = 3857
)

station_st <- st_as_sftime(
  station_sf,
  time_column_name = "time",
  sf_column_name = "geometry"
)

fit <- fitVariogramST(
  formula = PM10 ~ 1,
  data = station_st,
  typestv = "sumMetric",
  candidate_model = c("Sph", "Exp", "Gau", "Ste"),
  cutoff = 300000,
  width = 30000,
  tlags = 0:7
)

pred <- predictKrigeST(
  fit = fit,
  data = station_st,
  newdata = prediction_grid_st,
  formula = PM10 ~ 1,
  nmax = 40
)
```

[`fitVariogramST()`](https://sigmafelix.github.io/autoSTK/reference/fitVariogramST.md)
and
[`predictKrigeST()`](https://sigmafelix.github.io/autoSTK/reference/predictKrigeST.md)
are useful when you want to reuse the same fitted variogram across
several prediction grids.

### Use `cubble` Data

Use `cubble` when your workflow stores station metadata in the spatial
face and repeated measurements in the temporal face. `autoSTK` can
convert either the nested or temporal face to `sftime`.

``` r

library(autoSTK)
library(cubble)

# cb is a cubble_df created from an sf object with station geometries and a
# temporal table containing PM10 observations.
pm10_st <- cubble_to_sftime(cb, time_col = "time", key_col = "id")

akst_cb <- autoKrigeST(
  formula = PM10 ~ 1,
  input_data = pm10_st,
  cutoff = 300000,
  width = 30000,
  tlags = 0:7,
  type_stv = "sumMetric"
)
```

You can also pass a `cubble_df` directly to the main Kriging workflow
when supplying a prediction grid:

``` r

akst_cb <- autoKrigeST(
  formula = PM10 ~ 1,
  input_data = cb,
  new_data = prediction_grid_st,
  cutoff = 300000,
  width = 30000,
  tlags = 0:7
)
```

For cross-validation, convert `cubble` or `sftime` data to a `spacetime`
object first, because
[`autoKrigeST.cv()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.cv.md)
builds folds from the `@sp` and `@time` slots.

``` r

pm10_stfdf <- as(as(pm10_st, "STIDF"), "STFDF")

akst_cv_cb <- autoKrigeST.cv(
  formula = PM10 ~ 1,
  data = pm10_stfdf,
  nfold = 3,
  fold_dim = "temporal",
  cutoff = 300000,
  width = 30000,
  tlags = 0:7
)
```

## Cross-Validation

[`autoKrigeST.cv()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.cv.md)
evaluates prediction performance by holding out different parts of the
spatio-temporal data set.

| `fold_dim` | What is held out | Good for |
|----|----|----|
| `"spatial"` | Groups of monitoring locations | Testing transfer to unseen stations. |
| `"temporal"` | Groups of dates/times | Testing forecasting over unseen periods. |
| `"spacetime"` | Blocks of locations and times | Testing combined spatial and temporal extrapolation. |
| `"random"` | Random observations | Testing interpolation under scattered missingness. |

``` r

akst_cv_t <- autoKrigeST.cv(
  formula = PM10 ~ 1,
  data = deair_rs,
  nfold = 3,
  fold_dim = "temporal",
  cutoff = 300000,
  width = 30000,
  tlags = 0:7,
  cores = 8,
  optimizer = "sa"
)

akst_cv_s <- autoKrigeST.cv(
  formula = PM10 ~ 1,
  data = deair_rs,
  nfold = 3,
  fold_dim = "spatial",
  cutoff = 300000,
  width = 30000,
  tlags = 0:7,
  cores = 8
)

akst_cv_spt <- autoKrigeST.cv(
  formula = PM10 ~ 1,
  data = deair_rs,
  nfold = 4,
  fold_dim = "spacetime",
  cutoff = 300000,
  width = 30000,
  tlags = 0:7,
  cores = 8
)
```

The result is a data frame with one row per fold:

``` r

akst_cv_t
#>   CVFold     RMSE      MAE      BIAS
#> 1      1  ...
#> 2      2  ...
#> 3      3  ...
```

The columns are:

- `CVFold`: fold identifier.
- `RMSE`: root mean squared prediction error.
- `MAE`: mean absolute prediction error.
- `BIAS`: mean prediction minus mean observed value.

Summarise the cross-validation results to compare model settings:

``` r

summary_cv <- data.frame(
  fold_dim = "temporal",
  mean_RMSE = mean(akst_cv_t$RMSE, na.rm = TRUE),
  mean_MAE = mean(akst_cv_t$MAE, na.rm = TRUE),
  mean_BIAS = mean(akst_cv_t$BIAS, na.rm = TRUE)
)

summary_cv
```

Lower `RMSE` and `MAE` indicate smaller prediction errors. `BIAS` values
close to zero indicate little systematic over- or under-prediction.

For `fold_dim = "spacetime"`, `nfold` must be a perfect square, such as
`4`, `9`, or `16`, because the folds are built from spatial groups
crossed with temporal groups.

## Notes

- Projected coordinate reference systems are recommended because
  variogram distances are computed in map units.
- Universal Kriging formulas such as `PM10 ~ elevation + traffic`
  require `new_data` with matching covariate columns.
- `predict_chunk` can be used for large prediction grids to reduce
  memory pressure.
- `variogram_from_full = TRUE` in
  [`autoKrigeST.cv()`](https://sigmafelix.github.io/autoSTK/reference/autoKrigeST.cv.md)
  fits one variogram on the full data set and reuses it across folds,
  which can be much faster when that assumption is appropriate.
  Validation observations influence this shared fit.
