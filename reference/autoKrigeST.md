# Automatic Spatio-Temporal Kriging

Fit a space-time model and predict in one call. The default gstat
workflow uses
[`autofitVariogramST`](https://sigmafelix.github.io/autoSTK/reference/autofitVariogramST.md)
and
[`predictKrigeST`](https://sigmafelix.github.io/autoSTK/reference/predictKrigeST.md).

## Usage

``` r
autoKrigeST(
  formula,
  input_data,
  new_data,
  type_stv = "sumMetric",
  block = 0,
  model = c("Sph", "Exp", "Gau", "Ste"),
  kappa = c(0.05, seq(0.2, 2, 0.1), 5, 10),
  fix.values = c(NA, NA, NA),
  newdata_mode = "rect",
  newdata_npoints = 3000,
  GLS.model = NA,
  tlags = 0:6,
  cutoff = 20000,
  width = 500,
  forward = 6,
  predict_chunk = NULL,
  nmax = Inf,
  aniso_method = "vgm",
  type_joint = "Exp",
  prodsum_k = 0.25,
  surface = FALSE,
  start_vals = c(NA, NA, NA),
  miscFitOptions = list(),
  measurement_error = c(0, 0, 0),
  cores = 1L,
  verbose = TRUE,
  optimizer = "lbfgsb",
  objective = "WLS",
  n_restart = 1L,
  optimizer_control = list(),
  engine = c("gstat", "DiceKriging", "TMB", "sdmTMB")
)
```

## Arguments

- formula:

  A response formula such as `PM10 ~ 1`. Only gstat supports covariates,
  which must also be supplied in `new_data`.

- input_data:

  An STFDF, STSDF, STIDF, cubble, sftime or point sf object, or a data
  frame with numeric `x` and `y` and a Date or POSIXct `time` column.
  For sf, supply one Date or POSIXct column or name the desired column
  `time`.

- new_data:

  Prediction grid. If missing, generated automatically via
  [`create_new_data.ST`](https://sigmafelix.github.io/autoSTK/reference/create_new_data.ST.md).

- type_stv:

  Character. ST variogram model type. Passed as `typestv` to
  [`autofitVariogramST`](https://sigmafelix.github.io/autoSTK/reference/autofitVariogramST.md).

- block:

  Numeric. Block size for block Kriging.

- model:

  Character vector. Candidate marginal variogram model families.

- kappa:

  Numeric vector. Kappa values for Matern-family models.

- fix.values:

  Numeric vector (3). Fixed initial values for nugget, range, sill.

- newdata_mode:

  Character. `"rect"` or `"chull"`.

- newdata_npoints:

  Integer. Number of prediction grid points.

- GLS.model:

  Variogram model for GLS sample variogram (rarely needed).

- tlags:

  Integer vector. Temporal lags.

- cutoff:

  Numeric. Maximum spatial lag.

- width:

  Numeric. Spatial lag bin width.

- forward:

  Integer. Number of future time steps to predict.

- predict_chunk:

  Integer or NULL. Chunk size for large prediction grids.

- nmax:

  Numeric. Maximum number of ST neighbours.

- aniso_method:

  Character. Anisotropy estimation method.

- type_joint:

  Character. Joint variogram component model family.

- prodsum_k:

  Numeric. k parameter for productSum models.

- surface:

  Logical. Return variogram surface?

- start_vals:

  Numeric vector (3). Not used in v2.0 (kept for API compat).

- miscFitOptions:

  List. Not used in v2.0 (kept for API compat).

- measurement_error:

  Numeric vector (3). Measurement error components.

- cores:

  Integer. Cores for variogramST computation.

- verbose:

  Logical. Print progress messages.

- optimizer:

  Character. One of `"lbfgsb"` (default), `"grid"`, `"sa"` (simulated
  annealing), or `"ga"` (genetic algorithm).

- objective:

  Character. `"WLS"` or `"MLE"`.

- n_restart:

  Integer. Number of optimisation restarts.

- optimizer_control:

  List. Extra control arguments for the optimiser.

- engine:

  Prediction engine. Install the corresponding optional package for each
  alternative to `"gstat"`. These engines require `response ~ 1`,
  Cartesian coordinates and a full prediction grid. Variogram and
  optimiser settings apply only to gstat. Other engines require
  `nmax = Inf` and `predict_chunk = NULL`.

## Value

An `autoKrigeST` list. The `krige_output` element is an STFDF with
predictions `var1.pred` and engine-specific variances `var1.var`. Sites
vary fastest within each time. The `var_model` element holds the fitted
model or the TMB optimiser result. Optional engines also return their
name in `engine`.

## Details

- DiceKriging:

  Fits a Matern 5/2 covariance with an estimated nugget. The reported
  variance is the squared universal kriging standard error.

- TMB:

  Fits an exponential covariance with independent measurement noise. A
  C++ compiler is required on first use in each session. The conditional
  latent variance excludes measurement noise.

- sdmTMB:

  Fits a Gaussian spatial field with AR(1) space-time effects. Supply at
  least two equally spaced training times and predict at observed times.
  The variance is the squared standard error of the fitted mean.

DiceKriging and TMB divide both spatial axes by the larger training span
and scale elapsed time by the training duration.

## Examples

``` r
library(spacetime)
library(gstat)
data(air)
deair <- STFDF(stations, dates, data.frame(PM10 = as.vector(air)))
deair_rs <- deair[, 3751:3800]
## Not run:
if (FALSE) { # \dontrun{
akst <- autoKrigeST(formula = PM10 ~ 1, input_data = deair_rs,
                    cutoff = 300000, width = 30000, tlags = 0:7, cores = 4)
} # }
```
