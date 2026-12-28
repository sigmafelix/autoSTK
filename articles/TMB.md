# Predict daily PM10 in Germany with TMB

## Hold out one station

Use daily rural background PM10 concentrations from the German
monitoring stations in the `spacetime` package’s `air` dataset. These 12
stations have complete records for 7–16 January 2008. Hold out station
DETH042 on all ten days and use the other eleven stations to predict its
concentrations.

Project the stations to ETRS89 / LAEA Europe (EPSG 3035) and convert
metres to kilometres. Each column of `air` contains one day’s
measurements, so the station order repeats for each date.

``` r

library(autoSTK)
set.seed(2026)
data(air, package = "spacetime")
ids <- c("DENI063", "DEBE056", "DEHE046", "DESH008", "DESN049", "DESN076",
         "DETH026", "DEMV017", "DETH061", "DERP014", "DEBY047", "DETH042")
days <- as.Date("2008-01-07") + 0:9
pm <- air[ids, match(days, dates)]
stopifnot(!anyNA(pm))
sites <- sf::st_as_sf(stations[match(ids, rownames(air)), ])
xy <- sf::st_coordinates(sf::st_transform(sites, 3035)) / 1000
obs <- data.frame(station = ids, x = xy[, 1], y = xy[, 2],
                  time = rep(days, each = length(ids)), PM10 = as.vector(pm))
hold <- obs$station == "DETH042"
train <- obs[!hold, ]
grid <- obs[hold, c("x", "y", "time")]
stopifnot(nrow(train) == 110, nrow(grid) == 10)
```

## Fit with TMB

Install `TMB`, `RcppEigen` and a compatible R C++ toolchain before
running this example. The first call compiles the bundled C++ template
in the R session temporary directory using the Eigen headers from
`RcppEigen`. Later calls reuse the loaded library.

The model estimates a constant mean, exponential covariance range,
partial sill and independent noise by Gaussian maximum likelihood.
Distance combines coordinates divided by the larger spatial span with
elapsed time divided by the training duration. Check for convergence
code zero before interpreting estimates.

``` r

fit <- autoKrigeST(PM10 ~ 1, train, grid, engine = "TMB")
```

    ## using C++ compiler: 'g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0'

``` r

fit$var_model$convergence
```

    ## [1] 0

``` r

exp(fit$var_model$par[-1])
```

    ##    log_range     log_sill    log_noise 
    ## 2.198700e-01 2.515121e+01 2.458443e-07

## Check daily predictions

The grid has one station and dates in increasing order. Compare the
predicted mean with each held-out measurement. The RMSE measures error
at this station over these ten days. It does not measure forecast
accuracy on future dates.

``` r

out <- fit$krige_output@data
stopifnot(nrow(out) == 10, all(is.finite(out$var1.pred)), all(out$var1.var >= 0))
actual <- obs$PM10[hold]
data.frame(date = grid$time, actual, predicted = out$var1.pred,
           standard_error = sqrt(out$var1.var))
```

    ##          date actual predicted standard_error
    ## 1  2008-01-07  9.215  11.52939       4.090970
    ## 2  2008-01-08 13.278  13.13603       4.024377
    ## 3  2008-01-09 11.523  13.33892       4.018862
    ## 4  2008-01-10  7.348  11.84952       4.018409
    ## 5  2008-01-11  6.354  10.92650       4.018348
    ## 6  2008-01-12  8.446  11.07361       4.018348
    ## 7  2008-01-13  9.863  11.61375       4.018409
    ## 8  2008-01-14 11.992  11.96646       4.018862
    ## 9  2008-01-15  7.965  10.40371       4.024377
    ## 10 2008-01-16  4.875   8.03041       4.090970

``` r

sqrt(mean((actual - out$var1.pred)^2))
```

    ## [1] 2.751719

``` r

plot(grid$time, actual, type = "b", ylim = range(actual, out$var1.pred),
     xlab = "January 2008", ylab = expression(PM[10]~(mu*g/m^3)), pch = 16)
lines(grid$time, out$var1.pred, type = "b", col = "#007D83", pch = 1)
legend("topright", c("Observed", "TMB"), col = c("black", "#007D83"),
       pch = c(16, 1), lty = 1, bty = "n")
```

![](TMB_files/figure-html/compare-1.png)
