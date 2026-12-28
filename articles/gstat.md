# Predict daily PM10 in Germany with gstat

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

## Fit with gstat

Fit a metric variogram using 40 km bins out to 350 km and daily lags
zero through four. Linear anisotropy estimation avoids a second spatial
variogram fit. Inspect the estimated spatial range and the multiplier
converting time to distance.

``` r

fit <- autoKrigeST(PM10 ~ 1, train, grid, type_stv = "metric",
                   model = c("Sph", "Gau", "Exp"), aniso_method = "linear",
                   tlags = 0:4, cutoff = 350, width = 40, verbose = FALSE,
                   optimizer_control = list(maxit = 60))
gstat::extractPar(fit$var_model)
```

    ##     sill    range   nugget     anis 
    ## 28.41703 96.36291  0.00000 22.45741

``` r

attr(fit$var_model, "MSE")
```

    ## [1] 132.4672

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
    ## 1  2008-01-07  9.215 11.351118       4.468476
    ## 2  2008-01-08 13.278 11.798870       4.411860
    ## 3  2008-01-09 11.523 11.972548       4.387779
    ## 4  2008-01-10  7.348 11.840375       4.379253
    ## 5  2008-01-11  6.354 11.558511       4.376710
    ## 6  2008-01-12  8.446 11.256146       4.376710
    ## 7  2008-01-13  9.863 10.905084       4.379253
    ## 8  2008-01-14 11.992 10.376898       4.387779
    ## 9  2008-01-15  7.965  9.601585       4.411860
    ## 10 2008-01-16  4.875  8.722424       4.468476

``` r

sqrt(mean((actual - out$var1.pred)^2))
```

    ## [1] 2.886066

``` r

plot(grid$time, actual, type = "b", ylim = range(actual, out$var1.pred),
     xlab = "January 2008", ylab = expression(PM[10]~(mu*g/m^3)), pch = 16)
lines(grid$time, out$var1.pred, type = "b", col = "#007D83", pch = 1)
legend("topright", c("Observed", "gstat"), col = c("black", "#007D83"),
       pch = c(16, 1), lty = 1, bty = "n")
```

![](gstat_files/figure-html/compare-1.png)
