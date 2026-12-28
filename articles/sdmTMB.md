# Predict daily PM10 in Germany with sdmTMB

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

## Fit with sdmTMB

The Gaussian model combines a spatial field with an AR(1) field on a
mesh built from observed locations. Use equally spaced times. Prediction
dates must occur in the training set. Station DETH042 lies inside the
station network. Outside the mesh the spatial contribution can
disappear. Inspect the fit for convergence warnings and the estimated
temporal correlation.

``` r

fit <- autoKrigeST(PM10 ~ 1, train, grid, engine = "sdmTMB")
```

    ## Prediction can be slow when `se_fit = TRUE` and random fields are included
    ## (i.e., `re_form = NULL`). Consider using the `nsim` argument to take draws from
    ## the joint precision matrix and summarizing the standard deviation of those
    ## draws.

``` r

print(fit$var_model)
```

    ## Spatiotemporal model fit by ML ['sdmTMB']
    ## Formula: value ~ 1
    ## Mesh: mesh (isotropic covariance)
    ## Time column: t
    ## Data: train
    ## Family: gaussian(link = 'identity')
    ##  
    ## Conditional model:
    ##             coef.est coef.se
    ## (Intercept)    11.65    2.75
    ## 
    ## Dispersion parameter: 1.54
    ## Spatiotemporal AR1 correlation (rho): 0.39
    ## Matérn range: 347.78
    ## Spatial SD: 2.73
    ## Spatiotemporal marginal AR1 SD: 2.44
    ## ML criterion at convergence: 285.052
    ## 
    ## See ?tidy.sdmTMB to extract these values as a data frame.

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
    ## 1  2008-01-07  9.215 10.016646      0.8084497
    ## 2  2008-01-08 13.278 14.247682      0.8199707
    ## 3  2008-01-09 11.523 14.204528      0.7836031
    ## 4  2008-01-10  7.348 10.372916      0.8134733
    ## 5  2008-01-11  6.354  9.708984      0.7744231
    ## 6  2008-01-12  8.446 10.769676      0.7703366
    ## 7  2008-01-13  9.863 11.294060      0.8172321
    ## 8  2008-01-14 11.992 15.005028      0.8203294
    ## 9  2008-01-15  7.965  9.684940      0.8647966
    ## 10 2008-01-16  4.875  6.259977      0.9260909

``` r

sqrt(mean((actual - out$var1.pred)^2))
```

    ## [1] 2.249036

``` r

plot(grid$time, actual, type = "b", ylim = range(actual, out$var1.pred),
     xlab = "January 2008", ylab = expression(PM[10]~(mu*g/m^3)), pch = 16)
lines(grid$time, out$var1.pred, type = "b", col = "#007D83", pch = 1)
legend("topright", c("Observed", "sdmTMB"), col = c("black", "#007D83"),
       pch = c(16, 1), lty = 1, bty = "n")
```

![](sdmTMB_files/figure-html/compare-1.png)
