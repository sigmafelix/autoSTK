# Predict daily PM10 in Germany with DiceKriging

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

## Fit with DiceKriging

Estimate a Matérn 5/2 kernel with a common length scale and an estimated
nugget. Both spatial axes are divided by the larger spatial span. Time
is divided by the training duration. These choices set the relative
weight of one day and one kilometre. Dense covariance factorization
makes small station networks a good starting point.

``` r

fit <- autoKrigeST(PM10 ~ 1, train, grid, engine = "DiceKriging")
show(fit$var_model)
```

    ## 
    ## Call:
    ## DiceKriging::km(design = train, response = y, nugget.estim = TRUE, 
    ##     control = list(trace = FALSE), iso = TRUE)
    ## 
    ## Trend  coeff.:
    ##                Estimate
    ##  (Intercept)    11.2596
    ## 
    ## Covar. type  : matern5_2, isotropic
    ## Covar. coeff.:
    ##                Estimate
    ##        theta     0.2499
    ## 
    ## Variance estimate: 23.73223
    ## 
    ## Nugget effect estimate: 5.937661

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
    ## 1  2008-01-07  9.215 10.970124       3.898728
    ## 2  2008-01-08 13.278 14.084649       3.817754
    ## 3  2008-01-09 11.523 14.210853       3.810566
    ## 4  2008-01-10  7.348 11.211202       3.809944
    ## 5  2008-01-11  6.354  9.811899       3.809810
    ## 6  2008-01-12  8.446 10.416772       3.809810
    ## 7  2008-01-13  9.863 11.962834       3.809944
    ## 8  2008-01-14 11.992 13.138783       3.810566
    ## 9  2008-01-15  7.965  9.784005       3.817754
    ## 10 2008-01-16  4.875  5.818126       3.898728

``` r

sqrt(mean((actual - out$var1.pred)^2))
```

    ## [1] 2.272525

``` r

plot(grid$time, actual, type = "b", ylim = range(actual, out$var1.pred),
     xlab = "January 2008", ylab = expression(PM[10]~(mu*g/m^3)), pch = 16)
lines(grid$time, out$var1.pred, type = "b", col = "#007D83", pch = 1)
legend("topright", c("Observed", "DiceKriging"), col = c("black", "#007D83"),
       pch = c(16, 1), lty = 1, bty = "n")
```

![](DiceKriging_files/figure-html/compare-1.png)
