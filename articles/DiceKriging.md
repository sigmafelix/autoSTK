# Map daily PM10 in Germany with DiceKriging

## Prepare the monitoring network

Fit a model to daily rural background PM10 measurements from 7–16
January 2008. The eleven German stations below have complete records for
these ten days. Project their locations using the European equal-area
projection (EPSG 3035) with kilometres as the linear unit. This keeps
coordinate values small enough for the spatial mesh used in the sdmTMB
example.

``` r

library(autoSTK)
library(sf)
library(spacetime)
library(stars)
set.seed(2026)
data(air, package = "spacetime")
ids <- c("DENI063", "DEBE056", "DEHE046", "DESH008", "DESN049", "DESN076",
         "DETH026", "DEMV017", "DETH061", "DERP014", "DEBY047")
days <- as.Date("2008-01-07") + 0:9
pm <- air[ids, match(days, dates)]
stopifnot(!anyNA(pm))
laea_km <- sub("units=m", "units=km", st_crs(3035)$proj4string)
sites <- st_transform(st_as_sf(stations[match(ids, rownames(air)), ]), laea_km)
deair <- STFDF(as(st_geometry(sites), "Spatial"), days,
               data.frame(PM10 = as.vector(pm)))
train <- as(deair, "STSDF")
```

## Separate interpolation from extrapolation

The station network’s convex hull defines the interpolation region. The
rest of Germany is the extrapolation region. The six maps cover 10–15
January 2008. All six dates occur in the training data, so this
distinction is purely spatial.

Clip a 20 km grid to each region. A cell crossing the hull contributes a
piece to each side. Use a point on each piece so a prediction location
cannot fall across the border, even along the coast.

``` r

germany <- st_transform(st_as_sfc(DE), laea_km)
hull <- st_convex_hull(st_union(st_geometry(sites)))
inner <- st_intersection(germany, hull)
outer <- st_difference(germany, hull)
cells <- st_make_grid(germany, cellsize = 20)
map_days <- days[4:9]

make_grid <- function(region) {
  pieces <- st_intersection(cells, region)
  pieces <- pieces[st_dimension(pieces) == 2]
  points <- st_point_on_surface(pieces)
  grid <- STFDF(as(points, "Spatial"), map_days,
                data.frame(PM10 = rep(NA_real_, length(points) * length(map_days))))
  list(cells = pieces, grid = grid)
}
inside <- make_grid(inner)
outside <- make_grid(outer)
```

## Fit with DiceKriging

Estimate a Matérn 5/2 kernel with a common length scale and an estimated
nugget. Both spatial axes are divided by the larger spatial span. Time
is divided by the training duration. These choices set the relative
weight of one day and one kilometre. Dense covariance factorization
makes small station networks a good starting point.

Fit each region separately using the same observations and settings.
Reset the seed so any random starting values match across fits.

``` r

fit_region <- function(grid) {
  set.seed(2026)
  autoKrigeST(PM10 ~ 1, train, grid, engine = "DiceKriging")
}
interpolation <- fit_region(inside$grid)
extrapolation <- fit_region(outside$grid)
show(interpolation$var_model)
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

``` r

interpolated <- st_as_stars(interpolation$krige_output)$var1.pred
extrapolated <- st_as_stars(extrapolation$krige_output)$var1.pred
```

## Compare the two surfaces

The solid blue line encloses the interpolated surface. The extrapolated
surface runs from this line to the dashed national border. Black dots
show the stations. Colours use the same PM10 scale for all six dates and
all four engines. Predictions far from the stations rely more heavily on
the fitted covariance model.

``` r

stopifnot(all(dim(interpolated) == c(length(inside$cells), length(map_days))),
          all(dim(extrapolated) == c(length(outside$cells), length(map_days))),
          all(is.finite(interpolated)), all(is.finite(extrapolated)))
breaks <- c(-Inf, seq(8, 20, by = 2), Inf)
colours <- hcl.colors(length(breaks) - 1, "YlOrRd", rev = TRUE)
draw_cells <- function(cells, values) {
  bins <- cut(values, breaks)
  plot(cells, add = TRUE, col = colours[bins], border = NA)
}

par(mfrow = c(3, 2), mar = c(0, 0, 2, 0), oma = c(5, 0, 0, 0))
for (i in seq_along(map_days)) {
  plot(germany, col = NA, border = NA, main = format(map_days[i], "%d %b %Y"))
  draw_cells(outside$cells, extrapolated[, i])
  draw_cells(inside$cells, interpolated[, i])
  plot(germany, add = TRUE, border = "grey20", lty = 2, lwd = 1.3)
  plot(inner, add = TRUE, border = "#12539A", lwd = 2, col = NA)
  plot(st_geometry(sites), add = TRUE, pch = 16, cex = 0.7)
}
par(fig = c(0, 1, 0, 0.055), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
plot.new()
legend("top", legend = c("Interpolation boundary", "Extrapolation limit", "Stations"),
       col = c("#12539A", "grey20", "black"), lty = c(1, 2, NA),
       lwd = c(2, 1.3, NA), pch = c(NA, NA, 16), horiz = TRUE, bty = "n", cex = 0.85)
legend("bottom", title = expression(PM[10]~(mu*g/m^3)),
       legend = c("<=8", "8-10", "10-12", "12-14", "14-16", "16-18", "18-20", ">20"),
       fill = colours, horiz = TRUE, bty = "n", cex = 0.8)
```

![Daily PM10 in Germany from 10 to 15 January 2008 with the station hull
and national border outlining the two prediction
regions.](DiceKriging_files/figure-html/map-1.png)
