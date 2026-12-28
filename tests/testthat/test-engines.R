wind_sample <- function() {
  data("wind", package = "gstat", envir = environment())
  degrees <- function(x) as.numeric(sp::char2dms(as.character(x)))
  xy <- sf::st_as_sf(data.frame(x = degrees(wind.loc$Longitude),
                                y = degrees(wind.loc$Latitude)),
                     coords = c("x", "y"), crs = 4326)
  xy <- sf::st_coordinates(sf::st_transform(xy, 2157)) / 1000
  data.frame(x = xy[, 1], y = xy[, 2],
             time = rep(as.Date("1961-01-01") + 0:9, each = 12),
             z = as.vector(t(as.matrix(wind[1:10, as.character(wind.loc$Code)]))))
}

test_that("sparse input retains observations and time ordering", {
  d <- wind_sample()[-c(1, 6, 20), ]
  s <- sf::st_as_sf(d, coords = c("x", "y"))
  expect_equal(.to_stsdf(d)@data$z, d$z)
  expect_equal(.to_stsdf(s)@index, .to_stsdf(d)@index)
  s$time <- NULL
  expect_error(.to_stsdf(s), "time column")
})

for (engine_name in c("TMB", "DiceKriging", "sdmTMB")) local({
  engine <- engine_name
  test_that(paste(engine, "predicts on a grid without a response"), {
    skip_on_cran()
    skip_if_not_installed(engine)
    set.seed(42)
    d <- wind_sample()
    hold <- d$x == d$x[6]
    ans <- autoKrigeST(z ~ 1, d[!hold, ], d[hold, 1:3], engine = engine)
    expect_s3_class(ans, "autoKrigeST")
    expect_s4_class(ans$krige_output, "STFDF")
    result <- ans$krige_output@data
    expect_equal(nrow(result), 10L)
    expect_true(all(is.finite(result$var1.pred)))
    expect_true(all(is.finite(result$var1.var) & result$var1.var >= 0))
  })
})

test_that("chunking preserves site order at every time including a singleton tail", {
  d <- wind_sample()
  grid <- d[d$x %in% d$x[1:5], 1:3]
  fit <- fitVariogramST(z ~ 1, d[!d$x %in% d$x[6], ], typestv = "metric",
                        candidate_model = c("Sph", "Gau", "Exp"),
                        tlags = 0:4, cutoff = 350, width = 40, aniso_method = "linear")
  predict_grid <- function(n) predictKrigeST(fit, d, grid, z ~ 1,
                                              predict_chunk = n)$krige_output
  expect_equal(as.matrix(predict_grid(2)@data), as.matrix(predict_grid(NULL)@data),
               ignore_attr = TRUE)
  expect_error(predict_grid(0), "positive integer")
})

test_that("candidate mapping uses the caller's future plan", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  future::value(future::future(NULL))
  before <- future::plan()
  d <- wind_sample()
  out <- selectModelST(d[d$x != d$x[6], ], z ~ 1, c("metric", "separable"),
                       candidate_model = c("Sph", "Gau", "Exp"), parallel = TRUE,
                       tlags = 0:4, cutoff = 350, width = 40, aniso_method = "linear")
  expect_equal(nrow(out$comparison), 2L)
  expect_true(all(is.finite(out$comparison$score)))
  expect_identical(future::plan(), before)
})

test_that("random and uneven space-time folds score each observation once", {
  d <- wind_sample()
  d$z <- seq_len(nrow(d))
  seen <- numeric()
  local_mocked_bindings(autoKrigeST = function(new_data, ...) {
    seen <<- c(seen, new_data@data$z)
    list(krige_output = list(var1.pred = .to_stfdf(new_data)@data$z + 1))
  })
  for (kind in c("random", "spacetime")) {
    seen <- numeric()
    res <- autoKrigeST.cv(d, fold_dim = kind, formula = z ~ 1, nfold = 9L)
    expect_equal(sort(seen), d$z)
    expect_equal(res$RMSE, rep(1, 9))
    expect_equal(res$BIAS, rep(1, 9))
  }
})

test_that("time lags respect the units of the fitted variogram", {
  d <- .to_stsdf(wind_sample())
  expect_equal(max(.obs_lag_pairs(d, "days")$timelag), 9)
  expect_equal(max(.obs_lag_pairs(d, "hours")$timelag), 216)
})
