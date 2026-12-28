#' Extract coordinates in observation order
#'
#' @param x An \code{STSDF} training set or \code{STFDF} prediction grid.
#' @return A data frame with spatial coordinates \code{x} and \code{y} and
#'   time \code{t} in seconds since the Unix epoch. Sparse rows follow the
#'   observation index. On a full grid, sites vary fastest within each time.
#' @noRd
.gp_coords <- function(x) {
  xy <- sp::coordinates(x@sp)
  time <- as.numeric(as.POSIXct(zoo::index(x@time), tz = "UTC"))
  idx <- if (inherits(x, "STSDF")) x@index else
    expand.grid(seq_len(nrow(xy)), seq_along(time))
  data.frame(x = xy[idx[, 1], 1], y = xy[idx[, 1], 2], t = time[idx[, 2]])
}

#' Fit an intercept-only Gaussian process and predict on a full grid
#'
#' Rows with non-finite responses are excluded. DiceKriging and TMB share
#' a spatial scale based on the larger coordinate span and a time scale
#' based on the training duration. sdmTMB uses consecutive time indices.
#'
#' @param engine One of \code{"DiceKriging"}, \code{"TMB"} or \code{"sdmTMB"}.
#' @param response Name of the numeric response column in \code{data}.
#' @param data An \code{STSDF} with Cartesian point coordinates.
#' @param grid An \code{STFDF} in the same coordinate system as \code{data}.
#' @return An \code{autoKrigeST} list containing the prediction grid
#'   \code{krige_output}, the fit \code{var_model} and the engine name.
#' @noRd
.predict_gp <- function(engine, response, data, grid) {
  if (!requireNamespace(engine, quietly = TRUE))
    stop("Install ", engine, " to use this engine.")
  if (isTRUE(sf::st_is_longlat(data@sp)))
    stop("Project coordinates before fitting a GP.")
  y <- data@data[[response]]
  keep <- is.finite(y)
  train <- .gp_coords(data)[keep, ]
  y <- y[keep]
  if (length(unique(y)) < 2L) stop("Need two distinct finite observations.")
  target <- .gp_coords(grid)
  times <- sort(unique(train$t))
  if (engine == "sdmTMB") {
    if (length(times) < 2L || length(unique(diff(times))) != 1L)
      stop("sdmTMB requires equally spaced training times.")
    if (!all(target$t %in% times)) stop("sdmTMB requires observed time steps.")
    train$t <- match(train$t, times)
    target$t <- match(target$t, times)
    train$value <- y
    mesh <- sdmTMB::make_mesh(train, c("x", "y"), cutoff = 0)
    fit <- sdmTMB::sdmTMB(value ~ 1, data = train, mesh = mesh,
                          time = "t", spatiotemporal = "ar1")
    pred <- stats::predict(fit, newdata = target, se_fit = TRUE)
    mu <- pred$est
    variance <- pred$est_se^2
  } else {
    # Use one common spatial scale to preserve distances.
    origin <- vapply(train, min, numeric(1))
    span <- vapply(train, max, numeric(1)) - origin
    scale <- c(rep(max(span[1:2]), 2), span[3])
    scale[scale == 0] <- 1
    normalize <- function(d) as.data.frame(base::scale(d, origin, scale))
    train <- normalize(train)
    target <- normalize(target)
    if (engine == "DiceKriging") {
      fit <- DiceKriging::km(design = train, response = y, iso = TRUE,
                             nugget.estim = TRUE, control = list(trace = FALSE))
      pred <- DiceKriging::predict(fit, newdata = target, type = "UK",
                                  cov.compute = FALSE)
      mu <- pred$mean
      variance <- pred$sd^2
    } else {
      pred <- .tmb_gp(train, y, target)
      fit <- pred$fit
      mu <- pred$mean
      variance <- pred$variance
    }
  }
  grid@data <- data.frame(var1.pred = as.numeric(mu), var1.var = as.numeric(variance))
  structure(list(krige_output = grid, var_model = fit, engine = engine),
            class = c("autoKrigeST", "list"))
}

#' Fit an exponential Gaussian process with independent measurement noise
#'
#' The first call compiles the bundled TMB template in the session temporary
#' directory. Subsequent calls reuse the loaded library.
#'
#' @param train Data frame of scaled training coordinates \code{x}, \code{y}
#'   and \code{t}.
#' @param y Numeric response vector in training row order.
#' @param target Prediction coordinates with the same columns and scaling.
#' @return A list with the \code{nlminb} result \code{fit}, conditional
#'   \code{mean} and latent process \code{variance} in target row order.
#'   The variance excludes measurement noise and parameter uncertainty.
#' @noRd
.tmb_gp <- function(train, y, target) {
  dll <- "autostkgp"
  if (!dll %in% names(getLoadedDLLs())) {
    src <- system.file("tmb", "autostkgp.cpp", package = "autoSTK", mustWork = TRUE)
    file.copy(src, tempdir(), overwrite = TRUE)
    cpp <- file.path(tempdir(), basename(src))
    TMB::compile(cpp, flags = "-O1 -g0", max.order = 1)
    dyn.load(TMB::dynlib(file.path(tempdir(), dll)))
  }
  d <- as.matrix(stats::dist(train))
  obj <- TMB::MakeADFun(list(y = y, distance = d),
    list(mu = mean(y), log_range = log(0.3), log_sill = log(stats::var(y)),
         log_noise = log(stats::var(y) / 10)), DLL = dll, silent = TRUE)
  fit <- stats::nlminb(obj$par, obj$fn, obj$gr)
  if (fit$convergence != 0) warning(fit$message)
  p <- exp(fit$par[-1])
  K <- p[2] * exp(-d / p[1])
  diag(K) <- diag(K) + p[3]
  L <- t(chol(K))
  # Cross distances only, never allocate a target-by-target covariance matrix.
  cross <- sqrt(Reduce(`+`, Map(function(a, b) outer(a, b, "-")^2, train, target)))
  V <- forwardsolve(L, p[2] * exp(-cross / p[1]))
  mu <- fit$par[1] + crossprod(V, forwardsolve(L, y - fit$par[1]))
  list(fit = fit, mean = mu, variance = pmax(0, p[2] - colSums(V^2)))
}
