## autoKrigeST.cv

#' Cross-validation of spatiotemporal Kriging
#'
#' @param data A full space-time grid in any input format accepted by autoKrigeST.
#' @param fold_dim character. the dimension at which you want to cross-validate (spatial, temporal, spacetime, and random)
#' @param nfold integer. the number of folds. 10 as the default
#' @param formula formula. e.g., y~1
#' @param type_stv character. One of 'sumMetric', 'metric', 'productSum', and 'separable'
#' @param block numeric. passed to conduct block spatiotemporal Kriging.
#' @param model character vector. Default is c("Sph", "Exp", "Gau", "Ste"), but users can specify the list of theoretical variograms by referring gstat::vgm.
#' @param kappa numeric vector. Kappa values tested for Matern-family variogram models.
#' @param fix.values numeric vector. Initial values in order of nugget, range, and sill, respectively.
#' @param tlags integer vector (increasing, preferably to be consecutive). temporal lags.
#' @param cutoff numeric. The maximum distance at which the sample variogram will be computed.
#' @param width numeric. The interval at which the variogram cloud will be summarized.
#' @param nmax integer or positive infinite. The maximum number of spatiotemporal neighbors to conduct the local spatiotemporal Kriging.
#' @param aniso_method character. One of 'vgm', 'linear', 'range', and 'metric'. Please refer to ?gstat::estiStAni.
#' @param type_joint character. The model form of joint spatiotemporal variogram.
#' @param prodsum_k numeric. The parameter for the case when 'productSum' is chosen for type_stv.
#' @param surface logical. If TRUE, also return variogram surface in fitting path.
#' @param start_vals numeric vector (3). The initial values to optimize the spatiotemporal variogram model.
#' @param miscFitOptions list. See ?automap::autofitVariogram.
#' @param measurement_error numeric vector of length 3: spatial, temporal, and joint measurement error terms.
#' @param cores integer. The number of threads that will be used to compute the sample spatiotemporal variogram.
#' @param seed integer. Random seed for fold generation.
#' @param variogram_from_full logical. If TRUE, fit one ST variogram on full data and reuse across folds.
#' @param optimizer character. Optimization method passed to ST variogram fitting.
#' @param objective character. Objective for ST variogram fitting ('WLS' or 'MLE').
#' @param n_restart integer. Number of restarts for optimizer = 'lbfgsb'.
#' @param optimizer_control list. Extra control options forwarded to the selected optimizer.
#' @return The cross-validated spatiotemporal Kriging results.
#' @examples
#' \donttest{
#' library(sp)
#' library(gstat)
#' library(spacetime)
#' library(stars)
#' library(dplyr)
#' data(air)
#' deair <- STFDF(stations, dates, data.frame(PM10 = as.vector(air)))
#' deair_sf <- st_as_stars(deair, crs = "+proj=longlat +ellps=sphere")
#' deair_sf <- st_transform(deair_sf, 3857)
#' deair_r <- as(deair_sf, "STFDF")
#' deair_r@sp@proj4string <- CRS("EPSG:3857")
#' deair_rs <- deair_r[, 3751:3800]
#' ## autoKrigeST.cv test
#' \dontrun{
#' akst_cv_t <- autoKrigeST.cv(
#'   formula = PM10 ~ 1, data = deair_rs, nfold = 3, fold_dim = "temporal",
#'   cutoff = 300000, width = 30000, tlags = 0:7, cores = 8
#' )
#' akst_cv_s <- autoKrigeST.cv(
#'   formula = PM10 ~ 1, data = deair_rs, nfold = 3, fold_dim = "spatial",
#'   cutoff = 300000, width = 30000, tlags = 0:7, cores = 8
#' )
#' # akst_cv_r = autoKrigeST.cv(formula = PM10~1, data = deair_rs,  nfold = 3, fold_dim = 'random',
#' #                          cutoff = 300000, width = 30000, tlags = 0:7, cores = 8)
#' akst_cv_spt <- autoKrigeST.cv(
#'   formula = PM10 ~ 1, data = deair_rs, nfold = 4, fold_dim = "spacetime",
#'   cutoff = 300000, width = 30000, tlags = 0:7, cores = 8
#' )
#' }
#' }
#' @importFrom sp coordinates
#' @importFrom stats kmeans setNames
#' @importFrom methods as
#' @export
autoKrigeST.cv <- function(data,
                           fold_dim = c('spatial', 'temporal', 'random', 'spacetime'),
                           nfold = 10L,
                           formula,
                           type_stv = "sumMetric",
                           block = 0,
                           model = c("Sph", "Exp", "Gau", "Ste"),
                           kappa = c(0.05, seq(0.2, 2, 0.1), 5, 10),
                           fix.values = c(NA, NA, NA),
                           tlags = 0:6,
                           cutoff = 2e4,
                           width = 5e2,
                           nmax = Inf,
                           aniso_method = "vgm",
                           type_joint = "Exp",
                           prodsum_k = 0.25,
                           surface = FALSE,
                           start_vals = c(NA, NA, NA),
                           miscFitOptions = list(),
                           measurement_error = c(0, 0, 0),
                           cores = 1,
                           seed = 130425L,
                           variogram_from_full = FALSE,
                           optimizer = "lbfgsb",
                           objective = "WLS",
                           n_restart = 1L,
                           optimizer_control = list()) {
  fold_dim <- match.arg(fold_dim)

  if (!inherits(data, "STFDF")) data <- .to_stfdf(data)
  len_time <- nrow(data@time)
  len_space <- length(data@sp)
  set.seed(seed)
  get_data_fold <- function(data, dimension = fold_dim, nfold) {
    data_fold <- vector("list", length = nfold)
    data_validation <- vector("list", length = nfold)

    if (grepl("^spatial$|^space$", dimension)) {
      sp_coords <- sp::coordinates(data@sp)
      sp_coords_km <- stats::kmeans(sp_coords, nfold)
      indices <- sp_coords_km$cluster

      vv <- split(1:len_space, indices)
      for (i in seq_len(length(vv))) {
        idata <- data[-vv[[i]], , drop = FALSE]
        vdata <- data[vv[[i]], , drop = FALSE]
        data_fold[[i]] <- as(idata, "STSDF")
        data_validation[[i]] <- as(vdata, "STSDF")
      }
    }
    if (grepl("^(temp|tim)", dimension)) {
      q <- len_time %% nfold
      if (q != 0) {
        targ <- floor(len_time / nfold)
        v <- rep(targ, nfold)
        vindex <- sample(nfold, q, replace = FALSE)
        v[vindex] <- v[vindex] + 1
      } else {
        targ <- len_time / nfold
        v <- rep(targ, nfold)
      }
      vv <- split(c(1:len_time), rep(1:nfold, v))

      for (i in seq_len(length(vv))) {
        idata <- data[, -vv[[i]], drop = FALSE]
        vdata <- data[, vv[[i]], drop = FALSE]
        data_fold[[i]] <- as(idata, "STSDF")
        data_validation[[i]] <- as(vdata, "STSDF")
      }
    }
    if (grepl("^(spatiotemp|spacetime)", dimension)) {
      if (sqrt(nfold) %% 1 > 0) {
        stop("Spatiotemporal CV is only available for integer sqrt(nfold).")
      }
      q_t <- len_time %% sqrt(nfold)
      if (q_t != 0) {
        targ <- floor(len_time / sqrt(nfold))
        v_t <- rep(targ, sqrt(nfold))
        v_tindex <- sample(sqrt(nfold), q_t, replace = FALSE)
        v_t[v_tindex] <- v_t[v_tindex] + 1
      } else {
        targ <- len_time / sqrt(nfold)
        v_t <- rep(targ, sqrt(nfold))
      }

      sp_coords <- sp::coordinates(data@sp)
      sp_coords_km <- stats::kmeans(sp_coords, sqrt(nfold))
      indices <- sp_coords_km$cluster

      vv_sp <- split(1:len_space, indices)
      vv_t <- split(c(1:len_time), rep(1:sqrt(nfold), v_t))
      # vv_sp = split(c(1:len_space), rep(1:sqrt(nfold), v_sp))

      for (i in seq_len(length(vv_sp))) {
        for (j in seq_len(length(vv_t))) {
          idata <- data[-vv_sp[[i]], -vv_t[[j]], drop = FALSE]
          vdata <- data[vv_sp[[i]], vv_t[[j]], drop = FALSE]
          data_fold[[sqrt(nfold) * (i - 1) + j]] <- as(idata, "STSDF")
          data_validation[[sqrt(nfold) * (i - 1) + j]] <- as(vdata, "STSDF")
        }
      }
    }

    if (grepl("^rand", dimension)) {
      sparse <- as(data, "STSDF")
      folds <- sample(rep_len(seq_len(nfold), nrow(sparse@data)))
      subset_rows <- function(rows) {
        spacetime::STSDF(sparse@sp, zoo::index(sparse@time),
                         sparse@data[rows, , drop = FALSE], sparse@index[rows, , drop = FALSE])
      }
      for (i in seq_len(nfold)) {
        data_fold[[i]] <- subset_rows(folds != i)
        data_validation[[i]] <- subset_rows(folds == i)
      }
    }
    return(list(data_fold, data_validation))
  }

  folded <- get_data_fold(data = data, dimension = fold_dim, nfold = nfold)
  data_fold       <- folded[[1]]
  data_validation <- folded[[2]]

  # Optionally fit one variogram on the full dataset and reuse across folds.
  # Validation observations influence this shared fit.
  full_vgm_fit <- NULL
  if (variogram_from_full) {
    message("Fitting variogram on full dataset (variogram_from_full = TRUE)...")
    full_vgm_fit <- fitVariogramST(
      formula           = formula,
      data              = .to_stsdf(data),
      typestv           = type_stv,
      candidate_model   = model,
      tlags             = tlags,
      cutoff            = cutoff,
      width             = width,
      aniso_method      = aniso_method,
      type_joint        = type_joint,
      measurement_error = measurement_error,
      cores             = cores,
      optimizer         = optimizer,
      objective         = objective,
      n_restart         = n_restart,
      optimizer_control = optimizer_control
    )
  }

  cvresult <- mapply(function(id, vd) {
    if (variogram_from_full && !is.null(full_vgm_fit)) {
      # Reuse pre-fitted variogram; only predict
      kriged_obj <- predictKrigeST(
        fit     = full_vgm_fit,
        data    = id,
        newdata = vd,
        formula = formula,
        nmax    = nmax
      )
    } else {
      kriged_obj <- autoKrigeST(
        formula           = formula,
        input_data        = id,
        new_data          = vd,
        type_stv          = type_stv,
        model             = model,
        block             = block,
        kappa             = kappa,
        fix.values        = fix.values,
        tlags             = tlags,
        cutoff            = cutoff,
        width             = width,
        nmax              = nmax,
        prodsum_k         = prodsum_k,
        measurement_error = measurement_error,
        cores             = cores,
        optimizer         = optimizer,
        objective         = objective,
        n_restart         = n_restart,
        optimizer_control = optimizer_control
      )
    }

    kriged    <- kriged_obj$krige_output$var1.pred
    pos <- vd@index[, 1] + (vd@index[, 2] - 1L) * length(vd@sp)
    error <- kriged[pos] - vd@data[[as.character(formula)[2L]]]
    RMSE <- sqrt(mean(error^2, na.rm = TRUE))
    MAE  <- mean(abs(error), na.rm = TRUE)
    BIAS <- mean(error, na.rm = TRUE)
    c(RMSE = RMSE, MAE = MAE, BIAS = BIAS)
  }, data_fold, data_validation, SIMPLIFY = FALSE)

  res <- do.call(rbind, cvresult)
  res <- data.frame(cbind(CVFold = seq_len(nfold), res))
  return(res)
}
