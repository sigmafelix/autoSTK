# optimizer_local.R — multi-start L-BFGS-B wrapper for vgmST fitting.

# Rebuild the components in gstat::extractPar order using public constructors.
.set_stvgm_par <- function(model_template, par) {
  p <- unname(par)
  component <- function(v, i, nugget = TRUE) {
    j <- nrow(v)
    gstat::vgm(p[i], as.character(v$model[j]), p[i + 1L],
               nugget = if (nugget) p[i + 2L] else 0, kappa = v$kappa[j])
  }
  m <- model_template
  type <- m$stModel
  switch(type,
    separable = {
      p <- c(1 - p[2], p[1:2], 1 - p[4], p[3:5])
      gstat::vgmST(type, space = component(m$space, 1),
                   time = component(m$time, 4), sill = p[7])
    },
    productSumOld = gstat::vgmST(type, space = component(m$space, 1, FALSE),
                                 time = component(m$time, 3, FALSE),
                                 sill = p[5], nugget = p[6]),
    productSum = gstat::vgmST(type, space = component(m$space, 1),
                              time = component(m$time, 4), k = p[7]),
    sumMetric = gstat::vgmST(type, space = component(m$space, 1),
                             time = component(m$time, 4),
                             joint = component(m$joint, 7), stAni = p[10]),
    simpleSumMetric = gstat::vgmST(type, space = component(m$space, 1, FALSE),
                                   time = component(m$time, 3, FALSE),
                                   joint = component(m$joint, 5, FALSE),
                                   nugget = p[7], stAni = p[8]),
    metric = gstat::vgmST(type, joint = component(m$joint, 1), stAni = p[4]),
    stop("Unsupported model: ", type)
  )
}

# Multi-start L-BFGS-B optimisation via gstat::fit.StVariogram.
#
# Arguments:
#   stva_emp       — empirical ST variogram
#   model_template — initial vgmST model
#   bounds         — list(lower, upper) from st_param_bounds()
#   n_restart      — number of optimisation runs (1 = current behaviour)
#   maxit          — maximum L-BFGS-B iterations
#
# Returns the best-fitting vgmST object (lowest MSE).
.optimize_stv_lbfgsb <- function(stva_emp, model_template, bounds,
                                  n_restart = 1L, maxit = 2500L) {
  best_model <- NULL
  best_mserr <- Inf

  for (i in seq_len(n_restart)) {
    if (i == 1) {
      mod_start <- model_template
    } else {
      # Sample a new starting point from within bounds via LHS
      if (requireNamespace("lhs", quietly = TRUE)) {
        u <- lhs::randomLHS(1L, length(bounds$lower))[1L, ]
      } else {
        u <- stats::runif(length(bounds$lower))
      }
      new_par   <- bounds$lower + u * (bounds$upper - bounds$lower)
      mod_start <- .set_stvgm_par(model_template, new_par)
    }

    # Clamp starting params inside bounds
    init_par <- gstat::extractPar(mod_start)
    init_par <- pmax(pmin(init_par, bounds$upper), bounds$lower)
    mod_start_clamped <- .set_stvgm_par(mod_start, init_par)
    mod_fit <- tryCatch(
      gstat::fit.StVariogram(
        object = stva_emp, model = mod_start_clamped, method = "L-BFGS-B",
        lower = bounds$lower, upper = bounds$upper, control = list(maxit = maxit)
      ),
      error = function(e) NULL
    )

    if (!is.null(mod_fit)) {
      mserr <- attr(mod_fit, "MSE")
      if (!is.null(mserr) && is.finite(mserr) && mserr < best_mserr) {
        best_mserr <- mserr
        best_model <- mod_fit
      }
    }
  }

  if (is.null(best_model)) {
    warning("All optimisation attempts failed; returning initial model template.")
    best_model <- model_template
  }

  best_model
}
