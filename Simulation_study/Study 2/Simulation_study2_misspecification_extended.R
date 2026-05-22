############################################################
# Misspecification simulation study for RMST inference
# Proposed estimator:  Defective Gompertz regression model
# Competing methods:
#   (1) Kaplan-Meier RMST (nonparametric benchmark)
#   (2) Weibull regression RMST (proper parametric competitor)
#   (3) Royston-Parmar flexible parametric model (via flexsurv)
#
# Study design
#   Block A: Non-cure parametric data-generating mechanisms
#     A1: Weibull increasing hazard
#     A2: Weibull decreasing hazard
#     A3: Log-normal non-monotone hazard
#   Block B: Mixture cure data-generating mechanisms
#     B1: Mixture cure with Weibull latency, shape ~ 1
#     B2: Mixture cure with Weibull latency, increasing hazard
#     B3: Mixture cure with log-normal latency
#
# Default design choices
#   tau    = 20
#   n      = seq(100, 1000, 100) per group
#   Censoring: C ~ Uniform(0, 30)
#   Target true RMSTs matched to the colorectal cancer application
#
# NOTE ON ROYSTON-PARMAR:
#   Requires the 'flexsurv' package (>= 2.0).
#   Install with: install.packages("flexsurv")
#   The model is fitted via flexsurvspline() with k = 2 internal
#   knots on the log-cumulative-hazard scale (scale = "hazard"),
#   which gives a smooth, proper parametric survival function.
#   RMST is obtained by numerically integrating the fitted
#   survival function up to tau using flexsurv::rmst_flexsurvreg().
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(numDeriv)
  library(parallel)
  library(survival)
  library(survRM2)
  library(flexsurv)   # NEW: for Weibull regression and Royston-Parmar
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
})

set.seed(10101)
start.time <- Sys.time()

############################################################
# 1. Utility functions
############################################################

safe_integrate <- function(f, lower, upper, rel.tol = 1e-10,
                           subdivisions = 1000) {
  integrate(
    f = f,
    lower = lower,
    upper = upper,
    rel.tol = rel.tol,
    subdivisions = subdivisions
  )$value
}

root_solve <- function(fun, interval = c(-30, 20),
                       extendInt = "yes") {
  uniroot(fun, interval = interval, extendInt = extendInt)$root
}

classify_crossing <- function(time_grid, S0, S1, tol = 1e-6) {
  d <- S1 - S0
  d[abs(d) < tol] <- 0
  d_nonzero <- d[d != 0]
  if (length(d_nonzero) <= 1) return(FALSE)
  any(diff(sign(d_nonzero)) != 0)
}

############################################################
# 2. True survival, hazard, RMST, and random generation
############################################################

#-------------------------
# Weibull  S(t) = exp(-lambda * t^shape)
#-------------------------

surv_weibull <- function(t, shape, lambda) {
  exp(-lambda * t^shape)
}

haz_weibull <- function(t, shape, lambda) {
  lambda * shape * t^(shape - 1)
}

rmst_weibull_true <- function(tau, shape, lambda) {
  safe_integrate(
    f = function(tt) surv_weibull(tt, shape = shape, lambda = lambda),
    lower = 0,
    upper = tau
  )
}

rweibull_custom <- function(n, shape, lambda) {
  u <- runif(n)
  (-log(1 - u) / lambda)^(1 / shape)
}

#-------------------------
# Log-normal
#-------------------------

surv_lognormal <- function(t, meanlog, sdlog) {
  ifelse(t <= 0, 1, 1 - plnorm(t, meanlog = meanlog, sdlog = sdlog))
}

rmst_lognormal_true <- function(tau, meanlog, sdlog) {
  safe_integrate(
    f = function(tt) surv_lognormal(tt, meanlog = meanlog,
                                    sdlog = sdlog),
    lower = 0,
    upper = tau
  )
}

rlognormal_custom <- function(n, meanlog, sdlog) {
  rlnorm(n, meanlog = meanlog, sdlog = sdlog)
}

#-------------------------
# Mixture cure  S_pop(t) = pi + (1-pi) S_latency(t)
#-------------------------

surv_mixture <- function(t, pi, latency_family, pars) {
  if (latency_family == "weibull") {
    Su <- surv_weibull(t, shape = pars$shape, lambda = pars$lambda)
  } else if (latency_family == "lognormal") {
    Su <- surv_lognormal(t, meanlog = pars$meanlog, sdlog = pars$sdlog)
  } else {
    stop("Unknown latency family: ", latency_family)
  }
  pi + (1 - pi) * Su
}

rmst_mixture_true <- function(tau, pi, latency_family, pars) {
  safe_integrate(
    f = function(tt) surv_mixture(tt, pi = pi,
                                   latency_family = latency_family,
                                   pars = pars),
    lower = 0,
    upper = tau
  )
}

rmixture_cure <- function(n, pi, latency_family, pars) {
  cured <- runif(n) < pi
  T <- rep(Inf, n)
  n_susc <- sum(!cured)
  if (n_susc > 0) {
    if (latency_family == "weibull") {
      T[!cured] <- rweibull_custom(n_susc, shape = pars$shape,
                                    lambda = pars$lambda)
    } else if (latency_family == "lognormal") {
      T[!cured] <- rlognormal_custom(n_susc, meanlog = pars$meanlog,
                                      sdlog = pars$sdlog)
    } else {
      stop("Unknown latency family: ", latency_family)
    }
  }
  T
}

############################################################
# 3. Calibration functions
############################################################

calibrate_weibull_lambda_from_rmst <- function(target_rmst, tau, shape,
                                               interval = c(1e-8, 100)) {
  f <- function(lambda) {
    rmst_weibull_true(tau = tau, shape = shape, lambda = lambda) -
      target_rmst
  }
  root_solve(f, interval = interval)
}

calibrate_lognormal_meanlog_from_rmst <- function(target_rmst, tau,
                                                  sdlog,
                                                  interval = c(-30, 20)) {
  f <- function(meanlog) {
    rmst_lognormal_true(tau = tau, meanlog = meanlog, sdlog = sdlog) -
      target_rmst
  }
  root_solve(f, interval = interval)
}

calibrate_latency_to_mixture_rmst <- function(target_rmst, tau, pi,
                                              latency_family,
                                              shape    = NA_real_,
                                              sdlog    = NA_real_) {
  target_latency_rmst <- (target_rmst - pi * tau) / (1 - pi)
  if (!is.finite(target_latency_rmst) ||
      target_latency_rmst <= 0 ||
      target_latency_rmst >= tau) {
    stop(
      "Invalid target latency RMST. Check target_rmst, tau, and pi. ",
      "target_latency_rmst = ", target_latency_rmst
    )
  }

  if (latency_family == "weibull") {
    lambda <- calibrate_weibull_lambda_from_rmst(
      target_rmst = target_latency_rmst, tau = tau, shape = shape
    )
    return(list(shape = shape, lambda = lambda,
                target_latency_rmst = target_latency_rmst))
  }

  if (latency_family == "lognormal") {
    meanlog <- calibrate_lognormal_meanlog_from_rmst(
      target_rmst = target_latency_rmst, tau = tau, sdlog = sdlog
    )
    return(list(meanlog = meanlog, sdlog = sdlog,
                target_latency_rmst = target_latency_rmst))
  }

  stop("Unknown latency family: ", latency_family)
}

############################################################
# 4. Build misspecification scenarios  (unchanged)
############################################################

build_default_misspecification_scenarios <- function(
    tau          = 20,
    target_rmst0 = 9.683,
    target_rmst1 = 10.504,
    pi0          = 0.35,
    pi1          = 0.45) {

  tibble::tibble(
    block = c(rep("A: non-cure parametric", 3),
              rep("B: mixture cure", 3)),
    scenario_name = c(
      "A1 Weibull increasing",
      "A2 Weibull decreasing",
      "A3 Log-normal",
      "B1 Cure Weibull shape ~ 1",
      "B2 Cure Weibull increasing",
      "B3 Cure log-normal"
    ),
    generator = c(
      "weibull", "weibull", "lognormal",
      "mixture", "mixture", "mixture"
    ),
    latency_family = c(
      NA, NA, NA,
      "weibull", "weibull", "lognormal"
    ),
    hazard_shape = c(
      "monotone increasing",
      "monotone decreasing",
      "non-monotone unimodal",
      "mixture cure; Weibull latency shape ~ 1",
      "mixture cure; increasing Weibull latency",
      "mixture cure; non-monotone log-normal latency"
    ),
    target_rmst0    = target_rmst0,
    target_rmst1    = target_rmst1,
    shape0          = c(1.50, 0.65, NA, NA, NA, NA),
    shape1          = c(1.50, 0.65, NA, NA, NA, NA),
    sdlog0          = c(NA,   NA, 0.80, NA,   NA,   NA),
    sdlog1          = c(NA,   NA, 0.80, NA,   NA,   NA),
    pi0             = c(0,    0,  0,   pi0,  pi0,  pi0),
    pi1             = c(0,    0,  0,   pi1,  pi1,  pi1),
    latency_shape0  = c(NA,   NA, NA,  1.00, 1.50, NA),
    latency_shape1  = c(NA,   NA, NA,  1.00, 1.50, NA),
    latency_sdlog0  = c(NA,   NA, NA,  NA,   NA,   0.80),
    latency_sdlog1  = c(NA,   NA, NA,  NA,   NA,   0.80)
  )
}

calibrate_scenario <- function(sc, tau) {
  sc <- as.list(sc)

  if (sc$generator == "weibull") {
    lambda0 <- calibrate_weibull_lambda_from_rmst(
      sc$target_rmst0, tau, sc$shape0)
    lambda1 <- calibrate_weibull_lambda_from_rmst(
      sc$target_rmst1, tau, sc$shape1)
    pars0 <- list(shape = sc$shape0, lambda = lambda0)
    pars1 <- list(shape = sc$shape1, lambda = lambda1)

  } else if (sc$generator == "lognormal") {
    meanlog0 <- calibrate_lognormal_meanlog_from_rmst(
      sc$target_rmst0, tau, sc$sdlog0)
    meanlog1 <- calibrate_lognormal_meanlog_from_rmst(
      sc$target_rmst1, tau, sc$sdlog1)
    pars0 <- list(meanlog = meanlog0, sdlog = sc$sdlog0)
    pars1 <- list(meanlog = meanlog1, sdlog = sc$sdlog1)

  } else if (sc$generator == "mixture") {
    pars0 <- calibrate_latency_to_mixture_rmst(
      target_rmst   = sc$target_rmst0,
      tau           = tau,
      pi            = sc$pi0,
      latency_family = sc$latency_family,
      shape         = sc$latency_shape0,
      sdlog         = sc$latency_sdlog0
    )
    pars1 <- calibrate_latency_to_mixture_rmst(
      target_rmst   = sc$target_rmst1,
      tau           = tau,
      pi            = sc$pi1,
      latency_family = sc$latency_family,
      shape         = sc$latency_shape1,
      sdlog         = sc$latency_sdlog1
    )
  } else {
    stop("Unknown generator: ", sc$generator)
  }

  time_grid <- seq(0, tau, length.out = 500)
  S0 <- true_survival(time_grid, z = 0, sc = sc,
                      pars0 = pars0, pars1 = pars1)
  S1 <- true_survival(time_grid, z = 1, sc = sc,
                      pars0 = pars0, pars1 = pars1)

  list(
    scenario      = sc,
    pars0         = pars0,
    pars1         = pars1,
    true_rmst0    = true_rmst(tau, z = 0, sc = sc,
                              pars0 = pars0, pars1 = pars1),
    true_rmst1    = true_rmst(tau, z = 1, sc = sc,
                              pars0 = pars0, pars1 = pars1),
    crossing_detected = classify_crossing(time_grid, S0, S1)
  )
}

############################################################
# 5. Generic true survival and RMST wrappers
############################################################

true_survival <- function(t, z, sc, pars0, pars1) {
  pars <- if (z == 0) pars0 else pars1

  if (sc$generator == "weibull")
    return(surv_weibull(t, shape = pars$shape, lambda = pars$lambda))
  if (sc$generator == "lognormal")
    return(surv_lognormal(t, meanlog = pars$meanlog, sdlog = pars$sdlog))
  if (sc$generator == "mixture") {
    pi <- if (z == 0) sc$pi0 else sc$pi1
    return(surv_mixture(t, pi = pi,
                        latency_family = sc$latency_family,
                        pars = pars))
  }
  stop("Unknown generator: ", sc$generator)
}

true_rmst <- function(tau, z, sc, pars0, pars1) {
  safe_integrate(
    f    = function(tt) true_survival(tt, z = z, sc = sc,
                                      pars0 = pars0, pars1 = pars1),
    lower = 0,
    upper = tau
  )
}

############################################################
# 6. Generate one dataset
############################################################

generate_dataset_misspecification <- function(
    n0, n1, sc, pars0, pars1,
    censoring = c("uniform", "administrative"),
    c_max     = 22,
    admin_time = NULL) {

  censoring <- match.arg(censoring)
  z  <- c(rep(0, n0), rep(1, n1))
  n  <- length(z)
  T_true <- rep(NA_real_, n)

  if (sc$generator == "weibull") {
    T_true[z == 0] <- rweibull_custom(n0, shape = pars0$shape,
                                       lambda = pars0$lambda)
    T_true[z == 1] <- rweibull_custom(n1, shape = pars1$shape,
                                       lambda = pars1$lambda)
  } else if (sc$generator == "lognormal") {
    T_true[z == 0] <- rlognormal_custom(n0, meanlog = pars0$meanlog,
                                         sdlog = pars0$sdlog)
    T_true[z == 1] <- rlognormal_custom(n1, meanlog = pars1$meanlog,
                                         sdlog = pars1$sdlog)
  } else if (sc$generator == "mixture") {
    T_true[z == 0] <- rmixture_cure(n0, pi = sc$pi0,
                                     latency_family = sc$latency_family,
                                     pars = pars0)
    T_true[z == 1] <- rmixture_cure(n1, pi = sc$pi1,
                                     latency_family = sc$latency_family,
                                     pars = pars1)
  } else {
    stop("Unknown generator: ", sc$generator)
  }

  if (censoring == "uniform") {
    C <- runif(n, min = 0, max = c_max)
  } else {
    if (is.null(admin_time))
      stop("admin_time must be provided for administrative censoring.")
    C <- rep(admin_time, n)
  }

  time  <- pmin(T_true, C)
  delta <- as.integer(T_true <= C)
  data.frame(time = time, delta = delta, z = z,
             T_true = T_true, C = C)
}

############################################################
# 7. Defective Gompertz regression  (unchanged from original)
############################################################

surv_gomp <- function(t, z, alpha0, alpha1, beta0, beta1,
                      eps = 1e-10) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  if (abs(a) < eps) exp(-b * t)
  else              exp(-(b / a) * expm1(a * t))
}

default_gompertz_inits <- function() {
  list(
    c(alpha0 = -0.10, alpha1 = -0.05, beta0 = -2.00, beta1 =  0.00),
    c(alpha0 =  0.05, alpha1 =  0.00, beta0 = -2.00, beta1 =  0.00),
    c(alpha0 =  0.05, alpha1 =  0.05, beta0 = -2.00, beta1 =  0.00),
    c(alpha0 = -0.05, alpha1 =  0.10, beta0 = -2.50, beta1 =  0.20),
    c(alpha0 =  0.10, alpha1 = -0.10, beta0 = -2.00, beta1 = -0.20)
  )
}

fit_gompertz_regression <- function(t, delta, z,
                                    init_list = default_gompertz_inits(),
                                    method    = "BFGS",
                                    maxit     = 5000,
                                    reltol    = 1e-10,
                                    eps       = 1e-10) {

  loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1,
                               beta0, beta1, eps = 1e-10) {
    a  <- alpha0 + alpha1 * z
    b  <- exp(beta0 + beta1 * z)
    ll <- ifelse(
      abs(a) < eps,
      delta * log(b) - b * t,
      delta * (log(b) + a * t) - (b / a) * expm1(a * t)
    )
    ll
  }

  negloglik_gomp <- function(par, t, delta, z, eps = 1e-10) {
    ll <- loglik_gomp_ind(
      t = t, delta = delta, z = z,
      alpha0 = par[1], alpha1 = par[2],
      beta0  = par[3], beta1  = par[4],
      eps    = eps
    )
    if (any(!is.finite(ll))) return(1e20)
    -sum(ll)
  }

  fits <- lapply(init_list, function(init) {
    tryCatch(
      optim(par = init, fn = negloglik_gomp,
            t = t, delta = delta, z = z, eps = eps,
            method = method, hessian = TRUE,
            control = list(maxit = maxit, reltol = reltol)),
      error = function(e) NULL
    )
  })

  fits <- Filter(Negate(is.null), fits)
  if (length(fits) == 0)
    return(list(convergence = 999,
                vcov = matrix(NA_real_, 4, 4)))

  values <- sapply(fits, function(f) f$value)
  best   <- fits[[which.min(values)]]
  est    <- best$par

  vcov_mat <- tryCatch(solve(best$hessian),
                       error = function(e) matrix(NA_real_, 4, 4))
  rownames(vcov_mat) <- names(est)
  colnames(vcov_mat) <- names(est)

  se <- rep(NA_real_, length(est))
  if (!any(is.na(vcov_mat)) && all(diag(vcov_mat) >= 0))
    se <- sqrt(diag(vcov_mat))
  names(se) <- names(est)

  list(
    coefficients = est,
    vcov         = vcov_mat,
    se           = se,
    convergence  = best$convergence,
    value        = best$value,
    logLik       = -best$value
  )
}

############################################################
# 8. RMST from fitted Gompertz  (unchanged)
############################################################

rmst_summary_gomp <- function(tau, est, vcov_mat) {

  theta <- c(est["alpha0"], est["alpha1"],
             est["beta0"],  est["beta1"])

  rmst_theta <- function(theta, z) {
    safe_integrate(
      f = function(tt) {
        sapply(tt, function(u) {
          surv_gomp(t = u, z = z,
                    alpha0 = theta[1], alpha1 = theta[2],
                    beta0  = theta[3], beta1  = theta[4])
        })
      },
      lower = 0, upper = tau
    )
  }

  rmst0 <- rmst_theta(theta, z = 0)
  rmst1 <- rmst_theta(theta, z = 1)

  grad0 <- numDeriv::grad(function(th) rmst_theta(th, z = 0), theta)
  grad1 <- numDeriv::grad(function(th) rmst_theta(th, z = 1), theta)

  var0 <- as.numeric(t(grad0) %*% vcov_mat %*% grad0)
  var1 <- as.numeric(t(grad1) %*% vcov_mat %*% grad1)
  se0  <- sqrt(pmax(var0, 0))
  se1  <- sqrt(pmax(var1, 0))

  diff_est     <- rmst1 - rmst0
  grad_diff    <- grad1 - grad0
  var_diff     <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff      <- sqrt(pmax(var_diff, 0))

  ratio_est      <- rmst1 / rmst0
  log_ratio_est  <- log(ratio_est)
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  var_log_ratio  <- as.numeric(
    t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio)
  se_log_ratio   <- sqrt(pmax(var_log_ratio, 0))

  list(
    group0     = c(Estimate = rmst0, SE = se0,
                   Lower95 = rmst0 - 1.96 * se0,
                   Upper95 = rmst0 + 1.96 * se0),
    group1     = c(Estimate = rmst1, SE = se1,
                   Lower95 = rmst1 - 1.96 * se1,
                   Upper95 = rmst1 + 1.96 * se1),
    difference = c(Estimate = diff_est, SE = se_diff,
                   Lower95 = diff_est - 1.96 * se_diff,
                   Upper95 = diff_est + 1.96 * se_diff),
    ratio      = c(Estimate = ratio_est,
                   SE       = ratio_est * se_log_ratio,
                   Lower95  = exp(log_ratio_est - 1.96 * se_log_ratio),
                   Upper95  = exp(log_ratio_est + 1.96 * se_log_ratio))
  )
}

############################################################
# 9. Kaplan-Meier RMST  (unchanged)
############################################################

rmst_summary_km <- function(time, delta, z, tau, alpha = 0.05) {
  tau_allowed <- min(max(time[z == 0]), max(time[z == 1]))
  if (tau > tau_allowed)
    stop("tau is larger than the available follow-up in at least one group.")

  fit       <- survRM2::rmst2(time = time, status = delta,
                               arm = z, tau = tau,
                               covariates = NULL, alpha = alpha)
  arm0_tab  <- fit$RMST.arm0$result
  arm1_tab  <- fit$RMST.arm1$result
  unadj_tab <- fit$unadjusted.result

  row_diff  <- grep("RMST.*\\(arm=1\\)-\\(arm=0\\)",
                    rownames(unadj_tab))
  row_ratio <- grep("RMST.*\\(arm=1\\)/\\(arm=0\\)",
                    rownames(unadj_tab))

  if (length(row_diff)  != 1)
    stop("Could not identify RMST difference row in survRM2 output.")
  if (length(row_ratio) != 1)
    stop("Could not identify RMST ratio row in survRM2 output.")

  list(
    group0     = c(Estimate = unname(arm0_tab[1, "Est."]),
                   SE       = unname(arm0_tab[1, "se"]),
                   Lower95  = unname(arm0_tab[1, "lower .95"]),
                   Upper95  = unname(arm0_tab[1, "upper .95"])),
    group1     = c(Estimate = unname(arm1_tab[1, "Est."]),
                   SE       = unname(arm1_tab[1, "se"]),
                   Lower95  = unname(arm1_tab[1, "lower .95"]),
                   Upper95  = unname(arm1_tab[1, "upper .95"])),
    difference = c(Estimate = unname(unadj_tab[row_diff,  "Est."]),
                   SE       = NA_real_,
                   Lower95  = unname(unadj_tab[row_diff,  "lower .95"]),
                   Upper95  = unname(unadj_tab[row_diff,  "upper .95"])),
    ratio      = c(Estimate = unname(unadj_tab[row_ratio, "Est."]),
                   SE       = NA_real_,
                   Lower95  = unname(unadj_tab[row_ratio, "lower .95"]),
                   Upper95  = unname(unadj_tab[row_ratio, "upper .95"]))
  )
}

############################################################
# 10. NEW: Weibull regression RMST
#
#  Model: log(T) = mu_z + sigma * epsilon,  epsilon ~ Gumbel
#  Equivalently: T | z ~ Weibull(shape = 1/sigma,
#                                scale = exp(mu_z))
#
#  Fitted via survreg(dist = "weibull") from the survival package.
#  RMST is obtained by numerically integrating the group-specific
#  Weibull survival function, with delta-method SEs propagated
#  from the survreg coefficient covariance matrix.
############################################################

fit_weibull_regression <- function(t, delta, z) {
  # survreg parameterization: scale = exp(mu), shape = 1/scale_par
  df  <- data.frame(time = t, status = delta, z = z)
  fit <- tryCatch(
    survreg(Surv(time, status) ~ z, data = df,
            dist = "weibull"),
    error = function(e) NULL
  )
  fit
}


rmst_summary_weibull <- function(tau, fit) {
  
  if (is.null(fit)) return(NULL)
  
  coefs <- coef(fit)
  vcov_full <- vcov(fit)
  
  if (!all(c("(Intercept)", "z") %in% names(coefs))) return(NULL)
  
  mu0   <- unname(coefs["(Intercept)"])
  beta_z <- unname(coefs["z"])
  sigma <- unname(fit$scale)
  
  if (!is.finite(mu0) || !is.finite(beta_z) ||
      !is.finite(sigma) || sigma <= 0) {
    return(NULL)
  }
  
  theta <- c(
    mu0 = mu0,
    beta_z = beta_z,
    log_sigma = log(sigma)
  )
  
  # Survival Weibull from survreg parameterization:
  # S(t | z) = exp(-(t / exp(mu_z))^(1 / sigma))
  # Written on the log-scale for numerical stability.
  surv_wb_aft <- function(t, mu, sigma) {
    
    out <- rep(NA_real_, length(t))
    
    out[t <= 0] <- 1
    
    idx <- t > 0 & is.finite(t) & is.finite(mu) &
      is.finite(sigma) & sigma > 0
    
    if (any(idx)) {
      shape <- 1 / sigma
      log_scale <- mu
      
      log_H <- shape * (log(t[idx]) - log_scale)
      
      H <- ifelse(
        log_H > log(.Machine$double.xmax), Inf,
        exp(log_H)
      )
      
      out[idx] <- exp(-H)
    }
    
    out[!is.finite(out)] <- NA_real_
    out
  }
  
  rmst_theta_wb <- function(theta, z) {
    
    mu <- theta["mu0"] + z * theta["beta_z"]
    sigma <- exp(theta["log_sigma"])
    
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
      return(NA_real_)
    }
    
    val <- tryCatch(
      integrate(
        f = function(tt) {
          s <- surv_wb_aft(tt, mu = mu, sigma = sigma)
          if (any(!is.finite(s))) {
            s[!is.finite(s)] <- NA_real_
          }
          s
        },
        lower = 0,
        upper = tau,
        rel.tol = 1e-8,
        subdivisions = 1000
      )$value,
      error = function(e) NA_real_
    )
    
    val
  }
  
  rmst0 <- rmst_theta_wb(theta, z = 0)
  rmst1 <- rmst_theta_wb(theta, z = 1)
  
  if (!is.finite(rmst0) || !is.finite(rmst1) ||
      rmst0 <= 0 || rmst1 <= 0) {
    return(NULL)
  }
  
  vcov_mat <- tryCatch({
    vc <- vcov_full[c("(Intercept)", "z", "Log(scale)"),
                    c("(Intercept)", "z", "Log(scale)")]
    rownames(vc) <- colnames(vc) <- c("mu0", "beta_z", "log_sigma")
    vc
  }, error = function(e) NULL)
  
  if (is.null(vcov_mat) || any(!is.finite(vcov_mat))) return(NULL)
  
  grad0 <- tryCatch(
    numDeriv::grad(function(th) rmst_theta_wb(th, z = 0), theta),
    error = function(e) rep(NA_real_, length(theta))
  )
  
  grad1 <- tryCatch(
    numDeriv::grad(function(th) rmst_theta_wb(th, z = 1), theta),
    error = function(e) rep(NA_real_, length(theta))
  )
  
  if (any(!is.finite(grad0)) || any(!is.finite(grad1))) return(NULL)
  
  var0 <- as.numeric(t(grad0) %*% vcov_mat %*% grad0)
  var1 <- as.numeric(t(grad1) %*% vcov_mat %*% grad1)
  
  se0 <- sqrt(pmax(var0, 0))
  se1 <- sqrt(pmax(var1, 0))
  
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0
  var_diff <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff <- sqrt(pmax(var_diff, 0))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  var_log_ratio <- as.numeric(
    t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio
  )
  se_log_ratio <- sqrt(pmax(var_log_ratio, 0))
  
  list(
    group0 = c(
      Estimate = rmst0,
      SE = se0,
      Lower95 = rmst0 - 1.96 * se0,
      Upper95 = rmst0 + 1.96 * se0
    ),
    group1 = c(
      Estimate = rmst1,
      SE = se1,
      Lower95 = rmst1 - 1.96 * se1,
      Upper95 = rmst1 + 1.96 * se1
    ),
    difference = c(
      Estimate = diff_est,
      SE = se_diff,
      Lower95 = diff_est - 1.96 * se_diff,
      Upper95 = diff_est + 1.96 * se_diff
    ),
    ratio = c(
      Estimate = ratio_est,
      SE = ratio_est * se_log_ratio,
      Lower95 = exp(log_ratio_est - 1.96 * se_log_ratio),
      Upper95 = exp(log_ratio_est + 1.96 * se_log_ratio)
    )
  )
}

############################################################
# 11. NEW: Royston-Parmar flexible parametric model RMST
#
#  Model: flexsurvspline() with k = 2 internal knots on the
#  log-cumulative-hazard scale (scale = "hazard").
#  k = 2 yields a smooth proper survival function with 2
#  additional degrees of freedom beyond the Weibull,
#  providing substantially more flexibility while remaining
#  parsimonious.
#
#  RMST is computed group-specifically by numerically
#  integrating the predict()-derived survival function over
#  [0, tau]. Delta-method SEs are obtained via the built-in
#  summary.flexsurvreg() with type = "rmst".
############################################################

fit_rp <- function(t, delta, z, k = 2) {
  # k: number of internal knots (k=1 -> Weibull, k=2 -> 4 params)
  df  <- data.frame(time = t, status = delta, z = z)
  fit <- tryCatch(
    flexsurv::flexsurvspline(
      Surv(time, status) ~ z,
      data  = df,
      k     = k,
      scale = "hazard"   # log-cumulative-hazard scale
    ),
    error = function(e) NULL
  )
  fit
}
rmst_summary_rp <- function(tau, fit) {
  
  if (is.null(fit)) return(NULL)
  
  extract_rmst_rp <- function(fit, z_val, tau) {
    
    nd <- data.frame(z = z_val)
    
    out <- tryCatch(
      summary(
        fit,
        newdata = nd,
        type = "rmst",
        t = tau,
        ci = TRUE
      ),
      error = function(e) NULL
    )
    
    if (is.null(out) || length(out) == 0) return(NULL)
    
    row <- out[[1]]
    
    est <- as.numeric(row$est[1])
    lcl <- as.numeric(row$lcl[1])
    ucl <- as.numeric(row$ucl[1])
    
    if (!is.finite(est)) return(NULL)
    
    c(
      Estimate = est,
      SE       = NA_real_,
      Lower95  = lcl,
      Upper95  = ucl
    )
  }
  
  r0 <- extract_rmst_rp(fit, z_val = 0, tau = tau)
  r1 <- extract_rmst_rp(fit, z_val = 1, tau = tau)
  
  if (is.null(r0) || is.null(r1)) return(NULL)
  
  rmst0 <- unname(r0["Estimate"])
  rmst1 <- unname(r1["Estimate"])
  
  if (!is.finite(rmst0) || !is.finite(rmst1) ||
      rmst0 <= 0 || rmst1 <= 0) {
    return(NULL)
  }
  
  theta_hat <- fit$res[, "est"]
  
  rmst_theta_rp <- function(theta_vec, z_val) {
    
    fit_tmp <- fit
    
    theta_vec <- as.numeric(theta_vec)
    names(theta_vec) <- names(theta_hat)
    
    if (!is.null(rownames(fit_tmp$res))) {
      fit_tmp$res[names(theta_hat), "est"] <- theta_vec
    } else {
      fit_tmp$res[, "est"] <- theta_vec
    }
    
    nd <- data.frame(z = z_val)
    
    out <- tryCatch(
      summary(
        fit_tmp,
        newdata = nd,
        type = "rmst",
        t = tau,
        ci = FALSE
      ),
      error = function(e) NULL
    )
    
    if (is.null(out) || length(out) == 0) return(NA_real_)
    
    est <- as.numeric(out[[1]]$est[1])
    
    if (!is.finite(est)) return(NA_real_)
    
    est
  }
  
  grad0_rp <- tryCatch(
    numDeriv::grad(
      func = function(th) rmst_theta_rp(th, z_val = 0),
      x = theta_hat
    ),
    error = function(e) rep(NA_real_, length(theta_hat))
  )
  
  grad1_rp <- tryCatch(
    numDeriv::grad(
      func = function(th) rmst_theta_rp(th, z_val = 1),
      x = theta_hat
    ),
    error = function(e) rep(NA_real_, length(theta_hat))
  )
  
  vcov_rp <- tryCatch(
    vcov(fit),
    error = function(e) NULL
  )
  
  if (is.null(vcov_rp) ||
      any(!is.finite(grad0_rp)) ||
      any(!is.finite(grad1_rp))) {
    
    return(list(
      group0 = c(
        Estimate = rmst0,
        SE       = NA_real_,
        Lower95  = unname(r0["Lower95"]),
        Upper95  = unname(r0["Upper95"])
      ),
      group1 = c(
        Estimate = rmst1,
        SE       = NA_real_,
        Lower95  = unname(r1["Lower95"]),
        Upper95  = unname(r1["Upper95"])
      ),
      difference = c(
        Estimate = rmst1 - rmst0,
        SE       = NA_real_,
        Lower95  = NA_real_,
        Upper95  = NA_real_
      ),
      ratio = c(
        Estimate = rmst1 / rmst0,
        SE       = NA_real_,
        Lower95  = NA_real_,
        Upper95  = NA_real_
      )
    ))
  }
  
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1_rp - grad0_rp
  
  var_diff <- as.numeric(
    t(grad_diff) %*% vcov_rp %*% grad_diff
  )
  
  se_diff <- sqrt(pmax(var_diff, 0))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- grad1_rp / rmst1 - grad0_rp / rmst0
  
  var_log_ratio <- as.numeric(
    t(grad_log_ratio) %*% vcov_rp %*% grad_log_ratio
  )
  
  se_log_ratio <- sqrt(pmax(var_log_ratio, 0))
  
  list(
    group0 = c(
      Estimate = rmst0,
      SE       = NA_real_,
      Lower95  = unname(r0["Lower95"]),
      Upper95  = unname(r0["Upper95"])
    ),
    group1 = c(
      Estimate = rmst1,
      SE       = NA_real_,
      Lower95  = unname(r1["Lower95"]),
      Upper95  = unname(r1["Upper95"])
    ),
    difference = c(
      Estimate = diff_est,
      SE       = se_diff,
      Lower95  = diff_est - 1.96 * se_diff,
      Upper95  = diff_est + 1.96 * se_diff
    ),
    ratio = c(
      Estimate = ratio_est,
      SE       = ratio_est * se_log_ratio,
      Lower95  = exp(log_ratio_est - 1.96 * se_log_ratio),
      Upper95  = exp(log_ratio_est + 1.96 * se_log_ratio)
    )
  )
}

############################################################
# 12. Flatten output helper  (extended for new methods)
############################################################
flatten_rmst_output <- function(prefix, obj) {
  
  clean_vec <- function(x) {
    x <- as.numeric(x)
    
    if (length(x) != 4) {
      x <- rep(NA_real_, 4)
    }
    
    names(x) <- c("Estimate", "SE", "Lower95", "Upper95")
    x
  }
  
  group0 <- clean_vec(obj$group0)
  group1 <- clean_vec(obj$group1)
  diff   <- clean_vec(obj$difference)
  ratio  <- clean_vec(obj$ratio)
  
  c(
    setNames(group0, paste0(prefix, "_rmst0_", names(group0))),
    setNames(group1, paste0(prefix, "_rmst1_", names(group1))),
    setNames(diff,   paste0(prefix, "_diff_",  names(diff))),
    setNames(ratio,  paste0(prefix, "_ratio_", names(ratio)))
  )
}


na_rmst_result <- function() {
  list(
    group0     = c(Estimate = NA, SE = NA, Lower95 = NA, Upper95 = NA),
    group1     = c(Estimate = NA, SE = NA, Lower95 = NA, Upper95 = NA),
    difference = c(Estimate = NA, SE = NA, Lower95 = NA, Upper95 = NA),
    ratio      = c(Estimate = NA, SE = NA, Lower95 = NA, Upper95 = NA)
  )
}

############################################################
# 13. One simulation replicate  (extended)
############################################################

one_simulation_misspecification <- function(rep_id,
                                            n0, n1, tau,
                                            cal,
                                            censoring  = "uniform",
                                            c_max      = 22,
                                            admin_time = NULL,
                                            seed       = NULL,
                                            rp_knots   = 2) {
  if (!is.null(seed)) set.seed(seed)

  sc    <- cal$scenario
  pars0 <- cal$pars0
  pars1 <- cal$pars1

  dat <- generate_dataset_misspecification(
    n0 = n0, n1 = n1,
    sc = sc, pars0 = pars0, pars1 = pars1,
    censoring  = censoring,
    c_max      = c_max,
    admin_time = admin_time
  )

  true_rmst0 <- cal$true_rmst0
  true_rmst1 <- cal$true_rmst1
  true_diff  <- true_rmst1 - true_rmst0
  true_ratio <- true_rmst1 / true_rmst0

  # ----------------------------------------------------------
  # (1) Defective Gompertz
  # ----------------------------------------------------------
  fit_gomp  <- fit_gompertz_regression(t = dat$time,
                                        delta = dat$delta,
                                        z = dat$z)
  gomp_ok   <- fit_gomp$convergence == 0 &&
    !any(is.na(fit_gomp$vcov))

  if (gomp_ok) {
    gomp_res <- tryCatch(
      rmst_summary_gomp(tau     = tau,
                        est     = fit_gomp$coefficients,
                        vcov_mat = fit_gomp$vcov),
      error = function(e) NULL
    )
    gomp_ok <- !is.null(gomp_res)
  }
  if (!gomp_ok) gomp_res <- na_rmst_result()

  # ----------------------------------------------------------
  # (2) Kaplan-Meier benchmark
  # ----------------------------------------------------------
  km_res <- tryCatch(
    rmst_summary_km(time = dat$time, delta = dat$delta,
                     z = dat$z, tau = tau),
    error = function(e) na_rmst_result()
  )

  # ----------------------------------------------------------
  # (3) NEW: Weibull regression
  # ----------------------------------------------------------
  fit_wb  <- fit_weibull_regression(t = dat$time,
                                     delta = dat$delta,
                                     z = dat$z)
  wb_ok   <- !is.null(fit_wb)

  if (wb_ok) {
    wb_res <- tryCatch(
      rmst_summary_weibull(tau = tau, fit = fit_wb),
      error = function(e) NULL
    )
    wb_ok <- !is.null(wb_res)
  }
  if (!wb_ok) wb_res <- na_rmst_result()

  # ----------------------------------------------------------
  # (4) NEW: Royston-Parmar flexible parametric model
  # ----------------------------------------------------------
  fit_rp_obj <- fit_rp(t = dat$time, delta = dat$delta,
                        z = dat$z, k = rp_knots)
  rp_ok      <- !is.null(fit_rp_obj)

  if (rp_ok) {
    rp_res <- tryCatch(
      rmst_summary_rp(tau = tau, fit = fit_rp_obj),
      error = function(e) NULL
    )
    rp_ok <- !is.null(rp_res)
  }
  if (!rp_ok) rp_res <- na_rmst_result()

  # ----------------------------------------------------------
  # Assemble output row
  # ----------------------------------------------------------
  data.frame(
    replicate          = rep_id,
    converged_gompertz = as.integer(gomp_ok),
    converged_weibull  = as.integer(wb_ok),
    converged_rp       = as.integer(rp_ok),
    event_rate         = mean(dat$delta),
    censoring_rate     = mean(1 - dat$delta),
    true_rmst0         = true_rmst0,
    true_rmst1         = true_rmst1,
    true_diff          = true_diff,
    true_ratio         = true_ratio,
    as.list(flatten_rmst_output("gomp", gomp_res)),
    as.list(flatten_rmst_output("km",   km_res)),
    as.list(flatten_rmst_output("wb",   wb_res)),
    as.list(flatten_rmst_output("rp",   rp_res)),
    check.names = FALSE
  )
}

############################################################
# 14. Performance summary  (extended for 4 methods)
############################################################

summarize_performance <- function(est, se = NULL, low = NULL,
                                  up = NULL, truth) {
  err    <- est - truth
  sq_err <- err^2
  rmse_val <- sqrt(mean(sq_err, na.rm = TRUE))
  B        <- sum(!is.na(est))

  sd_rmse <- if (B > 1 && is.finite(rmse_val) && rmse_val > 0) {
    sd(sq_err, na.rm = TRUE) / (2 * sqrt(B) * rmse_val)
  } else {
    NA_real_
  }

  data.frame(
    Truth      = truth,
    Mean       = mean(est, na.rm = TRUE),
    Bias       = mean(est, na.rm = TRUE) - truth,
    EmpSD      = sd(est, na.rm = TRUE),
    MeanSE     = if (is.null(se))  NA_real_ else mean(se, na.rm = TRUE),
    RMSE       = rmse_val,
    SD_RMSE    = sd_rmse,
    MeanCIWidth = if (is.null(low) || is.null(up)) NA_real_
    else mean(up - low, na.rm = TRUE),
    Coverage   = if (is.null(low) || is.null(up)) NA_real_
    else mean((low <= truth) & (truth <= up), na.rm = TRUE),
    N_valid    = B
  )
}

summarize_raw_results <- function(raw_res) {
  measures <- list(
    list(name = "RMST group 0",   truth_col = "true_rmst0", suffix = "rmst0"),
    list(name = "RMST group 1",   truth_col = "true_rmst1", suffix = "rmst1"),
    list(name = "RMST difference", truth_col = "true_diff",  suffix = "diff"),
    list(name = "RMST ratio",     truth_col = "true_ratio", suffix = "ratio")
  )

  # Four approaches: Gompertz, KM, Weibull, RP
  approaches <- c(
    "gomp" = "Gompertz",
    "km"   = "Kaplan-Meier",
    "wb"   = "Weibull",
    "rp"   = "Royston-Parmar"
  )

  out <- list()
  idx <- 0

  for (m in measures) {
    truth <- unique(raw_res[[m$truth_col]])[1]
    for (ap in names(approaches)) {
      idx      <- idx + 1
      est_col  <- paste0(ap, "_", m$suffix, "_Estimate")
      se_col   <- paste0(ap, "_", m$suffix, "_SE")
      low_col  <- paste0(ap, "_", m$suffix, "_Lower95")
      up_col   <- paste0(ap, "_", m$suffix, "_Upper95")

      out[[idx]] <- summarize_performance(
        est   = raw_res[[est_col]],
        se    = raw_res[[se_col]],
        low   = raw_res[[low_col]],
        up    = raw_res[[up_col]],
        truth = truth
      ) %>%
        mutate(
          Approach = approaches[[ap]],
          Measure  = m$name
        )
    }
  }

  bind_rows(out)
}

############################################################
# 15. Parallel backend  (extended clusterExport for new fns)
############################################################
run_parallel_replicates <- function(nsim, fun, n_cores) {
  
  os_type <- .Platform$OS.type
  
  if (os_type == "windows") {
    
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    
    parallel::clusterEvalQ(cl, {
      library(numDeriv)
      library(survival)
      library(survRM2)
      library(flexsurv)
      library(dplyr)
      NULL
    })
    
    objects_to_export <- c(
      # utilities
      "safe_integrate", "root_solve", "classify_crossing",
      
      # true-data functions
      "surv_weibull", "haz_weibull", "rmst_weibull_true",
      "rweibull_custom",
      "surv_lognormal", "rmst_lognormal_true",
      "rlognormal_custom",
      "surv_mixture", "rmst_mixture_true", "rmixture_cure",
      "true_survival", "true_rmst",
      "generate_dataset_misspecification",
      
      # calibration
      "calibrate_weibull_lambda_from_rmst",
      "calibrate_lognormal_meanlog_from_rmst",
      "calibrate_latency_to_mixture_rmst",
      "calibrate_scenario",
      
      # Gompertz
      "surv_gomp", "default_gompertz_inits",
      "fit_gompertz_regression", "rmst_summary_gomp",
      
      # KM
      "rmst_summary_km",
      
      # Weibull regression
      "fit_weibull_regression", "rmst_summary_weibull",
      
      # Royston-Parmar
      "fit_rp", "rmst_summary_rp",
      
      # helpers
      "flatten_rmst_output", "na_rmst_result",
      "one_simulation_misspecification"
    )
    
    parallel::clusterExport(
      cl,
      varlist = objects_to_export,
      envir = .GlobalEnv
    )
    
    parallel::parLapplyLB(
      cl = cl,
      X = seq_len(nsim),
      fun = fun
    )
    
  } else {
    
    parallel::mclapply(
      X = seq_len(nsim),
      FUN = fun,
      mc.cores = n_cores
    )
  }
}
############################################################
# 16. Run one scenario and master function
############################################################

run_one_misspecification_scenario <- function(
    scenario_id,
    scenario_row,
    nsim,
    n0, n1,
    tau        = 20,
    censoring  = "uniform",
    c_max      = 22,
    admin_time = NULL,
    rp_knots   = 2,
    n_cores    = max(1, detectCores() - 1),
    base_seed  = 2026,
    output_dir = "simulation_results_misspecification_extended") {

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cal <- calibrate_scenario(scenario_row, tau = tau)
  sc  <- cal$scenario

  true_diff  <- cal$true_rmst1 - cal$true_rmst0
  true_ratio <- cal$true_rmst1 / cal$true_rmst0

  cat("\n====================================================\n")
  cat("Scenario:", scenario_id, "-", sc$scenario_name, "\n")
  cat("Block:", sc$block, " | Generator:", sc$generator, "\n")
  cat("n0 =", n0, " | n1 =", n1, " | tau =", tau, "\n")
  cat("True RMST0 =", round(cal$true_rmst0, 4), "\n")
  cat("True RMST1 =", round(cal$true_rmst1, 4), "\n")
  cat("True diff  =", round(true_diff,  4), "\n")
  cat("True ratio =", round(true_ratio, 4), "\n")
  cat("RP knots   =", rp_knots, "\n")
  cat("====================================================\n")

  seeds <- base_seed + seq_len(nsim) +
    100000 * scenario_id + 1000 * n0

  res_list <- run_parallel_replicates(
    nsim    = nsim,
    n_cores = n_cores,
    fun     = function(b) {
      one_simulation_misspecification(
        rep_id     = b,
        n0         = n0,
        n1         = n1,
        tau        = tau,
        cal        = cal,
        censoring  = censoring,
        c_max      = c_max,
        admin_time = admin_time,
        seed       = seeds[b],
        rp_knots   = rp_knots
      )
    }
  )

  raw_res <- bind_rows(res_list)
  raw_res <- raw_res %>%
    mutate(
      scenario_id       = scenario_id,
      scenario_name     = sc$scenario_name,
      block             = sc$block,
      generator         = sc$generator,
      hazard_shape      = sc$hazard_shape,
      n0 = n0, n1 = n1, tau = tau,
      target_rmst0      = sc$target_rmst0,
      target_rmst1      = sc$target_rmst1,
      crossing_detected = cal$crossing_detected
    )

  raw_file <- file.path(
    output_dir,
    paste0("raw_results_scenario_", scenario_id, "_n", n0, ".csv")
  )
  write.csv(raw_res, raw_file, row.names = FALSE)

  summary_res <- summarize_raw_results(raw_res) %>%
    mutate(
      scenario_id              = scenario_id,
      scenario_name            = sc$scenario_name,
      block                    = sc$block,
      generator                = sc$generator,
      hazard_shape             = sc$hazard_shape,
      n0 = n0, n1 = n1, tau = tau,
      target_rmst0             = sc$target_rmst0,
      target_rmst1             = sc$target_rmst1,
      true_diff                = true_diff,
      true_ratio               = true_ratio,
      crossing_detected        = cal$crossing_detected,
      convergence_rate_gompertz = mean(raw_res$converged_gompertz,
                                        na.rm = TRUE),
      convergence_rate_weibull  = mean(raw_res$converged_weibull,
                                        na.rm = TRUE),
      convergence_rate_rp       = mean(raw_res$converged_rp,
                                        na.rm = TRUE),
      mean_event_rate           = mean(raw_res$event_rate,
                                        na.rm = TRUE),
      mean_censoring_rate       = mean(raw_res$censoring_rate,
                                        na.rm = TRUE),
      nsim_requested            = nsim
    )

  summary_file <- file.path(
    output_dir,
    paste0("summary_scenario_", scenario_id, "_n", n0, ".csv")
  )
  write.csv(summary_res, summary_file, row.names = FALSE)

  list(raw = raw_res, summary = summary_res, calibrated = cal)
}

run_misspecification_study <- function(
    nsim         = 1000,
    n_values     = seq(100, 1000, 100),
    tau          = 20,
    target_rmst0 = 9.683,
    target_rmst1 = 10.504,
    censoring    = "uniform",
    c_max        = 30,
    admin_time   = NULL,
    rp_knots     = 2,
    n_cores      = max(1, detectCores() - 1),
    base_seed    = 2026,
    output_dir   = "simulation_results_misspecification_extended") {

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  scenario_specs <- build_default_misspecification_scenarios(
    tau          = tau,
    target_rmst0 = target_rmst0,
    target_rmst1 = target_rmst1
  )

  all_summaries    <- list()
  scenario_counter <- 0

  for (n in n_values) {
    for (k in seq_len(nrow(scenario_specs))) {
      scenario_counter <- scenario_counter + 1

      out <- run_one_misspecification_scenario(
        scenario_id  = scenario_counter,
        scenario_row = scenario_specs[k, ],
        nsim         = nsim,
        n0           = n,
        n1           = n,
        tau          = tau,
        censoring    = censoring,
        c_max        = c_max,
        admin_time   = admin_time,
        rp_knots     = rp_knots,
        n_cores      = n_cores,
        base_seed    = base_seed,
        output_dir   = output_dir
      )

      all_summaries[[scenario_counter]] <- out$summary
    }
  }

  final_summary <- bind_rows(all_summaries)
  final_file    <- file.path(output_dir,
                              "all_scenarios_summary_extended.csv")
  write.csv(final_summary, final_file, row.names = FALSE)

  cat("\n====================================================\n")
  cat("All misspecification scenarios finished.\n")
  cat("Final summary saved to:\n", final_file, "\n")
  cat("====================================================\n")

  invisible(list(summary = final_summary))
}

############################################################
# 17. Performance plot  (extended for 4 methods)
############################################################

plot_performance_misspecification <- function(
    res,
    measures    = c("RMST difference", "RMST ratio"),
    metrics     = c("Bias", "RMSE", "Coverage"),
    output_file = NULL) {

  # Define a consistent color and shape palette for 4 methods
  method_colors <- c(
    "Gompertz"       = "#E41A1C",
    "Kaplan-Meier"   = "#377EB8",
    "Weibull"        = "#4DAF4A",
    "Royston-Parmar" = "#FF7F00"
  )
  method_shapes <- c(
    "Gompertz"       = 16,
    "Kaplan-Meier"   = 17,
    "Weibull"        = 15,
    "Royston-Parmar" = 18
  )

  plot_dat <- res %>%
    filter(Measure %in% measures) %>%
    select(scenario_name, block, hazard_shape, Approach,
           Measure, n0, all_of(metrics)) %>%
    pivot_longer(cols = all_of(metrics),
                 names_to = "Metric", values_to = "Value") %>%
    mutate(
      Metric   = recode(Metric, Coverage = "CP95%"),
      Metric   = factor(Metric, levels = c("Bias", "RMSE", "CP95%")),
      Approach = factor(Approach,
                        levels = c("Gompertz", "Kaplan-Meier",
                                   "Weibull", "Royston-Parmar")),
      Measure  = factor(Measure,
                        levels = c("RMST difference", "RMST ratio"))
    )

  scenario_order <- unique(res$scenario_name)
  plot_dat <- plot_dat %>%
    mutate(scenario_name = factor(scenario_name,
                                   levels = scenario_order))

  ref_lines <- data.frame(
    Metric = factor(c("Bias", "CP95%", "CP95%"),
                    levels = c("Bias", "RMSE", "CP95%")),
    yint   = c(0, 0.936, 0.964)
  )

  p <- ggplot(
    plot_dat,
    aes(x = n0, y = Value,
        color    = Approach,
        linetype = Approach,
        shape    = Approach)
  ) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 3.2) +
    geom_hline(
      data        = ref_lines,
      aes(yintercept = yint),
      inherit.aes = FALSE,
      linetype    = "dashed",
      linewidth   = 0.5,
      color       = "grey35"
    ) +
    facet_grid(Measure + Metric ~ scenario_name,
               scales = "free_y") +
    scale_color_manual(values = method_colors) +
    scale_shape_manual(values = method_shapes) +
    scale_x_continuous(breaks = sort(unique(plot_dat$n0))) +
    labs(
      x        = "Sample size per group (n)",
      y        = NULL,
      color    = "Method",
      linetype = "Method",
      shape    = "Method"
    ) +
    theme_bw(base_size = 22) +
    theme(
      axis.text.x      = element_text(angle = 75, hjust = 1),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = 18),
      legend.position  = "bottom",
      legend.text      = element_text(size = 22),
      panel.grid.minor = element_blank()
    )

  if (!is.null(output_file))
    ggsave(filename = output_file, plot = p, width = 30, height = 26)

  p
}

############################################################
# 18. Run study
############################################################

RUN_FULL_STUDY <- TRUE

if (RUN_FULL_STUDY) {

  out <- run_misspecification_study(
    nsim         = 20,
    n_values     = seq(100, 200, 100),
    tau          = 20,
    target_rmst0 = 9.683,
    target_rmst1 = 10.504,
    censoring    = "uniform",
    c_max        = 30,
    rp_knots     = 2,       # 2 internal knots for Royston-Parmar
    n_cores      = 20,
    base_seed    = 2026,
    output_dir   = "simulation_results_misspecification_extended"
  )

  final_results <- out$summary

  # Performance plot: RMST difference
  p_diff <- plot_performance_misspecification(
    final_results,
    measures    = "RMST difference",
    output_file = paste0(
      "simulation_results_misspecification_extended/",
      "performance_RMST_difference_extended.pdf"
    )
  )

  # Performance plot: RMST ratio
  p_ratio <- plot_performance_misspecification(
    final_results,
    measures    = "RMST ratio",
    output_file = paste0(
      "simulation_results_misspecification_extended/",
      "performance_RMST_ratio_extended.pdf"
    )
  )
}

end.time   <- Sys.time()
time.taken <- round(end.time - start.time, 2)
time.taken
