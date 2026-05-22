#===========================================================
# Main functions: Gompertz model 
#===========================================================

haz_gomp <- function(t, z, alpha0, alpha1, beta0, beta1) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  b * exp(a * t)
}

surv_gomp <- function(t, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)

  S <- ifelse(
    abs(a) < eps,
    exp(-b * t),
    exp(-(b / a) * (exp(a * t) - 1))
  )

  return(S)
}

loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)

  ll <- ifelse(
    abs(a) < eps,
    delta * log(b) - b * t,
    delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
  )

  return(ll)
}

#===========================================================
# Log-likelihood function
#===========================================================

negloglik_gomp <- function(par, t, delta, z) {
  alpha0 <- par[1]
  alpha1 <- par[2]
  beta0  <- par[3]
  beta1  <- par[4]

  ll <- loglik_gomp_ind(
    t = t,
    delta = delta,
    z = z,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )


  if (any(!is.finite(ll))) return(1e10)

  return(-sum(ll))
}

fit_gompertz_regression <- function(t, delta, z,
                                    init = c(alpha0 = 0.01, alpha1 = 0.00,
                                             beta0 = -2.00, beta1 = 0.00),
                                    method = "BFGS",
                                    maxit = 5000,
                                    reltol = 1e-10,
                                    eps = 1e-8) {

  #-----------------------------------------
  # log-likelihood
  #-----------------------------------------
  loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1, beta0, beta1, eps = 1e-8) {
    a <- alpha0 + alpha1 * z
    b <- exp(beta0 + beta1 * z)

    ll <- ifelse(
      abs(a) < eps,
      delta * log(b) - b * t,
      delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
    )

    return(ll)
  }

  #-----------------------------------------
  # log-likelihood
  #-----------------------------------------
  negloglik_gomp <- function(par, t, delta, z, eps = 1e-8) {
    alpha0 <- par[1]
    alpha1 <- par[2]
    beta0  <- par[3]
    beta1  <- par[4]

    ll <- loglik_gomp_ind(
      t = t,
      delta = delta,
      z = z,
      alpha0 = alpha0,
      alpha1 = alpha1,
      beta0 = beta0,
      beta1 = beta1,
      eps = eps
    )

    if (any(!is.finite(ll))) return(1e10)

    return(-sum(ll))
  }

  #-----------------------------------------
  # Fit model
  #-----------------------------------------
  fit <- optim(
    par = init,
    fn = negloglik_gomp,
    t = t,
    delta = delta,
    z = z,
    eps = eps,
    method = method,
    hessian = TRUE,
    control = list(maxit = maxit, reltol = reltol)
  )

  #-----------------------------------------
  # Basic summaries
  #-----------------------------------------
  est <- fit$par
  logLik_val <- -fit$value
  k <- length(est)
  n <- length(t)

  #-----------------------------------------
  # Variance-covariance matrix
  #-----------------------------------------
  vcov_mat <- tryCatch(
    solve(fit$hessian),
    error = function(e) {
      warning("Hessian could not be inverted. Returning NA matrix.")
      matrix(NA_real_, nrow = k, ncol = k)
    }
  )

  rownames(vcov_mat) <- names(est)
  colnames(vcov_mat) <- names(est)

  #-----------------------------------------
  # Standard errors and confidence intervals
  #-----------------------------------------
  se <- sqrt(diag(vcov_mat))

  lower <- est - 1.96 * se
  upper <- est + 1.96 * se

  results_table <- data.frame(
    Parameter = names(est),
    Estimate = as.numeric(est),
    SE = as.numeric(se),
    Lower95 = as.numeric(lower),
    Upper95 = as.numeric(upper),
    row.names = NULL
  )

  #-----------------------------------------
  # Information criteria
  #-----------------------------------------
  AIC_val <- -2 * logLik_val + 2 * k
  BIC_val <- -2 * logLik_val + log(n) * k

  fit_stats <- data.frame(
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    n = n,
    npar = k,
    convergence = fit$convergence
  )

  #-----------------------------------------
  # Return object
  #-----------------------------------------
  out <- list(
    coefficients = est,
    vcov = vcov_mat,
    summary = results_table,
    fit_stats = fit_stats,
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    optim = fit
  )

  class(out) <- "gompertz_regression_fit"
  return(out)
}


######################
# Hazard ratio (HR(t))
######################

time_dependent_HR <- function(est, vcov_mat, t_max, n_points = 300,
                              plot = TRUE) {

  #-----------------------------------------
  # time grid
  #-----------------------------------------
  t_grid <- seq(0, t_max, length.out = n_points)

  #-----------------------------------------
  # estimates
  #-----------------------------------------
  beta1_hat  <- est["beta1"]
  alpha1_hat <- est["alpha1"]

  #-----------------------------------------
  # variance-covariance components
  #-----------------------------------------
  var_beta1  <- vcov_mat["beta1", "beta1"]
  var_alpha1 <- vcov_mat["alpha1", "alpha1"]
  cov_ba     <- vcov_mat["beta1", "alpha1"]

  #-----------------------------------------
  # log(HR)
  #-----------------------------------------
  logHR <- beta1_hat + alpha1_hat * t_grid

  #-----------------------------------------
  # HR
  #-----------------------------------------
  HR <- exp(logHR)

  #-----------------------------------------
  # SE(logHR) via delta method
  #-----------------------------------------
  se_logHR <- sqrt(
    var_beta1 +
      (t_grid^2) * var_alpha1 +
      2 * t_grid * cov_ba
  )

  #-----------------------------------------
  # Pointwise 95% CI
  #-----------------------------------------
  lower <- exp(logHR - 1.96 * se_logHR)
  upper <- exp(logHR + 1.96 * se_logHR)

  #-----------------------------------------
  # output table
  #-----------------------------------------
  out <- data.frame(
    time = t_grid,
    HR = HR,
    Lower95 = lower,
    Upper95 = upper
  )

  #-----------------------------------------
  # plot
  #-----------------------------------------
  if (plot) {

    plot(t_grid, HR, type = "n",
         ylim = range(c(lower, upper)),
         xlab = "Time",
         ylab = "Hazard ratio: z = 1 vs z = 0")

    polygon(
      c(t_grid, rev(t_grid)),
      c(lower, rev(upper)),
      col = rgb(0.7, 0.7, 0.7, 0.4),
      border = NA
    )

    lines(t_grid, HR, lwd = 2)
    abline(h = 1, lty = 2)
  }

  return(out)
}

#######################
# long-term survivors #
#######################

estimate_cure_fraction <- function(fit, z_values = c(0, 1), conf_level = 0.95,
                                   bound_ci = TRUE) {
  if (is.null(fit$coefficients) || is.null(fit$vcov)) {
    stop("The fitted object must contain 'coefficients' and 'vcov'.")
  }

  est <- fit$coefficients
  vcov_mat <- fit$vcov

  needed <- c("alpha0", "alpha1", "beta0", "beta1")
  if (!all(needed %in% names(est))) {
    stop("The coefficient vector must contain: alpha0, alpha1, beta0, beta1.")
  }

  if (!all(dim(vcov_mat) == c(4, 4))) {
    stop("The variance-covariance matrix must be 4x4.")
  }

  alpha0 <- est["alpha0"]
  alpha1 <- est["alpha1"]
  beta0  <- est["beta0"]
  beta1  <- est["beta1"]

  zcrit <- qnorm(1 - (1 - conf_level) / 2)

  one_group <- function(z) {
    a <- alpha0 + alpha1 * z
    eta <- beta0 + beta1 * z
    b <- exp(eta)

    if (a >= 0) {
      return(data.frame(
        z = z,
        a = a,
        b = b,
        CureFraction = NA_real_,
        SE = NA_real_,
        LowerCI = NA_real_,
        UpperCI = NA_real_,
        stringsAsFactors = FALSE
      ))
    }

    p <- exp(b / a)

    dp_da <- p * (-b / a^2)
    dp_deta <- p * (b / a)

    grad <- c(
      alpha0 = dp_da,
      alpha1 = dp_da * z,
      beta0  = dp_deta,
      beta1  = dp_deta * z
    )

    var_p <- as.numeric(t(grad) %*% vcov_mat[needed, needed] %*% grad)

    if (!is.finite(var_p) || var_p < 0) {
      se_p <- NA_real_
      lower <- NA_real_
      upper <- NA_real_
    } else {
      se_p <- sqrt(var_p)
      lower <- p - zcrit * se_p
      upper <- p + zcrit * se_p

      if (bound_ci) {
        lower <- max(0, lower)
        upper <- min(1, upper)
      }
    }

    data.frame(
      z = z,
      a = a,
      b = b,
      CureFraction = p,
      SE = se_p,
      LowerCI = lower,
      UpperCI = upper,
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, lapply(z_values, one_group))
  rownames(out) <- NULL
  return(out)
}

###############################
### Summarize the estimates ###
###############################

summarize_gompertz_with_cure <- function(fit, conf_level = 0.95, bound_ci = TRUE) {
  if (is.null(fit$coefficients) || is.null(fit$vcov)) {
    stop("The fitted object must contain 'coefficients' and 'vcov'.")
  }

  est <- fit$coefficients
  vcov_mat <- fit$vcov

  needed <- c("alpha0", "alpha1", "beta0", "beta1")
  if (!all(needed %in% names(est))) {
    stop("The coefficient vector must contain: alpha0, alpha1, beta0, beta1.")
  }

  zcrit <- qnorm(1 - (1 - conf_level) / 2)

  par_est <- est[needed]
  par_se  <- sqrt(diag(vcov_mat[needed, needed]))
  par_low <- par_est - zcrit * par_se
  par_up  <- par_est + zcrit * par_se

  param_table <- data.frame(
    Parameter = needed,
    Estimate  = as.numeric(par_est),
    SE        = as.numeric(par_se),
    Lower95   = as.numeric(par_low),
    Upper95   = as.numeric(par_up),
    row.names = NULL
  )

  cure_one_group <- function(z, label) {
    a <- est["alpha0"] + est["alpha1"] * z
    eta_b <- est["beta0"] + est["beta1"] * z
    b <- exp(eta_b)

    if (a >= 0) {
      return(data.frame(
        Parameter = label,
        Estimate  = NA_real_,
        SE        = NA_real_,
        Lower95   = NA_real_,
        Upper95   = NA_real_,
        row.names = NULL
      ))
    }

    p <- exp(b / a)

    dp_da   <- p * (-b / a^2)
    dp_deta <- p * (b / a)

    grad <- c(
      alpha0 = dp_da,
      alpha1 = dp_da * z,
      beta0  = dp_deta,
      beta1  = dp_deta * z
    )

    var_p <- as.numeric(t(grad) %*% vcov_mat[needed, needed] %*% grad)

    if (!is.finite(var_p) || var_p < 0) {
      se_p <- NA_real_
      low  <- NA_real_
      up   <- NA_real_
    } else {
      se_p <- sqrt(var_p)
      low  <- p - zcrit * se_p
      up   <- p + zcrit * se_p

      if (bound_ci) {
        low <- max(0, low)
        up  <- min(1, up)
      }
    }

    data.frame(
      Parameter = label,
      Estimate  = p,
      SE        = se_p,
      Lower95   = low,
      Upper95   = up,
      row.names = NULL
    )
  }

  cure_table <- rbind(
    cure_one_group(z = 0, label = "p0"),
    cure_one_group(z = 1, label = "p1")
  )

  summary_table <- rbind(param_table, cure_table)

  fit_stats <- data.frame(
    logLik = fit$logLik,
    AIC    = fit$AIC
  )

  out <- list(
    summary = summary_table,
    fit_stats = fit_stats
  )

  return(out)
}

########
# RMST #
########

rmst_gomp <- function(tau, z, est) {
integrate(
  f = function(tt) {
    sapply(tt, function(u) {
      surv_gomp(
        t = u,
        z = z,
        alpha0 = est["alpha0"],
        alpha1 = est["alpha1"],
        beta0  = est["beta0"],
        beta1  = est["beta1"]
      )
    })
  },
  lower = 0,
  upper = tau
)$value
}

# RMST, SE and 95%CI

rmst_ci_gomp <- function(tau, z, est, vcov_mat) {

  rmst_theta <- function(theta) {
    integrate(
      f = function(tt) {
        sapply(tt, function(u) {
          surv_gomp(
            t = u,
            z = z,
            alpha0 = theta[1],
            alpha1 = theta[2],
            beta0  = theta[3],
            beta1  = theta[4]
          )
        })
      },
      lower = 0,
      upper = tau
    )$value
  }

  theta <- c(
    est["alpha0"],
    est["alpha1"],
    est["beta0"],
    est["beta1"]
  )

  rmst_est <- rmst_theta(theta)
  grad_est <- numDeriv::grad(rmst_theta, theta)
  var_est <- as.numeric(t(grad_est) %*% vcov_mat %*% grad_est)
  se_est <- sqrt(var_est)

  lower <- rmst_est - 1.96 * se_est
  upper <- rmst_est + 1.96 * se_est

  data.frame(
    RMST = rmst_est,
    SE = se_est,
    Lower95 = lower,
    Upper95 = upper
  )
}

# Difference RMST and 95%CI

rmst_diff_ci_gomp <- function(tau, est, vcov_mat) {

  rmst_diff_theta <- function(theta) {

    rmst0 <- integrate(
      f = function(tt) {
        sapply(tt, function(u) {
          surv_gomp(
            t = u,
            z = 0,
            alpha0 = theta[1],
            alpha1 = theta[2],
            beta0  = theta[3],
            beta1  = theta[4]
          )
        })
      },
      lower = 0,
      upper = tau
    )$value

    rmst1 <- integrate(
      f = function(tt) {
        sapply(tt, function(u) {
          surv_gomp(
            t = u,
            z = 1,
            alpha0 = theta[1],
            alpha1 = theta[2],
            beta0  = theta[3],
            beta1  = theta[4]
          )
        })
      },
      lower = 0,
      upper = tau
    )$value

    rmst1 - rmst0
  }

  theta <- c(
    est["alpha0"],
    est["alpha1"],
    est["beta0"],
    est["beta1"]
  )

  diff_est <- rmst_diff_theta(theta)
  grad_est <- numDeriv::grad(rmst_diff_theta, theta)
  var_est <- as.numeric(t(grad_est) %*% vcov_mat %*% grad_est)
  se_est <- sqrt(var_est)

  lower <- diff_est - 1.96 * se_est
  upper <- diff_est + 1.96 * se_est

  data.frame(
    Difference = diff_est,
    SE = se_est,
    Lower95 = lower,
    Upper95 = upper
  )
}

## summary of RMST with SE, 95%CI and p-values

rmst_summary_gomp <- function(tau, est, vcov_mat,
                              labels = c("z = 0", "z = 1")) {

  theta <- c(
    est["alpha0"],
    est["alpha1"],
    est["beta0"],
    est["beta1"]
  )

  rmst_theta <- function(theta, z) {
    integrate(
      f = function(tt) {
        sapply(tt, function(u) {
          surv_gomp(
            t = u,
            z = z,
            alpha0 = theta[1],
            alpha1 = theta[2],
            beta0  = theta[3],
            beta1  = theta[4]
          )
        })
      },
      lower = 0,
      upper = tau
    )$value
  }

  rmst0 <- rmst_theta(theta, z = 0)
  rmst1 <- rmst_theta(theta, z = 1)

  grad0 <- numDeriv::grad(function(th) rmst_theta(th, z = 0), theta)
  grad1 <- numDeriv::grad(function(th) rmst_theta(th, z = 1), theta)

  var0 <- as.numeric(t(grad0) %*% vcov_mat %*% grad0)
  var1 <- as.numeric(t(grad1) %*% vcov_mat %*% grad1)

  se0 <- sqrt(var0)
  se1 <- sqrt(var1)

  low0 <- rmst0 - 1.96 * se0
  up0  <- rmst0 + 1.96 * se0

  low1 <- rmst1 - 1.96 * se1
  up1  <- rmst1 + 1.96 * se1

  z0_stat <- rmst0 / se0
  z1_stat <- rmst1 / se1

  p0 <- 2 * (1 - pnorm(abs(z0_stat)))
  p1 <- 2 * (1 - pnorm(abs(z1_stat)))

  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0

  var_diff <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff  <- sqrt(var_diff)

  low_diff <- diff_est - 1.96 * se_diff
  up_diff  <- diff_est + 1.96 * se_diff

  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))

  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0

  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio)
  se_log_ratio  <- sqrt(var_log_ratio)

  low_ratio <- exp(log_ratio_est - 1.96 * se_log_ratio)
  up_ratio  <- exp(log_ratio_est + 1.96 * se_log_ratio)

  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))

  se_ratio <- ratio_est * se_log_ratio

  out <- data.frame(
    Measure = c(labels[1], labels[2], "Difference", "Ratio"),
    Estimate = c(rmst0, rmst1, diff_est, ratio_est),
    SE = c(se0, se1, se_diff, se_ratio),
    Lower95 = c(low0, low1, low_diff, low_ratio),
    Upper95 = c(up0, up1, up_diff, up_ratio),
    p_value = c(p0, p1, p_diff, p_ratio),
    row.names = NULL
  )

  return(out)
}




#########################################
# General defective Gompertz regression #
#########################################

build_gompertz_design_matrix <- function(z, x = NULL, add_intercept = TRUE) {
  z <- as.numeric(z)

  if (is.null(x)) {
    X <- matrix(z, ncol = 1)
    colnames(X) <- "z"
  } else {
    X <- as.matrix(x)
    if (nrow(X) != length(z)) {
      stop("'x' must have the same number of rows as length(z).")
    }
    X <- cbind(z = z, X)
  }

  if (add_intercept) {
    X <- cbind("(Intercept)" = 1, X)
  }

  return(X)
}

split_gompertz_parameters <- function(par, p) {
  if (length(par) != 2 * p) {
    stop("Parameter vector must have length 2 * ncol(X).")
  }

  alpha <- par[seq_len(p)]
  beta  <- par[p + seq_len(p)]

  list(alpha = alpha, beta = beta)
}

safe_matrix_inverse <- function(M) {
  tryCatch(
    solve(M),
    error = function(e) {
      warning("Hessian could not be inverted. Returning NA matrix.")
      matrix(NA_real_, nrow = nrow(M), ncol = ncol(M))
    }
  )
}

hazard_gompertz_general <- function(t, X, alpha, beta) {
  X <- as.matrix(X)
  a <- as.vector(X %*% alpha)
  b <- exp(as.vector(X %*% beta))
  b * exp(a * t)
}

survival_gompertz_general <- function(t, X, alpha, beta, eps = 1e-8) {
  X <- as.matrix(X)
  a <- as.vector(X %*% alpha)
  b <- exp(as.vector(X %*% beta))

  S <- ifelse(
    abs(a) < eps,
    exp(-b * t),
    exp(-(b / a) * (exp(a * t) - 1))
  )

  return(S)
}

loglik_gompertz_general_individual <- function(t, delta, X, alpha, beta, eps = 1e-8) {
  X <- as.matrix(X)
  a <- as.vector(X %*% alpha)
  b <- exp(as.vector(X %*% beta))

  ll <- ifelse(
    abs(a) < eps,
    delta * log(b) - b * t,
    delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
  )

  return(ll)
}

negative_loglik_gompertz_general <- function(par, t, delta, X, eps = 1e-8) {
  X <- as.matrix(X)
  p <- ncol(X)
  pars <- split_gompertz_parameters(par = par, p = p)

  ll <- loglik_gompertz_general_individual(
    t = t,
    delta = delta,
    X = X,
    alpha = pars$alpha,
    beta = pars$beta,
    eps = eps
  )

  if (any(!is.finite(ll))) return(1e10)

  return(-sum(ll))
}

fit_gompertz_regression_general <- function(t, delta, z, x = NULL,
                                            init_alpha = NULL,
                                            init_beta = NULL,
                                            method = "BFGS",
                                            maxit = 5000,
                                            reltol = 1e-10,
                                            eps = 1e-8) {
  X <- build_gompertz_design_matrix(z = z, x = x, add_intercept = TRUE)
  p <- ncol(X)

  if (is.null(init_alpha)) {
    init_alpha <- rep(0, p)
  }
  if (is.null(init_beta)) {
    init_beta <- rep(0, p)
    init_beta[1] <- -2
  }

  if (length(init_alpha) != p) {
    stop("'init_alpha' must have length equal to ncol(X).")
  }
  if (length(init_beta) != p) {
    stop("'init_beta' must have length equal to ncol(X).")
  }

  par0 <- c(init_alpha, init_beta)

  alpha_names <- paste0("alpha_", colnames(X))
  beta_names  <- paste0("beta_", colnames(X))
  names(par0) <- c(alpha_names, beta_names)

  fit <- optim(
    par = par0,
    fn = negative_loglik_gompertz_general,
    t = t,
    delta = delta,
    X = X,
    eps = eps,
    method = method,
    hessian = TRUE,
    control = list(maxit = maxit, reltol = reltol)
  )

  est <- fit$par
  logLik_val <- -fit$value
  k <- length(est)
  n <- length(t)

  vcov_mat <- safe_matrix_inverse(fit$hessian)
  rownames(vcov_mat) <- names(est)
  colnames(vcov_mat) <- names(est)

  se <- sqrt(diag(vcov_mat))
  lower <- est - 1.96 * se
  upper <- est + 1.96 * se

  summary_table <- data.frame(
    Parameter = names(est),
    Estimate = as.numeric(est),
    SE = as.numeric(se),
    Lower95 = as.numeric(lower),
    Upper95 = as.numeric(upper),
    row.names = NULL
  )

  AIC_val <- -2 * logLik_val + 2 * k
  BIC_val <- -2 * logLik_val + log(n) * k

  fit_stats <- data.frame(
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    n = n,
    npar = k,
    convergence = fit$convergence
  )

  out <- list(
    coefficients = est,
    vcov = vcov_mat,
    summary = summary_table,
    fit_stats = fit_stats,
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    optim = fit,
    design_matrix = X,
    z = z,
    x = if (is.null(x)) NULL else as.data.frame(x),
    alpha_names = alpha_names,
    beta_names = beta_names,
    p = p,
    eps = eps
  )

  class(out) <- "gompertz_regression_general_fit"
  return(out)
}





#===========================================================
# Cure fraction for the general defective Gompertz model
# at user-specified covariate values
#===========================================================


cure_fraction_gompertz_general_one <- function(fit, z, x,
                                               conf_level = 0.95,
                                               bound_ci = TRUE) {
  if (!inherits(fit, "gompertz_regression_general_fit")) {
    stop("'fit' must be an object returned by fit_gompertz_regression_general().")
  }
  
  # x must be a one-row data.frame or matrix
  x <- as.data.frame(x)
  if (nrow(x) != 1) {
    stop("'x' must have exactly one row.")
  }
  
  # Build design matrix for one profile
  X_new <- build_gompertz_design_matrix(
    z = z,
    x = x,
    add_intercept = TRUE
  )
  
  if (ncol(X_new) != fit$p) {
    stop("The supplied covariate structure is incompatible with the fitted model.")
  }
  
  if (!identical(colnames(X_new), colnames(fit$design_matrix))) {
    stop("Column names in the new design matrix do not match the fitted model.")
  }
  
  est <- fit$coefficients
  vcov_mat <- fit$vcov
  pars <- extract_general_alpha_beta(fit)
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  xi <- as.numeric(X_new[1, ])
  
  a <- sum(xi * pars$alpha)
  eta <- sum(xi * pars$beta)
  b <- exp(eta)
  
  # cure fraction only exists in defective regime
  if (a >= 0) {
    return(data.frame(
      z = z,
      x,
      a = a,
      b = b,
      CureFraction = NA_real_,
      SE = NA_real_,
      Lower95 = NA_real_,
      Upper95 = NA_real_
    ))
  }
  
  p <- exp(b / a)
  
  # Gradient wrt full theta = (alpha, beta)
  dp_da   <- p * (-b / a^2)
  dp_deta <- p * (b / a)
  
  grad_alpha <- dp_da * xi
  grad_beta  <- dp_deta * xi
  grad_full  <- c(grad_alpha, grad_beta)
  
  var_p <- as.numeric(t(grad_full) %*% vcov_mat %*% grad_full)
  se_p  <- sqrt(var_p)
  
  lower <- p - zcrit * se_p
  upper <- p + zcrit * se_p
  
  if (bound_ci) {
    lower <- max(0, lower)
    upper <- min(1, upper)
  }
  
  data.frame(
    z = z,
    x,
    a = a,
    b = b,
    CureFraction = p,
    SE = se_p,
    Lower95 = lower,
    Upper95 = upper
  )
}



cure_fraction_gompertz_general_grid <- function(fit, w_values = c(0, 1, 2),
                                                z_values = c(0, 1),
                                                conf_level = 0.95,
                                                bound_ci = TRUE) {
  grid <- expand.grid(
    z = z_values,
    w = w_values
  )
  
  out <- do.call(
    rbind,
    lapply(seq_len(nrow(grid)), function(i) {
      cure_fraction_gompertz_general_one(
        fit = fit,
        z = grid$z[i],
        x = data.frame(w = grid$w[i]),
        conf_level = conf_level,
        bound_ci = bound_ci
      )
    })
  )
  
  rownames(out) <- NULL
  out
}



extract_general_alpha_beta <- function(fit) {
  
  if (!inherits(fit, "gompertz_regression_general_fit")) {
    stop("'fit' must be an object returned by fit_gompertz_regression_general().")
  }
  
  theta <- fit$coefficients
  
  if (is.null(theta)) {
    stop("'fit$coefficients' was not found.")
  }
  
  if (is.null(fit$p)) {
    stop("'fit$p' was not found.")
  }
  
  p <- fit$p
  
  if (length(theta) != 2 * p) {
    stop(
      "'fit$coefficients' must contain 2 * fit$p parameters: ",
      "first the alpha parameters, then the beta parameters."
    )
  }
  
  x_names <- colnames(fit$design_matrix)
  
  if (is.null(x_names)) {
    x_names <- paste0("x", seq_len(p))
  }
  
  alpha <- theta[seq_len(p)]
  beta  <- theta[p + seq_len(p)]
  
  names(alpha) <- x_names
  names(beta)  <- x_names
  
  list(
    alpha = alpha,
    beta = beta
  )
}

########
# RMST #
########


rmst_gompertz_general_marginal_summary <- function(tau, fit, x = NULL,
                                                   conf_level = 0.95,
                                                   labels = c("Adjusted z = 0", "Adjusted z = 1")) {
  theta <- fit$coefficients
  zcrit <- qnorm(1 - (1 - conf_level) / 2)

  mu0_fun <- function(th) {
    rmst_gompertz_general_marginal(
      tau = tau, fit = fit, z_value = 0, x = x, theta = th
    )
  }

  mu1_fun <- function(th) {
    rmst_gompertz_general_marginal(
      tau = tau, fit = fit, z_value = 1, x = x, theta = th
    )
  }

  mu0 <- mu0_fun(theta)
  mu1 <- mu1_fun(theta)

  grad0 <- numDeriv::grad(mu0_fun, theta)
  grad1 <- numDeriv::grad(mu1_fun, theta)

  var0 <- as.numeric(t(grad0) %*% fit$vcov %*% grad0)
  var1 <- as.numeric(t(grad1) %*% fit$vcov %*% grad1)

  se0 <- sqrt(var0)
  se1 <- sqrt(var1)

  low0 <- mu0 - zcrit * se0
  up0  <- mu0 + zcrit * se0

  low1 <- mu1 - zcrit * se1
  up1  <- mu1 + zcrit * se1

  z0_stat <- mu0 / se0
  z1_stat <- mu1 / se1

  p0 <- 2 * (1 - pnorm(abs(z0_stat)))
  p1 <- 2 * (1 - pnorm(abs(z1_stat)))

  diff_est <- mu1 - mu0
  grad_diff <- grad1 - grad0
  var_diff <- as.numeric(t(grad_diff) %*% fit$vcov %*% grad_diff)
  se_diff <- sqrt(var_diff)
  low_diff <- diff_est - zcrit * se_diff
  up_diff <- diff_est + zcrit * se_diff
  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))

  ratio_est <- mu1 / mu0
  log_ratio_est <- log(ratio_est)
  grad_log_ratio <- grad1 / mu1 - grad0 / mu0
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% fit$vcov %*% grad_log_ratio)
  se_log_ratio <- sqrt(var_log_ratio)
  low_ratio <- exp(log_ratio_est - zcrit * se_log_ratio)
  up_ratio <- exp(log_ratio_est + zcrit * se_log_ratio)
  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  se_ratio <- ratio_est * se_log_ratio

  data.frame(
    Measure = c(labels[1], labels[2], "Adjusted difference", "Adjusted ratio"),
    Estimate = c(mu0, mu1, diff_est, ratio_est),
    SE = c(se0, se1, se_diff, se_ratio),
    Lower95 = c(low0, low1, low_diff, low_ratio),
    Upper95 = c(up0, up1, up_diff, up_ratio),
    p_value = c(p0, p1, p_diff, p_ratio),
    row.names = NULL
  )
}

bootstrap_rmst_gompertz_general_marginal <- function(tau, t, delta, z, x = NULL,
                                                     n_boot = 200,
                                                     init_alpha = NULL,
                                                     init_beta = NULL,
                                                     method = "BFGS",
                                                     maxit = 5000,
                                                     reltol = 1e-10,
                                                     eps = 1e-8,
                                                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  n <- length(t)
  boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = 4)
  colnames(boot_mat) <- c("mu0", "mu1", "diff", "ratio")

  for (b in seq_len(n_boot)) {
    idx <- sample.int(n = n, size = n, replace = TRUE)
    x_boot <- if (is.null(x)) NULL else as.data.frame(x)[idx, , drop = FALSE]

    fit_b <- tryCatch(
      fit_gompertz_regression_general(
        t = t[idx],
        delta = delta[idx],
        z = z[idx],
        x = x_boot,
        init_alpha = init_alpha,
        init_beta = init_beta,
        method = method,
        maxit = maxit,
        reltol = reltol,
        eps = eps
      ),
      error = function(e) NULL
    )

    if (is.null(fit_b)) next

    mu0 <- tryCatch(
      rmst_gompertz_general_marginal(tau = tau, fit = fit_b, z_value = 0, x = x_boot),
      error = function(e) NA_real_
    )
    mu1 <- tryCatch(
      rmst_gompertz_general_marginal(tau = tau, fit = fit_b, z_value = 1, x = x_boot),
      error = function(e) NA_real_
    )

    boot_mat[b, ] <- c(mu0, mu1, mu1 - mu0, mu1 / mu0)
  }

  as.data.frame(boot_mat)
}





#===========================================================
# Fast marginal standardized RMST using a fixed time grid
#===========================================================

rmst_gompertz_general_marginal_fast <- function(tau, fit, z_value, x = NULL,
                                                theta = NULL,
                                                n_grid = 300) {
  if (!inherits(fit, "gompertz_regression_general_fit")) {
    stop("'fit' must be an object returned by fit_gompertz_regression_general().")
  }
  
  #-----------------------------------------
  # Parameter extraction
  #-----------------------------------------
  pars <- extract_general_alpha_beta(fit = fit, theta = theta)
  
  #-----------------------------------------
  # Counterfactual design matrix
  #-----------------------------------------
  X_cf <- make_counterfactual_design_matrix(
    fit = fit,
    z_value = z_value,
    x = x
  )
  
  X_cf <- as.matrix(X_cf)
  n <- nrow(X_cf)
  
  #-----------------------------------------
  # Fixed time grid
  #-----------------------------------------
  t_grid <- seq(0, tau, length.out = n_grid)
  dt <- diff(t_grid)
  
  #-----------------------------------------
  # Survival matrix:
  # rows = individuals, cols = time points
  #-----------------------------------------
  S_mat <- sapply(t_grid, function(tt) {
    survival_gompertz_general(
      t = tt,
      X = X_cf,
      alpha = pars$alpha,
      beta = pars$beta,
      eps = fit$eps
    )
  })
  
  # Ensure matrix form when n_grid = 1 or n = 1
  S_mat <- as.matrix(S_mat)
  
  #-----------------------------------------
  # Trapezoidal integration for each individual
  #-----------------------------------------
  rmst_i <- rowSums((S_mat[, -n_grid, drop = FALSE] + S_mat[, -1, drop = FALSE]) / 2 * 
                      matrix(dt, nrow = n, ncol = length(dt), byrow = TRUE))
  
  #-----------------------------------------
  # Marginal standardized RMST
  #-----------------------------------------
  mean(rmst_i)
}


rmst_gompertz_general_marginal_summary_fast <- function(tau, fit, x = NULL,
                                                        conf_level = 0.95,
                                                        labels = c("Adjusted z = 0", "Adjusted z = 1"),
                                                        n_grid = 300) {
  theta <- fit$coefficients
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  #-----------------------------------------
  # Functions for delta method
  #-----------------------------------------
  mu0_fun <- function(th) {
    rmst_gompertz_general_marginal_fast(
      tau = tau, fit = fit, z_value = 0, x = x, theta = th, n_grid = n_grid
    )
  }
  
  mu1_fun <- function(th) {
    rmst_gompertz_general_marginal_fast(
      tau = tau, fit = fit, z_value = 1, x = x, theta = th, n_grid = n_grid
    )
  }
  
  #-----------------------------------------
  # Point estimates
  #-----------------------------------------
  mu0 <- mu0_fun(theta)
  mu1 <- mu1_fun(theta)
  
  #-----------------------------------------
  # Numerical gradients
  #-----------------------------------------
  grad0 <- numDeriv::grad(mu0_fun, theta)
  grad1 <- numDeriv::grad(mu1_fun, theta)
  
  #-----------------------------------------
  # Variances
  #-----------------------------------------
  var0 <- as.numeric(t(grad0) %*% fit$vcov %*% grad0)
  var1 <- as.numeric(t(grad1) %*% fit$vcov %*% grad1)
  
  se0 <- sqrt(var0)
  se1 <- sqrt(var1)
  
  #-----------------------------------------
  # Confidence intervals for group-specific adjusted RMST
  #-----------------------------------------
  low0 <- mu0 - zcrit * se0
  up0  <- mu0 + zcrit * se0
  
  low1 <- mu1 - zcrit * se1
  up1  <- mu1 + zcrit * se1
  
  #-----------------------------------------
  # p-values for adjusted RMST (H0: RMST = 0)
  #-----------------------------------------
  z0_stat <- mu0 / se0
  z1_stat <- mu1 / se1
  
  p0 <- 2 * (1 - pnorm(abs(z0_stat)))
  p1 <- 2 * (1 - pnorm(abs(z1_stat)))
  
  #-----------------------------------------
  # Adjusted difference
  #-----------------------------------------
  diff_est <- mu1 - mu0
  grad_diff <- grad1 - grad0
  
  var_diff <- as.numeric(t(grad_diff) %*% fit$vcov %*% grad_diff)
  se_diff <- sqrt(var_diff)
  
  low_diff <- diff_est - zcrit * se_diff
  up_diff  <- diff_est + zcrit * se_diff
  
  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))
  
  #-----------------------------------------
  # Adjusted ratio (log scale)
  #-----------------------------------------
  ratio_est <- mu1 / mu0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- grad1 / mu1 - grad0 / mu0
  
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% fit$vcov %*% grad_log_ratio)
  se_log_ratio <- sqrt(var_log_ratio)
  
  low_ratio <- exp(log_ratio_est - zcrit * se_log_ratio)
  up_ratio  <- exp(log_ratio_est + zcrit * se_log_ratio)
  
  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  
  se_ratio <- ratio_est * se_log_ratio
  
  #-----------------------------------------
  # Final table
  #-----------------------------------------
  data.frame(
    Measure = c(labels[1], labels[2], "Adjusted difference", "Adjusted ratio"),
    Estimate = c(mu0, mu1, diff_est, ratio_est),
    SE = c(se0, se1, se_diff, se_ratio),
    Lower95 = c(low0, low1, low_diff, low_ratio),
    Upper95 = c(up0, up1, up_diff, up_ratio),
    p_value = c(p0, p1, p_diff, p_ratio),
    row.names = NULL
  )
}















#===========================================================
# Ultra-fast marginal standardized RMST
# with fixed time grid + cached design matrices + parallel gradient
#===========================================================

rmst_gompertz_general_marginal_fast_cached <- function(tau, fit,
                                                       X_cf,
                                                       theta = NULL,
                                                       n_grid = 300) {
  if (!inherits(fit, "gompertz_regression_general_fit")) {
    stop("'fit' must be an object returned by fit_gompertz_regression_general().")
  }
  
  pars <- extract_general_alpha_beta(fit = fit, theta = theta)
  
  X_cf <- as.matrix(X_cf)
  n <- nrow(X_cf)
  
  # Fixed time grid
  t_grid <- seq(0, tau, length.out = n_grid)
  dt <- diff(t_grid)
  
  # Survival matrix: rows = individuals, cols = time points
  S_mat <- sapply(t_grid, function(tt) {
    survival_gompertz_general(
      t = tt,
      X = X_cf,
      alpha = pars$alpha,
      beta = pars$beta,
      eps = fit$eps
    )
  })
  
  S_mat <- as.matrix(S_mat)
  
  # Trapezoidal integration by row
  rmst_i <- rowSums(
    ((S_mat[, -n_grid, drop = FALSE] + S_mat[, -1, drop = FALSE]) / 2) *
      matrix(dt, nrow = n, ncol = length(dt), byrow = TRUE)
  )
  
  mean(rmst_i)
}


#-----------------------------------------------------------
# Parallel numerical gradient using central differences
#-----------------------------------------------------------

parallel_grad_central <- function(fun, theta, h = 1e-6, n_cores = 2,
                                  export_objects = NULL,
                                  export_env = parent.frame()) {
  p <- length(theta)
  
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  
  #-----------------------------------------
  # export objects local to this function
  #-----------------------------------------
  parallel::clusterExport(
    cl,
    varlist = c("fun", "theta", "h"),
    envir = environment()
  )
  
  #-----------------------------------------
  # export additional objects from caller
  #-----------------------------------------
  if (!is.null(export_objects) && length(export_objects) > 0) {
    parallel::clusterExport(
      cl,
      varlist = export_objects,
      envir = export_env
    )
  }
  
  grad_list <- parallel::parLapply(cl, seq_len(p), function(j) {
    theta_plus <- theta
    theta_minus <- theta
    
    theta_plus[j] <- theta_plus[j] + h
    theta_minus[j] <- theta_minus[j] - h
    
    f_plus <- fun(theta_plus)
    f_minus <- fun(theta_minus)
    
    (f_plus - f_minus) / (2 * h)
  })
  
  unlist(grad_list)
}

#-----------------------------------------------------------
# Ultra-fast marginal summary with parallel delta method
#-----------------------------------------------------------

rmst_gompertz_general_marginal_summary_parallel <- function(tau, fit, x = NULL,
                                                            conf_level = 0.95,
                                                            labels = c("Adjusted z = 0", "Adjusted z = 1"),
                                                            n_grid = 300,
                                                            n_cores = 4,
                                                            h = 1e-6) {
  if (!inherits(fit, "gompertz_regression_general_fit")) {
    stop("'fit' must be an object returned by fit_gompertz_regression_general().")
  }
  
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required.")
  }
  
  theta <- fit$coefficients
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  #-----------------------------------------
  # Cache counterfactual design matrices
  #-----------------------------------------
  X0 <- make_counterfactual_design_matrix(fit = fit, z_value = 0, x = x)
  X1 <- make_counterfactual_design_matrix(fit = fit, z_value = 1, x = x)
  
  #-----------------------------------------
  # Functions for each marginal mean
  #-----------------------------------------
  mu0_fun <- function(th) {
    rmst_gompertz_general_marginal_fast_cached(
      tau = tau,
      fit = fit,
      X_cf = X0,
      theta = th,
      n_grid = n_grid
    )
  }
  
  mu1_fun <- function(th) {
    rmst_gompertz_general_marginal_fast_cached(
      tau = tau,
      fit = fit,
      X_cf = X1,
      theta = th,
      n_grid = n_grid
    )
  }
  
  #-----------------------------------------
  # Point estimates
  #-----------------------------------------
  mu0 <- mu0_fun(theta)
  mu1 <- mu1_fun(theta)
  
  #-----------------------------------------
  # Objects to export to workers
  #-----------------------------------------
  export_common <- c(
    "rmst_gompertz_general_marginal_fast_cached",
    "extract_general_alpha_beta",
    "survival_gompertz_general",
    "fit",
    "tau",
    "n_grid"
  )
  
  #-----------------------------------------
  # Parallel gradients
  #-----------------------------------------
  grad0 <- parallel_grad_central(
    fun = mu0_fun,
    theta = theta,
    h = h,
    n_cores = n_cores,
    export_objects = c(export_common, "X0"),
    export_env = environment()
  )
  
  grad1 <- parallel_grad_central(
    fun = mu1_fun,
    theta = theta,
    h = h,
    n_cores = n_cores,
    export_objects = c(export_common, "X1"),
    export_env = environment()
  )
  
  names(grad0) <- names(theta)
  names(grad1) <- names(theta)
  
  #-----------------------------------------
  # Variances for marginal RMSTs
  #-----------------------------------------
  var0 <- as.numeric(t(grad0) %*% fit$vcov %*% grad0)
  var1 <- as.numeric(t(grad1) %*% fit$vcov %*% grad1)
  
  se0 <- sqrt(var0)
  se1 <- sqrt(var1)
  
  low0 <- mu0 - zcrit * se0
  up0  <- mu0 + zcrit * se0
  
  low1 <- mu1 - zcrit * se1
  up1  <- mu1 + zcrit * se1
  
  z0_stat <- mu0 / se0
  z1_stat <- mu1 / se1
  
  p0 <- 2 * (1 - pnorm(abs(z0_stat)))
  p1 <- 2 * (1 - pnorm(abs(z1_stat)))
  
  #-----------------------------------------
  # Adjusted difference
  #-----------------------------------------
  diff_est <- mu1 - mu0
  grad_diff <- grad1 - grad0
  
  var_diff <- as.numeric(t(grad_diff) %*% fit$vcov %*% grad_diff)
  se_diff <- sqrt(var_diff)
  
  low_diff <- diff_est - zcrit * se_diff
  up_diff  <- diff_est + zcrit * se_diff
  
  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))
  
  #-----------------------------------------
  # Adjusted ratio on log scale
  #-----------------------------------------
  ratio_est <- mu1 / mu0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- grad1 / mu1 - grad0 / mu0
  
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% fit$vcov %*% grad_log_ratio)
  se_log_ratio <- sqrt(var_log_ratio)
  
  low_ratio <- exp(log_ratio_est - zcrit * se_log_ratio)
  up_ratio  <- exp(log_ratio_est + zcrit * se_log_ratio)
  
  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  
  se_ratio <- ratio_est * se_log_ratio
  
  #-----------------------------------------
  # Final table
  #-----------------------------------------
  data.frame(
    Measure = c(labels[1], labels[2], "Adjusted difference", "Adjusted ratio"),
    Estimate = c(mu0, mu1, diff_est, ratio_est),
    SE = c(se0, se1, se_diff, se_ratio),
    Lower95 = c(low0, low1, low_diff, low_ratio),
    Upper95 = c(up0, up1, up_diff, up_ratio),
    p_value = c(p0, p1, p_diff, p_ratio),
    row.names = NULL
  )
}
