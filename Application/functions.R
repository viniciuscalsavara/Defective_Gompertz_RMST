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
  #----------------------------------------------------------
  # Checks
  #----------------------------------------------------------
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
  
  #----------------------------------------------------------
  # Internal function for one group
  #----------------------------------------------------------
  one_group <- function(z) {
    a <- alpha0 + alpha1 * z
    eta <- beta0 + beta1 * z
    b <- exp(eta)
    
    # Cure fraction only makes sense in the defective regime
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
    
    # p(z) = exp(b/a)
    p <- exp(b / a)
    
    # Gradient of p(z) with respect to (alpha0, alpha1, beta0, beta1)
    #
    # dp/da   = p * ( - b / a^2 )
    # dp/deta = p * ( b / a ), where eta = beta0 + beta1*z
    #
    # Therefore:
    # d/d alpha0 = dp/da * 1
    # d/d alpha1 = dp/da * z
    # d/d beta0  = dp/deta * 1
    # d/d beta1  = dp/deta * z
    
    dp_da <- p * (-b / a^2)
    dp_deta <- p * (b / a)
    
    grad <- c(
      alpha0 = dp_da,
      alpha1 = dp_da * z,
      beta0  = dp_deta,
      beta1  = dp_deta * z
    )
    
    # Delta method variance
    var_p <- as.numeric(t(grad) %*% vcov_mat[needed, needed] %*% grad)
    
    # Numerical safeguard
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
  
  #----------------------------------------------------------
  # Apply to all requested z values
  #----------------------------------------------------------
  out <- do.call(rbind, lapply(z_values, one_group))
  rownames(out) <- NULL
  return(out)
}


###############################
### Summarize the estimates ###
###############################

summarize_gompertz_with_cure <- function(fit, conf_level = 0.95, bound_ci = TRUE) {
  #----------------------------------------------------------
  # Checks
  #----------------------------------------------------------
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
  
  #----------------------------------------------------------
  # Parameter summary
  #----------------------------------------------------------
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
  
  #----------------------------------------------------------
  # Internal function for cure fraction by group
  #----------------------------------------------------------
  cure_one_group <- function(z, label) {
    a <- est["alpha0"] + est["alpha1"] * z
    eta_b <- est["beta0"] + est["beta1"] * z
    b <- exp(eta_b)
    
    # Cure fraction only exists in defective regime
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
    
    # p(z) = exp(b/a)
    p <- exp(b / a)
    
    # Gradient wrt (alpha0, alpha1, beta0, beta1)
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
  
  #----------------------------------------------------------
  # Combined summary table
  #----------------------------------------------------------
  summary_table <- rbind(param_table, cure_table)
  
  #----------------------------------------------------------
  # Fit statistics
  #----------------------------------------------------------
  fit_stats <- data.frame(
    logLik = fit$logLik,
    AIC    = fit$AIC
  )
  
  #----------------------------------------------------------
  # Return
  #----------------------------------------------------------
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
  
  #-----------------------------------------
  # RMST function depending on theta
  # theta = (alpha0, alpha1, beta0, beta1)
  #-----------------------------------------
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
  
  #-----------------------------------------
  # parameter vector
  #-----------------------------------------
  theta <- c(
    est["alpha0"],
    est["alpha1"],
    est["beta0"],
    est["beta1"]
  )
  
  #-----------------------------------------
  # estimate
  #-----------------------------------------
  rmst_est <- rmst_theta(theta)
  
  #-----------------------------------------
  # numerical gradient
  #-----------------------------------------
  grad_est <- numDeriv::grad(rmst_theta, theta)
  
  #-----------------------------------------
  # variance via delta method
  #-----------------------------------------
  var_est <- as.numeric(t(grad_est) %*% vcov_mat %*% grad_est)
  se_est <- sqrt(var_est)
  
  #-----------------------------------------
  # 95% CI
  #-----------------------------------------
  lower <- rmst_est - 1.96 * se_est
  upper <- rmst_est + 1.96 * se_est
  
  #-----------------------------------------
  # output
  #-----------------------------------------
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
  
  #-----------------------------------------
  # Parameter vector in fixed order
  #-----------------------------------------
  theta <- c(
    est["alpha0"],
    est["alpha1"],
    est["beta0"],
    est["beta1"]
  )
  
  #-----------------------------------------
  # RMST for one group as function of theta
  #-----------------------------------------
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
  
  #-----------------------------------------
  # Estimated RMSTs
  #-----------------------------------------
  rmst0 <- rmst_theta(theta, z = 0)
  rmst1 <- rmst_theta(theta, z = 1)
  
  #-----------------------------------------
  # Gradients for RMSTs
  #-----------------------------------------
  grad0 <- numDeriv::grad(function(th) rmst_theta(th, z = 0), theta)
  grad1 <- numDeriv::grad(function(th) rmst_theta(th, z = 1), theta)
  
  #-----------------------------------------
  # Variances for RMSTs
  #-----------------------------------------
  var0 <- as.numeric(t(grad0) %*% vcov_mat %*% grad0)
  var1 <- as.numeric(t(grad1) %*% vcov_mat %*% grad1)
  
  se0 <- sqrt(var0)
  se1 <- sqrt(var1)
  
  #-----------------------------------------
  # 95% CI for RMSTs
  #-----------------------------------------
  low0 <- rmst0 - 1.96 * se0
  up0  <- rmst0 + 1.96 * se0
  
  low1 <- rmst1 - 1.96 * se1
  up1  <- rmst1 + 1.96 * se1
  
  #-----------------------------------------
  # p-values for RMSTs (H0: RMST = 0)
  #-----------------------------------------
  z0_stat <- rmst0 / se0
  z1_stat <- rmst1 / se1
  
  p0 <- 2 * (1 - pnorm(abs(z0_stat)))
  p1 <- 2 * (1 - pnorm(abs(z1_stat)))
  
  #-----------------------------------------
  # Difference: RMST1 - RMST0
  #-----------------------------------------
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0
  
  var_diff <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff  <- sqrt(var_diff)
  
  low_diff <- diff_est - 1.96 * se_diff
  up_diff  <- diff_est + 1.96 * se_diff
  
  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))
  
  #-----------------------------------------
  # Ratio: RMST1 / RMST0
  # Delta method on log scale
  #-----------------------------------------
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  
  # gradient of log(RMST1 / RMST0)
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio)
  se_log_ratio  <- sqrt(var_log_ratio)
  
  low_ratio <- exp(log_ratio_est - 1.96 * se_log_ratio)
  up_ratio  <- exp(log_ratio_est + 1.96 * se_log_ratio)
  
  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  
  # optional approximate SE on original scale
  se_ratio <- ratio_est * se_log_ratio
  
  #-----------------------------------------
  # Final table
  #-----------------------------------------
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










############################################################
# RMST with bootstrap for standard mixture cure model
# fitted by flexsurvcure
#
# Example model:
# fit1 <- flexsurvcure(
#   Surv(time, delta) ~ as.factor(z),
#   data = df2,
#   link = "logistic",
#   dist = "exp",
#   mixture = TRUE
# )
############################################################


############################################################
# 1. Extract population survival from flexsurvcure
############################################################

surv_flexsurvcure <- function(fit, t, z, zvar = "z",
                              z_levels = c(0, 1)) {
  
  newdata <- data.frame(z)
  names(newdata) <- zvar
  
  # Important when the model uses as.factor(z)
  newdata[[zvar]] <- factor(newdata[[zvar]], levels = z_levels)
  
  ss <- summary(
    fit,
    newdata = newdata,
    t = t,
    type = "survival",
    ci = FALSE
  )
  
  # summary.flexsurvreg usually returns a list
  if (is.list(ss) && !is.data.frame(ss)) {
    ss <- ss[[1]]
  }
  
  if ("est" %in% names(ss)) {
    S <- ss$est
  } else if ("survival" %in% names(ss)) {
    S <- ss$survival
  } else {
    stop("Could not identify the survival estimate column in summary(fit).")
  }
  
  return(as.numeric(S))
}


############################################################
# 2. RMST for one group
############################################################

rmst_flexsurvcure <- function(fit, tau, z,
                              zvar = "z",
                              z_levels = c(0, 1),
                              n_grid = 5000) {
  
  t_grid <- seq(0, tau, length.out = n_grid)
  
  S_grid <- surv_flexsurvcure(
    fit = fit,
    t = t_grid,
    z = z,
    zvar = zvar,
    z_levels = z_levels
  )
  
  # Trapezoidal integration
  rmst <- sum(diff(t_grid) * (head(S_grid, -1) + tail(S_grid, -1)) / 2)
  
  return(rmst)
}


############################################################
# 3. RMST summary without bootstrap
############################################################

rmst_summary_flexsurvcure <- function(fit, tau,
                                      z_values = c(0, 1),
                                      zvar = "z",
                                      z_levels = c(0, 1),
                                      n_grid = 5000,
                                      labels = c("z = 0", "z = 1")) {
  
  rmst0 <- rmst_flexsurvcure(
    fit = fit,
    tau = tau,
    z = z_values[1],
    zvar = zvar,
    z_levels = z_levels,
    n_grid = n_grid
  )
  
  rmst1 <- rmst_flexsurvcure(
    fit = fit,
    tau = tau,
    z = z_values[2],
    zvar = zvar,
    z_levels = z_levels,
    n_grid = n_grid
  )
  
  diff_est  <- rmst1 - rmst0
  ratio_est <- rmst1 / rmst0
  
  out <- c(
    rmst0 = rmst0,
    rmst1 = rmst1,
    diff = diff_est,
    ratio = ratio_est,
    log_ratio = log(ratio_est)
  )
  
  return(out)
}


############################################################
# 4. Bootstrap RMST summary
############################################################

rmst_summary_flexsurvcure_boot_parallel <- function(data,
                                                    formula,
                                                    tau,
                                                    zvar = "z",
                                                    z_values = c(0, 1),
                                                    z_levels = c(0, 1),
                                                    link = "logistic",
                                                    dist = "exp",
                                                    mixture = TRUE,
                                                    B = 1000,
                                                    conf_level = 0.95,
                                                    n_grid = 5000,
                                                    n_cores = max(1, parallel::detectCores() - 1),
                                                    seed = NULL,
                                                    labels = c("z = 0", "z = 1"),
                                                    fit_args = list(),
                                                    verbose = TRUE) {
  
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required.")
  }
  
  if (!requireNamespace("flexsurvcure", quietly = TRUE)) {
    stop("Package 'flexsurvcure' is required.")
  }
  
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.")
  }
  
  alpha <- 1 - conf_level
  n <- nrow(data)
  
  # Keep factor levels fixed
  data[[zvar]] <- factor(data[[zvar]], levels = z_levels)
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  ##########################################################
  # Fit original model
  ##########################################################
  
  fit0 <- do.call(
    flexsurvcure::flexsurvcure,
    c(
      list(
        formula = formula,
        data = data,
        link = link,
        dist = dist,
        mixture = mixture
      ),
      fit_args
    )
  )
  
  point_est <- rmst_summary_flexsurvcure(
    fit = fit0,
    tau = tau,
    z_values = z_values,
    zvar = zvar,
    z_levels = z_levels,
    n_grid = n_grid
  )
  
  ##########################################################
  # Pre-generate bootstrap samples for reproducibility
  ##########################################################
  
  boot_indices <- lapply(seq_len(B), function(b) {
    sample(seq_len(n), size = n, replace = TRUE)
  })
  
  ##########################################################
  # Function for one bootstrap replicate
  ##########################################################
  
  boot_one <- function(idx) {
    
    out <- tryCatch({
      
      data_b <- data[idx, , drop = FALSE]
      data_b[[zvar]] <- factor(data_b[[zvar]], levels = z_levels)
      
      # Skip if bootstrap sample has only one group
      tab_z <- table(data_b[[zvar]])
      
      if (any(tab_z[z_levels] == 0)) {
        stop("Bootstrap sample does not contain both z groups.")
      }
      
      fit_b <- do.call(
        flexsurvcure::flexsurvcure,
        c(
          list(
            formula = formula,
            data = data_b,
            link = link,
            dist = dist,
            mixture = mixture
          ),
          fit_args
        )
      )
      
      rmst_summary_flexsurvcure(
        fit = fit_b,
        tau = tau,
        z_values = z_values,
        zvar = zvar,
        z_levels = z_levels,
        n_grid = n_grid
      )
      
    }, error = function(e) {
      c(
        rmst0 = NA_real_,
        rmst1 = NA_real_,
        diff = NA_real_,
        ratio = NA_real_,
        log_ratio = NA_real_
      )
    })
    
    out
  }
  
  ##########################################################
  # Run bootstrap in parallel
  ##########################################################
  
  if (verbose) {
    message("Running bootstrap with ", B, " replicates using ", n_cores, " cores.")
  }
  
  cl <- parallel::makeCluster(n_cores)
  
  on.exit({
    try(parallel::stopCluster(cl), silent = TRUE)
  }, add = TRUE)
  
  parallel::clusterEvalQ(cl, {
    library(survival)
    library(flexsurvcure)
    NULL
  })
  
  parallel::clusterExport(
    cl,
    varlist = c(
      "data",
      "formula",
      "tau",
      "zvar",
      "z_values",
      "z_levels",
      "link",
      "dist",
      "mixture",
      "fit_args",
      "n_grid",
      "surv_flexsurvcure",
      "rmst_flexsurvcure",
      "rmst_summary_flexsurvcure",
      "boot_one"
    ),
    envir = environment()
  )
  
  boot_list <- parallel::parLapplyLB(
    cl = cl,
    X = boot_indices,
    fun = boot_one
  )
  
  boot_mat <- do.call(rbind, boot_list)
  boot_mat <- as.data.frame(boot_mat)
  
  ##########################################################
  # Remove failed replicates
  ##########################################################
  
  valid <- complete.cases(boot_mat)
  boot_valid <- boot_mat[valid, , drop = FALSE]
  
  n_success <- nrow(boot_valid)
  n_failed <- B - n_success
  
  if (verbose) {
    message("Successful bootstrap replicates: ", n_success, " / ", B)
    message("Failed bootstrap replicates: ", n_failed, " / ", B)
  }
  
  if (n_success < B * 0.70) {
    warning("More than 30% of bootstrap replicates failed. Check model convergence.")
  }
  
  ##########################################################
  # Bootstrap SEs
  ##########################################################
  
  se_rmst0 <- sd(boot_valid$rmst0, na.rm = TRUE)
  se_rmst1 <- sd(boot_valid$rmst1, na.rm = TRUE)
  se_diff  <- sd(boot_valid$diff, na.rm = TRUE)
  
  # Ratio inference on log scale
  se_log_ratio <- sd(boot_valid$log_ratio, na.rm = TRUE)
  se_ratio <- as.numeric(point_est["ratio"]) * se_log_ratio
  
  ##########################################################
  # Percentile bootstrap CIs
  ##########################################################
  
  ci_rmst0 <- quantile(
    boot_valid$rmst0,
    probs = c(alpha / 2, 1 - alpha / 2),
    na.rm = TRUE
  )
  
  ci_rmst1 <- quantile(
    boot_valid$rmst1,
    probs = c(alpha / 2, 1 - alpha / 2),
    na.rm = TRUE
  )
  
  ci_diff <- quantile(
    boot_valid$diff,
    probs = c(alpha / 2, 1 - alpha / 2),
    na.rm = TRUE
  )
  
  # CI for ratio using log scale, then back-transform
  ci_log_ratio <- quantile(
    boot_valid$log_ratio,
    probs = c(alpha / 2, 1 - alpha / 2),
    na.rm = TRUE
  )
  
  ci_ratio <- exp(ci_log_ratio)
  
  ##########################################################
  # Wald-type p-values using bootstrap SEs
  ##########################################################
  
  z_diff <- as.numeric(point_est["diff"]) / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))
  
  z_ratio <- as.numeric(point_est["log_ratio"]) / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  
  ##########################################################
  # Final summary table
  ##########################################################
  
  summary_table <- data.frame(
    Measure = c(labels[1], labels[2], "Difference", "Ratio"),
    Estimate = c(
      point_est["rmst0"],
      point_est["rmst1"],
      point_est["diff"],
      point_est["ratio"]
    ),
    SE = c(
      se_rmst0,
      se_rmst1,
      se_diff,
      se_ratio
    ),
    Lower95 = c(
      ci_rmst0[1],
      ci_rmst1[1],
      ci_diff[1],
      ci_ratio[1]
    ),
    Upper95 = c(
      ci_rmst0[2],
      ci_rmst1[2],
      ci_diff[2],
      ci_ratio[2]
    ),
    p_value = c(
      NA,
      NA,
      p_diff,
      p_ratio
    ),
    row.names = NULL
  )
  
  ##########################################################
  # Return object
  ##########################################################
  
  out <- list(
    summary = summary_table,
    boot_estimates = boot_valid,
    n_boot = B,
    n_success = n_success,
    n_failed = n_failed,
    fit_original = fit0,
    point_estimates = point_est
  )
  
  return(out)
}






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

fit_rp <- function(t, delta, z, k = 2,scale ) {
  # k: number of internal knots (k=1 -> Weibull, k=2 -> 4 params)
  df  <- data.frame(time = t, status = delta, z = z)
  fit <- tryCatch(
    flexsurv::flexsurvspline(
      Surv(time, status) ~ z,
      data  = df,
      k     = k,
      scale = scale  # log-cumulative-hazard scale
    ),
    error = function(e) NULL
  )
  fit
}

rmst_summary_rp <- function(tau, fit) {
  # Uses flexsurv::summary.flexsurvreg with type = "rmst"
  # which returns the RMST at time tau for covariate values
  # specified via newdata, with delta-method CIs.
  
  if (is.null(fit)) return(NULL)
  
  extract_rmst_rp <- function(fit, z_val, tau) {
    nd  <- data.frame(z = z_val)
    out <- tryCatch(
      summary(fit, newdata = nd, type = "rmst",
              t = tau, ci = TRUE),
      error = function(e) NULL
    )
    if (is.null(out)) return(NULL)
    # summary returns a list with one element per newdata row
    row <- out[[1]]
    c(Estimate = row$est,
      SE       = NA_real_,           # flexsurv gives CI directly
      Lower95  = row$lcl,
      Upper95  = row$ucl)
  }
  
  r0 <- extract_rmst_rp(fit, z_val = 0, tau = tau)
  r1 <- extract_rmst_rp(fit, z_val = 1, tau = tau)
  
  if (is.null(r0) || is.null(r1)) return(NULL)
  
  rmst0 <- r0["Estimate"]
  rmst1 <- r1["Estimate"]
  
  # For difference and ratio, delta-method via numDeriv on the
  # full model parameter vector.
  #
  # We recompute RMST by integrating the predicted survival function
  # to propagate uncertainty for contrasts.
  
  rmst_theta_rp <- function(theta_vec, z_val) {
    # Temporarily substitute the parameter vector into the fit
    fit_tmp       <- fit
    fit_tmp$res   <- matrix(theta_vec,
                            nrow = length(theta_vec), ncol = 1,
                            dimnames = list(
                              names(fit$res[, "est"]), "est"))
    nd <- data.frame(z = z_val)
    out <- tryCatch(
      summary(fit_tmp, newdata = nd, type = "rmst",
              t = tau, ci = FALSE),
      error = function(e) NULL
    )
    if (is.null(out)) return(NA_real_)
    out[[1]]$est
  }
  
  theta_hat <- fit$res[, "est"]
  
  grad0_rp <- tryCatch(
    numDeriv::grad(function(th) rmst_theta_rp(th, z_val = 0),
                   theta_hat),
    error = function(e) rep(NA_real_, length(theta_hat))
  )
  grad1_rp <- tryCatch(
    numDeriv::grad(function(th) rmst_theta_rp(th, z_val = 1),
                   theta_hat),
    error = function(e) rep(NA_real_, length(theta_hat))
  )
  
  vcov_rp <- tryCatch(vcov(fit),
                      error = function(e) NULL)
  
  if (is.null(vcov_rp) || any(is.na(grad0_rp)) ||
      any(is.na(grad1_rp))) {
    # Fall back: return point estimates only, NA for SEs/CIs
    return(list(
      group0     = c(Estimate = rmst0, SE = NA_real_,
                     Lower95  = r0["Lower95"],
                     Upper95  = r0["Upper95"]),
      group1     = c(Estimate = rmst1, SE = NA_real_,
                     Lower95  = r1["Lower95"],
                     Upper95  = r1["Upper95"]),
      difference = c(Estimate = rmst1 - rmst0, SE = NA_real_,
                     Lower95  = NA_real_, Upper95 = NA_real_),
      ratio      = c(Estimate = rmst1 / rmst0, SE = NA_real_,
                     Lower95  = NA_real_, Upper95 = NA_real_)
    ))
  }
  
  var_diff     <- as.numeric(
    t(grad1_rp - grad0_rp) %*% vcov_rp %*% (grad1_rp - grad0_rp))
  se_diff      <- sqrt(pmax(var_diff, 0))
  diff_est     <- rmst1 - rmst0
  
  ratio_est      <- rmst1 / rmst0
  log_ratio_est  <- log(ratio_est)
  grad_log_ratio_rp <- grad1_rp / rmst1 - grad0_rp / rmst0
  var_log_ratio  <- as.numeric(
    t(grad_log_ratio_rp) %*% vcov_rp %*% grad_log_ratio_rp)
  se_log_ratio   <- sqrt(pmax(var_log_ratio, 0))
  
  list(
    group0     = c(Estimate = rmst0, SE = NA_real_,
                   Lower95  = r0["Lower95"],
                   Upper95  = r0["Upper95"]),
    group1     = c(Estimate = rmst1, SE = NA_real_,
                   Lower95  = r1["Lower95"],
                   Upper95  = r1["Upper95"]),
    difference = c(Estimate = diff_est, SE = se_diff,
                   Lower95  = diff_est - 1.96 * se_diff,
                   Upper95  = diff_est + 1.96 * se_diff),
    ratio      = c(Estimate = ratio_est,
                   SE       = ratio_est * se_log_ratio,
                   Lower95  = exp(log_ratio_est - 1.96 * se_log_ratio),
                   Upper95  = exp(log_ratio_est + 1.96 * se_log_ratio))
  )
}







rmst_summary_survreg <- function(fit, tau, z_coef = "z", alpha = 0.05) {
  
  if (!requireNamespace("numDeriv", quietly = TRUE)) {
    stop("Please install the 'numDeriv' package.")
  }
  
  coefs <- coef(fit)
  vc <- vcov(fit)
  dist_name <- fit$dist
  
  if (!"(Intercept)" %in% names(coefs)) {
    stop("The model must include an intercept.")
  }
  
  if (!z_coef %in% names(coefs)) {
    stop("Could not find the coefficient for z. Check z_coef.")
  }
  
  mu0 <- unname(coefs["(Intercept)"])
  beta_z <- unname(coefs[z_coef])
  
  has_log_scale <- "Log(scale)" %in% rownames(vc)
  
  if (has_log_scale) {
    sigma <- unname(fit$scale)
    
    theta <- c(
      mu0 = mu0,
      beta_z = beta_z,
      log_sigma = log(sigma)
    )
    
    vc_theta <- vc[c("(Intercept)", z_coef, "Log(scale)"),
                   c("(Intercept)", z_coef, "Log(scale)")]
    
    rownames(vc_theta) <- colnames(vc_theta) <- names(theta)
    
  } else {
    theta <- c(
      mu0 = mu0,
      beta_z = beta_z
    )
    
    vc_theta <- vc[c("(Intercept)", z_coef),
                   c("(Intercept)", z_coef)]
    
    rownames(vc_theta) <- colnames(vc_theta) <- names(theta)
  }
  
  surv_fun <- function(t, mu, sigma, dist_name) {
    
    out <- rep(NA_real_, length(t))
    out[t <= 0] <- 1
    
    idx <- t > 0 & is.finite(t)
    
    if (!any(idx)) return(out)
    
    logt <- log(t[idx])
    
    if (dist_name == "exponential") {
      
      eta <- logt - mu
      H <- ifelse(eta > log(.Machine$double.xmax), Inf, exp(eta))
      out[idx] <- exp(-H)
      
    } else if (dist_name == "weibull") {
      
      eta <- (logt - mu) / sigma
      H <- ifelse(eta > log(.Machine$double.xmax), Inf, exp(eta))
      out[idx] <- exp(-H)
      
    } else if (dist_name == "lognormal") {
      
      eta <- (logt - mu) / sigma
      out[idx] <- pnorm(eta, lower.tail = FALSE)
      
    } else if (dist_name == "loglogistic") {
      
      eta <- (logt - mu) / sigma
      out[idx] <- plogis(eta, lower.tail = FALSE)
      
    } else {
      
      stop("Distribution not supported.")
    }
    
    out[!is.finite(out)] <- NA_real_
    out
  }
  
  rmst_theta <- function(theta, z_value) {
    
    mu <- theta["mu0"] + z_value * theta["beta_z"]
    
    if ("log_sigma" %in% names(theta)) {
      sigma <- exp(theta["log_sigma"])
    } else {
      sigma <- 1
    }
    
    val <- tryCatch(
      integrate(
        f = function(tt) {
          s <- surv_fun(
            t = tt,
            mu = mu,
            sigma = sigma,
            dist_name = dist_name
          )
          s[!is.finite(s)] <- 0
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
  
  rmst0 <- rmst_theta(theta, z_value = 0)
  rmst1 <- rmst_theta(theta, z_value = 1)
  
  if (!is.finite(rmst0) || !is.finite(rmst1)) {
    stop("Non-finite RMST estimate. Check model fit and tau.")
  }
  
  grad0 <- numDeriv::grad(
    func = function(th) rmst_theta(th, z_value = 0),
    x = theta
  )
  
  grad1 <- numDeriv::grad(
    func = function(th) rmst_theta(th, z_value = 1),
    x = theta
  )
  
  var0 <- as.numeric(t(grad0) %*% vc_theta %*% grad0)
  var1 <- as.numeric(t(grad1) %*% vc_theta %*% grad1)
  
  se0 <- sqrt(pmax(var0, 0))
  se1 <- sqrt(pmax(var1, 0))
  
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0
  var_diff <- as.numeric(t(grad_diff) %*% vc_theta %*% grad_diff)
  se_diff <- sqrt(pmax(var_diff, 0))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  var_log_ratio <- as.numeric(
    t(grad_log_ratio) %*% vc_theta %*% grad_log_ratio
  )
  se_log_ratio <- sqrt(pmax(var_log_ratio, 0))
  
  zcrit <- qnorm(1 - alpha / 2)
  
  out <- data.frame(
    Measure = c(
      "RMST group 0",
      "RMST group 1",
      "RMST difference",
      "RMST ratio"
    ),
    Estimate = c(
      rmst0,
      rmst1,
      diff_est,
      ratio_est
    ),
    SE = c(
      se0,
      se1,
      se_diff,
      ratio_est * se_log_ratio
    ),
    Lower95 = c(
      rmst0 - zcrit * se0,
      rmst1 - zcrit * se1,
      diff_est - zcrit * se_diff,
      exp(log_ratio_est - zcrit * se_log_ratio)
    ),
    Upper95 = c(
      rmst0 + zcrit * se0,
      rmst1 + zcrit * se1,
      diff_est + zcrit * se_diff,
      exp(log_ratio_est + zcrit * se_log_ratio)
    )
  )
  
  out
}







############################################################
# Gompertz-based RMST pseudo-values in parallel
############################################################

rmst_gomp_marginal_from_fit <- function(fit, z, tau) {
  
  est <- fit$coefficients
  
  rmst0 <- rmst_gomp(tau = tau, z = 0, est = est)
  rmst1 <- rmst_gomp(tau = tau, z = 1, est = est)
  
  p1 <- mean(z == 1)
  rmst_marginal <- (1 - p1) * rmst0 + p1 * rmst1
  
  c(
    rmst_marginal = rmst_marginal,
    rmst0 = rmst0,
    rmst1 = rmst1
  )
}


pseudo_rmst_gompertz_parallel <- function(t,
                                          delta,
                                          z,
                                          x3 = NULL,
                                          tau = 20,
                                          init = c(alpha0 = 0.01,
                                                   alpha1 = 0.00,
                                                   beta0  = -2.00,
                                                   beta1  = 0.00),
                                          method = "BFGS",
                                          maxit = 5000,
                                          reltol = 1e-10,
                                          n_cores = max(1, parallel::detectCores() - 1),
                                          use_full_fit_as_init = TRUE,
                                          verbose = TRUE) {
  
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required.")
  }
  
  dat <- data.frame(
    id = seq_along(t),
    t = t,
    delta = delta,
    z = z
  )
  
  if (!is.null(x3)) {
    dat$x3 <- x3
  }
  
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  dat$z <- if (is.factor(dat$z)) {
    as.numeric(as.character(dat$z))
  } else {
    as.numeric(dat$z)
  }
  
  dat$delta <- as.numeric(dat$delta)
  
  if (!all(dat$z %in% c(0, 1))) {
    stop("The variable z must be coded as 0/1.")
  }
  
  n <- nrow(dat)
  n_cores <- min(n_cores, n)
  
  if (verbose) {
    message("Fitting full Gompertz model...")
  }
  
  fit_full <- fit_gompertz_regression(
    t = dat$t,
    delta = dat$delta,
    z = dat$z,
    init = init,
    method = method,
    maxit = maxit,
    reltol = reltol
  )
  
  rmst_full <- rmst_gomp_marginal_from_fit(
    fit = fit_full,
    z = dat$z,
    tau = tau
  )
  
  init_loo <- if (use_full_fit_as_init) {
    fit_full$coefficients
  } else {
    init
  }
  
  loo_one <- function(i) {
    
    idx <- seq_len(n) != i
    
    t_i <- dat$t[idx]
    delta_i <- dat$delta[idx]
    z_i <- dat$z[idx]
    
    if (length(unique(z_i)) < 2) {
      return(c(
        rmst_loo = NA_real_,
        convergence = NA_real_
      ))
    }
    
    out <- tryCatch({
      
      fit_i <- fit_gompertz_regression(
        t = t_i,
        delta = delta_i,
        z = z_i,
        init = init_loo,
        method = method,
        maxit = maxit,
        reltol = reltol
      )
      
      rmst_i <- rmst_gomp_marginal_from_fit(
        fit = fit_i,
        z = z_i,
        tau = tau
      )
      
      conv_i <- fit_i$fit_stats$convergence[1]
      
      c(
        rmst_loo = as.numeric(rmst_i["rmst_marginal"]),
        convergence = as.numeric(conv_i)
      )
      
    }, error = function(e) {
      
      c(
        rmst_loo = NA_real_,
        convergence = NA_real_
      )
    })
    
    out
  }
  
  if (verbose) {
    message("Running leave-one-out fits using ", n_cores, " cores...")
  }
  
  if (n_cores == 1) {
    
    loo_list <- lapply(seq_len(n), loo_one)
    
  } else {
    
    cl <- parallel::makeCluster(n_cores)
    
    on.exit({
      try(parallel::stopCluster(cl), silent = TRUE)
    }, add = TRUE)
    
    parallel::clusterExport(
      cl,
      varlist = c(
        "dat",
        "n",
        "tau",
        "init_loo",
        "method",
        "maxit",
        "reltol",
        "fit_gompertz_regression",
        "surv_gomp",
        "rmst_gomp",
        "rmst_gomp_marginal_from_fit",
        "loo_one"
      ),
      envir = environment()
    )
    
    loo_list <- parallel::parLapplyLB(
      cl = cl,
      X = seq_len(n),
      fun = loo_one
    )
  }
  
  loo_mat <- do.call(rbind, loo_list)
  loo_mat <- as.data.frame(loo_mat)
  
  dat$rmst_loo <- loo_mat$rmst_loo
  dat$convergence_loo <- loo_mat$convergence
  
  dat$pv_rmst <- n * as.numeric(rmst_full["rmst_marginal"]) -
    (n - 1) * dat$rmst_loo
  
  n_failed <- sum(!is.finite(dat$pv_rmst))
  
  if (verbose) {
    message("Failed leave-one-out fits: ", n_failed, " / ", n)
  }
  
  if (n_failed > 0.30 * n) {
    warning("More than 30% of leave-one-out fits failed. Check convergence.")
  }
  
  out <- list(
    data = dat,
    pseudo_values = dat$pv_rmst,
    rmst_full = rmst_full,
    fit_full = fit_full,
    n = n,
    n_failed = n_failed
  )
  
  return(out)
}


############################################################
# Regression using Gompertz-based RMST pseudo-values
############################################################

fit_gomp_pv_regression <- function(pv_obj,
                                   formula = pv_rmst ~ z + x3) {
  
  if (!requireNamespace("geepack", quietly = TRUE)) {
    stop("Package 'geepack' is required.")
  }
  
  dat <- pv_obj$data
  
  vars <- unique(c(all.vars(formula), "id"))
  dat <- dat[complete.cases(dat[, vars, drop = FALSE]), , drop = FALSE]
  
  fit <- geepack::geeglm(
    formula = formula,
    id = dat$id,
    data = dat,
    family = gaussian(link = "identity"),
    corstr = "independence"
  )
  
  list(
    model = fit,
    data = dat
  )
}


############################################################
# Adjusted RMST summary from pseudo-value regression
############################################################

summary_gomp_pv_adjusted <- function(fit_pv_obj,
                                     zvar = "z",
                                     conf_level = 0.95) {
  
  fit <- fit_pv_obj$model
  dat <- fit_pv_obj$data
  
  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  
  beta_hat <- coef(fit)
  V <- vcov(fit)
  
  dat0 <- dat
  dat1 <- dat
  
  dat0[[zvar]] <- 0
  dat1[[zvar]] <- 1
  
  Terms <- delete.response(terms(formula(fit)))
  
  X0 <- model.matrix(Terms, data = dat0)
  X1 <- model.matrix(Terms, data = dat1)
  
  X0 <- X0[, names(beta_hat), drop = FALSE]
  X1 <- X1[, names(beta_hat), drop = FALSE]
  V <- V[names(beta_hat), names(beta_hat), drop = FALSE]
  
  L0 <- colMeans(X0)
  L1 <- colMeans(X1)
  
  rmst0 <- as.numeric(L0 %*% beta_hat)
  rmst1 <- as.numeric(L1 %*% beta_hat)
  
  se0 <- sqrt(as.numeric(t(L0) %*% V %*% L0))
  se1 <- sqrt(as.numeric(t(L1) %*% V %*% L1))
  
  Ldiff <- L1 - L0
  diff_est <- rmst1 - rmst0
  se_diff <- sqrt(as.numeric(t(Ldiff) %*% V %*% Ldiff))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  
  grad_log_ratio <- L1 / rmst1 - L0 / rmst0
  se_log_ratio <- sqrt(as.numeric(t(grad_log_ratio) %*% V %*% grad_log_ratio))
  
  out <- data.frame(
    Measure = c(
      "Adjusted RMST, z = 0",
      "Adjusted RMST, z = 1",
      "Adjusted RMST difference",
      "Adjusted RMST ratio"
    ),
    Estimate = c(
      rmst0,
      rmst1,
      diff_est,
      ratio_est
    ),
    SE = c(
      se0,
      se1,
      se_diff,
      ratio_est * se_log_ratio
    ),
    Lower95 = c(
      rmst0 - zcrit * se0,
      rmst1 - zcrit * se1,
      diff_est - zcrit * se_diff,
      exp(log_ratio_est - zcrit * se_log_ratio)
    ),
    Upper95 = c(
      rmst0 + zcrit * se0,
      rmst1 + zcrit * se1,
      diff_est + zcrit * se_diff,
      exp(log_ratio_est + zcrit * se_log_ratio)
    ),
    p_value = c(
      NA,
      NA,
      2 * pnorm(-abs(diff_est / se_diff)),
      2 * pnorm(-abs(log_ratio_est / se_log_ratio))
    ),
    row.names = NULL
  )
  
  return(out)
}



fit_gomp_pv_regression <- function(pv_obj,
                                   formula = pv_rmst ~ z + x3) {
  
  if (!requireNamespace("geepack", quietly = TRUE)) {
    stop("Package 'geepack' is required.")
  }
  
  dat <- pv_obj$data
  
  vars <- unique(c(all.vars(formula), "id"))
  dat <- dat[complete.cases(dat[, vars, drop = FALSE]), , drop = FALSE]
  
  fit <- geepack::geeglm(
    formula = formula,
    id = id,
    data = dat,
    family = gaussian(link = "identity"),
    corstr = "independence"
  )
  
  list(
    model = fit,
    data = dat
  )
}
