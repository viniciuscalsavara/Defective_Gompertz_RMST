#########################################################################
# Power study for an RCT using RMST under defective Gompertz regression
#
# Updated version for fixed model coefficients and a grid of tau values:
#
# 1) The data-generating model is still the defective Gompertz regression:
#
#      h(t | z) = exp(beta0 + beta1*z) * exp{(alpha0 + alpha1*z)*t}
#
#      S(t | z) = exp[-{exp(beta0 + beta1*z)/(alpha0 + alpha1*z)}
#                    * {exp((alpha0 + alpha1*z)*t) - 1}]
#
# 2) Instead of calibrating beta0 and beta1 from target RMST values,
#    the user directly provides alpha0, alpha1, beta0, and beta1.
#
# 3) The study can be run over a grid of tau values, e.g.,
#      tau_grid = c(5, 10, 15, 20)
#
# 4) For each tau, the script computes the true RMST values, RMST
#    difference, RMST ratio, cure probabilities, empirical rejection
#    rates, and Monte Carlo summaries.
#########################################################################

rm(list = ls())

set.seed(10101)
start.time <- Sys.time()

suppressPackageStartupMessages({
  library(numDeriv)
  library(parallel)
  library(survival)
  library(survRM2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(knitr)
})

# ----------------------------------------------------------------------
# 1. Basic defective Gompertz functions
# ----------------------------------------------------------------------

surv_gomp <- function(t, z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  if (abs(a) < eps) {
    return(exp(-b * t))
  } else {
    return(exp(-(b / a) * (exp(a * t) - 1)))
  }
}

haz_gomp <- function(t, z, alpha0, alpha1, beta0, beta1) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  b * exp(a * t)
}

cure_prob_gomp <- function(z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  if (a < -eps) {
    return(exp(b / a))
  } else {
    return(0)
  }
}

rmst_gomp_true <- function(tau, z, alpha0, alpha1, beta0, beta1) {
  integrate(
    f = function(tt) {
      sapply(tt, function(u) {
        surv_gomp(
          t = u,
          z = z,
          alpha0 = alpha0,
          alpha1 = alpha1,
          beta0 = beta0,
          beta1 = beta1
        )
      })
    },
    lower = 0,
    upper = tau
  )$value
}

# ----------------------------------------------------------------------
# 2. Random generation from defective Gompertz
# ----------------------------------------------------------------------

rgomp_defective <- function(n, z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  p_inf <- cure_prob_gomp(
    z = z,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1,
    eps = eps
  )
  
  u <- runif(n)
  t <- rep(Inf, n)
  
  susceptible <- (u < (1 - p_inf))
  
  if (any(susceptible)) {
    us <- u[susceptible]
    
    if (abs(a) < eps) {
      # Exponential limiting case when a is close to zero
      t[susceptible] <- -log(1 - us) / b
    } else {
      t[susceptible] <- (1 / a) * log(1 - (a / b) * log(1 - us))
    }
  }
  
  t
}

# ----------------------------------------------------------------------
# 3. Data generation with censoring
# ----------------------------------------------------------------------

generate_dataset <- function(n0, n1,
                             alpha0, alpha1, beta0, beta1,
                             censoring = c("administrative", "uniform"),
                             c_max = NULL,
                             admin_time = NULL) {
  
  censoring <- match.arg(censoring)
  
  z <- c(rep(0, n0), rep(1, n1))
  n <- length(z)
  
  T_true <- numeric(n)
  
  T_true[z == 0] <- rgomp_defective(
    n = n0,
    z = 0,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  T_true[z == 1] <- rgomp_defective(
    n = n1,
    z = 1,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  if (censoring == "administrative") {
    if (is.null(admin_time)) stop("admin_time must be provided for administrative censoring.")
    C <- rep(admin_time, n)
  }
  
  if (censoring == "uniform") {
    if (is.null(c_max)) stop("c_max must be provided for uniform censoring.")
    C <- runif(n, min = 0, max = c_max)
  }
  
  time <- pmin(T_true, C)
  delta <- as.integer(T_true <= C)
  
  data.frame(time = time, delta = delta, z = z)
}

# ----------------------------------------------------------------------
# 4. Maximum likelihood estimation
# ----------------------------------------------------------------------

fit_gompertz_regression <- function(t, delta, z,
                                    init = c(alpha0 = -0.10, alpha1 = -0.05,
                                             beta0 = -2.00, beta1 = 0.00),
                                    method = "BFGS",
                                    maxit = 5000,
                                    reltol = 1e-10,
                                    eps = 1e-10) {
  
  loglik_gomp_ind <- function(t, delta, z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
    a <- alpha0 + alpha1 * z
    b <- exp(beta0 + beta1 * z)
    
    ifelse(
      abs(a) < eps,
      delta * log(b) - b * t,
      delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
    )
  }
  
  negloglik_gomp <- function(par, t, delta, z, eps = 1e-10) {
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
    -sum(ll)
  }
  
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
  
  est <- fit$par
  
  vcov_mat <- tryCatch(
    solve(fit$hessian),
    error = function(e) matrix(NA_real_, 4, 4)
  )
  
  rownames(vcov_mat) <- names(est)
  colnames(vcov_mat) <- names(est)
  
  se <- rep(NA_real_, length(est))
  if (!any(is.na(vcov_mat)) && all(diag(vcov_mat) >= 0)) {
    se <- sqrt(diag(vcov_mat))
  }
  names(se) <- names(est)
  
  list(
    coefficients = est,
    vcov = vcov_mat,
    se = se,
    convergence = fit$convergence,
    value = fit$value
  )
}

# ----------------------------------------------------------------------
# 5. Parametric RMST summary with delta method
# ----------------------------------------------------------------------

rmst_summary_gomp <- function(tau, est, vcov_mat) {
  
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
  
  se0 <- sqrt(pmax(var0, 0))
  se1 <- sqrt(pmax(var1, 0))
  
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0
  var_diff <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff <- sqrt(pmax(var_diff, 0))
  z_diff <- diff_est / se_diff
  p_diff <- 2 * (1 - pnorm(abs(z_diff)))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio)
  se_log_ratio <- sqrt(pmax(var_log_ratio, 0))
  se_ratio <- ratio_est * se_log_ratio
  z_ratio <- log_ratio_est / se_log_ratio
  p_ratio <- 2 * (1 - pnorm(abs(z_ratio)))
  
  list(
    rmst0 = c(Estimate = rmst0, SE = se0),
    rmst1 = c(Estimate = rmst1, SE = se1),
    difference = c(Estimate = diff_est, SE = se_diff, p_value = p_diff),
    ratio = c(Estimate = ratio_est, SE = se_ratio, SE_log = se_log_ratio, p_value = p_ratio)
  )
}

# ----------------------------------------------------------------------
# 6. Kaplan-Meier RMST summary using survRM2::rmst2()
# ----------------------------------------------------------------------

rmst_summary_km <- function(time, delta, z, tau, debug = FALSE) {
  
  if (length(time) != length(delta) || length(time) != length(z)) {
    return(list(diff_est = NA_real_, diff_p = NA_real_,
                ratio_est = NA_real_, ratio_p = NA_real_))
  }
  
  if (length(unique(z)) != 2) {
    return(list(diff_est = NA_real_, diff_p = NA_real_,
                ratio_est = NA_real_, ratio_p = NA_real_))
  }
  
  if (sum(delta[z == 0], na.rm = TRUE) < 1 || sum(delta[z == 1], na.rm = TRUE) < 1) {
    return(list(diff_est = NA_real_, diff_p = NA_real_,
                ratio_est = NA_real_, ratio_p = NA_real_))
  }
  
  fit <- tryCatch(
    survRM2::rmst2(time = time, status = delta, arm = z, tau = tau),
    error = function(e) {
      if (debug) message("rmst2() failed: ", e$message)
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(list(diff_est = NA_real_, diff_p = NA_real_,
                ratio_est = NA_real_, ratio_p = NA_real_))
  }
  
  tab <- NULL
  if (!is.null(fit$unadjusted.result)) {
    tab <- fit$unadjusted.result
  } else if (!is.null(fit$adjusted.result)) {
    tab <- fit$adjusted.result
  }
  
  if (is.null(tab)) {
    if (debug) message("No unadjusted.result or adjusted.result found.")
    return(list(diff_est = NA_real_, diff_p = NA_real_,
                ratio_est = NA_real_, ratio_p = NA_real_))
  }
  
  tab_df <- as.data.frame(tab, stringsAsFactors = FALSE)
  rn <- rownames(tab_df)
  cn <- colnames(tab_df)
  
  if (debug) {
    message("Row names:")
    print(rn)
    message("Column names:")
    print(cn)
    message("Table:")
    print(tab_df)
  }
  
  diff_est  <- NA_real_
  diff_p    <- NA_real_
  ratio_est <- NA_real_
  ratio_p   <- NA_real_
  
  # Main extraction by row/column names
  if (!is.null(rn) && !is.null(cn)) {
    
    row_diff <- grep("Difference", rn, ignore.case = TRUE)
    row_ratio <- grep("Ratio", rn, ignore.case = TRUE)
    
    if (length(row_diff) == 0) {
      row_diff <- grep("RMST.*arm=1.*arm=0", rn, ignore.case = TRUE)
    }
    if (length(row_ratio) == 0) {
      row_ratio <- grep("RMST.*/.*arm=0", rn, ignore.case = TRUE)
    }
    
    col_est <- grep("^Est\\.?$|Estimate", cn, ignore.case = TRUE)
    col_p   <- grep("^p$|p-value|pvalue", cn, ignore.case = TRUE)
    
    if (length(row_diff) > 0 && length(col_est) > 0) {
      diff_est <- suppressWarnings(as.numeric(tab_df[row_diff[1], col_est[1], drop = TRUE]))
    }
    if (length(row_diff) > 0 && length(col_p) > 0) {
      diff_p <- suppressWarnings(as.numeric(tab_df[row_diff[1], col_p[1], drop = TRUE]))
    }
    if (length(row_ratio) > 0 && length(col_est) > 0) {
      ratio_est <- suppressWarnings(as.numeric(tab_df[row_ratio[1], col_est[1], drop = TRUE]))
    }
    if (length(row_ratio) > 0 && length(col_p) > 0) {
      ratio_p <- suppressWarnings(as.numeric(tab_df[row_ratio[1], col_p[1], drop = TRUE]))
    }
  }
  
  # Fallback by common table dimensions
  if (anyNA(c(diff_est, diff_p, ratio_est, ratio_p))) {
    
    tab_mat <- as.matrix(tab_df)
    nr <- nrow(tab_mat)
    nc <- ncol(tab_mat)
    vec <- suppressWarnings(as.numeric(tab_mat))
    
    if (debug) {
      message("Fallback by dimensions: nr = ", nr, ", nc = ", nc)
      print(vec)
    }
    
    if (nr == 2 && nc == 4) {
      if (is.na(diff_est))  diff_est  <- vec[1]
      if (is.na(ratio_est)) ratio_est <- vec[2]
      if (is.na(diff_p))    diff_p    <- vec[7]
      if (is.na(ratio_p))   ratio_p   <- vec[8]
    }
    
    if (nr == 2 && nc >= 5) {
      if (is.na(diff_est))  diff_est  <- vec[1]
      if (is.na(ratio_est)) ratio_est <- vec[2]
      if (is.na(diff_p))    diff_p    <- vec[9]
      if (is.na(ratio_p))   ratio_p   <- vec[10]
    }
    
    if (nr == 3 && nc >= 5) {
      if (is.na(diff_est))  diff_est  <- vec[1]
      if (is.na(ratio_est)) ratio_est <- vec[2]
      if (is.na(diff_p))    diff_p    <- vec[10]
      if (is.na(ratio_p))   ratio_p   <- vec[11]
    }
  }
  
  out <- list(
    diff_est = suppressWarnings(as.numeric(diff_est)),
    diff_p = suppressWarnings(as.numeric(diff_p)),
    ratio_est = suppressWarnings(as.numeric(ratio_est)),
    ratio_p = suppressWarnings(as.numeric(ratio_p))
  )
  
  if (!is.na(out$diff_p) && (out$diff_p < 0 || out$diff_p > 1)) out$diff_p <- NA_real_
  if (!is.na(out$ratio_p) && (out$ratio_p < 0 || out$ratio_p > 1)) out$ratio_p <- NA_real_
  
  out
}


# ----------------------------------------------------------------------
# 6b. Helper to check whether the K-M RMST p-values are valid
# ----------------------------------------------------------------------

km_p_values_are_valid <- function(km_rmst,
                                  require_km_p = c("both", "difference", "ratio")) {
  require_km_p <- match.arg(require_km_p)
  
  valid_diff <- !is.na(km_rmst$diff_p) &&
    is.finite(km_rmst$diff_p) &&
    km_rmst$diff_p >= 0 &&
    km_rmst$diff_p <= 1
  
  valid_ratio <- !is.na(km_rmst$ratio_p) &&
    is.finite(km_rmst$ratio_p) &&
    km_rmst$ratio_p >= 0 &&
    km_rmst$ratio_p <= 1
  
  if (require_km_p == "difference") return(valid_diff)
  if (require_km_p == "ratio") return(valid_ratio)
  
  valid_diff && valid_ratio
}

# ----------------------------------------------------------------------
# 7. One simulation replicate
# ----------------------------------------------------------------------

one_simulation_power <- function(rep_id,
                                 n0, n1, tau,
                                 alpha0, alpha1, beta0, beta1,
                                 censoring = c("administrative", "uniform"),
                                 c_max = NULL,
                                 admin_time = NULL,
                                 init = c(alpha0 = -0.10, alpha1 = -0.05,
                                          beta0 = -2.00, beta1 = 0.00),
                                 alpha_sig = 0.05,
                                 seed = NULL,
                                 max_km_attempts = 200,
                                 require_km_p = c("both", "difference", "ratio"),
                                 stop_if_km_p_na = TRUE) {
  
  censoring <- match.arg(censoring)
  require_km_p <- match.arg(require_km_p)
  
  if (max_km_attempts < 1) {
    stop("max_km_attempts must be at least 1.")
  }
  
  km_valid <- FALSE
  attempt <- 0L
  
  # Regenerate the dataset whenever the K-M RMST p-value is NA.
  # This keeps exactly nsim accepted Monte Carlo replicates with valid
  # K-M p-values for the requested estimand(s).
  while (!km_valid && attempt < max_km_attempts) {
    
    attempt <- attempt + 1L
    
    if (!is.null(seed)) {
      set.seed(seed + attempt - 1L)
    }
    
    dat <- generate_dataset(
      n0 = n0,
      n1 = n1,
      alpha0 = alpha0,
      alpha1 = alpha1,
      beta0 = beta0,
      beta1 = beta1,
      censoring = censoring,
      c_max = c_max,
      admin_time = admin_time
    )
    
    km_rmst <- rmst_summary_km(
      time = dat$time,
      delta = dat$delta,
      z = dat$z,
      tau = tau
    )
    
    km_valid <- km_p_values_are_valid(
      km_rmst = km_rmst,
      require_km_p = require_km_p
    )
  }
  
  if (!km_valid && stop_if_km_p_na) {
    stop(
      "K-M RMST p-value remained NA after ",
      max_km_attempts,
      " attempts for replicate ",
      rep_id,
      ". Consider increasing max_km_attempts or checking the censoring/event pattern."
    )
  }
  
  # Fit the parametric model only after accepting the final dataset.
  # This keeps both methods evaluated on the same simulated sample.
  fit <- fit_gompertz_regression(
    t = dat$time,
    delta = dat$delta,
    z = dat$z,
    init = init
  )
  
  if (fit$convergence != 0 || any(is.na(fit$vcov))) {
    p_diff_par <- NA_real_
    p_ratio_par <- NA_real_
    diff_est_par <- NA_real_
    ratio_est_par <- NA_real_
    converged <- 0L
  } else {
    rmst_est <- rmst_summary_gomp(
      tau = tau,
      est = fit$coefficients,
      vcov_mat = fit$vcov
    )
    
    p_diff_par <- unname(rmst_est$difference["p_value"])
    p_ratio_par <- unname(rmst_est$ratio["p_value"])
    diff_est_par <- unname(rmst_est$difference["Estimate"])
    ratio_est_par <- unname(rmst_est$ratio["Estimate"])
    converged <- 1L
  }
  
  p_diff_km <- km_rmst$diff_p
  p_ratio_km <- km_rmst$ratio_p
  diff_est_km <- km_rmst$diff_est
  ratio_est_km <- km_rmst$ratio_est
  
  lr_fit <- tryCatch(
    survival::survdiff(survival::Surv(time, delta) ~ z, data = dat),
    error = function(e) NULL
  )
  
  p_logrank <- if (is.null(lr_fit)) {
    NA_real_
  } else {
    1 - pchisq(lr_fit$chisq, df = 1)
  }
  
  data.frame(
    replicate = rep_id,
    converged = converged,
    
    km_attempts = attempt,
    km_p_valid = as.integer(km_valid),
    
    p_diff_par = p_diff_par,
    p_ratio_par = p_ratio_par,
    p_diff_km = p_diff_km,
    p_ratio_km = p_ratio_km,
    p_logrank = p_logrank,
    
    reject_diff_par = as.integer(!is.na(p_diff_par) && p_diff_par < alpha_sig),
    reject_ratio_par = as.integer(!is.na(p_ratio_par) && p_ratio_par < alpha_sig),
    reject_diff_km = as.integer(!is.na(p_diff_km) && p_diff_km < alpha_sig),
    reject_ratio_km = as.integer(!is.na(p_ratio_km) && p_ratio_km < alpha_sig),
    reject_logrank = as.integer(!is.na(p_logrank) && p_logrank < alpha_sig),
    
    diff_est_par = diff_est_par,
    ratio_est_par = ratio_est_par,
    diff_est_km = diff_est_km,
    ratio_est_km = ratio_est_km,
    
    event_rate = mean(dat$delta)
  )
}


# ----------------------------------------------------------------------
# 8. Parallel runner
# ----------------------------------------------------------------------

run_parallel_replicates <- function(nsim, fun, n_cores) {
  os_type <- .Platform$OS.type
  
  if (os_type == "windows") {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    
    clusterEvalQ(cl, {
      library(numDeriv)
      library(survival)
      library(survRM2)
      NULL
    })
    
    clusterExport(
      cl,
      varlist = c(
        "surv_gomp",
        "haz_gomp",
        "cure_prob_gomp",
        "rmst_gomp_true",
        "rgomp_defective",
        "generate_dataset",
        "fit_gompertz_regression",
        "rmst_summary_gomp",
        "rmst_summary_km",
        "km_p_values_are_valid",
        "one_simulation_power"
      ),
      envir = environment()
    )
    
    res <- parLapply(cl, X = seq_len(nsim), fun = fun)
  } else {
    res <- mclapply(X = seq_len(nsim), FUN = fun, mc.cores = n_cores)
  }
  
  res
}

# ----------------------------------------------------------------------
# 9. Helper summaries
# ----------------------------------------------------------------------

mcse_binomial <- function(p, n) {
  sqrt(p * (1 - p) / n)
}

scenario_truths_fixed <- function(tau, alpha0, alpha1, beta0, beta1) {
  
  true_rmst0 <- rmst_gomp_true(
    tau = tau,
    z = 0,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  true_rmst1 <- rmst_gomp_true(
    tau = tau,
    z = 1,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  true_diff  <- true_rmst1 - true_rmst0
  true_ratio <- true_rmst1 / true_rmst0
  
  cure0 <- cure_prob_gomp(
    z = 0,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  cure1 <- cure_prob_gomp(
    z = 1,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  data.frame(
    tau = tau,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1,
    true_rmst0 = true_rmst0,
    true_rmst1 = true_rmst1,
    true_diff = true_diff,
    true_ratio = true_ratio,
    cure0 = cure0,
    cure1 = cure1,
    stringsAsFactors = FALSE
  )
}

summarize_power_methods <- function(raw_res, alpha_sig = 0.05) {
  valid_n <- nrow(raw_res)
  converged_n <- sum(raw_res$converged == 1, na.rm = TRUE)
  
  out <- bind_rows(
    data.frame(
      Method = "Parametric RMST difference",
      Power = mean(raw_res$reject_diff_par, na.rm = TRUE),
      MCSE = mcse_binomial(mean(raw_res$reject_diff_par, na.rm = TRUE), valid_n),
      MeanPValue = mean(raw_res$p_diff_par, na.rm = TRUE),
      stringsAsFactors = FALSE
    ),
    data.frame(
      Method = "Parametric RMST ratio",
      Power = mean(raw_res$reject_ratio_par, na.rm = TRUE),
      MCSE = mcse_binomial(mean(raw_res$reject_ratio_par, na.rm = TRUE), valid_n),
      MeanPValue = mean(raw_res$p_ratio_par, na.rm = TRUE),
      stringsAsFactors = FALSE
    ),
    data.frame(
      Method = "K-M RMST difference",
      Power = mean(raw_res$reject_diff_km, na.rm = TRUE),
      MCSE = mcse_binomial(mean(raw_res$reject_diff_km, na.rm = TRUE), valid_n),
      MeanPValue = mean(raw_res$p_diff_km, na.rm = TRUE),
      stringsAsFactors = FALSE
    ),
    data.frame(
      Method = "K-M RMST ratio",
      Power = mean(raw_res$reject_ratio_km, na.rm = TRUE),
      MCSE = mcse_binomial(mean(raw_res$reject_ratio_km, na.rm = TRUE), valid_n),
      MeanPValue = mean(raw_res$p_ratio_km, na.rm = TRUE),
      stringsAsFactors = FALSE
    ),
    data.frame(
      Method = "Log-rank",
      Power = mean(raw_res$reject_logrank, na.rm = TRUE),
      MCSE = mcse_binomial(mean(raw_res$reject_logrank, na.rm = TRUE), valid_n),
      MeanPValue = mean(raw_res$p_logrank, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  )
  
  out$Alpha <- alpha_sig
  out$ConvergenceRate <- converged_n / valid_n
  out$MeanEventRate <- mean(raw_res$event_rate, na.rm = TRUE)
  out$NSim <- valid_n
  
  if ("km_attempts" %in% names(raw_res)) {
    out$MeanKMAttempts <- mean(raw_res$km_attempts, na.rm = TRUE)
    out$MaxKMAttempts <- max(raw_res$km_attempts, na.rm = TRUE)
  }
  
  if ("km_p_valid" %in% names(raw_res)) {
    out$KMPValidRate <- mean(raw_res$km_p_valid, na.rm = TRUE)
  }
  
  out
}

make_tau_label <- function(tau) {
  paste0("tau_", gsub("\\.", "p", format(tau, trim = TRUE, scientific = FALSE)))
}

# ----------------------------------------------------------------------
# 10. One full scenario for one tau and one sample size
# ----------------------------------------------------------------------

run_one_power_scenario_fixed <- function(scenario_id,
                                         scenario_name,
                                         tau_id,
                                         nsim,
                                         n0, n1,
                                         tau,
                                         alpha0, alpha1, beta0, beta1,
                                         censoring = c("administrative", "uniform"),
                                         c_max = NULL,
                                         admin_time = NULL,
                                         init = c(alpha0 = -0.10, alpha1 = -0.05,
                                                  beta0 = -2.00, beta1 = 0.00),
                                         alpha_sig = 0.05,
                                         n_cores = max(1, detectCores() - 1),
                                         base_seed = 12345,
                                         output_dir = "power_results_rmst_fixed_tau_grid",
                                         max_km_attempts = 200,
                                         require_km_p = c("both", "difference", "ratio"),
                                         stop_if_km_p_na = TRUE) {
  
  censoring <- match.arg(censoring)
  require_km_p <- match.arg(require_km_p)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  truths <- scenario_truths_fixed(
    tau = tau,
    alpha0 = alpha0,
    alpha1 = alpha1,
    beta0 = beta0,
    beta1 = beta1
  )
  
  tau_label <- make_tau_label(tau)
  
  seeds <- base_seed +
    seq_len(nsim) +
    100000 * scenario_id +
    10000 * tau_id +
    1000 * n0
  
  message(
    "Running ", scenario_name,
    " | tau = ", tau,
    " | n per group = ", n0
  )
  
  res_list <- run_parallel_replicates(
    nsim = nsim,
    n_cores = n_cores,
    fun = function(b) {
      one_simulation_power(
        rep_id = b,
        n0 = n0,
        n1 = n1,
        tau = tau,
        alpha0 = alpha0,
        alpha1 = alpha1,
        beta0 = beta0,
        beta1 = beta1,
        censoring = censoring,
        c_max = c_max,
        admin_time = admin_time,
        init = init,
        alpha_sig = alpha_sig,
        seed = seeds[b],
        max_km_attempts = max_km_attempts,
        require_km_p = require_km_p,
        stop_if_km_p_na = stop_if_km_p_na
      )
    }
  )
  
  raw_res <- bind_rows(res_list)
  power_res <- summarize_power_methods(raw_res = raw_res, alpha_sig = alpha_sig)
  
  # Add scenario information to the summary output
  power_res$scenario_id <- scenario_id
  power_res$scenario_name <- scenario_name
  power_res$tau_id <- tau_id
  power_res$tau <- tau
  power_res$n0 <- n0
  power_res$n1 <- n1
  
  power_res$true_alpha0 <- alpha0
  power_res$true_alpha1 <- alpha1
  power_res$true_beta0  <- beta0
  power_res$true_beta1  <- beta1
  
  power_res$true_rmst0 <- truths$true_rmst0
  power_res$true_rmst1 <- truths$true_rmst1
  power_res$true_diff <- truths$true_diff
  power_res$true_ratio <- truths$true_ratio
  power_res$cure0 <- truths$cure0
  power_res$cure1 <- truths$cure1
  
  # Add scenario information to the raw output
  raw_res$scenario_id <- scenario_id
  raw_res$scenario_name <- scenario_name
  raw_res$tau_id <- tau_id
  raw_res$tau <- tau
  raw_res$n0 <- n0
  raw_res$n1 <- n1
  
  raw_res$true_alpha0 <- alpha0
  raw_res$true_alpha1 <- alpha1
  raw_res$true_beta0  <- beta0
  raw_res$true_beta1  <- beta1
  
  raw_res$true_rmst0 <- truths$true_rmst0
  raw_res$true_rmst1 <- truths$true_rmst1
  raw_res$true_diff <- truths$true_diff
  raw_res$true_ratio <- truths$true_ratio
  raw_res$cure0 <- truths$cure0
  raw_res$cure1 <- truths$cure1
  
  raw_file <- file.path(
    output_dir,
    sprintf("raw_power_s%02d_%s_n%04d.csv", scenario_id, tau_label, n0)
  )
  write_csv(raw_res, raw_file)
  
  power_file <- file.path(
    output_dir,
    sprintf("summary_power_s%02d_%s_n%04d.csv", scenario_id, tau_label, n0)
  )
  write_csv(power_res, power_file)
  
  list(raw = raw_res, power = power_res, truths = truths)
}




# ----------------------------------------------------------------------
# Updated Section 11. Study runner across tau values, scenarios, and sample sizes
# ----------------------------------------------------------------------

run_rmst_power_study_fixed_tau_grid <- function(
    nsim = 1000,
    n_values = seq(100, 1000, 100),
    tau_grid = c(5, 10, 15, 20),
    
    # Coefficients for the default single scenario
    alpha0 = -0.173,
    alpha1 = -0.152,
    beta0 = -2.000,
    beta1 = 0.250,
    scenario_name = "Fixed coefficient scenario",
    
    # Optional: use this if you want multiple coefficient scenarios.
    # Each element must contain: name, alpha0, alpha1, beta0, beta1.
    scenario_list = NULL,
    
    censoring = c("administrative", "uniform"),
    c_max = 30,
    admin_time = NULL,
    alpha_sig = 0.05,
    power_targets = c(0.80, 0.90),
    n_cores = max(1, parallel::detectCores() - 1),
    base_seed = 2026,
    output_dir = "power_results_rmst_fixed_tau_grid",
    init = c(alpha0 = -0.10, alpha1 = -0.05,
             beta0 = -2.00, beta1 = 0.00),
    max_km_attempts = 200,
    require_km_p = c("both", "difference", "ratio"),
    stop_if_km_p_na = TRUE) {
  
  censoring <- match.arg(censoring)
  require_km_p <- match.arg(require_km_p)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  if (is.null(scenario_list)) {
    scenario_list <- list(
      list(
        name = scenario_name,
        alpha0 = alpha0,
        alpha1 = alpha1,
        beta0 = beta0,
        beta1 = beta1
      )
    )
  }
  
  if (censoring == "administrative" && is.null(admin_time)) {
    admin_time <- max(tau_grid)
    message("admin_time was not provided. Using admin_time = max(tau_grid) = ", admin_time)
  }
  
  # Scenario summary over all tau values
  scenario_table <- dplyr::bind_rows(lapply(seq_along(scenario_list), function(i) {
    sc <- scenario_list[[i]]
    
    dplyr::bind_rows(lapply(seq_along(tau_grid), function(j) {
      tau <- tau_grid[j]
      
      truths <- scenario_truths_fixed(
        tau = tau,
        alpha0 = sc$alpha0,
        alpha1 = sc$alpha1,
        beta0 = sc$beta0,
        beta1 = sc$beta1
      )
      
      data.frame(
        scenario_id = i,
        scenario_name = sc$name,
        tau_id = j,
        tau = tau,
        alpha0 = sc$alpha0,
        alpha1 = sc$alpha1,
        beta0 = sc$beta0,
        beta1 = sc$beta1,
        true_rmst0 = truths$true_rmst0,
        true_rmst1 = truths$true_rmst1,
        true_diff = truths$true_diff,
        true_ratio = truths$true_ratio,
        cure0 = truths$cure0,
        cure1 = truths$cure1,
        stringsAsFactors = FALSE
      )
    }))
  }))
  
  readr::write_csv(scenario_table, file.path(output_dir, "scenario_summary_by_tau.csv"))
  
  writeLines(
    knitr::kable(
      scenario_table %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))),
      format = "latex",
      booktabs = TRUE,
      caption = "Scenario definitions and true RMST quantities by tau."
    ),
    con = file.path(output_dir, "scenario_summary_by_tau.tex")
  )
  
  all_results <- list()
  idx <- 0
  
  for (n in n_values) {
    for (i in seq_along(scenario_list)) {
      sc <- scenario_list[[i]]
      
      for (j in seq_along(tau_grid)) {
        tau <- tau_grid[j]
        idx <- idx + 1
        
        ans <- run_one_power_scenario_fixed(
          scenario_id = i,
          scenario_name = sc$name,
          tau_id = j,
          nsim = nsim,
          n0 = n,
          n1 = n,
          tau = tau,
          alpha0 = sc$alpha0,
          alpha1 = sc$alpha1,
          beta0 = sc$beta0,
          beta1 = sc$beta1,
          censoring = censoring,
          c_max = c_max,
          admin_time = admin_time,
          init = init,
          alpha_sig = alpha_sig,
          n_cores = n_cores,
          base_seed = base_seed,
          output_dir = output_dir,
          max_km_attempts = max_km_attempts,
          require_km_p = require_km_p,
          stop_if_km_p_na = stop_if_km_p_na
        )
        
        all_results[[idx]] <- ans$power
      }
    }
  }
  
  power_summary <- dplyr::bind_rows(all_results) %>%
    dplyr::arrange(scenario_id, tau_id, n0, Method)
  
  readr::write_csv(power_summary, file.path(output_dir, "power_summary_by_tau.csv"))
  
  writeLines(
    knitr::kable(
      power_summary %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))),
      format = "latex",
      booktabs = TRUE,
      caption = "Monte Carlo rejection rates by tau for parametric RMST and K-M RMST procedures."
    ),
    con = file.path(output_dir, "power_summary_by_tau.tex")
  )
  
  minimum_n <- dplyr::bind_rows(lapply(power_targets, function(pt) {
    power_summary %>%
      dplyr::filter(Method != "Log-rank") %>%
      dplyr::group_by(scenario_id, scenario_name, tau, Method) %>%
      dplyr::arrange(n0, .by_group = TRUE) %>%
      dplyr::summarise(
        PowerTarget = pt,
        MinNPerGroup = if (any(Power >= pt, na.rm = TRUE)) {
          n0[which(Power >= pt)[1]]
        } else {
          NA_real_
        },
        AchievedPower = if (any(Power >= pt, na.rm = TRUE)) {
          Power[which(Power >= pt)[1]]
        } else {
          NA_real_
        },
        .groups = "drop"
      )
  }))
  
  readr::write_csv(minimum_n, file.path(output_dir, "minimum_sample_size_by_tau.csv"))
  
  writeLines(
    knitr::kable(
      minimum_n %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))),
      format = "latex",
      booktabs = TRUE,
      caption = "Minimum sample size per group required to attain the target power by tau."
    ),
    con = file.path(output_dir, "minimum_sample_size_by_tau.tex")
  )
  
  # Updated plotting call:
  # - no log-rank
  # - separate plots for RMST difference and RMST ratio
  # - scenarios shown in separate rows when more than one scenario is present
  p_power <- plot_power_curves_by_tau_split(
    power_summary = power_summary,
    tau_order = tau_grid,
    facet_by_scenario = length(scenario_list) > 1
  )
  
  n_tau <- length(unique(tau_grid))
  n_scenario <- length(scenario_list)
  
  plot_width <- max(12, 3.8 * n_tau)
  plot_height <- if (n_scenario > 1) max(6.5, 2.0 * n_scenario) else 8
  
  ggplot2::ggsave(
    filename = file.path(output_dir, "power_curves_rmst_difference_by_tau.png"),
    plot = p_power$difference,
    width = plot_width,
    height = plot_height,
    dpi = 300
  )
  
  ggplot2::ggsave(
    filename = file.path(output_dir, "power_curves_rmst_difference_by_tau.pdf"),
    plot = p_power$difference,
    width = plot_width,
    height = plot_height
  )
  
  ggplot2::ggsave(
    filename = file.path(output_dir, "power_curves_rmst_ratio_by_tau.png"),
    plot = p_power$ratio,
    width = plot_width,
    height = plot_height,
    dpi = 300
  )
  
  ggplot2::ggsave(
    filename = file.path(output_dir, "power_curves_rmst_ratio_by_tau.pdf"),
    plot = p_power$ratio,
    width = plot_width,
    height = plot_height
  )
  
  invisible(list(
    scenario_summary = scenario_table,
    power_summary = power_summary,
    minimum_sample_size = minimum_n,
    power_plot = p_power
  ))
}


# ----------------------------------------------------------------------
# Updated Section 12. Plot function
# ----------------------------------------------------------------------

plot_power_curves_by_tau_split <- function(power_summary,
                                           tau_order = NULL,
                                           facet_by_scenario = TRUE,
                                           base_size = 18,
                                           palette = c(
                                             "Parametric RMST difference" = "#F8766D",
                                             "K-M RMST difference" = "#00BFC4",
                                             "Parametric RMST ratio" = "#F8766D",
                                             "K-M RMST ratio" = "#00BFC4"
                                           )) {
  
  if (is.null(tau_order)) {
    tau_order <- sort(unique(as.numeric(power_summary$tau)))
  }
  
  method_levels <- c(
    "Parametric RMST difference",
    "K-M RMST difference",
    "Parametric RMST ratio",
    "K-M RMST ratio"
  )
  
  plot_dat <- power_summary %>%
    dplyr::filter(Method %in% method_levels) %>%
    dplyr::mutate(
      tau = as.numeric(tau),
      scenario_name = factor(scenario_name, levels = unique(scenario_name)),
      Method = factor(Method, levels = method_levels),
      tau_label = factor(
        paste0("tau = ", tau),
        levels = paste0("tau = ", tau_order)
      ),
      estimand = dplyr::case_when(
        grepl("difference", Method, ignore.case = TRUE) ~ "RMST difference",
        grepl("ratio", Method, ignore.case = TRUE) ~ "RMST ratio",
        TRUE ~ NA_character_
      )
    )
  
  make_panel_plot <- function(dat, estimand_name, method_subset, title_text) {
    
    dat_use <- dat %>%
      dplyr::filter(
        estimand == estimand_name,
        Method %in% method_subset
      ) %>%
      dplyr::mutate(Method = factor(Method, levels = method_subset))
    
    ref_dat <- dat_use %>%
      dplyr::filter(scenario_name == "Equality") %>%
      dplyr::distinct(scenario_name) %>%
      tidyr::crossing(yint = c(0.04311, 0.05689))
    
    p <- ggplot2::ggplot(
      dat_use,
      ggplot2::aes(
        x = n0,
        y = Power,
        color = Method,
        linetype = Method,
        shape = Method,
        group = Method
      )
    ) +
      ggplot2::geom_hline(
        data = ref_dat,
        ggplot2::aes(yintercept = yint),
        inherit.aes = FALSE,
        linetype = 2,
        linewidth = 0.6,
        color = "grey40"
      ) +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::facet_wrap(~ scenario_name, ncol = 2, scales = "free_y") +
      ggplot2::scale_x_continuous(breaks = sort(unique(dat_use$n0))) +
      ggplot2::scale_color_manual(values = palette[method_subset]) +
      ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
      ggplot2::scale_shape_manual(values = c(16, 17)) +
      ggplot2::labs(
        title = title_text,
        x = "Sample size per group",
        y = "Rejection rate",
        color = "Method",
        linetype = "Method",
        shape = "Method"
      ) +
      ggplot2::theme_bw(base_size = base_size) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
        strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(face = "bold"),
        legend.position = "bottom",
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid.minor = ggplot2::element_blank()
      ) +
      ggh4x::facetted_pos_scales(
        y = list(
          scenario_name == "Equality" ~ ggplot2::scale_y_continuous(
            limits = c(0, 0.10),
            breaks = seq(0, 0.10, 0.02)
          ),
          scenario_name != "Equality" ~ ggplot2::scale_y_continuous(
            limits = c(0, 1),
            breaks = seq(0, 1, 0.1)
          )
        )
      )
    
    return(p)
  }
  
  p_diff <- make_panel_plot(
    dat = plot_dat,
    estimand_name = "RMST difference",
    method_subset = c(
      "Parametric RMST difference",
      "K-M RMST difference"
    ),
    title_text = "RMST difference"
  )
  
  p_ratio <- make_panel_plot(
    dat = plot_dat,
    estimand_name = "RMST ratio",
    method_subset = c(
      "Parametric RMST ratio",
      "K-M RMST ratio"
    ),
    title_text = "RMST ratio"
  )
  
  list(
    difference = p_diff,
    ratio = p_ratio
  )
}




plot_power_curves_equality <- function(power_summary,
                                       tau_value = NULL,
                                       base_size = 18,
                                       palette = c(
                                         "Parametric RMST difference" = "#F8766D",
                                         "K-M RMST difference" = "#00BFC4",
                                         "Parametric RMST ratio" = "#F8766D",
                                         "K-M RMST ratio" = "#00BFC4"
                                       )) {
  
  method_levels <- c(
    "Parametric RMST difference",
    "K-M RMST difference",
    "Parametric RMST ratio",
    "K-M RMST ratio"
  )
  
  plot_dat <- power_summary %>%
    dplyr::filter(as.character(scenario_name) == "Equality")
  
  if (!is.null(tau_value)) {
    plot_dat <- plot_dat %>%
      dplyr::filter(tau == tau_value)
  }
  
  plot_dat <- plot_dat %>%
    dplyr::filter(Method %in% method_levels) %>%
    dplyr::mutate(
      tau = as.numeric(tau),
      n0 = as.numeric(n0),
      Method = factor(Method, levels = method_levels),
      estimand = dplyr::case_when(
        grepl("difference", Method, ignore.case = TRUE) ~ "RMST difference",
        grepl("ratio", Method, ignore.case = TRUE) ~ "RMST ratio",
        TRUE ~ NA_character_
      )
    )
  
  make_plot <- function(dat, estimand_name, method_subset, title_text) {
    
    dat_use <- dat %>%
      dplyr::filter(
        estimand == estimand_name,
        Method %in% method_subset
      ) %>%
      dplyr::mutate(Method = factor(Method, levels = method_subset))
    
    subtitle_text <- "Equality"
    
    p <- ggplot2::ggplot(
      dat_use,
      ggplot2::aes(
        x = n0,
        y = Power,
        color = Method,
        linetype = Method,
        shape = Method,
        group = Method
      )
    ) +
      ggplot2::geom_hline(
        yintercept = c(0.04311, 0.05689),
        linetype = 2,
        linewidth = 0.6,
        color = "grey40"
      ) +
      ggplot2::geom_hline(
        yintercept = 0.05,
        linetype = 1,
        linewidth = 0.5,
        color = "grey60"
      ) +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::scale_x_continuous(
        breaks = sort(unique(dat_use$n0))
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0.03, 0.07),
        breaks = seq(0.03, 0.07, 0.01)
      ) +
      ggplot2::scale_color_manual(values = palette[method_subset]) +
      ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
      ggplot2::scale_shape_manual(values = c(16, 17)) +
      ggplot2::labs(
        title = title_text,
        subtitle = subtitle_text,
        x = "Sample size per group",
        y = "Empirical type I error rate",
        color = "Method",
        linetype = "Method",
        shape = "Method"
      ) +
      ggplot2::theme_bw(base_size = base_size) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
        plot.subtitle = ggplot2::element_text(hjust = 0.5),
        legend.position = "bottom",
        axis.text.x = ggplot2::element_text(angle = 0, hjust = 1),
        panel.grid.minor = ggplot2::element_blank()
      )
    
    return(p)
  }
  
  p_diff <- make_plot(
    dat = plot_dat,
    estimand_name = "RMST difference",
    method_subset = c(
      "Parametric RMST difference",
      "K-M RMST difference"
    ),
    title_text = "RMST difference"
  )
  
  p_ratio <- make_plot(
    dat = plot_dat,
    estimand_name = "RMST ratio",
    method_subset = c(
      "Parametric RMST ratio",
      "K-M RMST ratio"
    ),
    title_text = "RMST ratio"
  )
  
  list(
    difference = p_diff,
    ratio = p_ratio
  )
}

# ----------------------------------------------------------------------
# 13. Optional diagnostic for KM extraction
# ----------------------------------------------------------------------

test_km_extraction <- function(dat, tau) {
  fit <- survRM2::rmst2(time = dat$time, status = dat$delta, arm = dat$z, tau = tau)
  cat("\n--- unadjusted.result ---\n")
  print(fit$unadjusted.result)
  cat("\n--- extracted summary ---\n")
  print(rmst_summary_km(dat$time, dat$delta, dat$z, tau))
}

# ----------------------------------------------------------------------
# 14. Example run
# ----------------------------------------------------------------------
# Keep FALSE to avoid running a large simulation when sourcing the file.
# Change to TRUE when you want to run the example.

# RUN_EXAMPLE <- FALSE
# 
# if (RUN_EXAMPLE) {
# 
#   results <- run_rmst_power_study_fixed_tau_grid(
#     nsim = 1000,
#     n_values = seq(25, 200, 25),
#     tau_grid = c(5, 10, 15, 20),
# 
#     # Fixed data-generating coefficients
#     alpha0 = -0.17,
#     alpha1 = -0.25,
#     beta0 = -2,
#     beta1 = 0.5,
#     scenario_name = "Fixed coefficient scenario",
# 
#     censoring = "uniform",
#     c_max = 30,
#     admin_time = NULL,
#     alpha_sig = 0.05,
#     power_targets = c(0.80, 0.90),
#     n_cores = max(1, detectCores() - 2),
#     base_seed = 2026,
#     output_dir = "power_results_rmst_fixed_tau_grid_application",
# 
#     # Initial values used by optim()
#     init = c(alpha0 = -0.10, alpha1 = -0.05,
#              beta0 = -2.00, beta1 = 0.00)
#   )
# 
#   print(results$scenario_summary)
#   print(results$minimum_sample_size)
#   print(results$power_plot)
# }

# ----------------------------------------------------------------------
# 15. Example with more than one fixed-coefficient scenario
# ----------------------------------------------------------------------
# Uncomment and adapt if needed.
#
RUN_MULTIPLE_SCENARIOS <- TRUE

if (RUN_MULTIPLE_SCENARIOS) {
  scenario_list <- list(
    list(
      name = "Equality",
      alpha0 = -0.173,
      alpha1 = 0,
      beta0 = -1.693,
      beta1 = 0
    ),
    list(
      name = "Scenario A",
      alpha0 = -0.1,
      alpha1 = -0.25,
      beta0  = -2,
      beta1  = 0.1542
    ),
    list(
      name = "Scenario B",
      alpha0 = 0.01,
      alpha1 = -0.2,
      beta0 = -2.5,
      beta1 = 0.6
    ),
    list(
      name = "Scenario C",
      alpha0 = 0.1,
      alpha1 = 0.2,
      beta0 = -3.86,
      beta1 = -2.5
    )
  )
  
  results_multi <- run_rmst_power_study_fixed_tau_grid(
    nsim = 1000,
    n_values = seq(25, 200, 25),
    tau_grid = c(20),
    scenario_list = scenario_list,
    censoring = "uniform",
    c_max = 30,
    alpha_sig = 0.05,
    power_targets = c(0.80, 0.90),
    n_cores = max(1, detectCores() - 2),
    base_seed = 2026,
    output_dir = "power_results_rmst_scenarios_power",
    max_km_attempts = 200,
    require_km_p = "both",
    stop_if_km_p_na = TRUE
  )
}

end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2)
time.taken


#################
# Plot: Results #
#################


library(readr)

#############################################
# Study 1 - considering different tau values#
#############################################


power_summary <- read_csv("power_results_rmst_fixed_tau_grid_application/power_summary_by_tau.csv")

power_summary <- read_csv("~/Vinicius/Research/RMST/Gompertz/RMST/Simulation Study/Study 3/Power_equality_scenarios/power_results_rmst_scenarios_power/Results/power_summary_by_tau.csv")


plots <- plot_power_curves_by_tau_split(
  power_summary,
  tau_order = c(5, 10, 15, 20)
)

plots$difference
plots$ratio



ggsave(
  filename = "power_curves_rmst_difference_application.pdf",
  plot = plots$difference,
  width = 11,
  height = 6,
  device = cairo_pdf
)

ggsave(
  filename = "power_curves_rmst_ratio_application.pdf",
  plot = plots$ratio,
  width = 11,
  height = 6,
  device=cairo_pdf
)



#Equality scenario only
plots_eq_tau20 <- plot_power_curves_equality(
  power_summary = power_summary,
  tau_value = 20,
  base_size = 18
)

plots_eq_tau20$difference
plots_eq_tau20$ratio



ggsave(
  filename = "type_I_error_rate_rmst_difference.pdf",
  plot = plots_eq_tau20$difference,
  width = 8,
  height = 6,
  device=cairo_pdf
)

ggsave(
  filename = "type_I_error_rate_rmst_ratio.pdf",
  plot = plots_eq_tau20$ratio,
  width = 8,
  height = 6,
  device=cairo_pdf
)






# Extract the two existing plots

library(dplyr)
library(ggplot2)
library(patchwork)


p1 <- plots_eq_tau20$difference
p2 <- plots_eq_tau20$ratio

# Standardize method names inside each plot
p1$data <- p1$data %>%
  mutate(
    Method = dplyr::recode(
      as.character(Method),
      "Parametric RMST difference" = "Parametric RMST",
      "K-M RMST difference" = "K-M RMST"
    ),
    Method = factor(Method, levels = c("Parametric RMST", "K-M RMST"))
  )

p2$data <- p2$data %>%
  mutate(
    Method = dplyr::recode(
      as.character(Method),
      "Parametric RMST ratio" = "Parametric RMST",
      "K-M RMST ratio" = "K-M RMST"
    ),
    Method = factor(Method, levels = c("Parametric RMST", "K-M RMST"))
  )

# Common scales for both plots
common_color_scale <- scale_color_manual(
  values = c(
    "Parametric RMST" = "#F8766D",
    "K-M RMST" = "#00BFC4"
  )
)

common_linetype_scale <- scale_linetype_manual(
  values = c(
    "Parametric RMST" = "solid",
    "K-M RMST" = "dashed"
  )
)

common_shape_scale <- scale_shape_manual(
  values = c(
    "Parametric RMST" = 16,
    "K-M RMST" = 17
  )
)

# Update p1
p1 <- p1 +
  common_color_scale +
  common_linetype_scale +
  common_shape_scale +
  labs(
    title = "RMST difference",
    subtitle = NULL,
    y = "Empirical type I error rate"
  ) +
  theme(
    legend.position = "bottom"
  )

# Update p2 and remove duplicated y-axis
p2 <- p2 +
  common_color_scale +
  common_linetype_scale +
  common_shape_scale +
  labs(
    title = "RMST ratio",
    subtitle = NULL,
    y = NULL
  ) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "bottom"
  )

# Combine plots with one legend
p_combined <- p1 + p2 +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(
  #  title = "Empirical type I error rate"
  ) &
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

p_combined

ggsave(
  filename = "typeI_error_equality_combined.pdf",
  plot = p_combined,
  width = 12,
  height = 6,
  device = cairo_pdf
)


######################################################
# Survival curve considered in the simulation study
######################################################


tau_grid <- c(5, 10, 15, 20)

par_true <- power_summary[1, ]

a0 <- par_true$true_alpha0
a1 <- par_true$true_alpha1
b0 <- par_true$true_beta0
b1 <- par_true$true_beta1

time_grid <- seq(0, max(tau_grid), length.out = 1000)

curve_base <- rbind(
  data.frame(
    time = time_grid,
    Survival = sapply(time_grid, function(t) {
      surv_gomp(t, z = 0, alpha0 = a0, alpha1 = a1, beta0 = b0, beta1 = b1)
    }),
    Group = "Grupo 0"
  ),
  data.frame(
    time = time_grid,
    Survival = sapply(time_grid, function(t) {
      surv_gomp(t, z = 1, alpha0 = a0, alpha1 = a1, beta0 = b0, beta1 = b1)
    }),
    Group = "Grupo 1"
  )
)

curve_dat <- do.call(
  rbind,
  lapply(tau_grid, function(tau_i) {
    tmp <- curve_base
    tmp$tau <- tau_i
    tmp
  })
)

curve_dat$Group <- factor(curve_dat$Group, levels = c("Grupo 0", "Grupo 1"))

curve_dat$tau_label <- factor(
  paste0("tau == ", curve_dat$tau),
  levels = paste0("tau == ", tau_grid)
)

vline_dat <- data.frame(
  tau = tau_grid,
  tau_label = factor(
    paste0("tau == ", tau_grid),
    levels = paste0("tau == ", tau_grid)
  )
)

p_surv_tau <- ggplot(
  curve_dat,
  aes(x = time, y = Survival, color = Group, linetype = Group)
) +
  geom_line(linewidth = 1) +
  geom_vline(
    data = vline_dat,
    aes(xintercept = tau),
    inherit.aes = FALSE,
    linetype = 3,
    color = "gray40"
  ) +
  #facet_wrap(~ tau_label, ncol = 4, labeller = label_parsed) +
  scale_color_manual(
    values = c(
      "Grupo 0" = "#F8766D",
      "Grupo 1" = "#00BFC4"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Grupo 0" = "solid",
      "Grupo 1" = "dashed"
    )
  ) +
  coord_cartesian(xlim = c(0, max(tau_grid)), ylim = c(0, 1)) +
  labs(
    x = "Time",
    y = "Survival function",
    color = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 22) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p_surv_tau

ggsave(
  filename = "power_curves_rmst_survival_curve.pdf",
  plot = p_surv_tau,
  width = 8,
  height = 6,
  device=cairo_pdf
)







######################
# Multiple scenarios #
######################


# --------------------------------------------------
# Study 4: true survival curves in 2 x 2 panel
# Shaded area under the survival curve up to tau = 20
# --------------------------------------------------

library(dplyr)
library(ggplot2)
library(purrr)

tau_plot <- 20

# --------------------------------------------------
# Defective Gompertz survival function
# --------------------------------------------------

surv_gomp_par <- function(t, z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
  
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  if (abs(a) < eps) {
    out <- exp(-b * t)
  } else {
    out <- exp(-(b / a) * (exp(a * t) - 1))
  }
  
  return(as.numeric(out))
}

# --------------------------------------------------
# RMST from true survival curve
# --------------------------------------------------

rmst_gomp_par <- function(tau, z, alpha0, alpha1, beta0, beta1) {
  
  integrate(
    f = function(tt) {
      surv_gomp_par(
        t = tt,
        z = z,
        alpha0 = alpha0,
        alpha1 = alpha1,
        beta0  = beta0,
        beta1  = beta1
      )
    },
    lower = 0,
    upper = tau
  )$value
}

# --------------------------------------------------
# Scenario definitions
# --------------------------------------------------

scenario_list <- list(
  list(
    name = "Equality",
    alpha0 = -0.173,
    alpha1 = 0,
    beta0 = -1.693,
    beta1 = 0
  ),
  list(
    name = "Scenario A",
    alpha0 = -0.1,
    alpha1 = -0.25,
    beta0  = -2,
    beta1  = 0.1542
  ),
  list(
    name = "Scenario B",
    alpha0 = 0.01,
    alpha1 = -0.2,
    beta0 = -2.5,
    beta1 = 0.6
  ),
  list(
    name = "Scenario C",
    alpha0 = 0.1,
    alpha1 = 0.2,
    beta0 = -3.86,
    beta1 = -2.5
  )
)
  

# --------------------------------------------------
# Build survival curve data
# --------------------------------------------------

curve_dat_all <- purrr::map_dfr(scenario_list, function(sc) {
  
  time_grid <- seq(0, tau_plot, length.out = 1000)
  
  dplyr::bind_rows(
    data.frame(
      Scenario = sc$name,
      time = time_grid,
      Survival = surv_gomp_par(
        t = time_grid,
        z = 0,
        alpha0 = sc$alpha0,
        alpha1 = sc$alpha1,
        beta0  = sc$beta0,
        beta1  = sc$beta1
      ),
      Group = "Group 0"
    ),
    data.frame(
      Scenario = sc$name,
      time = time_grid,
      Survival = surv_gomp_par(
        t = time_grid,
        z = 1,
        alpha0 = sc$alpha0,
        alpha1 = sc$alpha1,
        beta0  = sc$beta0,
        beta1  = sc$beta1
      ),
      Group = "Group 1"
    )
  )
})

curve_dat_all <- curve_dat_all %>%
  mutate(
    Scenario = factor(
      Scenario,
      levels = c("Equality", "Scenario A", "Scenario B", "Scenario C")
    ),
    Group = factor(Group, levels = c("Group 0", "Group 1"))
  )

# --------------------------------------------------
# Optional: true RMST summary table
# --------------------------------------------------

rmst_table <- purrr::map_dfr(scenario_list, function(sc) {
  
  rmst0 <- rmst_gomp_par(
    tau = tau_plot,
    z = 0,
    alpha0 = sc$alpha0,
    alpha1 = sc$alpha1,
    beta0  = sc$beta0,
    beta1  = sc$beta1
  )
  
  rmst1 <- rmst_gomp_par(
    tau = tau_plot,
    z = 1,
    alpha0 = sc$alpha0,
    alpha1 = sc$alpha1,
    beta0  = sc$beta0,
    beta1  = sc$beta1
  )
  
  data.frame(
    Scenario = sc$name,
    RMST0 = rmst0,
    RMST1 = rmst1,
    Difference = rmst1 - rmst0,
    Ratio = rmst1 / rmst0
  )
})

print(rmst_table)

# --------------------------------------------------
# Plot: 2 x 2 panel with shaded RMST area
# --------------------------------------------------

p_surv_panel <- ggplot(
  curve_dat_all,
  aes(
    x = time,
    y = Survival,
    color = Group,
    fill = Group,
    linetype = Group
  )
) +
  geom_ribbon(
    aes(ymin = 0, ymax = Survival),
    alpha = 0.18,
    color = NA
  ) +
  geom_line(linewidth = 1) +
  facet_wrap(~ Scenario, ncol = 2) +
  coord_cartesian(
    xlim = c(0, tau_plot),
    ylim = c(0, 1)
  ) +
  labs(
    x = "Time",
    y = "Survival function",
    color = NULL,
    fill = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p_surv_panel

# --------------------------------------------------
# Save figure
# --------------------------------------------------


ggsave(
  filename = "true_survival_curves_multiple_scenario_study4.pdf",
  plot = p_surv_panel,
  width = 12,
  height = 9,
  device = cairo_pdf()
)
