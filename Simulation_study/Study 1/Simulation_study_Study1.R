#########################################################################
# Parallel simulation study for RMST under defective Gompertz regression
#########################################################################

# Study 1: Datasets are generated from defective Gompertz according
# Scenario 1: It is similar obtained in the real-data application 
# Scenarios 2-4: It is similar Scenario 1 with larger effect size (mean difference increased by 2, 3, and 4 units)


rm(list = ls())

library(numDeriv)
library(parallel)

set.seed(10101)
start.time <- Sys.time()


############################################################
# 1. Basic defective Gompertz functions
############################################################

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

rmst_gomp_true <- function(tau, z, alpha0, alpha1, beta0, beta1) {
  integrate(
    f = function(tt) {
      sapply(tt, function(u) {
        surv_gomp(
          t = u, z = z,
          alpha0 = alpha0, alpha1 = alpha1,
          beta0 = beta0, beta1 = beta1
        )
      })
    },
    lower = 0,
    upper = tau
  )$value
}


############################################################
# 2. Random generation from general Gompertz model
#
# This function allows:
#   a < 0 : defective Gompertz, with long-term survivors
#   a = 0 : exponential limit
#   a > 0 : proper Gompertz, no cure fraction
############################################################

rgomp_general <- function(n, z, alpha0, alpha1, beta0, beta1, eps = 1e-10) {
  
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  
  # Draw cumulative hazard scale variable
  E <- rexp(n, rate = 1)
  
  T <- rep(Inf, n)
  
  # Exponential limit
  if (abs(a) < eps) {
    T <- E / b
    return(T)
  }
  
  # Defective case: a < 0
  # H(infinity) = -b/a, finite
  # If E >= H(infinity), the subject is a long-term survivor
  if (a < 0) {
    
    H_inf <- -b / a
    
    susceptible <- E < H_inf
    
    if (any(susceptible)) {
      T[susceptible] <- log1p((a / b) * E[susceptible]) / a
    }
    
    return(T)
  }
  
  # Proper case: a > 0
  # All subjects are susceptible
  if (a > 0) {
    T <- log1p((a / b) * E) / a
    return(T)
  }
}


############################################################
# 3. Calibration of beta0 and beta1 from target RMSTs
############################################################

calibrate_betas_from_rmst <- function(target_rmst0, target_rmst1,
                                      tau, alpha0, alpha1,
                                      interval_beta0 = c(-10, 5),
                                      interval_beta1 = c(-10, 10)) {
  
  f_beta0 <- function(beta0) {
    rmst_gomp_true(
      tau = tau, z = 0,
      alpha0 = alpha0, alpha1 = alpha1,
      beta0 = beta0, beta1 = 0
    ) - target_rmst0
  }
  
  beta0_hat <- uniroot(f_beta0, interval = interval_beta0)$root
  
  f_beta1 <- function(beta1) {
    rmst_gomp_true(
      tau = tau, z = 1,
      alpha0 = alpha0, alpha1 = alpha1,
      beta0 = beta0_hat, beta1 = beta1
    ) - target_rmst1
  }
  
  beta1_hat <- uniroot(f_beta1, interval = interval_beta1)$root
  
  c(beta0 = beta0_hat, beta1 = beta1_hat)
}

############################################################
# 4. Data generation with censoring
############################################################

generate_dataset <- function(n0, n1,
                             alpha0, alpha1, beta0, beta1,
                             censoring = c("administrative", "uniform"),
                             c_max = NULL,
                             admin_time = NULL) {
  
  censoring <- match.arg(censoring)
  
  z <- c(rep(0, n0), rep(1, n1))
  n <- length(z)
  
  T_true <- numeric(n)
  
  T_true[z == 0] <- rgomp_general(
    n = n0, z = 0,
    alpha0 = alpha0, alpha1 = alpha1,
    beta0 = beta0, beta1 = beta1
  )
  
  T_true[z == 1] <- rgomp_general(
    n = n1, z = 1,
    alpha0 = alpha0, alpha1 = alpha1,
    beta0 = beta0, beta1 = beta1
  )
  
  if (censoring == "administrative") {
    if (is.null(admin_time)) stop("admin_time must be provided.")
    C <- rep(admin_time, n)
  }
  
  if (censoring == "uniform") {
    if (is.null(c_max)) stop("c_max must be provided.")
    C <- runif(n, min = 0, max = c_max)
  }
  
  time <- pmin(T_true, C)
  delta <- as.integer(T_true <= C)
  
  data.frame(
    time = time,
    delta = delta,
    z = z,
    T_true = T_true,
    C = C
  )
}


############################################################
# 5. Maximum likelihood estimation
############################################################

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
    
    ll <- ifelse(
      abs(a) < eps,
      delta * log(b) - b * t,
      delta * (log(b) + a * t) - (b / a) * (exp(a * t) - 1)
    )
    
    ll
  }
  
  negloglik_gomp <- function(par, t, delta, z, eps = 1e-10) {
    alpha0 <- par[1]
    alpha1 <- par[2]
    beta0  <- par[3]
    beta1  <- par[4]
    
    ll <- loglik_gomp_ind(
      t = t, delta = delta, z = z,
      alpha0 = alpha0, alpha1 = alpha1,
      beta0 = beta0, beta1 = beta1,
      eps = eps
    )
    
    if (any(!is.finite(ll))) return(1e10)
    return(-sum(ll))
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
  lower <- rep(NA_real_, length(est))
  upper <- rep(NA_real_, length(est))
  p_value <- rep(NA_real_, length(est))
  
  if (!any(is.na(vcov_mat))) {
    se <- sqrt(diag(vcov_mat))
    lower <- est - 1.96 * se
    upper <- est + 1.96 * se
    z_stat <- est / se
    p_value <- 2 * (1 - pnorm(abs(z_stat)))
  }
  
  names(se) <- names(est)
  names(lower) <- names(est)
  names(upper) <- names(est)
  names(p_value) <- names(est)
  
  logLik_val <- -fit$value
  k <- length(est)
  n <- length(t)
  AIC_val <- -2 * logLik_val + 2 * k
  BIC_val <- -2 * logLik_val + log(n) * k
  
  list(
    coefficients = est,
    vcov = vcov_mat,
    se = se,
    lower95 = lower,
    upper95 = upper,
    p_value = p_value,
    logLik = logLik_val,
    AIC = AIC_val,
    BIC = BIC_val,
    convergence = fit$convergence,
    value = fit$value
  )
}

############################################################
# 6. RMST summary with delta method
############################################################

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
  
  se0 <- sqrt(var0)
  se1 <- sqrt(var1)
  
  low0 <- rmst0 - 1.96 * se0
  up0  <- rmst0 + 1.96 * se0
  
  low1 <- rmst1 - 1.96 * se1
  up1  <- rmst1 + 1.96 * se1
  
  p0 <- 2 * (1 - pnorm(abs(rmst0 / se0)))
  p1 <- 2 * (1 - pnorm(abs(rmst1 / se1)))
  
  diff_est <- rmst1 - rmst0
  grad_diff <- grad1 - grad0
  var_diff <- as.numeric(t(grad_diff) %*% vcov_mat %*% grad_diff)
  se_diff <- sqrt(var_diff)
  low_diff <- diff_est - 1.96 * se_diff
  up_diff  <- diff_est + 1.96 * se_diff
  p_diff <- 2 * (1 - pnorm(abs(diff_est / se_diff)))
  
  ratio_est <- rmst1 / rmst0
  log_ratio_est <- log(ratio_est)
  grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
  var_log_ratio <- as.numeric(t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio)
  se_log_ratio <- sqrt(var_log_ratio)
  se_ratio <- ratio_est * se_log_ratio
  low_ratio <- exp(log_ratio_est - 1.96 * se_log_ratio)
  up_ratio  <- exp(log_ratio_est + 1.96 * se_log_ratio)
  p_ratio <- 2 * (1 - pnorm(abs(log_ratio_est / se_log_ratio)))
  
  list(
    group0 = c(Estimate = rmst0, SE = se0, Lower95 = low0, Upper95 = up0, p_value = p0),
    group1 = c(Estimate = rmst1, SE = se1, Lower95 = low1, Upper95 = up1, p_value = p1),
    difference = c(Estimate = diff_est, SE = se_diff, Lower95 = low_diff, Upper95 = up_diff, p_value = p_diff),
    ratio = c(Estimate = ratio_est, SE = se_ratio, SE_log = se_log_ratio, Lower95 = low_ratio, Upper95 = up_ratio, p_value = p_ratio)
  )
}

############################################################
# 7. One simulation replicate
############################################################

one_simulation <- function(rep_id,
                           n0, n1, tau,
                           alpha0, alpha1, beta0, beta1,
                           censoring = c("administrative", "uniform"),
                           c_max = NULL,
                           admin_time = NULL,
                           init = c(alpha0 = -0.10, alpha1 = -0.05,
                                    beta0 = -2.00, beta1 = 0.00),
                           seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  dat <- generate_dataset(
    n0 = n0, n1 = n1,
    alpha0 = alpha0, alpha1 = alpha1,
    beta0 = beta0, beta1 = beta1,
    censoring = censoring,
    c_max = c_max,
    admin_time = admin_time
  )
  
  fit <- fit_gompertz_regression(
    t = dat$time,
    delta = dat$delta,
    z = dat$z,
    init = init
  )
  
  if (fit$convergence != 0 || any(is.na(fit$vcov))) {
    return(data.frame(
      replicate = rep_id,
      converged = 0,
      
      alpha0_hat = NA, se_alpha0 = NA, low_alpha0 = NA, up_alpha0 = NA, p_alpha0 = NA,
      alpha1_hat = NA, se_alpha1 = NA, low_alpha1 = NA, up_alpha1 = NA, p_alpha1 = NA,
      beta0_hat  = NA, se_beta0  = NA, low_beta0  = NA, up_beta0  = NA, p_beta0  = NA,
      beta1_hat  = NA, se_beta1  = NA, low_beta1  = NA, up_beta1  = NA, p_beta1  = NA,
      logLik = NA, AIC = NA, BIC = NA,
      
      rmst0 = NA, se_rmst0 = NA, low_rmst0 = NA, up_rmst0 = NA, p_rmst0 = NA,
      rmst1 = NA, se_rmst1 = NA, low_rmst1 = NA, up_rmst1 = NA, p_rmst1 = NA,
      diff = NA, se_diff = NA, low_diff = NA, up_diff = NA, p_diff = NA,
      ratio = NA, se_ratio = NA, se_log_ratio = NA, low_ratio = NA, up_ratio = NA, p_ratio = NA
    ))
  }
  
  rmst_est <- rmst_summary_gomp(
    tau = tau,
    est = fit$coefficients,
    vcov_mat = fit$vcov
  )
  
  data.frame(
    replicate = rep_id,
    converged = 1,
    
    alpha0_hat = fit$coefficients["alpha0"],
    se_alpha0  = fit$se["alpha0"],
    low_alpha0 = fit$lower95["alpha0"],
    up_alpha0  = fit$upper95["alpha0"],
    p_alpha0   = fit$p_value["alpha0"],
    
    alpha1_hat = fit$coefficients["alpha1"],
    se_alpha1  = fit$se["alpha1"],
    low_alpha1 = fit$lower95["alpha1"],
    up_alpha1  = fit$upper95["alpha1"],
    p_alpha1   = fit$p_value["alpha1"],
    
    beta0_hat = fit$coefficients["beta0"],
    se_beta0  = fit$se["beta0"],
    low_beta0 = fit$lower95["beta0"],
    up_beta0  = fit$upper95["beta0"],
    p_beta0   = fit$p_value["beta0"],
    
    beta1_hat = fit$coefficients["beta1"],
    se_beta1  = fit$se["beta1"],
    low_beta1 = fit$lower95["beta1"],
    up_beta1  = fit$upper95["beta1"],
    p_beta1   = fit$p_value["beta1"],
    
 
    
    rmst0 = rmst_est$group0["Estimate"],
    se_rmst0 = rmst_est$group0["SE"],
    low_rmst0 = rmst_est$group0["Lower95"],
    up_rmst0 = rmst_est$group0["Upper95"],
    p_rmst0 = rmst_est$group0["p_value"],
    
    rmst1 = rmst_est$group1["Estimate"],
    se_rmst1 = rmst_est$group1["SE"],
    low_rmst1 = rmst_est$group1["Lower95"],
    up_rmst1 = rmst_est$group1["Upper95"],
    p_rmst1 = rmst_est$group1["p_value"],
    
    diff = rmst_est$difference["Estimate"],
    se_diff = rmst_est$difference["SE"],
    low_diff = rmst_est$difference["Lower95"],
    up_diff = rmst_est$difference["Upper95"],
    p_diff = rmst_est$difference["p_value"],
    
    ratio = rmst_est$ratio["Estimate"],
    se_ratio = rmst_est$ratio["SE"],
    se_log_ratio = rmst_est$ratio["SE_log"],
    low_ratio = rmst_est$ratio["Lower95"],
    up_ratio = rmst_est$ratio["Upper95"],
    p_ratio = rmst_est$ratio["p_value"]
  )
}

############################################################
# 8. Performance summary
############################################################

summarize_performance <- function(est, se, low, up, truth) {
  data.frame(
    Truth = truth,
    Mean = mean(est, na.rm = TRUE),
    Bias = mean(est, na.rm = TRUE) - truth,
    EmpSD = sd(est, na.rm = TRUE),
    MeanSE = mean(se, na.rm = TRUE),
    RMSE = sqrt(mean((est - truth)^2, na.rm = TRUE)),
    MeanCIWidth = mean(up - low, na.rm = TRUE),
    Coverage = mean((low <= truth) & (truth <= up), na.rm = TRUE)
  )
}

############################################################
# 9. Parallel backend compatible with all OS
############################################################

run_parallel_replicates <- function(nsim, fun, n_cores) {
  
  os_type <- .Platform$OS.type
  
  if (os_type == "windows") {
    
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    
    clusterEvalQ(cl, {
      library(numDeriv)
      NULL
    })
    
    clusterExport(
      cl,
      varlist = c(
        "surv_gomp",
        "haz_gomp",
        "rmst_gomp_true",
        "rgomp_general",
        "generate_dataset",
        "fit_gompertz_regression",
        "rmst_summary_gomp",
        "one_simulation"
      ),
      envir = environment()
    )
    
    res <- parLapply(cl, X = seq_len(nsim), fun = fun)
    
  } else {
    
    res <- mclapply(
      X = seq_len(nsim),
      FUN = fun,
      mc.cores = n_cores
    )
  }
  
  res
}


############################################################
# 10. Run one full scenario in parallel
############################################################

############################################################
# Auxiliary function: classify regime
############################################################

classify_gompertz_regime <- function(a, eps = 1e-10) {
  
  if (a < -eps) {
    return("defective")
  }
  
  if (abs(a) <= eps) {
    return("exponential limit")
  }
  
  if (a > eps) {
    return("proper")
  }
}

run_one_scenario_parallel <- function(scenario_id,
                                      nsim,
                                      n0, n1,
                                      tau,
                                      alpha0, alpha1,
                                      target_rmst0, target_rmst1,
                                      censoring = c("administrative", "uniform"),
                                      c_max = NULL,
                                      admin_time = NULL,
                                      init = c(alpha0 = -0.10, alpha1 = -0.05,
                                               beta0 = -2.00, beta1 = 0.00),
                                      n_cores = max(1, detectCores() - 1),
                                      base_seed = 12345,
                                      output_dir = "simulation_results") {
  
  censoring <- match.arg(censoring)
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n====================================================\n")
  cat("Running scenario:", scenario_id, "\n")
  cat("n0 =", n0, " n1 =", n1,
      " tau =", tau,
      " target_rmst0 =", target_rmst0,
      " target_rmst1 =", target_rmst1, "\n")
  cat("====================================================\n")
  
  betas <- calibrate_betas_from_rmst(
    target_rmst0 = target_rmst0,
    target_rmst1 = target_rmst1,
    tau = tau,
    alpha0 = alpha0,
    alpha1 = alpha1
  )
  
  beta0 <- betas["beta0"]
  beta1 <- betas["beta1"]
  
  a_z0 <- alpha0
  a_z1 <- alpha0 + alpha1
  
  b_z0 <- exp(beta0)
  b_z1 <- exp(beta0 + beta1)
  
  regime_z0 <- classify_gompertz_regime(a_z0)
  regime_z1 <- classify_gompertz_regime(a_z1)
  
  cure_z0 <- ifelse(a_z0 < 0, exp(b_z0 / a_z0), 0)
  cure_z1 <- ifelse(a_z1 < 0, exp(b_z1 / a_z1), 0)
  
  cat("a(z=0) =", a_z0, " | regime:", regime_z0, "\n")
  cat("a(z=1) =", a_z1, " | regime:", regime_z1, "\n")
  cat("Cure fraction z=0 =", cure_z0, "\n")
  cat("Cure fraction z=1 =", cure_z1, "\n")
  
  true_rmst0 <- rmst_gomp_true(tau, z = 0, alpha0, alpha1, beta0, beta1)
  true_rmst1 <- rmst_gomp_true(tau, z = 1, alpha0, alpha1, beta0, beta1)
  true_diff  <- true_rmst1 - true_rmst0
  true_ratio <- true_rmst1 / true_rmst0
  
  seeds <- base_seed + seq_len(nsim) + 100000 * scenario_id
  
  res_list <- run_parallel_replicates(
    nsim = nsim,
    n_cores = n_cores,
    fun = function(b) {
      one_simulation(
        rep_id = b,
        n0 = n0, n1 = n1,
        tau = tau,
        alpha0 = alpha0, alpha1 = alpha1,
        beta0 = beta0, beta1 = beta1,
        censoring = censoring,
        c_max = c_max,
        admin_time = admin_time,
        init = init,
        seed = seeds[b]
      )
    }
  )
  
  raw_res <- do.call(rbind, res_list)
  
  raw_res$scenario_id <- scenario_id
  raw_res$n0 <- n0
  raw_res$n1 <- n1
  raw_res$tau <- tau
  raw_res$alpha0 <- alpha0
  raw_res$alpha1 <- alpha1
  raw_res$beta0 <- beta0
  raw_res$beta1 <- beta1
  raw_res$a_z0 <- a_z0
  raw_res$a_z1 <- a_z1
  raw_res$regime_z0 <- regime_z0
  raw_res$regime_z1 <- regime_z1
  raw_res$cure_z0 <- cure_z0
  raw_res$cure_z1 <- cure_z1
  raw_res$target_rmst0 <- target_rmst0
  raw_res$target_rmst1 <- target_rmst1
  
  raw_file <- file.path(output_dir, paste0("raw_results_scenario_", scenario_id, ".csv"))
  write.csv(raw_res, raw_file, row.names = FALSE)
  
  valid_res <- subset(raw_res, converged == 1)
  
  perf_alpha0 <- summarize_performance(
    est = valid_res$alpha0_hat,
    se = valid_res$se_alpha0,
    low = valid_res$low_alpha0,
    up = valid_res$up_alpha0,
    truth = alpha0
  )
  perf_alpha0$Measure <- "alpha0"
  
  perf_alpha1 <- summarize_performance(
    est = valid_res$alpha1_hat,
    se = valid_res$se_alpha1,
    low = valid_res$low_alpha1,
    up = valid_res$up_alpha1,
    truth = alpha1
  )
  perf_alpha1$Measure <- "alpha1"
  
  perf_beta0 <- summarize_performance(
    est = valid_res$beta0_hat,
    se = valid_res$se_beta0,
    low = valid_res$low_beta0,
    up = valid_res$up_beta0,
    truth = beta0
  )
  perf_beta0$Measure <- "beta0"
  
  perf_beta1 <- summarize_performance(
    est = valid_res$beta1_hat,
    se = valid_res$se_beta1,
    low = valid_res$low_beta1,
    up = valid_res$up_beta1,
    truth = beta1
  )
  perf_beta1$Measure <- "beta1"
  
  perf_rmst0 <- summarize_performance(
    est = valid_res$rmst0,
    se = valid_res$se_rmst0,
    low = valid_res$low_rmst0,
    up = valid_res$up_rmst0,
    truth = true_rmst0
  )
  perf_rmst0$Measure <- "RMST group 0"
  
  perf_rmst1 <- summarize_performance(
    est = valid_res$rmst1,
    se = valid_res$se_rmst1,
    low = valid_res$low_rmst1,
    up = valid_res$up_rmst1,
    truth = true_rmst1
  )
  perf_rmst1$Measure <- "RMST group 1"
  
  perf_diff <- summarize_performance(
    est = valid_res$diff,
    se = valid_res$se_diff,
    low = valid_res$low_diff,
    up = valid_res$up_diff,
    truth = true_diff
  )
  perf_diff$Measure <- "RMST difference"
  
  perf_ratio <- summarize_performance(
    est = valid_res$ratio,
    se = valid_res$se_ratio,
    low = valid_res$low_ratio,
    up = valid_res$up_ratio,
    truth = true_ratio
  )
  perf_ratio$Measure <- "RMST ratio"
  
  summary_res <- rbind(
    perf_alpha0,
    perf_alpha1,
    perf_beta0,
    perf_beta1,
    perf_rmst0,
    perf_rmst1,
    perf_diff,
    perf_ratio
  )
  
  summary_res <- summary_res[, c(
    "Measure", "Truth", "Mean", "Bias", "EmpSD",
    "MeanSE", "RMSE", "MeanCIWidth", "Coverage"
  )]
  
  summary_res$scenario_id <- scenario_id
  summary_res$n0 <- n0
  summary_res$n1 <- n1
  summary_res$tau <- tau
  summary_res$alpha0 <- alpha0
  summary_res$alpha1 <- alpha1
  summary_res$beta0 <- beta0
  summary_res$beta1 <- beta1
  summary_res$a_z0 <- a_z0
  summary_res$a_z1 <- a_z1
  summary_res$regime_z0 <- regime_z0
  summary_res$regime_z1 <- regime_z1
  summary_res$cure_z0 <- cure_z0
  summary_res$cure_z1 <- cure_z1
  summary_res$target_rmst0 <- target_rmst0
  summary_res$target_rmst1 <- target_rmst1
  summary_res$convergence_rate <- mean(raw_res$converged, na.rm = TRUE)
  summary_res$nsim_requested <- nsim
  summary_res$nsim_converged <- nrow(valid_res)
  
  summary_file <- file.path(output_dir, paste0("summary_scenario_", scenario_id, ".csv"))
  write.csv(summary_res, summary_file, row.names = FALSE)
  
  cat("Finished scenario:", scenario_id, "\n")
  cat("Raw results saved to:", raw_file, "\n")
  cat("Summary saved to:", summary_file, "\n")
  
  return(summary_res)
}

############################################################
# 11. Master function for multiple scenarios and sample sizes
############################################################

run_multiple_scenarios_vary_alpha <- function(nsim = 500,
                                              n_values = c(100, 200, 400),
                                              tau = 22,
                                              scenario_specs,
                                              censoring = c("administrative", "uniform"),
                                              c_max = NULL,
                                              admin_time = 22,
                                              n_cores = max(1, detectCores() - 1),
                                              base_seed = 12345,
                                              output_dir = "simulation_results") {
  
  censoring <- match.arg(censoring)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  required_cols <- c(
    "scenario_name",
    "alpha0",
    "alpha1",
    "target_rmst0",
    "target_rmst1"
  )
  
  if (!all(required_cols %in% names(scenario_specs))) {
    stop(
      "scenario_specs must contain the following columns: ",
      paste(required_cols, collapse = ", ")
    )
  }
  
  all_summaries <- list()
  scenario_counter <- 0
  
  for (n in n_values) {
    
    for (k in seq_len(nrow(scenario_specs))) {
      
      scenario_counter <- scenario_counter + 1
      
      scenario_name <- scenario_specs$scenario_name[k]
      alpha0_k <- scenario_specs$alpha0[k]
      alpha1_k <- scenario_specs$alpha1[k]
      target_rmst0_k <- scenario_specs$target_rmst0[k]
      target_rmst1_k <- scenario_specs$target_rmst1[k]
      
      a0 <- alpha0_k
      a1 <- alpha0_k + alpha1_k
      
      regime0 <- classify_gompertz_regime(a0)
      regime1 <- classify_gompertz_regime(a1)
      
      scenario_label <- paste0(
        scenario_name,
        "_n", n,
        "_alpha0_", round(alpha0_k, 4),
        "_alpha1_", round(alpha1_k, 4),
        "_rmst0_", round(target_rmst0_k, 4),
        "_rmst1_", round(target_rmst1_k, 4)
      )
      
      cat("\n>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>\n")
      cat("CURRENT SCENARIO:", scenario_label, "\n")
      cat("alpha0 =", alpha0_k, "\n")
      cat("alpha1 =", alpha1_k, "\n")
      cat("a(z=0) =", a0, " | regime:", regime0, "\n")
      cat("a(z=1) =", a1, " | regime:", regime1, "\n")
      cat(">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>\n")
      
      init_k <- c(
        alpha0 = alpha0_k,
        alpha1 = alpha1_k,
        beta0 = -2.00,
        beta1 = 0.00
      )
      
      scen_summary <- run_one_scenario_parallel(
        scenario_id = scenario_counter,
        nsim = nsim,
        n0 = n,
        n1 = n,
        tau = tau,
        alpha0 = alpha0_k,
        alpha1 = alpha1_k,
        target_rmst0 = target_rmst0_k,
        target_rmst1 = target_rmst1_k,
        censoring = censoring,
        c_max = c_max,
        admin_time = admin_time,
        init = init_k,
        n_cores = n_cores,
        base_seed = base_seed,
        output_dir = output_dir
      )
      
      scen_summary$scenario_name <- scenario_name
      scen_summary$scenario_label <- scenario_label
      
      all_summaries[[scenario_counter]] <- scen_summary
    }
  }
  
  final_summary <- do.call(rbind, all_summaries)
  
  final_file <- file.path(output_dir, "all_scenarios_summary.csv")
  write.csv(final_summary, final_file, row.names = FALSE)
  
  cat("\n====================================================\n")
  cat("All scenarios finished.\n")
  cat("Final combined summary saved to:\n", final_file, "\n")
  cat("====================================================\n")
  
  return(final_summary)
}

############################################################
# 12. Run
############################################################

#Scenarios

scenario_specs <- data.frame(
  scenario_name = c(
    "Scenario 1",
    "Scenario 2",
    "Scenario 3",
    "Scenario 4",
    "Scenario 5",
    "Scenario 6",
    "Scenario 7",
    "Scenario 8",
    "Scenario 9",
    "Scenario 10"
  ),
  alpha0 = c(
    -0.1726083,
    -0.23,
    -0.1726083,
    -0.45,
    -0.173,
    0.08,
    0.05,
    0.1,
    0.01,
    0.01
  ),
  alpha1 = c(
    -0.1522255,
    -0.27,
    -0.1522255, 
    -0.05,
    0.178,
    0.02,
    0.08,
    0.2,
    -0.07,
    -0.2
    
  ),
  target_rmst0 = c(
    9.6810485,
    5.00368560,
    8.3939800,
    11.777076,
    11.0220549,
    9.318315,
    8.164428,
    13.435452,
    9.485002,
    9.485002
  ),
  target_rmst1 = c(
    10.4996904,
    4.92082219,
    4.6492104,
    15.308237,
    8.4702,
    11.701692,
    13.831556,
    15.264945,
    13.870955,
    11.392516
  )
)



final_results <- run_multiple_scenarios_vary_alpha(
  nsim = 1000,
  n_values = seq(100, 1000, 100),
  tau = 20,
  scenario_specs = scenario_specs,
  censoring = "uniform",
  c_max = 30,
  n_cores = 20,
  base_seed = 2026,
  output_dir = "simulation_results_study1_all_scenarios"
)


#
# final_results

end.time <- Sys.time()
time.taken <- round(end.time-start.time,2)
time.taken





############################
# Plot: Simulation results
############################

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(stringr)

#----------------------------------------------------------
# Read data
#----------------------------------------------------------

res <- read_csv(
  "simulation_results_study1_all_scenarios/all_scenarios_summary.csv",
  show_col_types = FALSE
)

#----------------------------------------------------------
# Define scenario order explicitly
#----------------------------------------------------------

scenario_levels <- paste0("Scenario ", 1:10)

#----------------------------------------------------------
# Create scenario labels
#----------------------------------------------------------

if ("scenario_name" %in% names(res)) {
  
  scenario_lookup <- res %>%
    distinct(
      scenario_name,
      alpha0,
      alpha1,
      beta0,
      beta1,
      target_rmst0,
      target_rmst1
    ) %>%
    mutate(
      Scenario = as.character(scenario_name),
      Scenario = factor(Scenario, levels = scenario_levels)
    ) %>%
    arrange(Scenario)
  
  res_plot_base <- res %>%
    left_join(
      scenario_lookup,
      by = c(
        "scenario_name",
        "alpha0",
        "alpha1",
        "beta0",
        "beta1",
        "target_rmst0",
        "target_rmst1"
      )
    ) %>%
    mutate(
      Scenario = factor(Scenario, levels = scenario_levels)
    )
  
} else {
  
  scenario_lookup <- res %>%
    distinct(
      alpha0,
      alpha1,
      beta0,
      beta1,
      target_rmst0,
      target_rmst1
    ) %>%
    mutate(
      Scenario = paste0("Scenario ", row_number()),
      Scenario = factor(Scenario, levels = scenario_levels)
    ) %>%
    arrange(Scenario)
  
  res_plot_base <- res %>%
    left_join(
      scenario_lookup,
      by = c(
        "alpha0",
        "alpha1",
        "beta0",
        "beta1",
        "target_rmst0",
        "target_rmst1"
      )
    ) %>%
    mutate(
      Scenario = factor(Scenario, levels = scenario_levels)
    )
}

#----------------------------------------------------------
# Keep only scenarios present in the data
#----------------------------------------------------------

scenario_levels_present <- levels(droplevels(res_plot_base$Scenario))

res_plot_base <- res_plot_base %>%
  mutate(
    Scenario = factor(Scenario, levels = scenario_levels_present)
  )

#----------------------------------------------------------
# Function to prepare data
#----------------------------------------------------------

prepare_plot_data <- function(measure_sel) {
  
  res_plot_base %>%
    filter(Measure == measure_sel) %>%
    select(
      Scenario,
      n0,
      Bias,
      RMSE,
      Coverage,
      alpha0,
      alpha1,
      beta0,
      beta1,
      target_rmst0,
      target_rmst1
    ) %>%
    pivot_longer(
      cols = c(Bias, RMSE, Coverage),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    mutate(
      Metric = recode(Metric, Coverage = "CP95%"),
      Metric = factor(Metric, levels = c("Bias", "RMSE", "CP95%")),
      Scenario = factor(Scenario, levels = scenario_levels_present)
    ) %>%
    filter(!is.na(Value))
}

#----------------------------------------------------------
# Reference lines
#----------------------------------------------------------

ref_lines <- data.frame(
  Metric = factor(
    c("Bias", "CP95%", "CP95%"),
    levels = c("Bias", "RMSE", "CP95%")
  ),
  yint = c(0, 0.936, 0.964)
)

#----------------------------------------------------------
# Prepare data for RMST difference and RMST ratio
#----------------------------------------------------------

plot_dat1 <- prepare_plot_data("RMST difference")
plot_dat2 <- prepare_plot_data("RMST ratio")

#----------------------------------------------------------
# Line types and shapes in the exact scenario order
#----------------------------------------------------------

n_scen <- length(scenario_levels_present)

linetype_values <- rep(
  c("solid", "dashed", "dotted", "dotdash", "longdash",
    "twodash", "solid", "dashed", "dotted", "dotdash"),
  length.out = n_scen
)

shape_values <- rep(
  c(15, 16, 17, 18, 0, 1, 2, 5, 6, 8),
  length.out = n_scen
)

names(linetype_values) <- scenario_levels_present
names(shape_values) <- scenario_levels_present

#----------------------------------------------------------
# Function to create plot
#----------------------------------------------------------

make_plot <- function(plot_dat, title_text) {
  
  ggplot(
    plot_dat,
    aes(
      x = n0,
      y = Value,
      group = Scenario,
      color = Scenario,
      linetype = Scenario,
      shape = Scenario
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    geom_hline(
      data = ref_lines,
      aes(yintercept = yint),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.6,
      color = "grey35"
    ) +
    facet_wrap(
      ~ Metric,
      scales = "free_y",
      ncol = 3
    ) +
    scale_x_continuous(
      breaks = sort(unique(plot_dat$n0))
    ) +
    scale_linetype_manual(
      values = linetype_values,
      breaks = scenario_levels_present,
      drop = FALSE
    ) +
    scale_shape_manual(
      values = shape_values,
      breaks = scenario_levels_present,
      drop = FALSE
    ) +
    scale_color_discrete(
      breaks = scenario_levels_present,
      drop = FALSE
    ) +
    labs(
      x = "Sample size per group (n)",
      y = NULL,
      color = NULL,
      linetype = NULL,
      shape = NULL,
      title = title_text
    ) +
    theme_bw(base_size = 18) +
    theme(
      axis.text.x = element_text(angle = 55, hjust = 1),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      panel.grid.minor = element_blank()
    )
}

#----------------------------------------------------------
# Plots
#----------------------------------------------------------

p1 <- make_plot(plot_dat1, "RMST difference") 

ggsave(
  filename = "Simulation_study1_all_scenarios_Gompertz_RMST_difference.pdf",
  plot = p1,
  width = 12,
  height = 6
)


p1 <- make_plot(plot_dat1, "RMST difference") +
  theme(legend.position = "none")


p2 <- make_plot(plot_dat2, "RMST ratio")

ggsave(
  filename = "Simulation_study1_all_scenarios_Gompertz_RMST_ratio.pdf",
  plot = p2,
  width = 12,
  height = 6
)

#----------------------------------------------------------
# Combined plot
#----------------------------------------------------------

combined_plot <- p1 / p2

print(combined_plot)

#----------------------------------------------------------
# Save figure
#----------------------------------------------------------


ggsave(
  filename = "Simulation_study1_all_scenarios_Gompertz_RMST.pdf",
  plot = combined_plot,
  width = 12,
  height = 10
)




#----------------------------------------------------------
# Fixed parameter values from the simulation study
#----------------------------------------------------------

############################
# Plot S(t), h(t) and HR(t)
# using the parameter values from the simulated scenarios
############################

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)

#----------------------------------------------------------
# Read simulation summary
#----------------------------------------------------------

res <- read_csv(
  "simulation_results_study1_all_scenarios/all_scenarios_summary.csv",
  show_col_types = FALSE
)

#----------------------------------------------------------
# Use tau from the simulation results
# If you want to force tau = 20, replace this line by: tau <- 20
#----------------------------------------------------------

tau <- unique(res$tau)[1]

#----------------------------------------------------------
# Extract one row per scenario with the true parameters
#----------------------------------------------------------

if ("scenario_name" %in% names(res)) {
  
  scenarios_par <- res %>%
    filter(Measure == "RMST difference") %>%
    distinct(
      scenario_name,
      alpha0,
      alpha1,
      beta0,
      beta1,
      target_rmst0,
      target_rmst1
    ) %>%
    mutate(
      Scenario = scenario_name,
      scenario_id = readr::parse_number(Scenario)
    ) %>%
    arrange(scenario_id)
  
} else {
  
  scenarios_par <- res %>%
    filter(Measure == "RMST difference") %>%
    distinct(
      alpha0,
      alpha1,
      beta0,
      beta1,
      target_rmst0,
      target_rmst1
    ) %>%
    arrange(alpha0, alpha1, target_rmst0, target_rmst1) %>%
    mutate(
      scenario_id = row_number(),
      Scenario = paste0("Scenario ", scenario_id)
    )
}

#----------------------------------------------------------
# Order scenarios correctly
#----------------------------------------------------------

scenario_levels <- scenarios_par %>%
  arrange(scenario_id) %>%
  pull(Scenario)

scenarios_par <- scenarios_par %>%
  mutate(
    Scenario = factor(Scenario, levels = scenario_levels)
  )

print(scenarios_par)

#----------------------------------------------------------
# Time grid
#----------------------------------------------------------

time_grid <- seq(0, tau, length.out = 500)

#----------------------------------------------------------
# Build plotting dataset
#----------------------------------------------------------

plot_dat <- scenarios_par %>%
  mutate(
    a_group0 = alpha0,
    a_group1 = alpha0 + alpha1,
    rmst_lab = paste0(
      "RMST (Group 0) = ", sprintf("%.3f", target_rmst0),
      ", RMST (Group 1) = ", sprintf("%.3f", target_rmst1)
    ),
    alpha_lab = paste0(
      "a(0) = ", sprintf("%.3f", a_group0),
      ", a(1) = ", sprintf("%.3f", a_group1)
    ),
    facet_lab = paste0(
      as.character(Scenario), "\n",
      rmst_lab
      # "\n", alpha_lab
    )
  ) %>%
  mutate(
    facet_lab = factor(facet_lab, levels = unique(facet_lab[order(scenario_id)]))
  ) %>%
  mutate(
    data = pmap(
      list(alpha0, alpha1, beta0, beta1),
      function(alpha0, alpha1, beta0, beta1) {
        
        tibble(
          t = rep(time_grid, 2),
          z = rep(c(0, 1), each = length(time_grid))
        ) %>%
          mutate(
            Group = factor(
              z,
              levels = c(0, 1),
              labels = c("Group 0", "Group 1")
            ),
            S = map2_dbl(
              t, z,
              ~ surv_gomp(
                t = .x,
                z = .y,
                alpha0 = alpha0,
                alpha1 = alpha1,
                beta0 = beta0,
                beta1 = beta1
              )
            ),
            h = map2_dbl(
              t, z,
              ~ haz_gomp(
                t = .x,
                z = .y,
                alpha0 = alpha0,
                alpha1 = alpha1,
                beta0 = beta0,
                beta1 = beta1
              )
            )
          )
      }
    )
  ) %>%
  unnest(data)

#----------------------------------------------------------
# Survival plot with shaded RMST area up to tau
#----------------------------------------------------------

p_surv <- ggplot(plot_dat, aes(x = t, y = S)) +
  geom_area(
    aes(fill = Group),
    alpha = 0.20,
    position = "identity"
  ) +
  geom_line(
    aes(color = Group, linetype = Group),
    linewidth = 1
  ) +
  geom_vline(
    xintercept = tau,
    linetype = 2
  ) +
  facet_wrap(~ facet_lab, ncol = 2) +
  coord_cartesian(xlim = c(0, tau), ylim = c(0, 1)) +
  labs(
    x = "Time",
    y = "Survival function",
    color = NULL,
    fill = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

#----------------------------------------------------------
# Hazard plot
#----------------------------------------------------------

p_haz <- ggplot(
  plot_dat,
  aes(x = t, y = h, color = Group, linetype = Group)
) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ facet_lab, ncol = 2) +
  coord_cartesian(xlim = c(0, tau)) +
  labs(
    x = "Time",
    y = "Hazard function",
    color = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

#----------------------------------------------------------
# HR(t) dataset
#----------------------------------------------------------

plot_hr <- plot_dat %>%
  select(Scenario, scenario_id, facet_lab, t, Group, h) %>%
  pivot_wider(
    names_from = Group,
    values_from = h
  ) %>%
  mutate(
    HR = `Group 1` / `Group 0`
  )

#----------------------------------------------------------
# HR(t) plot
#----------------------------------------------------------

p_hr <- ggplot(
  plot_hr,
  aes(x = t, y = HR)
) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 1, linetype = 2) +
  facet_wrap(~ facet_lab, ncol = 2) +
  coord_cartesian(xlim = c(0, tau)) +
  labs(
    x = "Time",
    y = "HR(t)"
  ) +
  theme_bw(base_size = 18) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

#----------------------------------------------------------
# Print plots
#----------------------------------------------------------

p_surv
p_haz
p_hr

#----------------------------------------------------------
# Save plots
#----------------------------------------------------------

ggsave(
  filename = "plot_survival_simulation_study1_all_scenarios.pdf",
  plot = p_surv,
  width = 12,
  height = 15
)

ggsave(
  filename = "plot_hazard_function_simulation_study1_all_scenarios.pdf",
  plot = p_haz,
  width = 12,
  height = 14
)

ggsave(
  filename = "plot_hr_simulation_study1_all_scenarios.pdf",
  plot = p_hr,
  width = 12,
  height = 14
)

