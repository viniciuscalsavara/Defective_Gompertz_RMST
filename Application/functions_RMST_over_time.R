############################################################
# RMST curve as a function of tau for the colorectal cancer
# application — Defective Gompertz vs Kaplan-Meier
############################################################

library(numDeriv)
library(survival)
library(survRM2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# ----------------------------------------------------------
# 1. Fitted parameters from the application (unadjusted)
#    (Table 3 of the paper)
# ----------------------------------------------------------

theta_hat <- fit_gomp$coefficients

# Variance-covariance matrix from the application
# Replace with your actual vcov from the fitted model
vcov_hat <-vcov_mat

# ----------------------------------------------------------
# 2. Core Gompertz functions
# ----------------------------------------------------------

surv_gomp <- function(t, z, alpha0, alpha1, beta0, beta1,
                      eps = 1e-10) {
  a <- alpha0 + alpha1 * z
  b <- exp(beta0 + beta1 * z)
  if (abs(a) < eps) exp(-b * t)
  else              exp(-(b / a) * expm1(a * t))
}

rmst_gomp <- function(tau, z, theta) {
  integrate(
    f = function(tt) {
      sapply(tt, function(u) {
        surv_gomp(u, z = z,
                  alpha0 = theta[1], alpha1 = theta[2],
                  beta0  = theta[3], beta1  = theta[4])
      })
    },
    lower = 0, upper = tau,
    rel.tol = 1e-10, subdivisions = 1000
  )$value
}

# ----------------------------------------------------------
# 3. RMST curve and CIs via delta method — Gompertz
# ----------------------------------------------------------

rmst_curve_gomp <- function(tau_grid, theta, vcov_mat) {
  
  results <- lapply(tau_grid, function(tau) {
    
    # Point estimates
    rmst0 <- rmst_gomp(tau, z = 0, theta)
    rmst1 <- rmst_gomp(tau, z = 1, theta)
    
    # Gradients
    grad0 <- numDeriv::grad(
      function(th) rmst_gomp(tau, z = 0, th), theta)
    grad1 <- numDeriv::grad(
      function(th) rmst_gomp(tau, z = 1, th), theta)
    
    # Difference: Δ(τ) = RMST1 - RMST0
    diff_est  <- rmst1 - rmst0
    grad_diff <- grad1 - grad0
    se_diff   <- sqrt(as.numeric(
      t(grad_diff) %*% vcov_mat %*% grad_diff))
    
    # Ratio: R(τ) = RMST1 / RMST0 — inference on log scale
    ratio_est      <- rmst1 / rmst0
    log_ratio_est  <- log(ratio_est)
    grad_log_ratio <- grad1 / rmst1 - grad0 / rmst0
    se_log_ratio   <- sqrt(as.numeric(
      t(grad_log_ratio) %*% vcov_mat %*% grad_log_ratio))
    
    data.frame(
      tau       = tau,
      # Group-specific RMST
      rmst0     = rmst0,
      rmst1     = rmst1,
      se_rmst0  = sqrt(as.numeric(t(grad0) %*% vcov_mat %*% grad0)),
      se_rmst1  = sqrt(as.numeric(t(grad1) %*% vcov_mat %*% grad1)),
      # Difference
      diff      = diff_est,
      se_diff   = se_diff,
      low_diff  = diff_est - 1.96 * se_diff,
      up_diff   = diff_est + 1.96 * se_diff,
      # Ratio
      ratio     = ratio_est,
      low_ratio = exp(log_ratio_est - 1.96 * se_log_ratio),
      up_ratio  = exp(log_ratio_est + 1.96 * se_log_ratio)
    )
  })
  
  bind_rows(results)
}

# ----------------------------------------------------------
# 4. RMST curve — Kaplan-Meier
#    Requires the actual dataset (time, delta, z)
# ----------------------------------------------------------
rmst_curve_km <- function(tau_grid, time, delta, z) {
  
  results <- lapply(tau_grid, function(tau) {
    
    tau_max <- min(max(time[z == 0]), max(time[z == 1]))
    if (tau > tau_max) {
      return(data.frame(
        tau       = tau,
        rmst0     = NA_real_, rmst1    = NA_real_,
        diff      = NA_real_,
        low_diff  = NA_real_, up_diff  = NA_real_,
        ratio     = NA_real_,
        low_ratio = NA_real_, up_ratio = NA_real_
      ))
    }
    
    fit <- tryCatch(
      survRM2::rmst2(time = time, status = delta,
                     arm = z, tau = tau, alpha = 0.05),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      return(data.frame(
        tau       = tau,
        rmst0     = NA_real_, rmst1    = NA_real_,
        diff      = NA_real_,
        low_diff  = NA_real_, up_diff  = NA_real_,
        ratio     = NA_real_,
        low_ratio = NA_real_, up_ratio = NA_real_
      ))
    }
    
    unadj <- fit$unadjusted.result
    
    # --------------------------------------------------
    # Grep EXPLICITO: ancora em "RMST" no inicio da linha
    # para nao capturar linhas de RMTL
    # --------------------------------------------------
    row_diff  <- grep("^RMST.*\\(arm=1\\)-\\(arm=0\\)",
                      rownames(unadj))
    row_ratio <- grep("^RMST.*\\(arm=1\\)/\\(arm=0\\)",
                      rownames(unadj))
    
    # Protecao: se nao encontrou exatamente 1 linha, retorna NA
    if (length(row_diff) != 1 || length(row_ratio) != 1) {
      warning("tau = ", tau,
              ": nao foi possivel identificar linhas RMST univocamente.")
      return(data.frame(
        tau       = tau,
        rmst0     = NA_real_, rmst1    = NA_real_,
        diff      = NA_real_,
        low_diff  = NA_real_, up_diff  = NA_real_,
        ratio     = NA_real_,
        low_ratio = NA_real_, up_ratio = NA_real_
      ))
    }
    
    data.frame(
      tau       = tau,
      rmst0     = fit$RMST.arm0$result[1, "Est."],
      rmst1     = fit$RMST.arm1$result[1, "Est."],
      diff      = unadj[row_diff,  "Est."],
      low_diff  = unadj[row_diff,  "lower .95"],
      up_diff   = unadj[row_diff,  "upper .95"],
      ratio     = unadj[row_ratio, "Est."],
      low_ratio = unadj[row_ratio, "lower .95"],
      up_ratio  = unadj[row_ratio, "upper .95"]
    )
  })
  
  bind_rows(results)
}


rmst_curve_km_direct <- function(tau_grid, time, delta, z) {
  
  fit0 <- survfit(Surv(time, delta) ~ 1,
                  data = data.frame(time  = time[z == 0],
                                    delta = delta[z == 0]))
  fit1 <- survfit(Surv(time, delta) ~ 1,
                  data = data.frame(time  = time[z == 1],
                                    delta = delta[z == 1]))
  
  integrate_km <- function(fit, tau) {
    t_km <- c(0, fit$time)
    s_km <- c(1, fit$surv)
    idx  <- t_km <= tau
    if (!any(idx)) return(0)
    last_s <- s_km[max(which(idx))]
    t_km   <- c(t_km[idx], tau)
    s_km   <- c(s_km[idx], last_s)
    sum(diff(t_km) * s_km[-length(s_km)])
  }
  
  se_km_greenwood <- function(fit, tau) {
    tryCatch({
      idx  <- fit$time <= tau & fit$n.event > 0
      if (!any(idx)) return(0)
      t_ev <- fit$time[idx];    s_ev <- fit$surv[idx]
      d_ev <- fit$n.event[idx]; n_ev <- fit$n.risk[idx]
      ok   <- d_ev > 0 & n_ev > d_ev
      if (!any(ok)) return(NA_real_)
      t_ev <- t_ev[ok]; s_ev <- s_ev[ok]
      d_ev <- d_ev[ok]; n_ev <- n_ev[ok]
      greenwood_terms <- d_ev / (n_ev * (n_ev - d_ev))
      weights <- sapply(seq_along(t_ev), function(j) {
        idx_after <- fit$time > t_ev[j] & fit$time <= tau
        t_after   <- c(t_ev[j], fit$time[idx_after], tau)
        s_vals    <- fit$surv[fit$time > t_ev[j] & fit$time <= tau]
        idx_last  <- which(fit$time <= tau)
        s_last    <- if (length(idx_last) > 0)
          fit$surv[max(idx_last)] else s_ev[j]
        s_after   <- c(s_ev[j], s_vals, s_last)
        n_seg     <- min(length(t_after), length(s_after)) - 1
        if (n_seg <= 0) return(0)
        sum(diff(t_after[1:(n_seg+1)]) * s_after[1:n_seg])
      })
      sqrt(max(sum(weights^2 * greenwood_terms), 0))
    }, error = function(e) NA_real_)
  }
  
  # Usa ultimo tempo observado (nao apenas eventos)
  tau_max <- min(max(time[z == 0]), max(time[z == 1]))
  
  results <- lapply(tau_grid, function(tau) {
    
    if (tau > tau_max) {
      return(data.frame(
        tau = tau,
        rmst0 = NA_real_, se_rmst0 = NA_real_,
        rmst1 = NA_real_, se_rmst1 = NA_real_,
        diff = NA_real_, low_diff = NA_real_, up_diff = NA_real_,
        ratio = NA_real_, low_ratio = NA_real_, up_ratio = NA_real_
      ))
    }
    
    r0  <- integrate_km(fit0, tau)
    r1  <- integrate_km(fit1, tau)
    se0 <- se_km_greenwood(fit0, tau)
    se1 <- se_km_greenwood(fit1, tau)
    
    diff_est     <- r1 - r0
    ratio_est    <- r1 / r0
    log_ratio    <- log(ratio_est)
    
    se_diff      <- if (!anyNA(c(se0, se1)))
      sqrt(se0^2 + se1^2)       else NA_real_
    se_log_ratio <- if (!anyNA(c(se0, se1)))
      sqrt((se0/r0)^2 + (se1/r1)^2) else NA_real_
    
    data.frame(
      tau       = tau,
      rmst0     = r0,    se_rmst0  = se0,
      rmst1     = r1,    se_rmst1  = se1,
      diff      = diff_est,
      low_diff  = if (!is.na(se_diff))
        diff_est - 1.96 * se_diff  else NA_real_,
      up_diff   = if (!is.na(se_diff))
        diff_est + 1.96 * se_diff  else NA_real_,
      ratio     = ratio_est,
      low_ratio = if (!is.na(se_log_ratio))
        exp(log_ratio - 1.96 * se_log_ratio) else NA_real_,
      up_ratio  = if (!is.na(se_log_ratio))
        exp(log_ratio + 1.96 * se_log_ratio) else NA_real_
    )
  })
  
  bind_rows(results)
}



# ----------------------------------------------------------
# 7. Plot: RMST difference as function of tau
# ----------------------------------------------------------

plot_rmst_diff_curve <- function(curve_gomp, curve_km = NULL) {
  
  dat_plot <- curve_gomp %>%
    mutate(Method = "Defective Gompertz")
  
  if (!is.null(curve_km)) {
    dat_plot <- bind_rows(
      dat_plot,
      curve_km %>% mutate(Method = "Kaplan-Meier")
    )
  }
  
  method_colors <- c(
    "Defective Gompertz" = "#E41A1C",
    "Kaplan-Meier"       = "#377EB8"
  )
  
  ggplot(dat_plot, aes(x = tau, y = diff,
                       color = Method, fill = Method)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey40", linewidth = 0.7) +
    geom_ribbon(aes(ymin = low_diff, ymax = up_diff),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    scale_color_manual(values = method_colors) +
    scale_fill_manual(values = method_colors) +
    annotate(
      "text",
      x = 17, y = -0.05,
      label = "Chemo+Radio better",
      size = 3.5, color = "grey40", hjust = 0
    ) +
    annotate(
      "text",
      x = 17, y = 0.05,
      label = "Chemo or Radio better",
      size = 3.5, color = "grey40", hjust = 0
    ) +
    labs(
      x     = expression(paste("Restriction time ", tau, " (years)")),
      y     = expression(paste("RMST difference ", Delta(tau),
                               " (years)")),
      color = NULL, fill = NULL,
      title = ""
    ) +
    theme_bw(base_size = 18) +
    theme(
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )
}

# ----------------------------------------------------------
# 8. Plot: RMST ratio as function of tau
# ----------------------------------------------------------

plot_rmst_ratio_curve <- function(curve_gomp, curve_km = NULL) {
  
  dat_plot <- curve_gomp %>%
    mutate(Method = "Defective Gompertz")
  
  if (!is.null(curve_km)) {
    dat_plot <- bind_rows(
      dat_plot,
      curve_km %>% mutate(Method = "Kaplan-Meier")
    )
  }
  
  method_colors <- c(
    "Defective Gompertz" = "#E41A1C",
    "Kaplan-Meier"       = "#377EB8"
  )
  
  ggplot(dat_plot, aes(x = tau, y = ratio,
                       color = Method, fill = Method)) +
    geom_hline(yintercept = 1, linetype = "dashed",
               color = "grey40", linewidth = 0.7) +
    geom_ribbon(aes(ymin = low_ratio, ymax = up_ratio),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    scale_color_manual(values = method_colors) +
    scale_fill_manual(values = method_colors) +
    annotate(
      "text",
      x = 1, y = 0.9925,
      label = "Chemo+Radio better",
      size = 3.5, color = "grey40", hjust = 0
    ) +
    annotate(
      "text",
      x = 1, y = 1.0075,
      label = "Chemo or Radio better",
      size = 3.5, color = "grey40", hjust = 0
    ) +
    labs(
      x     = expression(paste("Restriction time ", tau, " (years)")),
      y     = expression(paste("RMST ratio ", R(tau))),
      color = NULL, fill = NULL,
      title = ""
    ) +
    theme_bw(base_size = 18) +
    theme(
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )
}


# ----------------------------------------------------------
# 5. Compute curves
#    Replace `time`, `delta`, `z` with your actual data vectors
# ----------------------------------------------------------

tau_grid <- seq(0.5, 20, by = 0.1)   # fine grid

curve_gomp <- rmst_curve_gomp(
  tau_grid = tau_grid,
  theta    = theta_hat,
  vcov_mat = vcov_hat
)




# Uncomment when running with the actual dataset:
curve_km <- rmst_curve_km(
  tau_grid = tau_grid,
  time     = df2$time,
  delta    = df2$delta,
  z        = df2$z
)


km_est<-cbind(curve_km$diff,curve_km$low_diff,curve_km$up_diff)
gomp_est<-cbind(curve_gomp$diff,curve_gomp$low_diff,curve_gomp$up_diff)
gomp_est[80:123,]
tau_grid[80:123]
# Amplitude = upper - lower
km_width   <- curve_km$up_diff   - curve_km$low_diff
gomp_width <- curve_gomp$up_diff - curve_gomp$low_diff

# Tabela comparativa
comparison <- data.frame(
  tau        = curve_gomp$tau,
  km_width   = km_width,
  gomp_width = gomp_width,
  wider      = ifelse(km_width > gomp_width, "KM", 
               ifelse(gomp_width > km_width, "Gompertz", "Equal"))
)

print(comparison)
# curve_km <- rmst_curve_km_direct(
#   tau_grid = tau_grid,
#   time     = df2$time,
#   delta    = df2$delta,
#   z        = df2$z
# )

# ----------------------------------------------------------
# 6. Combine for plotting
# ----------------------------------------------------------

curve_gomp$Method <- "Defective Gompertz"
curve_km$Method   <- "Kaplan-Meier"
curve_all <- bind_rows(curve_gomp, curve_km)


# ----------------------------------------------------------
# 9. Combined figure
# ----------------------------------------------------------

p_diff  <- plot_rmst_diff_curve(curve_gomp)
p_ratio <- plot_rmst_ratio_curve(curve_gomp)

combined <- p_diff / p_ratio
combined
# 


ggsave(
  filename = "rmst_diff_curve_application.pdf",
  plot     = p_diff,
  width    = 9,
  height   = 6
)

ggsave(
  filename = "rmst_ratio_curve_application.pdf",
  plot     = p_ratio,
  width    = 9,
  height   = 6
)


ggsave(
  filename = "rmst_curve_application.pdf",
  plot     = combined,
  width    = 10,
  height   = 10
)






# ----------------------------------------------------------
# Passo 5: Plote as duas curvas juntas
# ----------------------------------------------------------

p_diff  <- plot_rmst_diff_curve(curve_gomp, curve_km)
p_ratio <- plot_rmst_ratio_curve(curve_gomp, curve_km)

combined <- p_diff / p_ratio
combined

ggsave(
  filename = "rmst_diff_curve_Gompertz_and_KM_application.pdf",
  plot     = p_diff,
  width    = 9,
  height   = 6
)


ggsave(
  filename = "rmst_ratio_curve_Gompertz_and_KM_application.pdf",
  plot     = p_ratio,
  width    = 9,
  height   = 6
)

ggsave(
  filename = "rmst_curve_Gompertz_and_KM_application.pdf",
  plot     = combined,
  width    = 10,
  height   = 10
)

