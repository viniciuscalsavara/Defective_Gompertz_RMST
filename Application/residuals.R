#########################################################
## Randomized quantile residuals
#########################################################

RQ.res <- function(Spop, delta, seed = 123, eps = 1e-10) {
  
  if (length(Spop) != length(delta)) {
    stop("'Spop' and 'delta' must have the same length.")
  }
  
  set.seed(seed)
  
  # Fitted CDF at observed time
  Fhat <- 1 - Spop
  
  # For observed events: U = Fhat
  # For censored observations: U ~ Uniform(Fhat, 1)
  u <- ifelse(
    delta == 1,
    Fhat,
    runif(length(Fhat), min = Fhat, max = 1)
  )
  
  # Avoid Inf values from qnorm(0) or qnorm(1)
  u <- pmin(pmax(u, eps), 1 - eps)
  
  qnorm(u)
}



#########################################################
## QQ plot with simulation envelope
#########################################################

envelopeDS <- function(x, nsim = 1000, conf = 0.95, seed = 123) {
  
  set.seed(seed)
  
  x <- x[is.finite(x)]
  n <- length(x)
  
  d_obs <- sort(x)
  xq <- qnorm(ppoints(n))
  
  Xsim <- matrix(rnorm(nsim * n), nrow = nsim, ncol = n)
  Xsim_sort <- t(apply(Xsim, 1, sort))
  
  alpha <- (1 - conf) / 2
  
  lower <- apply(Xsim_sort, 2, quantile, probs = alpha)
  upper <- apply(Xsim_sort, 2, quantile, probs = 1 - alpha)
  median <- apply(Xsim_sort, 2, median)
  
  ylim <- range(d_obs, lower, upper, na.rm = TRUE)
  
  plot(
    xq, d_obs,
    xlab = "Theoretical N(0,1) quantiles",
    ylab = "Normalized randomized quantile residuals",
    pch = 20,
    ylim = ylim,
    las = 1,
    bty = "n"
  )
  
  lines(xq, lower, lty = 2, lwd = 2)
  lines(xq, median, lty = 1, lwd = 2)
  lines(xq, upper, lty = 2, lwd = 2)
  abline(0, 1, lty = 3, lwd = 2)
}






library(ggplot2)

envelopeDS_ggplot <- function(x,
                              nsim = 1000,
                              conf = 0.95,
                              seed = 123,
                              same_axis_range = TRUE,
                              axis_limits = NULL,
                              axis_by = 1) {
  
  set.seed(seed)
  
  x <- x[is.finite(x)]
  n <- length(x)
  
  # Observed sorted residuals
  d_obs <- sort(x)
  
  # Theoretical N(0,1) quantiles
  xq <- qnorm(ppoints(n))
  
  # Simulated normal residuals for envelope
  Xsim <- matrix(rnorm(nsim * n), nrow = nsim, ncol = n)
  Xsim_sort <- t(apply(Xsim, 1, sort))
  
  alpha <- (1 - conf) / 2
  
  lower  <- apply(Xsim_sort, 2, quantile, probs = alpha)
  upper  <- apply(Xsim_sort, 2, quantile, probs = 1 - alpha)
  median <- apply(Xsim_sort, 2, median)
  
  plot_data <- data.frame(
    theoretical = xq,
    observed = d_obs,
    lower = lower,
    upper = upper,
    median = median
  )
  
  # Axis limits
  if (is.null(axis_limits)) {
    
    if (same_axis_range) {
      lim <- range(
        plot_data$theoretical,
        plot_data$observed,
        plot_data$lower,
        plot_data$upper,
        na.rm = TRUE
      )
      
      lim <- c(
        floor(lim[1]),
        ceiling(lim[2])
      )
      
    } else {
      lim_x <- range(plot_data$theoretical, na.rm = TRUE)
      lim_y <- range(
        plot_data$observed,
        plot_data$lower,
        plot_data$upper,
        na.rm = TRUE
      )
      
      lim_x <- c(floor(lim_x[1]), ceiling(lim_x[2]))
      lim_y <- c(floor(lim_y[1]), ceiling(lim_y[2]))
    }
    
  } else {
    
    if (length(axis_limits) != 2) {
      stop("'axis_limits' must be a numeric vector of length 2, for example c(-5, 5).")
    }
    
    lim <- axis_limits
  }
  
  # Plot
  p <- ggplot(plot_data, aes(x = theoretical)) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      alpha = 0.25
    ) +
    geom_point(
      aes(y = observed),
      size = 0.6,
      alpha = 0.6
    ) +
    geom_line(
      aes(y = median),
      linewidth = 0.8,
      linetype = "solid"
    ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    labs(
      x = "Theoretical N(0,1) quantiles",
      y = "Normalized randomized quantile residuals"
    ) +
    theme_bw(base_size = 22) +
    theme(
      #axis.text = element_text(size = 12),
      #axis.title = element_text(size = 14),
      axis.title.x = element_text(size = 22),
      axis.title.y = element_text(size = 22),
      axis.text.x  = element_text(size = 22),
      axis.text.y  = element_text(size = 22),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  if (same_axis_range || !is.null(axis_limits)) {
    
    p <- p +
      scale_x_continuous(
        limits = lim,
        breaks = seq(lim[1], lim[2], by = axis_by)
      ) +
      scale_y_continuous(
        limits = lim,
        breaks = seq(lim[1], lim[2], by = axis_by)
      )# +
     # coord_equal()
    
  } else {
    
    p <- p +
      scale_x_continuous(
        limits = lim_x,
        breaks = seq(lim_x[1], lim_x[2], by = axis_by)
      ) +
      scale_y_continuous(
        limits = lim_y,
        breaks = seq(lim_y[1], lim_y[2], by = axis_by)
      )
  }
  
  p
}
