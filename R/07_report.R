# Full historical and forecast decomposition report
# Requires ggplot2 and gridExtra.

report_full <- function(decomp, pred_decomp, time = NULL, future_time = NULL) {
  
  n <- length(decomp$estimate)
  h <- length(pred_decomp$predict)
  
  if (is.null(time)) {
    time <- seq_len(n)
  }
  
  if (is.null(future_time)) {
    future_time <- max(time) + seq_len(h)
  }
  
  all_time <- c(time, future_time)
  
  #Prediction intervals
  if (!is.null(pred_decomp$PI_MC)) {
    
    PI_min <- pred_decomp$PI_MC$min
    PI_max <- pred_decomp$PI_MC$max
    PI_label <- "Monte Carlo PI"
    
  } else if (!is.null(pred_decomp$PI)) {
    
    PI_min <- pred_decomp$PI$min
    PI_max <- pred_decomp$PI$max
    PI_label <- "Analytical PI"
    
  } else {
    
    PI_min <- rep(NA, h)
    PI_max <- rep(NA, h)
    PI_label <- NULL
  }
  
  #Decomposition data
  df <- data.frame(
    time = all_time,
    spline = c(decomp$spline, pred_decomp$spline),
    constant = c(decomp$constant, pred_decomp$constant),
    seasonality = c(decomp$seasonality, pred_decomp$seasonality),
    observed = c(
      as.numeric(decomp$estimate) + as.numeric(decomp$errors),
      rep(NA, h)
    ),
    fit = c(as.numeric(decomp$estimate), rep(NA, h)),
    forecast = c(rep(NA, n), as.numeric(pred_decomp$predict)),
    PI_min = c(rep(NA, n), as.numeric(PI_min)),
    PI_max = c(rep(NA, n), as.numeric(PI_max))
  )
  
  #Individual spline contributions
  spline_all <- rbind(
    decomp$spline_components,
    pred_decomp$spline_components
  )
  
  if (is.null(colnames(spline_all))) {
    colnames(spline_all) <- paste0("X", seq_len(ncol(spline_all)))
  }
  
  df_spline <- data.frame(
    time = rep(all_time, times = ncol(spline_all)),
    component = rep(colnames(spline_all), each = length(all_time)),
    contribution = as.vector(spline_all)
  )
  
  #Individual Fourier harmonics
  fourier_all <- rbind(
    decomp$fourier_components,
    pred_decomp$fourier_components
  )
  
  if (is.null(colnames(fourier_all))) {
    colnames(fourier_all) <- paste0("Frequency_", seq_len(ncol(fourier_all)))
  }
  
  df_fourier <- data.frame(
    time = rep(all_time, times = ncol(fourier_all)),
    component = rep(colnames(fourier_all), each = length(all_time)),
    contribution = as.vector(fourier_all)
  )
  
  #Colors
  spline_colors <- setNames(
    grDevices::hcl.colors(ncol(spline_all), "Dark 3"),
    colnames(spline_all)
  )
  
  fourier_colors <- if (ncol(fourier_all) > 0) {
    setNames(
      grDevices::hcl.colors(ncol(fourier_all), "Dark 3"),
      colnames(fourier_all)
    )
  } else {
    NULL
  }
  
  #1. Total spline contribution
  plot_spline <- ggplot(df, aes(x = time, y = spline)) +
    geom_line(color = "#28745B", linewidth = 0.9) +
    geom_vline(xintercept = max(time), linetype = "dotted") +
    labs(
      title = "Spline component",
      x = "Time",
      y = "Contribution"
    ) +
    theme_minimal(base_size = 10)
  
  #2. Individual spline contributions
  plot_spline_individual <- ggplot(
    df_spline,
    aes(x = time, y = contribution, color = component)
  ) +
    geom_line(linewidth = 0.8) +
    geom_vline(xintercept = max(time), linetype = "dotted") +
    scale_color_manual(values = spline_colors) +
    labs(
      title = "Individual spline contributions",
      x = "Time",
      y = "Contribution",
      color = "Regressor"
    ) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "right")
  
  #3. Constant
  plot_constant <- ggplot(df, aes(x = time, y = constant)) +
    geom_line(color = "#B17A36", linewidth = 0.9) +
    geom_vline(xintercept = max(time), linetype = "dotted") +
    labs(
      title = "Constant",
      x = "Time",
      y = "Contribution"
    ) +
    theme_minimal(base_size = 10)
  
  #4. Individual Fourier harmonics
  if (ncol(fourier_all) > 0) {
    
    plot_fourier_individual <- ggplot(
      df_fourier,
      aes(x = time, y = contribution, color = component)
    ) +
      geom_line(linewidth = 0.8) +
      geom_vline(xintercept = max(time), linetype = "dotted") +
      scale_color_manual(values = fourier_colors) +
      labs(
        title = "Individual Fourier harmonics",
        x = "Time",
        y = "Contribution",
        color = "Frequency"
      ) +
      theme_minimal(base_size = 10) +
      theme(legend.position = "right")
    
  } else {
    
    plot_fourier_individual <- ggplot() +
      annotate(
        "text",
        x = 1,
        y = 1,
        label = "No Fourier components"
      ) +
      labs(title = "Individual Fourier harmonics") +
      theme_void()
  }
  
  #5. Total seasonality
  plot_seasonality <- ggplot(df, aes(x = time, y = seasonality)) +
    geom_line(color = "#376C9B", linewidth = 0.9) +
    geom_vline(xintercept = max(time), linetype = "dotted") +
    labs(
      title = "Total Fourier seasonality",
      x = "Time",
      y = "Contribution"
    ) +
    theme_minimal(base_size = 10)
  
  #6. Full model
  plot_total <- ggplot(df, aes(x = time)) +
    
    geom_ribbon(
      aes(ymin = PI_min, ymax = PI_max, fill = PI_label),
      alpha = 0.22,
      na.rm = TRUE
    ) +
    
    geom_line(
      aes(y = observed, color = "Observed series"),
      linewidth = 0.4,
      na.rm = TRUE
    ) +
    
    geom_line(
      aes(y = fit, color = "Fitted"),
      linewidth = 0.9,
      na.rm = TRUE
    ) +
    
    geom_line(
      aes(y = forecast, color = "Forecast"),
      linewidth = 1,
      na.rm = TRUE
    ) +
    
    geom_vline(xintercept = max(time), linetype = "dotted") +
    
    scale_color_manual(values = c(
      "Observed series" = "#777777",
      "Fitted" = "#28745B",
      "Forecast" = "#315C8A"
    )) +
    
    scale_fill_manual(values = c(
      "Monte Carlo PI" = "#D9A15B",
      "Analytical PI" = "#8DA9C4"
    )) +
    
    labs(
      title = "Full model reconstruction",
      x = "Time",
      y = "Y",
      color = "Series",
      fill = "Prediction interval"
    ) +
    
    theme_minimal(base_size = 10) +
    theme(legend.position = "right")
  
  #Display
  gridExtra::grid.arrange(
    plot_spline,
    plot_spline_individual,
    plot_constant,
    plot_fourier_individual,
    plot_seasonality,
    plot_total,
    ncol = 2,
    top = "Cubic spline regression: model decomposition"
  )
}
