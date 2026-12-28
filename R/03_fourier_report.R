# Fourier decomposition visualisation
# Requires ggplot2 and gridExtra.

report_fourier <- function(model, forecast = NULL, time = NULL) {
  
  n <- model$n
  
  if (is.null(time)) {
    time <- seq_len(n)
  }
  
  if (is.null(forecast)) {
    
    all_time <- time
    seasonality <- model$seasonality
    harmonics_all <- model$harmonics
    
  } else {
    
    h <- length(forecast$predict)
    
    all_time <- c(time, max(time) + seq_len(h))
    seasonality <- forecast$seasonality
    harmonics_all <- forecast$harmonics
  }
  
  #Original series
  df_series <- data.frame(
    time = time,
    series = model$residuals + model$seasonality
  )
  
  #Seasonality
  df_seasonality <- data.frame(
    time = all_time,
    seasonality = seasonality
  )
  
  #Residuals
  df_residuals <- data.frame(
    time = time,
    residuals = model$residuals
  )
  
  #Individual harmonics
  harmonics_matrix <- do.call(cbind, harmonics_all)
  colnames(harmonics_matrix) <- names(harmonics_all)
  
  df_harmonics <- data.frame(
    time = rep(all_time, times = ncol(harmonics_matrix)),
    component = rep(colnames(harmonics_matrix), each = length(all_time)),
    contribution = as.vector(harmonics_matrix)
  )
  
  #Colors
  harmonic_colors <- setNames(
    grDevices::hcl.colors(ncol(harmonics_matrix), "Dark 3"),
    colnames(harmonics_matrix)
  )
  
  #1. Original series
  plot_series <- ggplot(
    df_series,
    aes(x = time, y = series)
  ) +
    geom_line(color = "#555B63", linewidth = 0.8) +
    labs(
      title = "Original series",
      x = "Time",
      y = "Y"
    ) +
    theme_minimal(base_size = 10)
  
  #2. Total seasonality
  plot_seasonality <- ggplot(
    df_seasonality,
    aes(x = time, y = seasonality)
  ) +
    geom_line(color = "#376C9B", linewidth = 0.9) +
    labs(
      title = "Total Fourier seasonality",
      x = "Time",
      y = "Contribution"
    ) +
    theme_minimal(base_size = 10)
  
  #3. Deseasonalized series
  plot_residuals <- ggplot(
    df_residuals,
    aes(x = time, y = residuals)
  ) +
    geom_line(color = "#28745B", linewidth = 0.8) +
    labs(
      title = "Deseasonalized series",
      x = "Time",
      y = "Residual"
    ) +
    theme_minimal(base_size = 10)
  
  #4. Individual harmonics
  plot_harmonics <- ggplot(
    df_harmonics,
    aes(x = time, y = contribution, color = component)
  ) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = harmonic_colors) +
    labs(
      title = "Individual Fourier harmonics",
      x = "Time",
      y = "Contribution",
      color = "Period"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "right"
    )
  
  if (!is.null(forecast)) {
    
    plot_seasonality <- plot_seasonality +
      geom_vline(xintercept = max(time), linetype = "dotted")
    
    plot_harmonics <- plot_harmonics +
      geom_vline(xintercept = max(time), linetype = "dotted")
  }
  
  #Display
  gridExtra::grid.arrange(
    plot_series,
    plot_seasonality,
    plot_residuals,
    plot_harmonics,
    ncol = 1,
    heights = c(1, 1, 1, 1),
    top = "Fourier decomposition"
  )
}
