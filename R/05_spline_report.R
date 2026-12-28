# Historical spline decomposition report
# Requires ggplot2 and gridExtra.

report <- function(decomp, time = NULL) {
  
  n <- length(decomp$estimate)
  
  if (is.null(time)) {
    time <- seq_len(n)
  }
  
  #Decomposition data
  df <- data.frame(
    time = time,
    spline = decomp$spline,
    constant = decomp$constant,
    seasonality = decomp$seasonality,
    observed = as.numeric(decomp$estimate) + as.numeric(decomp$errors),
    fit = as.numeric(decomp$estimate)
  )
  
  #Individual spline contributions
  spline_all <- decomp$spline_components
  
  if (is.null(colnames(spline_all))) {
    colnames(spline_all) <- paste0("X", seq_len(ncol(spline_all)))
  }
  
  df_spline <- data.frame(
    time = rep(time, times = ncol(spline_all)),
    component = rep(colnames(spline_all), each = n),
    contribution = as.vector(spline_all)
  )
  
  #Individual Fourier harmonics
  fourier_all <- decomp$fourier_components
  
  if (is.null(colnames(fourier_all))) {
    colnames(fourier_all) <- paste0("Frequency_", seq_len(ncol(fourier_all)))
  }
  
  df_fourier <- data.frame(
    time = rep(time, times = ncol(fourier_all)),
    component = rep(colnames(fourier_all), each = n),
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
    labs(
      title = "Total Fourier seasonality",
      x = "Time",
      y = "Contribution"
    ) +
    theme_minimal(base_size = 10)
  
  #6. Full model
  plot_total <- ggplot(df, aes(x = time)) +
    geom_line(
      aes(y = observed, color = "Observed series"),
      linewidth = 0.4
    ) +
    geom_line(
      aes(y = fit, color = "Fitted"),
      linewidth = 0.9
    ) +
    scale_color_manual(values = c(
      "Observed series" = "#777777",
      "Fitted" = "#28745B"
    )) +
    labs(
      title = "Full model reconstruction",
      x = "Time",
      y = "Y",
      color = "Series"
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
    top = "Cubic spline regression: historical decomposition"
  )
}
