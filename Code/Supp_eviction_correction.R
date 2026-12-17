#Compare annual rmax with and without an upper-boundary correction.
#original create_P_kernel() and create_K_kernel() functions are restored automatically at the end.


# source("Code/Salmonparams.R")
# source("Code/MIPM_functions.R")

#settings to check
n <- 600
b <- seq(min.size, max.size, length.out = n + 1)
y <- 0.5 * (b[1:n] + b[2:(n + 1)])
h <- y[2] - y[1]

default_params$growth_sd_log <- 0.025
default_params$spawningmonth <- 11

#Temperatures and the survival growth scenarios to compare.
temperatures <- seq(0, 25, by = 1)
Params2test_df <- as.data.frame(Params2test)

scenario_parameters <- rbind(
  subset(Params2test_df, Growth == "MT_growth" & Mortality == "MT_mortality"),
  subset(Params2test_df, Growth == "50pcnt_reduction" & Mortality == "MT_mortality")
)

#the original functions
create_P_kernel_original <- create_P_kernel
create_K_kernel_original <- create_K_kernel

#Temporary upper-plus-group versions of the daily kernels
#retain lower-boundary growth loss but place upper-boundary loss in the terminal destination class. h * dnorm.
create_P_kernel <- function(y, h, Tc, t = timescale,
                            growth_sd_log = default_params$growth_sd_log,
                            at0 = at0, z0 = z0) {
  
  G <- h * outer(y, y, g.yx, Tc, t, growth_sd_log, at0 = at0)
  
  expected_next_logmass <- log(
    sizeNext(exp(y), Tc = Tc, t = t, at0 = at0)
  )
  
  lower_tail <- pnorm(
    b[1], mean = expected_next_logmass, sd = growth_sd_log
  )
  
  upper_tail <- 1 - pnorm(
    b[length(b)], mean = expected_next_logmass, sd = growth_sd_log
  )
  
  total_tail <- lower_tail + upper_tail
  upper_fraction <- ifelse(total_tail > 0, upper_tail / total_tail, 0)
  
  midpoint_missing <- pmax(0, 1 - colSums(G))
  upper_probability_added <- midpoint_missing * upper_fraction
  
  # Final destination class is an upper-size plus group.
  G[nrow(G), ] <- G[nrow(G), ] + upper_probability_added
  
  S <- s.x(y, Tc = Tc, z0 = z0)
  sweep(G, 2, S, "*")
}

create_K_kernel <- function(y, h, Tc, t = timescale,
                            growth_sd_log = default_params$growth_sd_log,
                            at0 = at0, z0 = z0) {
  
  G <- h * outer(y, y, g.yx, Tc, t, growth_sd_log, at0 = at0)
  
  expected_next_logmass <- log(
    sizeNext(exp(y), Tc = Tc, t = t, at0 = at0)
  )
  
  lower_tail <- pnorm(
    b[1], mean = expected_next_logmass, sd = growth_sd_log
  )
  
  upper_tail <- 1 - pnorm(
    b[length(b)], mean = expected_next_logmass, sd = growth_sd_log
  )
  
  total_tail <- lower_tail + upper_tail
  upper_fraction <- ifelse(total_tail > 0, upper_tail / total_tail, 0)
  
  midpoint_missing <- pmax(0, 1 - colSums(G))
  upper_probability_added <- midpoint_missing * upper_fraction
  
  # Final destination class is an upper-size plus group.
  G[nrow(G), ] <- G[nrow(G), ] + upper_probability_added
  
  S <- s.x(y, Tc = Tc, z0 = z0)
  P <- sweep(G, 2, S, "*")
  
  F <- outer(y, y, f.yx)
  D <- h * outer(y, y, d.yx)
  R <- F * D
  
  P + R
}

#annual rmax with the eviction correction
results_corrected <- data.frame()

for (i in seq_len(nrow(scenario_parameters))) {
  for (temp in temperatures) {
    
    fixed_temp_data <- create_fixed_temp_df(fixdtemp = temp)
    
    monthly_matrices <- get_month_matrices(
      y = y,
      h = h,
      n = n,
      Temp_vector_data = fixed_temp_data,
      spawningmonth = default_params$spawningmonth,
      spawningday = default_params$spawningday,
      at0 = scenario_parameters$at0[i],
      z0 = scenario_parameters$z0[i]
    )
    
    annual_matrix <- Reduce("%*%", rev(monthly_matrices))
    lambda_annual <- max(Re(eigen(annual_matrix, only.values = TRUE)$values))
    
    results_corrected <- rbind(
      results_corrected,
      data.frame(
        Temp = temp,
        Growth = scenario_parameters$Growth[i],
        correction = "Upper-tail assigned to terminal class",
        Lambda = lambda_annual,
        rmax = log(lambda_annual)
      )
    )
    
    message("Completed corrected model: ", scenario_parameters$Growth[i],
            ", ", temp, " C")
  }
}

#Restore the original daily kernel functions.
create_P_kernel <- create_P_kernel_original
create_K_kernel <- create_K_kernel_original

#=Calculate annual rmax using the original functions
results_uncorrected <- data.frame()

for (i in seq_len(nrow(scenario_parameters))) {
  for (temp in temperatures) {
    
    fixed_temp_data <- create_fixed_temp_df(fixdtemp = temp)
    
    monthly_matrices <- get_month_matrices(
      y = y,
      h = h,
      n = n,
      Temp_vector_data = fixed_temp_data,
      spawningmonth = default_params$spawningmonth,
      spawningday = default_params$spawningday,
      at0 = scenario_parameters$at0[i],
      z0 = scenario_parameters$z0[i]
    )
    
    annual_matrix <- Reduce("%*%", rev(monthly_matrices))
    lambda_annual <- max(Re(eigen(annual_matrix, only.values = TRUE)$values))
    
    results_uncorrected <- rbind(
      results_uncorrected,
      data.frame(
        Temp = temp,
        Growth = scenario_parameters$Growth[i],
        correction = "Uncorrected boundary loss",
        Lambda = lambda_annual,
        rmax = log(lambda_annual)
      )
    )
    
    message("Completed uncorrected model: ", scenario_parameters$Growth[i],
            ", ", temp, " C")
  }
}

#plot
rmax_comparison <- rbind(results_uncorrected, results_corrected)
rmax_comparison$Growth <- factor(
  rmax_comparison$Growth,
  levels = c("MT_growth", "50pcnt_reduction"),
  labels = c("MT growth", "50% reduced growth")
)
rmax_comparison$correction <- factor(
  rmax_comparison$correction,
  levels = c("Uncorrected boundary loss", "Upper-tail assigned to terminal class")
)

# One panel for each growth scenario. 
col_uncorrected <- "#D55E00"  #colour-blind-friendly contrast
col_corrected <- "#0072B2"    

#SUPP FIGURE
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

for (scenario in levels(rmax_comparison$Growth)) {
  
  plot_data <- subset(rmax_comparison, Growth == scenario)
  y_limits <- range(rmax_comparison$rmax, finite = TRUE)
  
  uncorrected <- subset(plot_data, correction == "Uncorrected boundary loss")
  corrected <- subset(plot_data, correction == "Upper-tail assigned to terminal class")
  
  plot(
    corrected$Temp,
    corrected$rmax,
    type = "l",
    lty = 1,
    lwd = 2,
    col = col_corrected,
    ylim = y_limits,
    xlab = expression("Fixed mean temperature (" * degree * "C)"),
    ylab = expression(Annual~r[max]),
    main = scenario
  )
  
  lines(
    uncorrected$Temp,
    uncorrected$rmax,
    type = "l",
    lty = 2,
    lwd = 2,
    col = col_uncorrected
  )
  
  abline(h = 0, lty = 3, col = "grey50")
  
  legend(
    "bottomleft",
    inset = 0.03,
    legend = c("Uncorrected", "Upper-tail correction"),
    col = c(col_uncorrected, col_corrected),
    lty = c(2, 1),
    lwd = 2,
    seg.len = 3,
    cex = 0.8,
    y.intersp = 2,
    bty = "n"
  )
}


