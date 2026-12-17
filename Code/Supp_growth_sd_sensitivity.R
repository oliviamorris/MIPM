#Growth-SD sensitivity of annual rmax under mean and seasonal temperatures
#Source Salmonparams.R and MIPM_functions.R
#uses n = 600 and MT growth / survival 

#Settings
sd_values <- c(0.01, 0.025, 0.05, 0.075, 0.10)
temps <- seq(0, 30, by = 1)  # Change resolution here if needed.
spawningmonth <- 11L
spawningday <- default_params$spawningday

#Preserve the current global model state and then set the chosen mesh.
n_original <- n
b_original <- b
y_original <- y
h_original <- h
growth_sd_original <- default_params$growth_sd_log

n <- 600
b <- seq(min.size, max.size, length.out = n + 1)
y <- 0.5 * (b[1:n] + b[2:(n + 1)])
h <- y[2] - y[1]

Params2test_df <- as.data.frame(Params2test)
MT_params <- subset(Params2test_df, Growth == "MT_growth" & Mortality == "MT_mortality")


#Annual rmax
# thermal_regime = "Mean" gives a fixed temperature year.
# thermal_regime = "Seasonal" gives a sinusoidal seasonal temperature year.
get_annual_rmax <- function(temp, thermal_regime, at0_value, z0_value) {
  if (thermal_regime == "Mean") {
    temp_data <- create_fixed_temp_df(fixdtemp = temp)
  } else if (thermal_regime == "Seasonal") {
    temp_data <- create_seasonal_temp_df(vary_Temp = temp)
  } else {
    stop("thermal_regime must be either 'Mean' or 'Seasonal'.")
  }
  
  monthly_matrices <- get_month_matrices(
    y = y, h = h, n = n,
    Temp_vector_data = temp_data,
    spawningmonth = spawningmonth,
    spawningday = spawningday,
    at0 = at0_value,
    z0 = z0_value
  )
  
  annual_ipm_analysis(monthly_matrices)$r_annual
}

#Calculate annual rmax
results_list <- vector("list", length(sd_values) * length(temps) * 2)
row_id <- 1L

for (growth_sd in sd_values) {
  
  # This is the SD used by create_P_kernel() and create_K_kernel().
  default_params$growth_sd_log <- growth_sd
  
  for (temp in temps) {
    for (thermal_regime in c("Mean", "Seasonal")) {
      
      rmax_value <- get_annual_rmax(
        temp = temp,
        thermal_regime = thermal_regime,
        at0_value = MT_params$at0,
        z0_value = MT_params$z0
      )
      
      results_list[[row_id]] <- data.frame(
        growth_sd_log = growth_sd,
        Temp = temp,
        thermal_regime = thermal_regime,
        rmax = rmax_value
      )
      
      message(
        "Completed: growth SD = ", growth_sd,
        ", temperature = ", temp,
        ", regime = ", thermal_regime
      )
      
      row_id <- row_id + 1L
    }
  }
}

rmax_growth_sd <- do.call(rbind, results_list)
rmax_growth_sd$thermal_regime <- factor(
  rmax_growth_sd$thermal_regime,
  levels = c("Mean", "Seasonal"),
  labels = c("Mean", "Fluctuating")
)

#Restore the original global growth SD keep n = 600
default_params$growth_sd_log <- growth_sd_original

#Plots
sd_cols <- c(
  "0.010" = "#CC79A7",
  "0.025" = "#D55E00",
  "0.050" = "#0072B2",
  "0.075" = "#009E73",
  "0.100" = "#E69F00"
)

sd_names <- format(sd_values, nsmall = 3)
y_limits <- range(rmax_growth_sd$rmax, finite = TRUE)

#so all aesthetics share one ordered legend.
rmax_growth_sd$growth_sd_label <- factor(
  format(rmax_growth_sd$growth_sd_log, nsmall = 3),
  levels = sd_names
)

#FIGURE FOR SUPPP
ggplot(
  rmax_growth_sd,
  aes(x = Temp, y = rmax, colour = growth_sd_label, linetype = thermal_regime)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = sd_cols, name = expression(sigma[g])) +
  scale_linetype_manual(
    values = c("Mean" = "solid", "Fluctuating" = "dashed"),
    name = "Thermal regime"
  ) +
  scale_x_continuous(limits = range(temps), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = y_limits, expand = expansion(mult = c(0.04, 0.04))) +
  labs(
    x = expression("Temperature (" * degree * "C)"),
    y = expression("Annual " * r[max])
  ) +
  ylim(c(-.8,3))+
  xlim(c(0,26))+
  theme_cowplot() 
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal"
  )


