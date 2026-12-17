# Mesh-convergence check across alternative log-scale growth SD values.
#Source Salmonparams.R and MIPM_functions.R

#Parameters
sd_values <- c(0.01, 0.025, 0.05, 0.075, 0.10)
n_values <- c(100, 200, 300, 400, 600, 700, 800)

Tc_test <- 5
spawningmonth_test <- 11L
growth_sd_original <- default_params$growth_sd_log

#Save original mesh
n_original <- n
b_original <- b
y_original <- y
h_original <- h


#One 365-day fixed-temperature year
fixed_temp_data <- create_fixed_temp_df(fixdtemp = Tc_test)

# Store all n-by-SD results in one table.
convergence_all <- expand.grid(
  growth_sd_log = sd_values,
  n = n_values,
  KEEP.OUT.ATTRS = FALSE
)
convergence_all <- convergence_all[order(
  convergence_all$growth_sd_log,
  convergence_all$n
), ]
convergence_all$h <- NA_real_
convergence_all$lambda_annual <- NA_real_
convergence_all$min_G_column_sum <- NA_real_
convergence_all$max_G_column_sum <- NA_real_

for (q in seq_len(nrow(convergence_all))) {
  
  default_params$growth_sd_log <- convergence_all$growth_sd_log[q]
  
  n <- convergence_all$n[q]
  b <- seq(min.size, max.size, length.out = n + 1)
  y <- 0.5 * (b[1:n] + b[2:(n + 1)])
  h <- y[2] - y[1]
  
  #Growth-only diagnostic at the same SD used for the annual projection.
  G_check <- h * outer(
    y, y, g.yx,
    Tc = Tc_test,
    t = timescale,
    growth_sd_log = default_params$growth_sd_log,
    at0 = MT_at0
  )
  
  convergence_all$h[q] <- h
  convergence_all$min_G_column_sum[q] <- min(colSums(G_check))
  convergence_all$max_G_column_sum[q] <- max(colSums(G_check))
  
  monthly_matrices <- get_month_matrices(
    y = y,
    h = h,
    n = n,
    Temp_vector_data = fixed_temp_data,
    spawningmonth = 11,
    spawningday = default_params$spawningday,
    at0 = MT_at0,
    z0 = MT_z0
  )
  
  annual_K <- Reduce("%*%", rev(monthly_matrices))
  convergence_all$lambda_annual[q] <- max(
    Re(eigen(annual_K, only.values = TRUE)$values)
  )
  
  message(
    "Completed: growth SD = ", convergence_all$growth_sd_log[q],
    ", n = ", n
  )
}

#rmaxs
convergence_all$rmax_annual <- log(convergence_all$lambda_annual)

#original model settings
default_params$growth_sd_log <- growth_sd_original
n <- n_original
b <- b_original
y <- y_original
h <- h_original





#plot

sd_cols <- c(
  "0.010" = "#CC79A7",
  "0.025" = "#D55E00",
  "0.050" = "#0072B2",
  "0.075" = "#009E73",
  "0.100" = "#E69F00"
)

sd_pch <- c(
  "0.010" = 15,
  "0.025" = 16,
  "0.050" = 17,
  "0.075" = 18,
  "0.100" = 19
)

par(mfrow = c(1, 2), mar = c(4.5, 4.8, 3, 1))

plot(
  NA,
  xlim = range(n_values),
  ylim = range(convergence_all$rmax_annual, finite = TRUE),
  xlab = "Number of discretised cells",
  ylab = expression(Annual~r[max]),
  main = expression(Annual~r[max]~convergence)
)

abline(h = 0, lty = 3, col = "grey50")

for (sd in sd_values) {
  
  d <- subset(convergence_all, growth_sd_log == sd)
  sd_name <- format(sd, nsmall = 3)
  
  lines(
    d$n,
    d$rmax_annual,
    type = "b",
    lwd = 2,
    col = sd_cols[sd_name],
    #lty = sd_lty[sd_name],
    pch = sd_pch[sd_name]
  )
}

legend(
  "topleft", inset = c(.3, 0),
  legend = paste("Growth SD =", format(sd_values, nsmall = 3)),
  col = sd_cols[format(sd_values, nsmall = 3)],
  #lty = sd_lty[format(sd_values, nsmall = 3)],
  pch = sd_pch[format(sd_values, nsmall = 3)],
  lwd = 2,
  bty = "n", x.intersp = 0.1, seg.len = 0.7
)

#Panel B: all mesh sizes for 0.025 growth SD
focal_sd <- 0.025

focal_convergence <- subset(
  convergence_all,
  growth_sd_log == focal_sd
)

plot(
  focal_convergence$n,
  focal_convergence$rmax_annual,
  type = "b",
  pch = 16,
  lty = 1,
  lwd = 2,
  col = sd_cols["0.025"],
  xlim = range(n_values),
  ylim = range(focal_convergence$rmax_annual, finite = TRUE),
  xlab = "Number of discretised cells",
  ylab = expression(Annual~r[max]),
  main = expression(
    "Annual " * r[max] * " convergence: " * sigma[g] * " = 0.025"
  )
)

abline(h = 0, lty = 3, col = "grey50")

abline(
  v = 600,
  lty = 2,
  lwd = 1.5,
  col = "grey40"
)

text(
  x = 600,
  y = max(focal_convergence$rmax_annual),
  labels = "Selected mesh",
  pos = 2,
  cex = 0.8,
  col = "grey30"
)
