# Annual IPM elasticities and sensitvities

#Source IPM functions R script and salmon specific parameters
source("Code/Salmonparams.R")
source("Code/MIPM_functions.R")

spawningmonth <- 11L
spawningday <- default_params$spawningday

Params2test_df <- as.data.frame(Params2test)
MT_params <- subset(Params2test_df, Growth == "MT_growth" & Mortality == "MT_mortality")
red50_params <- subset(Params2test_df, Growth == "50pcnt_reduction" & Mortality == "MT_mortality")


#annual-kernel
make_annual_elasticity <- function(temp, at0_value, z0_value) {
  
  fixed_temp_data <- create_fixed_temp_df(fixdtemp = temp)
  
  monthly_matrices <- get_month_matrices(
    y = y, h = h, n = n,
    Temp_vector_data = fixed_temp_data,
    spawningmonth = spawningmonth,
    spawningday = spawningday,
    at0 = at0_value,
    z0 = z0_value
  )
  
  # First listed month is applied first to a population column vector.
  K <- Reduce("%*%", rev(monthly_matrices))
  
  # Dominant annual eigenvalue.
  eigenvalues <- eigen(K, only.values = TRUE)$values
  lambda <- max(Re(eigenvalues))
  
  # Dominant RIGHT eigenvector: stable size distribution.
  w <- rep(1 / n, n)
  
  for (iter_right in seq_len(10000)) {
    w_new <- as.numeric(K %*% w)
    w_new <- w_new / sum(w_new)
    
    if (max(abs(w_new - w)) < 1e-12) break
    
    w <- w_new
  }
  
  w <- w_new
  
  if (iter_right == 10000) {
    warning("Right-eigenvector power iteration did not converge.")
  }
  
  # Dominant LEFT eigenvector: reproductive value.
  v <- rep(1 / n, n)
  
  for (iter_left in seq_len(10000)) {
    v_new <- as.numeric(t(K) %*% v)
    v_new <- v_new / sum(v_new)
    
    if (max(abs(v_new - v)) < 1e-12) break
    
    v <- v_new
  }
  
  v <- v_new
  
  if (iter_left == 10000) {
    warning("Left-eigenvector power iteration did not converge.")
  }
  
  # Refine lambda using the positive right eigenvector.
  lambda <- sum(K %*% w) / sum(w)
  
  # Check that the calculated vectors correspond to lambda.
  right_residual <- max(abs(K %*% w - lambda * w))
  left_residual <- max(abs(t(K) %*% v - lambda * v))
  
  # Continuous IPM-kernel convention.
  sensitivity <- outer(v, w, "*") / sum(v * w * h)
  elasticity <- sensitivity * (K / h) / lambda
  
  list(
    monthly_matrices = monthly_matrices,
    K = K,
    lambda = lambda,
    rmax = log(lambda),
    w = w,
    v = v,
    sensitivity = sensitivity,
    elasticity = elasticity,
    elasticity_integral = sum(elasticity) * h^2,
    right_residual = right_residual,
    left_residual = left_residual,
    right_iterations = iter_right,
    left_iterations = iter_left,
    vw_inner_product = sum(v * w * h)
  )
}

#For the different scenarios
result_5_MT <- make_annual_elasticity(5, MT_params$at0, MT_params$z0)
result_15_MT <- make_annual_elasticity(15, MT_params$at0, MT_params$z0)
result_5_red50 <- make_annual_elasticity(5, red50_params$at0, red50_params$z0)
result_15_red50 <- make_annual_elasticity(15, red50_params$at0, red50_params$z0)

lambda_5_MT <- result_5_MT$lambda
lambda_15_MT <- result_15_MT$lambda
lambda_5_red50 <- result_5_red50$lambda
lambda_15_red50 <- result_15_red50$lambda

rmax_5_MT <- log(lambda_5_MT)
rmax_15_MT <- log(lambda_15_MT)
rmax_5_red50 <- log(lambda_5_red50)
rmax_15_red50 <- log(lambda_15_red50)

elas_5_MT <- result_5_MT$elasticity
elas_15_MT <- result_15_MT$elasticity
elas_5_red50 <- result_5_red50$elasticity
elas_15_red50 <- result_15_red50$elasticity

annual_rmax <- log(annual_lambdas)

sens_5_MT <- result_5_MT$sensitivity
sens_15_MT <- result_15_MT$sensitivity
sens_5_red50 <- result_5_red50$sensitivity
sens_15_red50 <- result_15_red50$sensitivity

#Shared colours/scale
#elasticity
all_elasticity_values <- c(elas_5_MT, elas_15_MT, elas_5_red50, elas_15_red50)
elasticity_zlim <- range(all_elasticity_values, finite = TRUE)
elasticity_levels <- pretty(elasticity_zlim, n = 8)
elasticity_levels <- elasticity_levels[
  elasticity_levels > 0 & elasticity_levels <= elasticity_zlim[2]
]

#sensitivity
all_sensitivity_values <- c(sens_5_MT, sens_15_MT, sens_5_red50, sens_15_red50)
sensitivity_zlim <- range(all_sensitivity_values, finite = TRUE)
sensitivity_levels <- pretty(sensitivity_zlim, n = 8)
sensitivity_levels <- sensitivity_levels[
  sensitivity_levels > 0 & sensitivity_levels <= sensitivity_zlim[2]
]

#Light grey = low value; dark grey = high value.
grey_palette <- gray.colors(60, start = 0.97, end = 0.10)


#SUPPLEMENTARY FIGURES

#elasticity maps
par(mfrow = c(2, 2), mar = c(4.3, 4.6, 3.2, 1.0))

image(y, y, t(elas_5_MT), zlim = elasticity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("5 C: MT growth\nElasticity; annual rmax = ", round(rmax_5_MT, 3)))
contour(y, y, t(elas_5_MT), levels = elasticity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(elas_15_MT), zlim = elasticity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("15 C: MT growth\nElasticity; annual rmax = ", round(rmax_15_MT, 3)))
contour(y, y, t(elas_15_MT), levels = elasticity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(elas_5_red50), zlim = elasticity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("5 C: 50% reduced growth\nElasticity; annual rmax = ", round(rmax_5_red50, 3)))
contour(y, y, t(elas_5_red50), levels = elasticity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(elas_15_red50), zlim = elasticity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("15 C: 50% reduced growth\nElasticity; annual rmax = ", round(rmax_15_red50, 3)))
contour(y, y, t(elas_15_red50), levels = elasticity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

#sensitivity maps
par(mfrow = c(2, 2), mar = c(4.3, 4.6, 3.2, 1.0))

image(y, y, t(sens_5_MT), zlim = sensitivity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("5 C: MT growth\nSensitivity; annual rmax = ", round(rmax_5_MT, 3)))
contour(y, y, t(sens_5_MT), levels = sensitivity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(sens_15_MT), zlim = sensitivity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("15 C: MT growth\nSensitivity; annual rmax = ", round(rmax_15_MT, 3)))
contour(y, y, t(sens_15_MT), levels = sensitivity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(sens_5_red50), zlim = sensitivity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("5 C: 50% reduced growth\nSensitivity; annual rmax = ", round(rmax_5_red50, 3)))
contour(y, y, t(sens_5_red50), levels = sensitivity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")

image(y, y, t(sens_15_red50), zlim = sensitivity_zlim, col = grey_palette,
      xlab = "Log mass at time t", ylab = "Log mass at time t + 1 year",
      main = paste0("15 C: 50% reduced growth\nSensitivity; annual rmax = ", round(rmax_15_red50, 3)))
contour(y, y, t(sens_15_red50), levels = sensitivity_levels, add = TRUE, drawlabels = TRUE, col = "grey15")
