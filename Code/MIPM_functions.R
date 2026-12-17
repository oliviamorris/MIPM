#MIPM functions for changing at0 and z0 parameters

#Global MIPM params
# integration limits
min.size<- log(minmass) 
max.size<- log(maxmass)
# number of cells in the discretised kernel
n=600 #can be changed 
# boundary points (the edges of the cells defining the kernel)
b= seq(min.size, max.size, length.out = n+1)
# mesh points (midpoints of the cells)
y=0.5*(b[1:n]+b[2:(n+1)])
# width of the cells
h=y[2]-y[1] #same as (max.size - min.size)/n


#######################################
#Fecundity functions

#Number of eggs
f.yx <- function(xo, x, adult_mass = adult_mass_at_maturity, intercept = fecundity_lm_intercept, slope = fecundity_lm_slope){  #m: mass(g), intercept and slope: from number of eggs produced per mass 
  x<-exp(x) 
  #create empty vector to populate
  egg <- rep(0, length(x))
  #sequence along mass to calculate number of eggs produced if over or equal to adult mass size
  for (i in seq_along(x)){
    if (x[i] >= adult_mass){
      m <- x[i]
      egg_number <- exp(intercept)*(m^slope) 
      female_egg_number<- egg_number/2 #divide egg number by two to account for 1:1 sex ratio to model females
      egg[i]<- female_egg_number 
    } else {
      egg[i] <- 0
    }
  }
  return(egg)
}

#Size dist of egg sizes: input in log space
d.yx<- function(x, xo, mean_egg_size = default_params$mean_egg_size, egg_size_sd = default_params$egg_size_sd){ 
  dnorm(x, mean = log(mean_egg_size), sd = egg_size_sd) 
} 

#######################################

#Growth functions
k = 8.617*(10^(-5)) # global parameter: boltzmann's constant

#a. Development time from mass 
development_time <- function(m, Tc, at0, activation_energy = E, m0 = minmass, M = maxmass){ #m: mass(g), Tc: temp degrees celsius, t0: normalisation constant, a: slope, alpha=-E/kT20
  alpha = activation_energy/(k*(273.15^2))
  t <-  log( (1-( (m0/M)^(0.25) ))/ ( 1- ((m/M)^(0.25)) ) ) * (4 * (M^0.25) / ( at0 * exp(alpha* ( Tc/(1+(Tc/273.15))) )) ) 
  return(t)   #time in days to reach mass m
}

#b. Mass reached over developmental time 
development_mass <- function(t, Tc, at0, activation_energy = E, m0 = minmass, M = maxmass){ #t: time in days from above function, Tc: temp degrees celsius, t0: normalisation constant, a: slope, alpha=-E/kT_0^2
  alpha = activation_energy/(k*(273.15^2)) 
  a_temp<- at0 * exp(alpha* (Tc/(1+(Tc/273.15))) )
  m <- M * ( 1- (1-((m0/M)^0.25)) * (exp(-a_temp*t/(4*(M^0.25))) )) ^4
  return(m) #mass reached after amount of time t
}

#c. size next
sizeNext<-function(mass_vector, Tc, t, at0){ #Tc = temp degrees cels, t = time in days
  time <- development_time(mass_vector, Tc, at0)  + t
  mass_vector_next<- development_mass(time, Tc, at0)
  return(mass_vector_next)
}


#The growth function with normal distr and sd, input in log space
g.yx=function(x, xp, Tc , t, growth_sd_log, at0) { 
  #exponentiate masses 
  mp<-exp(xp)
  #sizeNext under Tc after t days
  mass_t<-sizeNext(mp, Tc, t, at0)
  #Log sizeNext 
  log_mass_t<-log(mass_t)
  #create normal distribution 
  dnorm(x, mean = log_mass_t, sd = growth_sd_log) 
}

####################################
#Survival Functions

#U-shaped mortality
Inv_sharpe_schoolfield_edited<- function(Tc, m, T_pk, z0, E, E_D, power){ #K is specified as global param for all other eqns
  #Convert input temp to kelvin
  Temp <- Tc+273.15 
  
  #Reference temp
  T_ref<- 0+273.15 
  #T_pk has to be in kelvs too 
  T_pk_kel<-T_pk+273.15
  #Eqn
  Inv_S_S<- ((z0) * m^ (-power))* (( ( ( ( - E * exp( (E_D*(Temp-T_pk_kel))/(Temp*T_pk_kel*k) )  + E - E_D)  )* exp( - (( E*(Temp-T_ref))/ (Temp * T_ref * k)) ) ) /  (  E-E_D )))  
  
  return(Inv_S_S)
}

s.x<- function(x, Tc, z0, activation_energy = E, temp_peak = T_pk, mass_power = power, deactivation_energy = E_D){
  m<- exp(x) #exponentiate masses
  #daily mortality rate
  Z<-Inv_sharpe_schoolfield_edited(Tc, m, temp_peak, z0, activation_energy, deactivation_energy, mass_power)
  #Convert to a daily survival probability
  S_prob<- exp(-(Z)) #using exponential CDF
  
  return(S_prob)
} 



######################################################################
#CREATE MATRICES

#Start with normal day daily P
create_P_kernel<- function(y, h, Tc, t = timescale, growth_sd_log = default_params$growth_sd_log, at0 = at0, z0 = z0){ #specify min and max mass, n number of mesh points, exp-mesh = yes/no?
  
  #Growth matrix G
  G = h*outer(y, y, g.yx, Tc, t, growth_sd_log, at0 = at0)  
  # survival S
  S = s.x(y, Tc, z0 = z0)
  # P matrix:
  P = G       
  for(i in 1:n) P[,i]=G[,i]*S[i]  
  
  return(P)
}

create_P_month<- function(y, h, month, Temp_vector, leapyear, at0 = at0, z0 = z0){  # month as a number e.g. Jan = 1, Feb = 2... etc, Tempvector data has be of year length and start from julian day 1 (01/01/YYYY)
  #The Julian day at the beginning of each month 
  if (leapyear == "yes"){
    jday =  c(1,  32,  61,  92, 122, 153, 183, 214, 245, 275, 306, 336, 366)
  }else if (leapyear == "no") {
    jday =  c(1,  32,  60,  91, 121, 152, 182, 213, 244, 274, 305, 335, 365)
  } else (stop("check leapyear"))
  
  #Temperature vector depending on 
  if (month == 12){
    month_temps<- Temp_vector[(jday[month]):(jday[month+1])] #the final day in the vector
  }else  {
    month_temps<- Temp_vector[(jday[month]):(jday[month+1]-1)]
  }
  
  #Create survival matrices
  P_day <- vector("list",length(month_temps))
  for (i in seq_along(month_temps)){
    P_day[[i]]<- create_P_kernel (y, h, Tc = month_temps[i], at0 = at0, z0 = z0)
  }
  
  #Use Reduce function reduce to multiply all elements
  month_matrix<-Reduce("%*%", rev(P_day)) #reverse the list so daily matrices are applied in chronological order
  
  return(month_matrix)
}



#Reproduction day K = P+R
create_K_kernel<- function(y, h, Tc, t = timescale, growth_sd_log = default_params$growth_sd_log, at0 = at0, z0 = z0){ #specify min and max mass, n number of mesh points, exp-mesh = yes/no
  
  #Growth matrix
  G = h*outer(y,y,g.yx, Tc, t, growth_sd_log, at0 = at0)  
  # survival 
  S = s.x(y, Tc = Tc, z0 = z0)
  #these give us our P matrix:
  P = G          
  for(i in 1:n) P[,i]=G[,i]*S[i]  
  #Fecundity matrix
  F=outer(y, y, f.yx)   # reproduction kernel
  #Eggs
  D = h*outer(y,y,d.yx)
  #Number and size of eggs
  R= F*D
  #the whole kernel
  K = P+R 
  return(K)
}


#fecundity on one day of the month, later specified as 1st day here
create_K_month<- function(y, h, Temp_vector, leapyear, month, spawningday, at0 = at0, z0 = z0){  # month as a number e.g. Jan = 1, Feb = 2... etc, Tempvector data has be of year length and start from julian day 1 (01/01/YYY)
  #The Julian day at the beginning of each month 
  if (leapyear == "yes"){
    jday =  c(1,  32,  61,  92, 122, 153, 183, 214, 245, 275, 306, 336, 366)
  }else if (leapyear == "no") {
    jday =  c(1,  32,  60,  91, 121, 152, 182, 213, 244, 274, 305, 335, 365)
  } else (stop("check leapyear"))
  
  #Temperature vector depending on 
  if (month == 12){
    month_temps<- Temp_vector[(jday[month]):(jday[month+1])] #the final day in the vector
  }else  {
    month_temps<- Temp_vector[(jday[month]):(jday[month+1]-1)]
  }
  
  #Create survival matrices
  P_day <- vector("list",length(month_temps))
  for (i in seq_along(month_temps)){
    P_day[[i]]<- create_P_kernel(y, h, Tc = month_temps[i], at0 = at0, z0 = z0)
  }
  
  #Spawning day
  spawning_day_temp<-Temp_vector[(jday[month]+spawningday-1)]
  K_day<- create_K_kernel(y, h, Tc = spawning_day_temp, at0 = at0, z0 = z0)
  
  #Replace P matrix in P_day with K matrix created
  P_day[[spawningday]]<- K_day
  
  #Use Reduce function reduce to multiply all elements
  month_matrix<-Reduce("%*%", rev(P_day)) #reverse the list so daily matrices are applied in chronological order
  
  return(month_matrix)
}



#Create month matrices
project_monthmatrices<- function (y, h, n, Temp_vector_data, initial_abundance, spawningmonth = default_params$spawningmonth, spawningday = default_params$spawningday, at0 = at0, z0 = z0){
  
  start_time<-Sys.time()
  
  years<- unique(Temp_vector_data$no.years.for.sim)
  
  #Convert input years to months
  total_period_projection_months<-max(years)* 12 
  #Create empty matrix to populate (abundance data)
  allabundances<- matrix(0, nrow = n, ncol = total_period_projection_months+1) #plus one for initial abundance
  #Insert initial abundance
  allabundances[,1]<- initial_abundance
  
  #create vector to put all months into
  allmonths<-vector("list", max(years))
  
  #time frame beginning with spawning month
  if (spawningmonth==1){
    time <- 1:12
  } else if (spawningmonth %in% 2:12) {
    time<- c(spawningmonth:12,1:(spawningmonth-1))
  }
  
  #leap year
  for (i in seq_along(years)){
    
    data2subset<-subset(Temp_vector_data, no.years.for.sim == i) #no years
    Temp_vector<- data2subset$meantemp 
    
    if (nrow(data2subset) == 366){
      leapyear <- "yes"
    } else if (nrow(data2subset) == 365){
      leapyear <- "no"
    } else {
      stop("wrong number of days in a year in temperature data")
    }
    
    #create months list 
    months<- list()
    
    #spawning month as first month
    months[[1]] <-create_K_month(y, h, Temp_vector = Temp_vector, leapyear = leapyear, month = spawningmonth, spawningday = spawningday, at0 = at0, z0 = z0)
    #rest of months
    for (j in 2:12){
      months[[j]] <- create_P_month(y, h, month = time[j] , Temp_vector = Temp_vector, leapyear = leapyear, at0 = at0, z0 = z0)
    }
    
    #months into a year
    allmonths[[i]]<- months
    
  }
  
  #Un list allmonths to loop over
  allmonths<-lapply(rapply(allmonths, enquote, how="unlist"), eval)
  
  #Project loop
  for (i in 2:(total_period_projection_months+1)){
    allabundances[,i]<- allmonths[[i-1]] %*% allabundances[,i-1]
  }
  
  end_time<- Sys.time()
  #How long function takes to run
  print(end_time - start_time)
  
  return(allabundances)
}



###### 
#Create month matrices (a modification from projectmonthmatrices)
get_month_matrices<- function (y, h, n, Temp_vector_data, spawningmonth = default_params$spawningmonth, spawningday = default_params$spawningday, at0 = at0, z0 = z0){
  
  start_time<-Sys.time()
  
  years<- unique(Temp_vector_data$no.years.for.sim)
  
  #create vector to put all months into
  allmonths<-vector("list", max(years))
  
  #time frame beginning with spawning month
  if (spawningmonth==1){
    time <- 1:12
  } else if (spawningmonth %in% 2:12) {
    time<- c(spawningmonth:12,1:(spawningmonth-1))
  }
  
  #leap year
  for (i in seq_along(years)){
    
    data2subset<-subset(Temp_vector_data, no.years.for.sim == i) #novyears
    Temp_vector<- data2subset$meantemp #Temp_vector_data needs to have meantemp column
    
    if (nrow(data2subset) == 366){
      leapyear <- "yes"
    } else if (nrow(data2subset) == 365){
      leapyear <- "no"
    } else {
      stop("wrong number of days")
    }
    
    #create months list
    months<- list()
    
    #spawning month as first month 
    months[[1]] <-create_K_month(y, h, Temp_vector = Temp_vector, leapyear = leapyear, month = spawningmonth, spawningday = spawningday, at0 = at0, z0 = z0)
    #rest of months
    for (j in 2:12){
      months[[j]] <- create_P_month(y, h, month = time[j] , Temp_vector = Temp_vector, leapyear = leapyear, at0 = at0, z0 = z0)
    }
    
    #months into a year
    allmonths[[i]]<- months
    
  }
  
  #Un list allmonths to loop over
  allmonths<-lapply(rapply(allmonths, enquote, how="unlist"), eval)
  
  #How long function takes to run
  end_time<- Sys.time()
  print(end_time - start_time)
  
  return(allmonths) 
}


#ouput from above goes into this to get matrix out
Project_abundances_matrix<- function(allmonths, Temp_vector_data, initial_abundance){
  
  #From temperature data input
  years<- unique(Temp_vector_data$no.years.for.sim)
  #Convert input years to months
  total_period_projection_months<-max(years)* 12
  #Create empty matrix to populate (abundance data)
  allabundances<- matrix(0, nrow = n, ncol = total_period_projection_months+1) #plus one for initial abundance
  #Insert initial abundance
  allabundances[,1]<- initial_abundance
  
  #Project loop
  for (i in 2:(total_period_projection_months+1)){
    allabundances[,i]<- allmonths[[i-1]] %*% allabundances[,i-1]
  }
  
  return(allabundances)
}

################################################################################
#Pop growth rates 

#Annual lambda for a deterministic annually repeating IPM
#One 12-month annual cycle
annual_ipm_analysis <- function(monthly_matrices) {
  if (length(monthly_matrices) != 12) {
    stop("Supply exactly 12 monthly matrices for one annual cycle")
  }
  
  #A_1 is the first month and A_12 the last month, this creates: A_year = A_12 %*% ... %*% A_2 %*% A_1
  #A_1 is applied first to a population column vector
  annual_matrix <- Reduce("%*%", rev(monthly_matrices))
  
  eig <- eigen(annual_matrix)
  dominant_index <- which.max(Re(eig$values))
  lambda_annual <- Re(eig$values[dominant_index])
  
  #Right eigenvector is the SSD at the annual census phase immediately before monthly_matrices[[1]] is applied
  stable_size_distribution <- Re(eig$vectors[, dominant_index])
  if (sum(stable_size_distribution) < 0) {
    stable_size_distribution <- -stable_size_distribution
  }
  stable_size_distribution <- stable_size_distribution /
    sum(stable_size_distribution)
  
  list(
    annual_matrix = annual_matrix,
    lambda_annual = lambda_annual,
    r_annual = log(lambda_annual),
    stable_size_distribution = stable_size_distribution
  )
}

#Make one fixed-temperature year
create_fixed_temp_df <- function(fixdtemp) {
  data.frame(
    meantemp = rep(fixdtemp, 365),
    no.years.for.sim = rep(1, 365)
  )
}

#Annual lambda at a fixed temperature for every parameter combination
calc_fxd_temps_lambda <- function(fxd_Temp, Parameter_data) {
  fixed_temp_data <- create_fixed_temp_df(fixdtemp = fxd_Temp)
  Lambda <- numeric(nrow(Parameter_data))
  r_annual <- numeric(nrow(Parameter_data))
  
  for (i in seq_len(nrow(Parameter_data))) {
    monthly_matrices <- get_month_matrices(y = y, h = h, n = n, Temp_vector_data = fixed_temp_data, spawningmonth = default_params$spawningmonth, spawningday = default_params$spawningday,
      at0 = Parameter_data$at0[i],
      z0 = Parameter_data$z0[i]
    )
    
    result <- annual_ipm_analysis(monthly_matrices)
    Lambda[i] <- result$lambda_annual
    r_annual[i] <- result$r_annual
  }
  
  cbind(Parameter_data, Lambda = Lambda, r_annual = r_annual, Temp = fxd_Temp)
}

#Fluctuations lambdas

#amplitudes relationship to temp
amplitude_func<- function(meantemp, x = 5.4265, y = -0.0163){   
  amp<-( y * meantemp) + x
  return(amp)
}

#Make one deterministic seasonal year and calculate annual lambda
create_seasonal_temp_df <- function(vary_Temp) {
  day <- seq_len(365)
  data.frame(
    meantemp = amplitude_func(vary_Temp) *
      sin((2 * pi * day) / 365 - 2.5) + vary_Temp,
    no.years.for.sim = rep(1, 365)
  )
}

calc_varied_temps_lambda <- function(vary_Temp, Parameter_data) {
  seasonal_temp_data <- create_seasonal_temp_df(vary_Temp = vary_Temp)
  Lambda <- numeric(nrow(Parameter_data))
  r_annual <- numeric(nrow(Parameter_data))
  
  for (i in seq_len(nrow(Parameter_data))) {
    monthly_matrices <- get_month_matrices(y = y, h = h, n = n, Temp_vector_data = seasonal_temp_data, spawningmonth = default_params$spawningmonth, spawningday = default_params$spawningday,
      at0 = Parameter_data$at0[i],
      z0 = Parameter_data$z0[i]
    )
    
    result <- annual_ipm_analysis(monthly_matrices)
    Lambda[i] <- result$lambda_annual
    r_annual[i] <- result$r_annual
  }
  
  cbind(Parameter_data, Lambda = Lambda, r_annual = r_annual, Temp = vary_Temp)
}

############################################################################
#Periodic stable distribution and August median mass

get_periodic_month_distribution <- function(monthly_matrices, target_month_index) {
  if (length(monthly_matrices) != 12) {
    stop("monthly_matrices must contain 12 matrices")
  }
  
  annual_result <- annual_ipm_analysis(monthly_matrices)
  v <- annual_result$stable_size_distribution
  
  # Apply matrices up to and including the target month
  for (i in 1:target_month_index) {
    v <- monthly_matrices[[i]] %*% v
    v <- as.numeric(v)
    v <- v / sum(v)
  }
  
  return(v)
}


month_index_from_spawning <- function(target_month, spawningmonth) {
  match(target_month, c(spawningmonth:12, 1:(spawningmonth - 1)))
}


#median
weighted.median <- function(x, w) {
  w <- w[order(x)]
  x <- x[order(x)]

  prob <- cumsum(w)/sum(w)
  ps <- which(abs(prob - .5) == min(abs(prob - .5)))
  return(x[ps])
}

#august size distribution median mass - fixed mean temperature regime
aug_median_mass_fxdtemp <- function(fxd_Temp, at0, z0){
  
  fixed_temp_data <- data.frame(
    meantemp = rep(fxd_Temp, 365),
    no.years.for.sim = rep(1, 365)
  )
  
  monthly_matrices <- get_month_matrices(
    y = y,
    h = h,
    n = n,
    Temp_vector_data = fixed_temp_data,
    spawningmonth = default_params$spawningmonth,
    spawningday = default_params$spawningday,
    at0 = at0,
    z0 = z0
  )
  
  august_index <- month_index_from_spawning(target_month = 8, spawningmonth = default_params$spawningmonth)
  
  august_dist <- get_periodic_month_distribution(
    monthly_matrices = monthly_matrices,
    target_month_index = august_index
  )
  
  aug_median_mass <- weighted.median(y, august_dist) #exp(y)
  
  return(aug_median_mass)
}

#august size distribution median mass - seasonal fluctuating temperature regime
aug_median_mass_vary_temp <- function(vary_Temp, at0, z0){
  
  seasonal_temp_data <- create_seasonal_temp_df(vary_Temp = vary_Temp)
  
  monthly_matrices <- get_month_matrices(
    y = y,
    h = h,
    n = n,
    Temp_vector_data = seasonal_temp_data,
    spawningmonth = default_params$spawningmonth,
    spawningday = default_params$spawningday,
    at0 = at0,
    z0 = z0
  )
  
  august_index <- month_index_from_spawning(target_month = 8, spawningmonth = default_params$spawningmonth)
  
  august_dist <- get_periodic_month_distribution(
    monthly_matrices = monthly_matrices,
    target_month_index = august_index
  )
  
  aug_median_mass <- weighted.median(y, august_dist) #exp(y)
  
  return(aug_median_mass)
}

########################################################################