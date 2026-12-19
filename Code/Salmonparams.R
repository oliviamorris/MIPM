#Atlantic salmon parameters

minmass<-0.03 #g
maxmass<-20000 #g, asymptotic body mass and upper MIPM boundary

timescale = 1 #1 day

spawningmonth_n = 11 #November
spawningday_n = 1 #1st of the month

#Data needed for fecundity function
adult_mass_at_maturity = 1600 #g
fecundity_lm_intercept = 0.265029
fecundity_lm_slope = 1.012753

mean_egg_size = 0.125
egg_size_sd = 0.2

#Data needed for growth
#activation energy
E=0.45
#at0 varied
MT_at0<- 0.0145767684333848 #Initial parameter estimate
  
#Survival
T_pk = 9.05793 #t peak
power = 0.25 #quarter power
E_D = 2.10602 #deactivation energy
#z0 varied
MT_z0<-0.009285401 #Initial parameter estimate for mortality

growth_sd_log <- 0.025  #sd of daily growth variation on the natural-log mass scale


default_params <- list(
  spawningmonth = spawningmonth_n,
  spawningday = spawningday_n,
  growth_sd_log = growth_sd_log,
  mean_egg_size = mean_egg_size,
  egg_size_sd = egg_size_sd
)
