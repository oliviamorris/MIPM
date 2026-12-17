#Load packages needed
library(tidyr)
library(dplyr)
library(ggplot2)
library(cowplot)


#Source IPM functions R script and salmon specific parameters
source("Code/Salmonparams.R")
source("Code/MIPM_functions.R")

# Parameter combinations
at0 <- c(MT_at0, MT_at0 * 0.75, MT_at0 * 0.50)  #25 and 50% reduction from metabolically optimal growth
z0 <- c(MT_z0, MT_z0 * 1.25) #25% increase from metabolically optimal mortality

#Create parameter data
Params2test<-crossing(at0, z0) %>% 
  mutate(Growth = case_when(at0 == MT_at0 * 0.5 ~ "50pcnt_reduction", at0 == MT_at0 * 0.75 ~ "25pcnt_reduction", at0 == MT_at0 ~ "MT_growth"),
         Mortality = case_when(z0 == MT_z0 * 1.25 ~ "High_mortality", z0 == MT_z0 ~ "MT_mortality"))

################################################################################
#POP GROWTH: FIXED TEMPERATURES

temperature_values <- seq(0, 25, by = 1)

#Run MIPM for each fixed temperature
fixed_temperature_results <- lapply(
  temperature_values,
  function(temp_C) {calc_fxd_temps_lambda(fxd_Temp = temp_C, Parameter_data = Params2test)}
)

#combine all temperatures into one data frame
fixd_temps_lambdas <- do.call(rbind, fixed_temperature_results)
fixd_temps_lambdas <- as.data.frame(fixd_temps_lambdas)

#labels for plotting and groupings
fixd_temps_lambdas$Temp_model<- "Mean"
fixd_temps_lambdas$Param_combo <- paste(fixd_temps_lambdas$Growth, fixd_temps_lambdas$Mortality, sep="_")

fixd_temps_lambdas

################################################################################################
#POP GROWTH: FLUCTUATING TEMPERATURES

#Run MIPM for each seasonal temperatures
seasonal_temperature_results <- lapply(
  temperature_values,
  function(temp_C) {calc_varied_temps_lambda(vary_Temp = temp_C,Parameter_data = Params2test)}
)

#combine all temperatures into one data frame
lambdas_fluctuating <- do.call(rbind, seasonal_temperature_results)
lambdas_fluctuating <- as.data.frame(lambdas_fluctuating)

#labels for plotting and groupings
lambdas_fluctuating$Temp_model<- "Fluctuating"
lambdas_fluctuating$Param_combo <- paste(lambdas_fluctuating$Growth, lambdas_fluctuating$Mortality, sep="_")

lambdas_fluctuating

###########################################################################################
#MEDIANS FIXED TEMP

results <- lapply(temperature_values, function(temp_C) {
  
  peak <- sapply(seq_len(nrow(Params2test)), function(i) {
    aug_median_mass_fxdtemp(
      fxd_Temp = temp_C,
      at0 = Params2test$at0[i],
      z0 = Params2test$z0[i]
    )
  })
  
  as.data.frame(cbind(Params2test, peak = peak, Temp = temp_C))
})

fixd_temps_peaks <- do.call(rbind, results)
fixd_temps_peaks$Param_combo <- paste(fixd_temps_peaks$Growth, fixd_temps_peaks$Mortality, sep = "_")
fixd_temps_peaks

########################################################################################
#MEDIANS FLUCTUATING TEMP

results <- lapply(temperature_values, function(temp_C) {
  
  peak <- sapply(seq_len(nrow(Params2test)), function(i) {
    aug_median_mass_vary_temp(
      vary_Temp = temp_C,
      at0 = Params2test$at0[i],
      z0 = Params2test$z0[i]
    )
  })
  
  as.data.frame(cbind(Params2test, peak = peak, Temp = temp_C))
})

vary_temps_peaks <- do.call(rbind, results)
vary_temps_peaks$Param_combo <- paste(vary_temps_peaks$Growth, vary_temps_peaks$Mortality, sep = "_")
vary_temps_peaks

############################################################################################
#combine into one data frame for plotting

#add column where lambda is greater than 1 (rmax greater than 0)
fixd_temps_lambdas<-fixd_temps_lambdas[order(fixd_temps_lambdas$Param_combo),] 
fixd_temps_peaks<-fixd_temps_peaks[order(fixd_temps_peaks$Param_combo),]
fixd_temps_peaks$lambda_1<- fixd_temps_lambdas$Lambda >= 1

lambdas_fluctuating<-lambdas_fluctuating[order(lambdas_fluctuating$Param_combo),]
vary_temps_peaks<-vary_temps_peaks[order(vary_temps_peaks$Param_combo),]
vary_temps_peaks$lambda_1<- lambdas_fluctuating$Lambda >= 1

#rmax into into one data used for plotting
data2plot <- bind_rows(fixd_temps_lambdas, lambdas_fluctuating)

#############################################################

#PLOTS

#colours for plotting 
colorBlind8<-c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")

data2plot$Resource<- ifelse(data2plot$Growth == "50pcnt_reduction", "50% reduction", 
                            ifelse(data2plot$Growth == "MT_growth", "Metabolically optimal", "25% reduction"
                            ))
data2plot$Resource<- factor(data2plot$Resource, levels = c("Metabolically optimal","25% reduction","50% reduction"))
data2plot$Temp_model <- factor(data2plot$Temp_model, levels = c("Mean", "Fluctuating"))

ggplot(subset(data2plot, Mortality == "MT_mortality"),  aes(Temp, log(Lambda), group = Param_combo, colour = Resource, linetype = Temp_model))+
  annotate("rect", fill = "grey", alpha = 0.7, 
           xmin = 3, xmax = 15,
           ymin = -Inf, ymax = Inf) +
  geom_line(stat="smooth", size =1.5, se = F)+
  theme_cowplot(font_size = 18)+
  scale_colour_manual(values = colorBlind8)+
  labs(colour = "Resource level", y = expression(r[max]), x = expression("Temperature (" * degree * "C)"), linetype = "Thermal regime feature")+
  geom_hline(yintercept=0, linetype = "longdash", colour = "darkgrey")+
  coord_cartesian(ylim = c(-.5,2.5))

fixd_temps_peaks$Growth<- factor(fixd_temps_peaks$Growth, levels = c("MT_growth","25pcnt_reduction","50pcnt_reduction"))
ggplot(subset(fixd_temps_peaks, lambda_1 == TRUE & Mortality == "MT_mortality"), aes(Temp, peak, colour = Growth, group = Param_combo))+
  geom_line(size= 1.5)+
  theme_cowplot(font_size = 18)+
  scale_colour_manual(values = colorBlind8)+
  labs(x = expression("Temperature (" * degree * "C)"), y = "Median mass in August")+
  geom_line(data =  subset(vary_temps_peaks, lambda_1 == TRUE & Mortality == "MT_mortality"), aes(Temp, peak, colour = Growth, group = Param_combo) ,size = 1.5, linetype = "dashed")

#Supp fig 1
data2plot$mort<- ifelse(data2plot$Mortality == "High_mortality", "25% increase in mortality",  "Intrinsic mortality")
data2plot$mort<- factor(data2plot$mort, levels = c("Intrinsic mortality","25% increase in mortality"))

ggplot(data2plot,  aes(Temp, log(Lambda), group = Param_combo, colour = Resource, linetype = Temp_model))+
  annotate("rect", fill = "grey", alpha = 0.7, 
           xmin = 3, xmax = 15,
           ymin = -Inf, ymax = Inf) +
  geom_line(stat="smooth", size =1.5, se = F)+
  theme_cowplot(font_size = 18)+
  scale_colour_manual(values = colorBlind8)+
  labs(colour = "Resource level", y = expression(r[max]), x = "Temperature", linetype = "Thermal regime feature")+
  geom_hline(yintercept=0, linetype = "longdash", colour = "darkgrey")+
  facet_wrap(~mort)+
  coord_cartesian(ylim = c(-.5,2.5))


