#Supplementary code for Atlantic salmon parameter derivations

#Packages needed
library(ggplot2)
library(dplyr)
library(minpack.lm)
library(cowplot)

#read in digitised data
ogmtestdata<-read.csv("Data/OGMdata.csv")

#subset temperature data
tempdata<-ogmtestdata[!is.na(ogmtestdata$Temperature), ]

#remove IDs with less than 5 measurements
tempdata_subs<-tempdata %>% 
  group_by(ID) %>% 
  filter(n() >= 5)


#Subset data
ID12 <-subset(tempdata, ID == 12)
ID16 <-subset(tempdata, ID == 16)
ID24 <-subset(tempdata, ID == 24)
ID25 <-subset(tempdata, ID == 25)
ID26 <-subset(tempdata, ID == 26)
ID27 <-subset(tempdata, ID == 27)

growthdata<-rbind(ID12, ID16, ID24, ID25, ID26, ID27)

#OGM. Mass m reached over developmental time t
ogm <- function(t, a, t0, m0 = 0.03, mA = 20000){ #t: time in days, Tc: temp degrees celsius, t0: normalisation constant, a: slope, alpha=-E/kT_0^2
  k <- 8.617*(10^(-5))
  m <- mA * ( 1- (1-((m0/mA)^0.25)) * (exp(-a*(t+t0)/(4*(mA^0.25))) )) ^4
  return(m) #mass reached after amount of time t
}

#fit nlls
ogm_nls_12<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID12, start=list(a = 0.01, t0 = 0) )

ogm_nls_16<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID16, start=list(a = 0.01, t0 = 0) )

ogm_nls_24<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID24, start=list(a = 0.01, t0 = 0) )

ogm_nls_25<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID25, start=list(a = 0.01, t0 = 0) )

ogm_nls_26<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID26, start=list(a = 0.01, t0 = 0) )

ogm_nls_27<- nlsLM(Weight_g ~ ogm(t = Standardised_day, a, t0),
                   data=ID27, start=list(a = 0.01, t0 = 0) )

#visulaise
p12<-ggplot(aes(Standardised_day, Weight_g), data = ID12)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_12)))+
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")
p16<-ggplot(aes(Standardised_day, Weight_g), data = ID16)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_16)))+
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")
p24<-ggplot(aes(Standardised_day, Weight_g), data = ID24)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_24)))+
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")        
p25<-ggplot(aes(Standardised_day, Weight_g), data = ID25)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_25)))  +
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")
p26<-ggplot(aes(Standardised_day, Weight_g), data = ID26)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_26)))+
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")
p27<-ggplot(aes(Standardised_day, Weight_g), data = ID27)+
  geom_point(alpha = .6)+
  geom_line(aes( y=predict(ogm_nls_27)))+
  theme_cowplot()+
  labs(x = "Time (Standardised day)", y = "Mass (g)")

plot_grid(p12, p16, p24, p25, p26, p27)


#parameter a from fits to data
a<-c(coef(ogm_nls_12)[1], coef(ogm_nls_16)[1], coef(ogm_nls_24)[1], coef(ogm_nls_25)[1], coef(ogm_nls_26)[1], coef(ogm_nls_27)[1])
#Time elapsed
t0<-c(coef(ogm_nls_12)[2], coef(ogm_nls_16)[2], coef(ogm_nls_24)[2], coef(ogm_nls_25)[2], coef(ogm_nls_26)[2], coef(ogm_nls_27)[2])
#Temperature
temps<-c(unique(ID12$Temperature), unique(ID16$Temperature), unique(ID24$Temperature), unique(ID25$Temperature), unique(ID26$Temperature), unique(ID27$Temperature))
at0stemps<-as.data.frame(cbind(a, t0, temps))
#Inverse temperature
at0stemps$inversetemp<- (1/( k * (at0stemps$temps +273))) - (1/( k * (273)))
at0stemps

lma<-lm(log(at0stemps$a)~ at0stemps$inversetemp)

ggplot(at0stemps, aes(inversetemp, log(a)))+
  geom_point()+
  geom_line(aes( y=predict(lma)), col = "red", size = 1)+
  theme_cowplot(font_size = 18)+
  labs(x = expression('1/kT - 1/kT'[0]), y = expression('log ('*a*')'  ))


###Mortality derivation###

#Read in data
mortality_data<-read.csv("Data/mortalitydata.csv")

#Inverse sharpe-schoolfield function
Mort_Inv_sharpeschoo<- function(Tc, T_pk, E_D, X0){ #Tc: temp in cels, T_pk: thermal optimum(in this case minimum), E_D: deactivation energy, S0: inverse s-s constant
  #Convert input temps to kelvin
  Temp <- Tc+273.15
  T_pk_kel<-T_pk+273.15
  #Assign T_ref, E and k
  T_ref<- 0+273.15 #in kelvins
  E<- 0.45 #Activation energy
  k<- 8.617*(10^(-5)) #Boltzmann's constant
  #Eqn
  Inv_S_S<- X0 * (( ( ( ( - E * exp( (E_D*(Temp-T_pk_kel))/(Temp*T_pk_kel*k) )  + E - E_D)  )* exp( - (( E*(Temp-T_ref))/ (Temp * T_ref * k)) ) ) /  (  E-E_D )))  
  return(Inv_S_S)
}


schoofit<- nlsLM(OriginalTraitValue ~ Mort_Inv_sharpeschoo(ConTemp,T_pk, E_D, X0), data=mortality_data, start = list(T_pk=9, E_D=4, X0=0))

#Visualise the fit

#for this generate a vector of x axis variable for plotting
Lengths <- seq(min(mortality_data$ConTemp),max(mortality_data$ConTemp),len=109)
predic2plotschoo<- Mort_Inv_sharpeschoo(Lengths, coef(schoofit)["T_pk"], coef(schoofit)["E_D"], coef(schoofit)["X0"])

ggplot(mortality_data, aes(ConTemp, OriginalTraitValue))+
  geom_point()+
  geom_line(aes( y= predic2plotschoo, x =  Lengths), col = "red", size = 1)+
  labs(y="Brown trout embryo mortality rate", x=expression(Temperature~degree~C))+
  theme_cowplot(font_size = 18)


#SHIFTING

#arrhenius mortality
arrhenius<- function(m, Tc, z0 = 19.24, power = -0.25, E = 0.45){ #parameters from savage et al
  Temp = Tc+273.15    #convert Tc to kelvin
  k<- 8.617*(10^(-5)) #Boltzmann's constant
  Z <- exp(z0) * (m^ (power)) * exp(-(E/(k*Temp))) #mortality rate/year from savage et al 
  dailyZ <- Z/365.25 #/day
  return(dailyZ)
}

temps<-0:30

Z_arrh<-arrhenius(m = 0.04930978, Tc = temps)
Z<-Mort_Inv_sharpeschoo(X0 = as.numeric(coef(schoofit)["X0"]), Tc= temps, T_pk = as.numeric(coef(schoofit)["T_pk"]), E_D = as.numeric(coef(schoofit)["E_D"]))

#calculate shift
embryo_mass_g <- 0.04930978 #from Ojanguren et al. (2003)
Tc_ref <- 12

T_pk_fit <- as.numeric(coef(schoofit)["T_pk"])
E_D_fit <- as.numeric(coef(schoofit)["E_D"])
as.numeric(coef(schoofit)["X0"])

z_savage_ref <- arrhenius(m = embryo_mass_g, Tc = Tc_ref)
iss_shape_ref <- Mort_Inv_sharpeschoo(Tc = Tc_ref, T_pk = T_pk_fit, E_D = E_D_fit, X0 = 1) #calculate inverse Sharpe–Schoolfield curve at reference temperature for unit of xo

X0_calibrated <- z_savage_ref / iss_shape_ref
z0_calibrated <- X0_calibrated * embryo_mass_g^0.25

move<-Mort_Inv_sharpeschoo(X0 = X0_calibrated, Tc= temps, T_pk = as.numeric(coef(schoofit)["T_pk"]), E_D = as.numeric(coef(schoofit)["E_D"]))

ggplot()+
  geom_line(aes(x = temps,y = log(move)), col = "firebrick2")+
  geom_line(aes(x = temps,y = log(Z)), col = "firebrick2", alpha = .2)+
  geom_line(aes(x = temps,y = log(Z_arrh)))+
  geom_segment(aes(x = 12, y = -1.8, xend = 12, yend = -3), arrow = arrow(length = unit(0.5, "cm")), col = "firebrick2")+
  labs(x=expression(Temperature~degree~C), y = "ln(z)")+
  theme_cowplot(font_size = 18)


