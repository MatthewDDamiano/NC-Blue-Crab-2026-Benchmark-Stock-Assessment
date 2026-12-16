# NC DMF blue crab stock assessment
# M. Damiano & M. Zink
# Last modified: MDD 12-07-2026

rm(list=ls())
require(PBSadmb)
require(psychTools)
library(here)
setwd(here())
# Run script for model functions to get unchanging values like LW, Maturity
source("01_Functions_old.R")

# Run script to generate data inputs
# Set up data
# Model dimension
first_year = 1987
terminal_year = 2024
years = seq(first_year,terminal_year,1)

# read in data
catch.data <- as.matrix(read.csv("BC_catch_2seas_reconfig_mil.csv")) # "reconfig" refers to new two-season model
survey.data <- as.matrix(read.csv("BC_survey_2seas_reconfig_rescale.csv"))

# catch.data <- as.matrix(read.csv("BC_catch_2seas_reconfig_mil_1989.csv")) # "reconfig" refers to new two-season model
# survey.data <- as.matrix(read.csv("BC_survey_2seas_reconfig_rescale_1989.csv"))
# Note that year-season begins in May and ends with April of the following year
# Therefore, to the size-structured model, 1 = May, 12 = April (next year), which is important
# for telling the model when surveys, peak spawning occur

# set the number of years 
years = rep(first_year:terminal_year)

# set annual time step
n_t = length(years)

year_start = years[1]

year_end = tail(years, n = 1)

# set number of fleets
n_fleets = 1

# set seasonal timestep; 1=no seasonality
n_s = c(1,2)[2] 

# for retro
nsteps = n_t*n_s

# set blocks for time-varying quantities, parameters
n_block = n_s

# set number of surveys
n_survey = 2

# We assume that most things happen in season one (May-Oct), including (most) fishing, growth, and recruitment
# proportion of recruitment in each season
rec_seas_prop = c(0.9, 0.1) # set to 1 if annual
# proportion of growth in each season
grow_seas_prop = c(0.9,0.1) # set to 1 if annual - I don't think this gets used...

N_init_flag = 3 # what option for estimating initial N (8 options, see documentation)

# run data file setup
source("01_SetData_reconfig.R")

grow_flag = 1 # set to 1 to use internal VBGF, set to 0 to read in matrices 
# If reading in Jie's GTMs...
if(grow_flag == 0){
  GM <- array(NA, dim =c(length(size_bm),length(size_bm),2))
  
  # GM[,,1] <- as.matrix(read.csv("GTM_molt_early_MayOct.csv"))
  # GM[,,2] <- as.matrix(read.csv("GTM_molt_early_NovApr.csv"))

  GM[,,1] <- as.matrix(read.csv("GTM_molt_central_MayOct.csv"))
  GM[,,2] <- as.matrix(read.csv("GTM_molt_central_NovApr.csv"))

  # GM[,,1] <- as.matrix(read.csv("GTM_molt_late_MayOct.csv"))
  # GM[,,2] <- as.matrix(read.csv("GTM_molt_late_NovApr.csv"))
}

# Create input files for each model run
# Set input file directory
AM.code.dir = here("Assessment model and figure code")
result.dir = here()
scenario         = c('Reconfig base index sanity check Ninit opt3 rsig0.7 phases') # give a new name for each run so it creates a separate results folder
sce.dir          = paste(result.dir,'/',scenario,sep='')

input.dir        = paste(result.dir,'/',scenario,'/InputFiles',sep='')
input.season.dir = paste(input.dir,'/Season',sep='')
input.year.dir   = paste(input.dir,'/Year',sep='')

dir.create(sce.dir)
dir.create(input.dir)
dir.create(input.season.dir)
dir.create(input.year.dir)

file.copy(from=paste(AM.code.dir,'/NSLSAP01.exe',sep=''),to=sce.dir) 
file.copy(from=paste(AM.code.dir,'/PlotFuncs.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/reptoRlist.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/OutputPlots.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/01_RunPlots_reconfig.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/01_RunProj.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/01_ReadADMB.R',sep=''),to=sce.dir)
file.copy(from=paste(AM.code.dir,'/01_BRP.R',sep=''),to=sce.dir)

# Set model priors/parameters to estimate
# I took this out of a separate R file to make quick alternate model runs a bit easier

# Prior for M - cannot be estimated for blue crab
M_prior = matrix(c(M_value_as, 0.1, 1.2, -1, 0.2, 0.0, 1), nrow = n_s, ncol = 7, byrow = TRUE) 

# Lorenzen natural mortality b parameter prior - not used for blue crab
M_b_prior = matrix(c(0.25, 0.1, 1.0, -1, 0.2, 0.0, 1), nrow = n_s, ncol = 7, byrow = TRUE)

# cpue_power_prior
cpue_power_prior = c(1, 0.5, 1.5, -1, 0.5, 0, 1)
# fleet selectivity prior
f_sel_pars_prior = matrix(c(20, 0, 1000, 3, 1, 0, 1), nrow = 4, ncol = 7, byrow = TRUE)
# initial F prior
f_first_prior1 = matrix(c(F_init_v[1], -5, 5, 1, 1, 0.0, 1), nrow = n_fleets, ncol = 7, byrow = TRUE)
f_first_prior2 = matrix(c(F_init_v[2], -5, 5, 1, 1, 0.0, 1), nrow = n_fleets, ncol = 7, byrow = TRUE)
if(n_s > 1){
  f_first_prior = rbind(f_first_prior1, f_first_prior2)
} else {
  f_first_prior = f_first_prior1
  F_init_v = -0.1
}
# F deviations prior
f_devs_prior = matrix(c(0, -1000, 1000, 3, 1, 0.0, 4), nrow = n_s*n_fleets, ncol = 7, byrow = TRUE)
# Growth priors (season one)
# Linf_prior = c(Linf, 50, 400, -1, 0.5, 0, 1)
# K_prior = c(K, 0, 0.9, -1, 0.5, 0, 6)
# sd_Linf_prior = c(SELinf, 0, 0.5, -1, 0.5, 0, 1)
# sd_K_prior = c(SEK, 0, 0.5, -1, 0.5, 0, 1)
# rho_prior = c(rhoLinfK, -0.9, 0.9, -1, 0.5, 0, 1)
Linf_prior1 = c(Linf, 50, 400, -1, 0.5, 0, 1)
K_prior1 = c(K*0.9, 0, 2.0, -1, 0.5, 0, 1)
sd_Linf_prior1 = c(SELinf, 0, 0.5, -1, 0.5, 0, 1)
sd_K_prior1 = c(SEK, 0, 0.5, -1, 0.5, 0, 1)
rho_prior1 = c(rhoLinfK, -0.9, 0.9, -1, 0.5, 0, 1)
Linf_prior2 = c(Linf, 50, 400, -1, 0.5, 0, 1)
K_prior2 = c(K*0.1, 0, 1.0, -1, 0.5, 0, 1) # force K to be 10% of season 1 K to approximate lower growth in season 2
sd_Linf_prior2 = c(SELinf, 0, 0.5, -1, 0.5, 0, 1)
sd_K_prior2 = c(SEK, 0, 0.5, -1, 0.5, 0, 1)
rho_prior2 = c(rhoLinfK, -0.9, 0.9, -1, 0.5, 0, 1)
# Initial N prior
N_init_prior = c(N_init_tot, N_init_tot*0.01, N_init_tot*100, 1, 10, 0, 1)
N_mu_prior = c(N_init_mu, -10, 10, 1, 10, 0, 1)
N_sigma_prior = c(N_init_sigma, 0.001, 1.0, 1, 10, 0, 1)
# R proportion prior
R_l_pro_prior = c(0.1, 0, 1.0, -1, 0.5, 0, 1)
# SRR priors
alpha_prior = c(alpha, alpha*0.01, alpha*100, 1, 0.5, 0, 1)
beta_prior = c(beta, beta*0.01, beta*100, -1, 0.2, 0, 1)
# environmental effects prior
R_env_prior1 = matrix(c(0.25, 0.1, 1.0, -1, 0.2, 0.0, 1), nrow = 1, ncol = 7, byrow = TRUE)
R_env_prior2 = matrix(c(0.25, 0.1, 1.0, -1, 0.2, 0.0, 1), nrow = 1, ncol = 7, byrow = TRUE)
R_env_prior3 = matrix(c(0.25, 0.1, 1.0, -1, 0.2, 0.0, 1), nrow = 1, ncol = 7, byrow = TRUE)
R_env_prior = rbind(R_env_prior1, R_env_prior2, R_env_prior3)
# rec autocorrelation prior
R_autocor_prior = c(0, 0, 1, -1, 1, 0, 1)
# # rec devs prior information
R_devs_v_prior = c(0, -10, 10, 2, 1, 0, 1)
# R_devs_v_prior = c(0.05, -0.4, 0.62, 1, -1, 0, 1)
sd_R_devs_prior = c(sd_Rdevs, 0, 1, -1, -1, 0, 1)

# # sex information
Rsex = c(0.1, 0, 100, -1, 0.5, 0, 1)
# # length at 50% selection prior
L50_prior = c(L50, 80, 150, -1, 0.5, 0, 1)

# survey priors
# survey catchability power prior
q_power_prior = c(exp(-6), 0, 5, 1, 0.5, 0, 1)
# survey selectivity prior (season one)
survey_sel_prior1 = matrix(c(20, 0, 1000, -3, 1, 0.0, 1), nrow = n_s, ncol = 7, byrow=TRUE)
survey_sel_prior2 = matrix(c(20, 0, 1000, 3, 1, 0.0, 1), nrow = n_s, ncol = 7, byrow=TRUE)
survey_sel_prior = rbind(survey_sel_prior1,survey_sel_prior2)
# Number of years projected - not used, but required for data file
num.proj = 1

# Run script to generate .dat files for model input
source("01_DataGen_reconfig.R")

# Run assessment model
setwd(sce.dir)
file.create("NSLSAP01.DAT")
runAD("NSLSAP01",verbose=T) 

# Run plots
source("01_RunPlots_reconfig.R")
