
# block_array = array(1, dim=3)

# set size bins
# when you calculate sel, you're using the midpoint of each size class;
# anything size-based, you want to use the midpoint, not just sel, mat,
# growth

# define size bins (mm)
size_bins = seq(5,195,10) # midpoints are 10mm - 190mm in 10 mm increments

# size_bins = seq(10,230,20)
# midpoints
size_bm = c()
for(i in 2:length(size_bins)){
  size_bm[i-1] = size_bins[i]-5
}
size_bm = size_bm

# set length structure variable based on number of size bins
n_l = length(size_bm) # 19 size bins total

# set last year to year end to faciliate retrospective analysis
year_end_retro = year_end

# Biological specifications
########### Weight-Length #################
# set weight-length relationship parameters
WL_pars_m = matrix(NA, nrow = n_t, ncol = 2) # important to note whether these and size bins are in mm or cm (currently mm)
avg_fem_par1 <- log(mean(c(0.0034865,0.0000551)))
avg_fem_par2 <- mean(c(2.1165,1.8660))

for (n in 1:n_t) # default assumption is WL relationship ~ Rocco and Cao 2026
{
  # WL_pars_m[n,]=c(log(0.0034865),2.1165) # Chesbay F
  # WL_pars_m[n,]=c(log(0.0000551), 1.8660) # FL F
  # WL_pars_m[n,]=c(avg_fem_par1, avg_fem_par2) # avg of F pars from ChesBay and FL
  WL_pars_m[n,]=c(log(0.006413), 2.032393) # Rocco and Cao 2026 pars
}
weight_m <- get_weight(WL_pars_m,size_bm,n_t)
# plot(size_bm, weight_m[1,], type = "l", lwd = 2, ylab = "Weight (grams)", xlab = "Size bin midpoints (mm)") # check

########### Maturity #################
# Define maturity/sex change variables
L50 = 121.8 # old value 120 # can be used for female maturity even if there are no sex changes
F50 = 110 #length at 50% female maturity (for sex changing spp only) - not used for BC 
# inter = quantile(size_bm, 0.75)-quantile(size_bm,0.25) # interquartile range for use in the maturity function
inter = 17 #0.13 # set to slope par from logistic model fit to FI mature crab
# set maturity/sex change parameters
fe_prop_pars_m = matrix(NA, nrow = n_t, ncol = 2)
for(n in 1:n_t)
{
  fe_prop_pars_m[n,]=c(L50, inter)
}
fe_prop_pars_m
# plot(fe_prop_pars_m[,1]) # check
# for AM data gen
L50_mat = matrix(c(L50), ncol = 1, nrow = n_t, byrow = TRUE)
# check
maturity_m <- get_matu_prop(fe_prop_pars_m,F50,size_bm,n_t)
# par(mar=c(4,4,4,4))
# plot(size_bm, maturity_m[1,], type = "l",  xlab = "size bin midpoints (mm)", ylab = "Proportion mature")
# maturity_m <- get_mas(slope, L50, size_bm, n_t)
# plot(size_bm, maturity_m[1,], type = "l", lwd = 2, ylab = "Maturity", xlab = "Size bin midpoints (mm)") # check
# sex ratio
sex_ratio <- array(NA,dim=c(n_t,n_l))# assumes 50:50 split between males and females
sex_ratio[] <- 0.5

########### Natural Mortality #################
M =  0.6 # 0.87
# based on Eggleston et al. (2004); empirical value from Cope's M tool using Rocco and Cao's growth = 
# values range from 2.77 to 3.65
M_year_v = matrix(M, nrow = n_t, ncol = 1) 
# matrix for size effect on M
M_size_v = matrix(1, nrow = 1, ncol = n_l) # no size effect
M_value_as = M
M_m <- get_M(M_size_v,M_year_v)

########### Selectivity #################
# choose selectivity parameters
# logistic selectivity curve parameters (alpha, beta); slope and A50 (typically) age/size at 50% selection
sel_pars_v = c(121, 0.22) # 127, 0.15

dome_pars = c(10,0.1,150,0.05) # not used currently

# set gear selectivity curve type
# 2 = Logistic
sel_switch = 2
switch_v = matrix(data=rep(2,n_fleets), nrow = n_fleets, ncol=1) 
# set sel parameters 
sel_pars_m = matrix(NA, nrow = n_t, ncol = length(sel_pars_v))
for(n in 1:n_t)
{
sel_pars_m[n,]= sel_pars_v 
}
# check
sels <- cal_sels(sel_pars_v,sel_switch,dome_pars,size_bm)
# plot(size_bm, sels) # check

########### Fishing Mortality #################
# create empty array for F by year, season and fleet - needed for initialization
F_array = array(NA,c(n_t,n_s,n_fleets)) 
log_F_devs = array(-0.1,dim=dim(F_array)) # had to set to a high number for it to work
# Use avg of first three Fdevs for initial F
log_initF_s1 <- sum(log_F_devs[1:3,1,1])/3
log_initF_s2 <- sum(log_F_devs[1:3,2,1])/3
# log_initF_s1 <- log_initF_s2 <- -1
F_init_v = c(log_initF_s1,log_initF_s2) # will give identical results whichever one you choose

# F_init_v = c(-0.4,-1)
# selectivity blocks and parameters for data generation files
f_sel_n_bloc = 1 

f_sel_switch_v = matrix(NA, ncol = 1, nrow = n_fleets)
for(i in 1:n_fleets)
{
  f_sel_switch_v[i] = switch_v[i]
}
f_sel_block_array = array(1, dim=c(n_t,n_fleets,n_s))

########### Growth #################
# Von Bertalanffy growth function parameters
# Set up minimum and maximum size and increments 
Linc = 10
Lmin = size_bm[1]
Lmax = size_bm[19]
# Increment by which size changes

# Start with Rocco and Cao's (2026) growth estimates
# Eggleston et al. (2004) estimates: Linf = 216.9, K = 0.47
Linf = 150 # lower 160.89 (worth trying)
# CV for VBGF
vbcvK = 0.1 # start with 5% error
vbcvLinf = 0.1
# Standard error of Linf
# CV = sd/mean, sd = CV*mean
SELinf = vbcvLinf*Linf
#K 
K = 1.6
# Standard error of K
SEK = vbcvK*K
# correlation between Linf and K, we don't know this, but Linf and K tend to be negatively correlated for finfish
rhoLinfK = 0.1 # arbitrary small positive value
# for time-varying growth, create matrices for VBGF parameters - not used
Linf_v = matrix(Linf,nrow = n_t, ncol = 1)
SELinf_v = matrix(SELinf, nrow = n_t, ncol = 1)
K_v = matrix(K, nrow = n_t, ncol = 1)
SEK_v = matrix(SEK, nrow=n_t, ncol = 1)
rhoLinfK_v = matrix(rhoLinfK, nrow = n_t, ncol=1)
# set growth blocks to time-varying block
n_growblock = n_s
# matrix of growblocks for data generation
growblock_m <- matrix(NA, nrow = n_t, ncol = n_growblock)

########### Recruitment #################
# Define recruitment parameters # need for initialization
alpha = 100 # assume 100 million recruits a year to start

beta = 0.005 # not used in mean recruitment model, value from 2018 NC assessment
# SR relationship, 2 = 2 parameter BH
indicator = 1 # 1 is mean recruitment model, 2 is Beverton-Holt, 3 is Ricker, 4 is Cushing, 5 is BH with env effect, 6 is Ricker with env effects
# Spawning month: 
ssb_month = 3 # peak spawning is thought to occur during Jun-Aug; on new seasonal scale, July = 3

########### Population Dynamics #################
# Create initial proportion at age (PIA) - only needed if PIA option set to 1
N_init_tot =  100 # ~= 2x number of crab landed in 1988 converted to numbers (pounds x 0.356)

# If you use options 3- for initial condition:
N_init_mu = 3 # 3 for lognormal
N_init_sigma = 0.1

# 1987 s1 abundance-weighted length comps
N_init_comp = c(8.89E-04,	0.004808656,	0.028945613,	0.082554077,	0.133413916,
                0.116126747,	0.096717098,	0.086260818,	0.055818868,
                0.049401301,	0.045713459,	0.050653589,	0.060959496,	0.07103368,
                0.054554254,	0.035783075,	0.018577256,	0.006455366,	0.001333638)

# 1989 s1 abundance-weighted length comps
# N_init_comp = c(0.001578145,	0.011168992,	0.056495483,	0.106912462,
#                 0.103634197,	0.086479067,	0.060995842,	0.047515684,
#                 0.054754706,	0.049745535,	0.065007127,	0.06943604,
#                 0.069670117,	0.080034642,	0.067430397,	0.04684424,
#                 0.018408014,	0.00354313,	3.46E-04)

# check that it sums to 1
sum(N_init_comp)
# create vector for recruitment deviations - needed for initialization
R_devs_v = matrix(0, nrow = n_t, ncol = 1)

# set proportion of recruits going to each length class, depends on how we define recruitment
# Recruitment size bins: assumes recruitment to sizes 10-60mm based on average of
# empirical abundance-weighted fishery-independent proportions at size

# 10-40mm (min) - does not work with external GTMs - MDD 12-14-26
# R_l_pro <- c(0.01398440, 0.06919833, 0.29191857, 0.62489870, rep(0,n_l-4))

# 10-60mm
# R_l_pro <- c(0.005703967, 0.027404111, 0.115766598, 0.236561264, 0.302881925, 0.311682135,
#              rep(0,n_l-6))

# 10-70mm
# R_l_pro <- c(0.004387111, 0.021382815, 0.091593480, 0.186367782, 0.236702499, 0.241573097,
#             0.217993215, rep(0,n_l-7))

# rec size bins 10-80mm
# R_l_pro <- c(0.003603367, 0.017854590, 0.077390745,
#              0.157077347, 0.198493666, 0.201303513,
#              0.180536289, 0.163740483, rep(0,n_l-8))

# 10-90mm
# R_l_pro <- c(0.003054127, 0.015400104, 0.067546460, 0.137058009, 0.172555393, 0.174150131,
#             0.155305467, 0.140385434, 0.134544876, rep(0,n_l-9))

# 10-100mm
# R_l_pro <- c(0.002639848, 0.013577665, 0.060238419, 0.122555293, 0.153919161, 0.154794425,
#               0.137275069, 0.123665557, 0.118070510, 0.113264053, rep(0,n_l-10))

# # and for rec size bins 10-110mm 
R_l_pro <- c(0.002296757, 0.012052324, 0.054041171, 0.110212046, 0.138128563,
             0.138395824, 0.122043327, 0.109576488, 0.104202749, 0.099477993,
             0.109572758, rep(0,n_l-11))
# # 10-120 mm (pre-recruit stage from two-stage model)
# R_l_pro <- c(0.00206122, 0.01094886, 0.04940592, 0.10082759, 0.12611685, 0.12607112,
#              0.11073155, 0.09923093, 0.09408277, 0.08954249, 0.09836272, 0.09261799,
#              rep(0,n_l-12))

n_R_l = length(which(R_l_pro != 0))

# sd for rec devs
sd_Rdevs = 0.7

# for environmental effects
# fit environmental effects to rec devs? 1 = yes, 0 = no
R_fit_env = 0

# number of environmental data sets - default setting is 3
n_env = 3

# environmental data matrix (year x n_env)
env_data = matrix(0, nrow = n_t, ncol = n_env)
# for(i in 1:n_t){
#   env_data[i] <- env.data[i,2] # uncomment if R_fit_env = 1
# }

########### Survey #################
# set survey catchability 
survey_q = exp(-6) # arbitrarily low value

# Survey selectivity parameters (first season or annual)
survey_sel_pars_s1 = c(10,0.1)
survey_sel_pars =  survey_sel_pars_s1
survey_sel_pars_s2 = c(50,0.1) # initialized based on estimate


# select survey selectivity relationship; 2 = logistic, 3 = double logistic, 4 = 4 par double
survey_sel_switch = 2
survey_sels1 <- cal_sels(survey_sel_pars_s1,survey_sel_switch,dome_pars,size_bm)
survey_sels2 <- cal_sels(survey_sel_pars_s2,survey_sel_switch,dome_pars,size_bm)
# plot(size_bm, survey_sels) # check

# matrix of survey sel pars
if(n_s > 1){
survey_sel_pars_m = matrix(NA, ncol = length(survey_sel_pars), nrow = n_s)
survey_sel_pars_m = rbind(survey_sel_pars_s1, survey_sel_pars_s2)
} else {
  # survey_sel_switch = 2
  survey_sel_pars_m = matrix(NA, ncol = length(survey_sel_pars), nrow = n_t) # use if annual, will overwrite above
  for (n in 1:n_t)
  {
    survey_sel_pars_m[n,] = survey_sel_pars_m # currently assumes same selectivity by season
  }
}


