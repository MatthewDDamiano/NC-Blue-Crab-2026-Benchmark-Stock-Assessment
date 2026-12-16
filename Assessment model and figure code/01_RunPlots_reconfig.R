source("reptoRlist.r");source("01_ReadADMB.r")
filename="NSLSAP01"
report<-read.admb(filename);par_est <- std_read("nslsap01.std")

# Geometric mean function for calculating terminal recruitment and fishing mortality
geomean <- function(x) {
  ## compute geometric mean of a time series x
  nx <- length(x)
  y <- prod(x)^(1 / nx)
  return(y)
}
# Call functions from Cao et al.'s old code and modified version of Yan Li's BRP code
source("PlotFuncs.r")
source('01_BRP.R')

# Plot observed vs. predicted catch
# windows(10,10)
par(mfrow=c(1,2))
plot(years, report$Catch_Obs[1,], type = "b", lwd = 1.5, col = "red", ylab = "Catch (1000 mt)", xlab = "Years", main = "Season 1")
lines(years, report$Catch_Pred[1,], lwd = 1.5, col = "black")
plot(years, report$Catch_Obs[2,], type = "b", lwd = 1.5, col = "red", ylab = "Catch (1000 mt)", xlab = "Years", main = "Season 2")
lines(years, report$Catch_Pred[2,], lwd = 1.5, col = "black")
legend("topright", cex = 0.75, c("Observed", "Predicted"), col = c("red", "black"), lty = 1)
# Plot observed vs. predicted indices of relative abundance
# windows(10,10)
par(mfrow=c(1,2))
plot(years, report$Survey_Index_Obs[1,], type = "b", lwd = 1.5, col = "red", ylab = "Survey index", xlab = "Years", main = "Season 1")
lines(years, report$Survey_Index_Pred[1,], lwd = 1.5, col = "black")
legend("topright", cex = 0.75, c("Observed", "Predicted"), col = c("red", "black"), lty = 1)
plot(years, c(rep(NA,17),report$Survey_Index_Obs[2,1:21]), type = "b", lwd = 1.5, col = "red", ylab = "Survey index", xlab = "Years", main = "Season 2")
lines(years, c(rep(NA,17),report$Survey_Index_Pred[2,18:38]), lwd = 1.5, col = "black")

# Plot starting selectivity vs. predicted selectivity by fleet and index
# windows(10,10)
par(mar=c(4,4,4,4))
par(mfrow=c(1,3))
plot(size_bm, sels, type ="b", col = "red", lwd = 1.5, ylab = "Fleet selectivity", xlab = "Size (mm)", ylim=c(0,1), main = "Fleet")
# lines(size_bm, report$Fleet_selectivity[1,], col = "black", lwd = 1.5)
# legend("topleft", cex = 0.8, c("Initial", "Estimated"), col=c("red","black"), lty = 1)
plot(size_bm, survey_sels1, type = "b",col = "red", ylab = "Survey selectivity (season 1)", xlab = "Size (mm)",ylim=c(0,1), main = "Survey season 1")
# lines(size_bm, report$Index_selectivity[1,], col = "black", lwd = 1.5)
plot(size_bm, survey_sels2, type = "b", col = "red", ylab = "Survey selectivity (season 2)", xlab = "Size (mm)",ylim=c(0,1), main = "Survey season 2")
# lines(size_bm, report$Index_selectivity[(n_t+1),], col = "black", lwd = 1.5)

# full.F <- array(NA, dim = c(38,2,23))
# for(i in 1:38){
#   for(s in 1:2){
#   full.F[i,s,] <- report$Fishing_Mortality[s,i]*report$Fleet_selectivity[1,]
#     }
#   }
# rowSums(full.F[,1,])

# Some calculated quantities
N.est <- rowSums(report$Abundance_at_Size)
N.est.sum <- N.est[1:n_t]+N.est[(n_t+1):(n_t*2)]
F_annual <- c((report$Fishing_Mortality[1,1:37] + report$Fishing_Mortality[2,1:37]),geomean(report$Fishing_Mortality[1,36:38])+(geomean(report$Fishing_Mortality[2,36:38])))
# try another way...
F_annual.sd <- sd(F_annual)
F_annual.se <- F_annual.sd/sqrt(length(F_annual))
F_annual.upper.CI <- F_annual + 1.96*F_annual.se
F_annual.lower.CI <- F_annual - 1.96*F_annual.se
f.est.s1 <- report$Fishing_Mortality[1,]
f.sd.s1 <- sd(f.est.s1)
f.se.s1 <- f.sd.s1/sqrt(length(f.est.s1))
f.upper.s1 <- f.est.s1 + 1.96*f.se.s1
f.lower.s1 <- f.est.s1 - 1.96*f.se.s1
# plot(f.est.s1, type = "l", col = "red")
# lines(f.upper.s1)
# lines(f.lower.s1)
f.est.s2 <- report$Fishing_Mortality[2,]
f.sd.s2 <- sd(f.est.s2)
f.se.s2 <- f.sd.s2/sqrt(length(f.est.s2))
f.upper.s2 <- f.est.s2 + 1.96*f.se.s2
f.lower.s2 <- f.est.s2 - 1.96*f.se.s2
# plot(f.est.s2, type = "l", col = "red")
# lines(f.upper.s2)
# lines(f.lower.s2)
# f.tot <- f.est.s1+f.est.s2
# f.upper.tot <- f.upper.s1 + f.upper.s2
# f.lower.tot <- f.lower.s1 + f.lower.s2
# plot(f.tot, type = "l", col = "red", ylim = c(0,max(f.upper.tot)))
# lines(f.upper.tot)
# lines(f.lower.tot)
rec.se <- par_est$std$PbdvLogRecruitDevs
rec.upper.CI <- exp((par_est$est$`PbnvLogRSPara[1]`+par_est$est$PbdvLogRecruitDevs)+(1.96*rec.se))
rec.lower.CI <- exp((par_est$est$`PbnvLogRSPara[1]`+par_est$est$PbdvLogRecruitDevs)-(1.96*rec.se))
#95% CIs for SSB
ssb.se <- par_est$std$SSB_out
ssb.upper.CI <- report$Spawning_stock_Biomass + 1.96*ssb.se
ssb.lower.CI <- report$Spawning_stock_Biomass - 1.96*ssb.se

# Vital rates plot: recruitment, abundance, SSB, F (season one), F (season two), F (annual)
# windows(10,10)
par(mar=c(4,3,3,4))
par(mfrow=c(1,3))
plot(years,report$recruitment_Pred, type = "l",  col = "black",lwd = 1.5, ylab = "Recruits (million crabs)", xlab = "Years",main = "Recruitment",ylim = c(0, max(rec.upper.CI)))
lines(years, rec.upper.CI, lty = "dashed")
lines(years, rec.lower.CI, lty = "dashed")
plot(years,N.est.sum, type = "l",  col = "black", lwd = 1.5, xlab = "Years", ylab = "Abundance (million crabs)", main = "Abundance", ylim = c(0, max(N.est.sum)))
plot(years,report$Spawning_stock_Biomass, type = "l",  col = "black", lwd = 1.5, xlab = "Years", ylab = "SSB (mt)", main = "Spawning Stock Biomass", ylim = c(0, max(ssb.upper.CI)))
lines(years, ssb.upper.CI, lty = "dashed")
lines(years, ssb.lower.CI, lty = "dashed")

# windows(10,10)
par(mfrow=c(1,3))
plot(years,report$Fishing_Mortality[1,], type = "l", lwd = 1.5, col = "black", ylab = "F (season 1)", xlab = "Years", main = "Season 1 Fishing Mortality", ylim = c(0,max(f.upper.s1)))
lines(years, f.upper.s1, lty = "dashed")
lines(years, f.lower.s1, lty = "dashed")
plot(years,report$Fishing_Mortality[2,], type = "l", lwd = 1.5, col = "black", ylab = "F (season 2)", xlab = "Years", main = "Season 2 Fishing Mortality", ylim = c(0,max(f.upper.s2)))
lines(years, f.upper.s2, lty = "dashed")
lines(years, f.lower.s2, lty = "dashed")
plot(years, F_annual, type = "l", lwd = 1.5, col = "black", ylab = "F (annual)", xlab = "Years", main = "Total annual fishing mortality", ylim = c(0,max(F_annual.upper.CI)))
lines(years, F_annual.upper.CI, lty = "dashed")
lines(years, F_annual.lower.CI, lty = "dashed")
# Get stock status
ssb.f0 <- EquiSSBFun(spr.f0,1,1) # SSBF0
ssb.fterm <- EquiSSBFun(spr.term,1,1) #SSBFterminal year
spr.fthresh <- SPRFunc(BRPsummary[1,'FTargetSpr'],n_t,0,0) #SPR F40
ssb.fthresh <- EquiSSBFun(spr.fthresh,1,1) #SSB F40 
spr.ftarg <- SPRFunc((BRPsummary[1,'FTargetSpr']*0.75),n_t,0,0) # 75% SPR F40
ssb.ftarg <- EquiSSBFun(spr.ftarg,1,1)  # SSB 75% F40
spr.f20 <- SPRFunc((BRPsummary[1,'FThreshSpr']),n_t,0,0) #SPR F20
ssb.f20 <- EquiSSBFun(spr.f20,1,1) # SSBF20, almost exactly the same as 50% of SSBF40

# Plot stock status
# windows(10,10)
# par(mfrow=c(1,2))
# plot(years, F_annual, type = "l", lwd = 1.5, col = "black", ylab = "Total F (annual)", xlab = "Years", ylim=c(0,1.5))
# lines(years, F_annual.upper.CI, lty = "dashed")
# lines(years, F_annual.lower.CI, lty = "dashed")
# lines(years, BRPsummary[,'FTargetSpr'], col = "blue")
# lines(years, BRPsummary[,'FTargetSpr']*0.75, col = "green")
# # lines(years, BRPsummary[,'FThreshSpr'], col = "red")
# legend("topleft", cex = 0.6, c("F40", "75%F40"), col=c("blue","green"), lty = 1)
# plot(years, report$Spawning_stock_Biomass, type = "l", lwd = 1.5, col = "black", ylab = "Spawning stock biomass (1000 mt)", xlab = "Years",, ylim=c(0,max(ssb.upper.CI)))
# lines(years, ssb.upper.CI, lty = "dashed")
# lines(year, ssb.lower.CI, lty = "dashed")
# lines(years, rep(ssb.fthresh,n_t), col = "blue")
# lines(years, rep(ssb.ftarg,n_t), col = "green")
# lines(years, rep(ssb.f20,n_t), col = "red")
# lines(years, rep((0.5*ssb.fthresh),n_t), col = "black")
# lines(years, rep((0.25*ssb.f0), n_t), col = "orange") # 25% SSBF0
# lines(years, rep((0.75*ssb.fthresh), n_t), col = "pink") # 75% SSBF40
# legend("topright", cex = 0.6, c("SSBF40", "SSB 75%F40", "SSBF20", "50% SSBF40", "25% SSBF0", "75% SSBF40"), col=c("blue","green", "red","black", "orange", "pink"), lty = 1)

# windows(10,10)
par(mfrow=c(1,2))
plot(years, F_annual, type = "l", lwd = 1.5, col = "black", ylab = "Total F (annual)", xlab = "Years", ylim=c(0,1.5))
lines(years, F_annual.upper.CI, lty = "dashed")
lines(years, F_annual.lower.CI, lty = "dashed")
lines(years, BRPsummary[,'FTargetSpr'], col = "blue")
lines(years, BRPsummary[,'FTargetSpr']*0.75, col = "green")
# lines(years, BRPsummary[,'FThreshSpr'], col = "red")
legend("topleft", cex = 0.6, c("F40", "75%F40"), col=c("blue","green"), lty = 1)
plot(years, c(report$Spawning_stock_Biomass[1:37],geomean(report$Spawning_stock_Biomass[36:38])), type = "l", lwd = 1.5, col = "black", ylab = "Spawning stock biomass (mt)", xlab = "Years",, ylim=c(0,max(ssb.upper.CI)))
lines(years, ssb.upper.CI, lty = "dashed")
lines(year, ssb.lower.CI, lty = "dashed")
lines(years, rep(ssb.fthresh,n_t), col = "blue")
lines(years, rep(ssb.ftarg,n_t), col = "green")
# lines(years, rep(ssb.f20,n_t), col = "red")
lines(years, rep((0.5*ssb.fthresh),n_t), col = "black")
# lines(years, rep((0.25*ssb.f0), n_t), col = "orange") # 25% SSBF0
# lines(years, rep((0.75*ssb.fthresh), n_t), col = "pink") # 75% SSBF40
legend("topright", cex = 0.6, c("SSBF40", "SSB 75%F40", "50% SSBF40"), col=c("blue","green", "black"), lty = 1)

# Calculate CIs for log-scale recruitment and Fdevs
# extract SEs from std object
# r.bc <- exp((sd_Rdevs^2)/2.0)

# f.se <- as.numeric(par_est$std[1:86])
# f.est <- as.numeric(par_est$est[1:86])
# # f.sd <- sd(f.est) # log sd for Fdevs
# # f.bc <- exp(f.sd^2 / 2.0)
# f.upper.CI <- f.est+1.96*f.se
# f.lower.CI <- f.est-1.96*f.se

# Plot log-scale recruitment and F devs with 95% CIs
# windows(10,10)
# par(mfrow=c(1,2))
# plot(seq(1982,2024,1),exp(par_est$est$`PbnvLogRSPara[1]`+par_est$est$PbdvLogRecruitDevs)*10, lwd = 1.5, type = "l", ylim = c(min(rec.lower.CI*10),max(rec.upper.CI*10)), ylab = "Estimated recruitment (millions of crabs)", xlab = "Years")
# lines(seq(1982,2024,1),rec.upper.CI*10, lty = "dashed")
# lines(seq(1982,2024,1),rec.lower.CI*10, lty = "dashed")
# plot(seq(1982,2024.5,0.5), f.est, type = "l", lwd = 1.5, ylab = "log-scale F deviations", xlab = "Year-season", ylim=c(min(f.lower.CI),max(f.upper.CI)))
# lines(seq(1982,2024.5,0.5), f.upper.CI, lty = "dashed")
# lines(seq(1982,2024.5,0.5), f.lower.CI, lty = "dashed")
# lines(years, log(BRPsummary[,'FTargetSpr']), col = "blue")
# lines(years, log(BRPsummary[,'FTargetSpr'])*0.75, col = "green")

# calculate dynamic B0 
# rec_pred <- c(report$recruitment_Pred[1:42],geomean(report$recruitment_Pred[41:43]))
# dSSB75F40 <- array(NA, dim = c(1,length(rec_pred)))
# dSSBF40 <- array(NA, dim = c(1,length(rec_pred)))
# dSSBF0 <- array(NA, dim = c(1,length(rec_pred)))
# # modify function to loop through recruitment vector
# DynSSBFun=function(dvSPR,iRS=1) # default is mean recruitment
# {
#   if(iRS==1)    #annual average R independent of spawner
#   {
#     alpha = rec_pred[i] # produce median equilibrium SSB e.g, Chesbay 2026 assessment
#     dvR = alpha*dvSPR
#   }
#   dvR
# }
# # loop through function
# for(i in 1:length(rec_pred)){
#   dSSBF40[i] <- DynSSBFun(spr.fthresh, 1)
#   dSSB75F40[i] <- DynSSBFun(spr.ftarg, 1)
#   dSSBF0[i] <- DynSSBFun(spr.f0, 1)
# }
# # Dynamic B0 SSB plot
# windows(10,10)
# par(mfrow=c(1,1))
# par(mar=c(3,3,3,3))
# plot(years, report$Spawning_stock_Biomass, type = "o", lwd = 1.5, col = "black", ylab = "Spawning stock biomass (1000 mt)", xlab = "Years", ylim=c(0,max(dSSBF0)))
# lines(years, dSSBF40, col = "blue")
# lines(years, dSSB75F40, col = "green")
# lines(years, 0.5*dSSBF40, col = "black")
# lines(years, dSSBF0, col = "purple")
# lines(years, rep((0.5*ssb.fthresh),n_t), col = "red")
# legend("topright", cex = 0.6, c("dSSBF40", "dSSB 75%F40", "50% dSSBF40", "dSSBF0", "50% sSSBF40"), col=c("blue","green", "black","purple","red"),lty = 1)
# 

# Plot survey index size composition
# windows(10,10)
PlotSLC() # if using the windows() function, will only show second season's comps
# Plot abundance at size (from Cao et al.'s original code)
# windows(10,10)
PlotAbun()

PlotCC(1,1)
PlotCC(1,2)

# Modify Cao et al.'s stock recruitment plot to give correct scale
# PlotR=function()
# {
#   Year=seq(report$BeginYear,report$EndYear,1)
#   R=report$recruitment_Pred
#   Rbar=report$Mean_Recruitment
#   Rdev=report$recruitment_log_Dev
#   RdevSD=report$recruitment_log_DevSD2
#   if(report$SexAtSizeLamda>0)
#   {SSB=report$Spawning_stock_Biomass
#   }else
#     SSB=report$Spawning_stock_Biomass_input
#   par(mfrow=c(3,1))
#   # par(mar = c(4, 4.5, 2, 0.5))
# 
#   plot(Year,R,ylab="Recruits (1000 mt)",xlab="Year",type='o',
#        col='black',cex=1.5,pch=20,lwd=1.5,lty='dashed',cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
#   plot(Year,Rdev,xlab="Year",ylab="Log recruitment deviation",type='b',
#        col='black',cex=1.5,pch=20,lty='dotted',cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
#   abline(h=0,col="gray",lwd=1.5)
#   plot(SSB,R,xlab="Spawning biomass (1000 mt)",ylab="Recruits (1000 mt)",
#        col='black',cex=1.5,pch=20,cex.lab=1.5, cex.axis=1.5, cex.main=1.5, cex.sub=1.5)
#   par(mfrow=c(1,1))
# }
# Stock recruitment plot from Cao et al.'s original code
# windows(10,10)
PlotR()
# Plot to compare NAO index with log-scale recruitment deviations
#windows(10,10)
#par(mar=c(3,3,3,3))
#par(mfrow=c(1,2))
#plot(years,env.data[,2], type = "o", lwd = 1.5, ylab = "NAO index", xlab = "Years")
#lines(years,rep(0,length(years)), col = "black")
#plot(years,par_est$est$PbdvLogRecruitDevs, type = "o", lwd = 1.5, ylab = "log-scale recruitment deviations", xlab = "Years")
#lines(years,rep(0,length(years)), col = "black")


# Calculate index residuals
index_resids_s1 <- c()
index_resids_s1 <- report$Survey_Index_Obs[1,]-report$Survey_Index_Pred[1,]
index_resids_s2 <- c()
index_resids_s2 <- report$Survey_Index_Obs[2,1:21]-report$Survey_Index_Pred[2,18:38]
# 
# # Runs Tests
library(randtests)
runs.test(index_resids_s1)
runs.test(index_resids_s2)
library(DescTools)
RunsTest(index_resids_s1)
RunsTest(index_resids_s2)
# 
# # index_resids[29,2] <- 0.0 # test to see if failure s driven by large outliers
# # index_resids[37,2] <- 0.0
# #
# # runs.test(index_resids[,2])
# 
sigma_res1 <- sum(index_resids_s1)/38
sd_res1 <- sqrt(sigma_res1)
sigma_res2 <- sum(index_resids_s2)/21
sd_res2 <- sqrt(sigma_res2)
# 
sindex_resids_s1 <- index_resids_s1/sd_res1
sindex_resids_s2 <- index_resids_s2/sd_res2
# 
# # Index residual plots
# windows(10,10)
par(mfrow=c(1,2))
plot(years, index_resids_s1, type = "o", lwd = 1.5, ylab = "Residuals", xlab = "Years", main = "Season 1")
lines(years, rep(0,length(years)))
plot(seq(2004,2024,1), index_resids_s2,  type = "o", lwd = 1.5, ylab = "Residuals", xlab = "Years", main = "Season 2")
lines(seq(2004,2024,1), rep(0,21))
# 
# # The Graveyard
# 
# # Annual plots if using annual model
# # years = seq(1982,2024,1)
# # windows(10,10)
# # par(mfrow=c(1,2))
# # plot(years, report$Catch_Obs)
# # lines(years, report$Catch_Pred)
# # plot(years, report$Survey_Index_Obs)
# # lines(years, report$Survey_Index_Pred)
# # 
# # windows(10,10)
# # par(mfrow=c(1,2))
# # plot(size_bm, sels)
# # lines(size_bm, report$Fleet_selectivity[1,])
# # plot(size_bm, survey_sels)
# # lines(size_bm, report$Index_selectivity[1,])
# # 
# # #
# # windows(10,10)
# # par(mfrow=c(1,2))
# # plot(years, c(report$Fishing_Mortality[1:42],geomean(report$Fishing_Mortality[40:42])), lwd = 1.5, type = "o", ylab = "F", xlab = "Years", main = "Annual Fishing Mortality", ylim = c(0,2.0) ) # if annual
# # plot(years, report$Spawning_stock_Biomass, type = "o", lwd = 1.5, col = "black", ylab = "SSB (1000 mt)", xlab = "Years", main = "Spawning Stock Biomass", ylim=c(0,40))
# 
# # Other stuff
# # View(par_est$est)
# # write.csv(par_est, filename = "base_parestest.csv")
# # 
# # Fdevs_est <- as.numeric(par_est$est[1:86])
# # Fdevs_sd <- as.numeric(par_est$std[1:86])
# # Fdevs <- cbind(Fdevs_est,Fdevs_sd)
# # write.csv(Fdevs, "fdevs.csv")
# # Rdevs_est <- par_est$est$PbdvLogRecruitDevs
# # Rdevs_sd <- par_est$std$PbdvLogRecruitDevs
# # Rdevs <- cbind(Rdevs_est, Rdevs_sd)
# # write.csv(Rdevs, "rdevs.csv")
# # Initcomp <- par_est$est$MvNASPJD_1
# # Initcomp_sd <- par_est$std$MvNASPJD_1
# # initcomp <- cbind(Initcomp, Initcomp_sd)

Plot_GM_tb(1,6)
