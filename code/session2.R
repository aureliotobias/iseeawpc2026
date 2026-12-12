################################################################################
### Pre-Conference Workshop ISEE AWPC 2026 BKK                               ###
### Conducting Multicentre Studies in Environmental Epidemiology             ###
### Aurelio Tobias, Paul Chua, Lina Madaniyazi, Chris Ng, Masahiro Hashizume ###
### ------------------------------------------------------------------------ ###
### LAST UPDATE: 12 Dec 2026                                                 ###
################################################################################

rm(list = ls())

# Load packages and function ---------------------------------------------------

library(splines)
library(dlnm)
library(meta)
library(mixmeta)
library(gnm)
source("findmin.R")

# Load data and data management ------------------------------------------------

data <- read.csv("EngWales.csv")
data$date <- as.Date(data$date, "%d/%m/%Y")
data <- data[order(data$region, data$date), ]
data$dow <- factor(data$dow)
dlist <- split(data, data$regnames)
regions <- names(dlist)

# Generate latitudes by region.
lat <- c("N-East"=54.84815, "N-West"=53.58832, "York&Hum"=53.72352,
         "E-Mid"=52.85539, "W-Mid"=52.53304, "East"=52.03734,
         "London"=51.50583, "S-East"=51.24213, "S-West"=51.05361,
         "Wales"=52.02615)
lat <- unname(lat[regions])

################################################################################
# Two-stage design 
################################################################################

# First stage -----------------------------------------------------------------

logRR <- logRRse <- numeric(10)
bcoef <- matrix(NA, 10, 4)
bvcov <- vector("list", 10)
par(mfrow=c(2, 5))

# Degress of freedom for time-trend.
df <- 10
ny <- length(unique(data$year))
ndf <- df*ny

# Loop for regions.
for (i in 1:10) {
  sub <- dlist[[i]]
  
  # Crossbasis and model fit.
  argvar <- list(fun="ns", knots=quantile(sub$tmean, c(.10,.75,.90)))
  arglag <- list(fun="ns", knots=logknots(21, 3))
  cb <- crossbasis(sub$tmean, lag=21, 
                   argvar=argvar, arglag=arglag)

  model <- glm(all ~ cb + ns(time, df=ndf) + dow,
               data=sub, family=quasipoisson)
  mmt <- findmin(cb, model)
  pred <- crosspred(cb, model, cen=mmt, by=.1)
  plot(pred, "overall", main=regions[i], 
       xlab="Temperature (C)", ylab="RR",
       xlim=c(-10,30), ylim=c(0.99,2.0))

  # Risk heat P99 vs MMT for univariate meta-analysis.
  heat <- quantile(sub$tmean, .99)
  pred <- crosspred(cb, model, cen=mmt, at=heat)
  logRR[i] <- pred$allfit
  logRRse[i] <- pred$allse

  # Reduced crossbasis for multivariate meta-analysis.
  reduced <- crossreduce(cb, model, cen=mmt)
  bcoef[i, ] <- coef(reduced)
  bvcov[[i]] <- vcov(reduced)
}
par(mfrow=c(1, 1))

# Univariate meta-analysis ----------------------------------------------------

meta <- metagen(TE=logRR, seTE=logRRse, studlab=regions, sm="RR",
                random=TRUE, common=FALSE, method.tau="REML")
summary(meta)

# Forest plot.
forest(meta, xlab="RR", leftcols="studlab", leftlabs="Study",
       rightcols=c("effect", "ci"), rightlabs=c("RR", "95% CI"),
       backtransf=TRUE, details=FALSE)

# Univariate meta-regression --------------------------------------------------

meta.lat <- metareg(meta, ~ lat)
lat.seq <- seq(min(lat), max(lat), length.out=100)
pred.meta <- predict(meta.lat, newmods=lat.seq, transf=exp)

# Bubble plot.
bubble(meta.lat, main="Meta-regression by latitude",
       xlab="Latitude", ylab="RR", backtransf=TRUE, 
       ylim=c(0.95,1.2), xlim=c(51,55), 
       pch=19, col="grey",
       col.ref="black", lty.ref=3, box=FALSE)
lines(lat.seq, pred.meta$ci.lb, lty=2)
lines(lat.seq, pred.meta$ci.ub, lty=2)

# Multivariate meta-analysis --------------------------------------------------

mv <- mixmeta(bcoef ~ 1, bvcov, method="ml")
summary(mv)

# Reconstruct exposure-response curve.
aggregate(tmean ~ regnames, data=data, FUN=range)
x <- seq(floor(min(data$tmean)), ceiling(max(data$tmean)), by=1)
argvar <- list(fun="ns", knots=quantile(data$tmean, c(.10,.75,.90)),
               Boundary.knots=range(data$tmean))
basis <- do.call(onebasis, c(list(x=x), argvar))

mmt <- findmin(basis, coef=coef(mv), vcov=vcov(mv))
pred <- crosspred(basis, coef=coef(mv), vcov=vcov(mv),
                  model.link="log", cen=mmt, at=x)

# Exposure-response curve and risk estimate.
plot(pred, main="Multivariate meta-analysis",
     xlab="Temperature (C)", ylab="RR", 
     xlim=c(-10,30), ylim=c(0.99,2.0))

aggregate(tmean ~ regnames, data=data, FUN=function(x) quantile(x, .99))
heat <- as.character(round(quantile(data$tmean, .99)))
cbind(MMT=mmt, RR=pred$allRRfit[heat], lower=pred$allRRlow[heat], upper=pred$allRRhigh[heat])

# Multivariate meta-regression ------------------------------------------------

mv.lat <- update(mv, . ~ lat)
summary(mv.lat)

# Curves at the 25th and 75th percentiles of latitude.
lat.values <- quantile(lat, c(.25, .75))
lat.pred <- predict(mv.lat, newdata=data.frame(lat=lat.values), vcov=TRUE)
pred.low <- crosspred(basis, coef=lat.pred[[1]]$fit, vcov=lat.pred[[1]]$vcov,
                      model.link="log", cen=mmt, by=.1)
pred.high <- crosspred(basis, coef=lat.pred[[2]]$fit, vcov=lat.pred[[2]]$vcov,
                       model.link="log", cen=mmt, by=.1)

plot(pred.high, type="n", ci="n", 
     main="Effect modification by latitude",
     xlab="Temperature (C)", ylab="RR", 
     xlim=c(-10,30), ylim=c(0.99,2.0))
lines(pred.high, col=4, ci="area", ci.arg=list(density=40, col=4))
lines(pred.low, col=2, ci="area", ci.arg=list(density=40, angle=-45, col=2))
legend("top", c("Low (south)","High (north)"), col=c(2,4), lty=1, title="Latitude")

################################################################################
# Other designs.
################################################################################

# Pooled space-time-stratified case-crossover ----------------------------------

# Define stratum set.
data$region <- factor(data$region)
data$year <- factor(data$year)
data$month <- factor(data$month)
data$dow <- factor(data$dow)
data$stratum <- with(data, as.factor(region:year:month:dow))
data$ind <- tapply(data$all, data$stratum, sum)[data$stratum]

# Crossbasis and model fit.
argvar <- list(fun="ns", knots=quantile(data$tmean, c(.10,.75,.90)))
cb <- crossbasis(data$tmean, lag=21, 
                 group=factor(data$region),
                 argvar=argvar, arglag=arglag)

model <- gnm(all ~ cb, eliminate=stratum, subset=ind>0, data=data,
             family=quasipoisson, trace=FALSE)
mmt <- findmin(cb, model)
x <- seq(floor(min(data$tmean)), ceiling(max(data$tmean)), by=1)
pred <- crosspred(cb, model, cen=mmt, at=x)

# Exposure-response curve and risk estimate.
plot(pred, "overall", 
     main="Pooled space-time-stratified case-crossover",
     xlab="Temperature (C)", ylab="RR",
     xlim=c(-10,30), ylim=c(0.99,2.0))
heat <- as.character(round(quantile(data$tmean, .99)))
cbind(MMT=mmt, RR=pred$allRRfit[heat], lower=pred$allRRlow[heat], upper=pred$allRRhigh[heat])

# One-stage analysis ----------------------------------------------------------

# Aggergate dataset by region.
national <- merge(aggregate(all ~ date, data, sum), 
                  aggregate(tmean ~ date, data, mean), 
                  by="date")
national$time <- 1:nrow(national)
national$dow <- factor(as.POSIXlt(national$date)$wday)

# Crossbasis and model fit.
argvar <- list(fun="ns", knots=quantile(national$tmean, c(.10,.75,.90)))
cb <- crossbasis(national$tmean, lag=21,
                 argvar=argvar, arglag=arglag)

model <- glm(all ~ cb + ns(time, df=ndf) + dow,
             data=national, family=quasipoisson)
mmt <- findmin(cb, model)
x <- seq(floor(min(national$tmean)), ceiling(max(national$tmean)), by=1)
pred <- crosspred(cb, model, cen=mmt, at=x)

# Exposure-response curve and risk estimate.
plot(pred, "overall", 
     main="One-stage",
     xlab="Mean temperature (C)", ylab="RR", 
     xlim=c(-10,30), ylim=c(0.99,2.0))
heat <- as.character(round(quantile(national$tmean, .99)))
cbind(MMT=mmt, RR=pred$allRRfit[heat], lower=pred$allRRlow[heat], upper=pred$allRRhigh[heat])

################################################################################
### End of script                                                            ###
################################################################################

