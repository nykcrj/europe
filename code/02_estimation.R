## ===================================================================== ##
#
# Purpose
# - Runs the econometric estimation pipeline (fixest) for the main specification
#   and multiple robustness/extension blocks controlled by SWITCH_* flags.
# - Writes regression outputs (coefficients, vcov matrices, predictions) to ../results/
#   which are then plotted/assembled into paper and SI figures by the Python scripts.
#
# Downstream plotting
# - 03_plot_predictions.py, 03_plot_map_heterogeneity.py, 03_cumulative.py, etc.
#   read these files and create the final figure PDFs/PNGs.
#
# Usage note
# - The calculation of marginal effects is currently commented out (lines 105-152) because it requires 
#   large memory and long runtime.
# 
## ===================================================================== ##

## prediction with user-specified cov-matrix
predict.fixest <- function(model_fixest, newdata){
  m.mat <- as.matrix(newdata)
  m.coef <- coef(model_fixest)
  vcov <- vcov(model_fixest)
  m.coef <- m.coef[labels(m.coef)[[1]] %in% labels(m.mat)[[2]]]
  m.vcov <- vcov[labels(vcov)[[1]] %in% labels(m.mat)[[2]], labels(vcov)[[2]] %in% labels(m.mat)[[2]]]
  fit <- as.vector(m.mat %*% m.coef)
  se.fit <- sqrt(diag(m.mat%*%m.vcov%*%t(m.mat)))
  return(list(fit=fit, se.fit=se.fit))
}

## ===================================================================== ##

SWITCH_MAIN <- TRUE
SWITCH_NATIONAL <- TRUE

SWITCH_BINS <- TRUE
SWITCH_POLYNOMIAL <- TRUE
SWITCH_SPLINE5 <- TRUE

SWITCH_ROBUSTNESS <- TRUE

SWITCH_LAGS <- TRUE
SWITCH_LAGS_SPLINE <- TRUE
SWITCH_DYNAMIC <- TRUE
SWITCH_DYNAMIC_INTERVAL <- TRUE

SWITCH_HETEROGENEITY <- TRUE
SWITCH_HETEROGENEITY_BY_INDUSTRY <- TRUE
SWITCH_HETEROGENEITY_BY_INDUSTRY_SEASONAL <- TRUE

SWITCH_HETEROGENEITY_MULTIPLE <- TRUE

SWITCH_BALANCED <- TRUE

SWITCH_BINS_BYREGION <- TRUE
SWITCH_PRECIPITATION_CONTROLS <- TRUE
SWITCH_PRECIPITATION_SPLINE <- TRUE

SWITCH_ROBUSTNESS_UK <- TRUE
SWITCH_ROBUSTNESS_SURPRISES <- TRUE

## ===================================================================== ##

if (SWITCH_MAIN) {

print("MAIN")
library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational.csv')

## ===================================================================== ##

if (FALSE) {

library(splines)
library(marginaleffects)
library(sandwich)

df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
knots <- c(277.15, 283.15, 289.15)
model_lm <- lm(dependent ~ bs(T_mean, knots=knots, degree=3) + 
						P_mean + UNIT_ID + TIME_FE + UNIT_ID * TIME,
						df, weights=df$weight_total)
coeffs <- data.frame(coef(model_lm))
cl_vcov_mat <- vcovCL(model_lm, cluster = df$iso3)

#save.image(file = "my_work_space.RData")
#load("my_work_space.RData")

## ======

coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.5))
newdata <- data.frame(
  T_mean = coords,
  P_mean = 0,
  UNIT_ID = factor('AL011', levels = levels(df$UNIT_ID)),
  TIME = 2015,
  iso3 = factor('ALB', levels = levels(df$iso3)),
  TIME_FE = factor(paste0('T', 2015), levels = levels(df$TIME_FE))
)

predictions <- predict(model_lm, vcov=cl_vcov_mat, newdata=newdata, se.fit=TRUE, interval="confidence") # - predict(model_lm, newdata=newdata))
pred <- data.frame(y=predictions$fit)
pred$lwr <- predictions$lwr
pred$upr <- predictions$upr
pred$T_mean <- newdata$T_mean
write.csv(pred, '../results/predicted_splines_subnational_lm.csv')

## ======

mfx <- slopes(model_lm, vcov=cl_vcov_mat, newdata=newdata, variables = "T_mean")
write.csv(data.frame(mfx), '../results/marginals_splines_subnational_lm.csv')

}

} # END SWITCH MAIN

## ===================================================================== ##

if (SWITCH_NATIONAL) {
print("NATIONAL")

library(fixest)
df <- read.csv("../data/finaldata_national_BHM.csv")
df$TIME_FE <- as.factor(df$TIME)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df$P_mean_2 <- df$P_mean ** 2.
df["dependent"] <- df["g_gdp_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean + T_mean_2 +
								P_mean + P_mean_2 | iso3 + TIME_FE + iso3[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
newdata <- data.frame(list(T_mean=coords - meanvalue))
newdata$T_mean_2 <- coords ** 2. - meanvalue ** 2.
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
pred <- data.frame(predict.fixest(model_fixest, newdata))
pred$T_mean <- coords
write.csv(pred, '../results/predicted_quadratic_national_BHM_all.csv')
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_national_BHM_all.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_national_BHM_all.csv')

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_national_BHM_matchedsample.csv")
df$TIME_FE <- as.factor(df$TIME)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df$P_mean_2 <- df$P_mean ** 2.
df["dependent"] <- df["g_gdp_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean + T_mean_2 +
								P_mean + P_mean_2 | iso3 + TIME_FE + iso3[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
newdata <- data.frame(list(T_mean=coords - meanvalue))
newdata$T_mean_2 <- coords ** 2. - meanvalue ** 2.
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
pred <- data.frame(predict.fixest(model_fixest, newdata))
pred$T_mean <- coords
write.csv(pred, '../results/predicted_quadratic_national_BHM_matchedsample.csv')
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_national_BHM_matchedsample.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_national_BHM_matchedsample.csv')

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_national_EU.csv")
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df$P_mean_2 <- df$P_mean ** 2.
df["dependent"] <- df["g_gdp_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean + T_mean_2 +
								P_mean + P_mean_2 | iso3 + TIME_FE + iso3[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
newdata <- data.frame(list(T_mean=coords - meanvalue))
newdata$T_mean_2 <- coords ** 2. - meanvalue ** 2.
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
pred <- data.frame(predict.fixest(model_fixest, newdata))
pred$T_mean <- coords
write.csv(pred, '../results/predicted_quadratic_national_EU_gdp.csv')
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_national_EU_gdp.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_national_EU_gdp.csv')

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_national_EU.csv")
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df$P_mean_2 <- df$P_mean ** 2.
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean + T_mean_2 +
								P_mean + P_mean_2 | iso3 + TIME_FE + iso3[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
newdata <- data.frame(list(T_mean=coords - meanvalue))
newdata$T_mean_2 <- coords ** 2. - meanvalue ** 2.
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
pred <- data.frame(predict.fixest(model_fixest, newdata))
pred$T_mean <- coords
write.csv(pred, '../results/predicted_quadratic_national_EU_gva.csv')
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_national_EU_gva.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_national_EU_gva.csv')

} # END SWITCH NATIONAL

## ===================================================================== ##

if (SWITCH_BINS) {
print("BINS")

library(fixest)
df <- read.csv("../data/finaldata_subnational_bins4deg.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean_b00 + T_mean_b01 + T_mean_b02 + T_mean_b03 + T_mean_b05 + 
									P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_binned_subnational_4deg.csv')

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_subnational_bins2deg.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean_b00 + T_mean_b01 + T_mean_b02 + T_mean_b03 + T_mean_b04 +
									T_mean_b05 + T_mean_b06 + T_mean_b08 + T_mean_b09 +
									P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_binned_subnational_2deg.csv')

} # END SWITCH BINS

## ===================================================================== ##

if (SWITCH_POLYNOMIAL) {
print("POLYNOMIAL")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ T_mean + T_mean_2 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
newdata <- data.frame(list(T_mean=coords - meanvalue))
newdata$T_mean_2 <- coords ** 2. - meanvalue ** 2.
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
pred <- data.frame(predict.fixest(model_fixest, newdata))
pred$T_mean <- coords
write.csv(pred, '../results/predicted_quadratic_subnational.csv')
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational.csv')

} # END SWITCH POLYNOMIALS

## ===================================================================== ##

if (SWITCH_SPLINE5) {
print("SPLINES")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(275.15, 279.15, 283.15, 287.15, 291.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + b7 + b8 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines5_subnational.csv')

} # END SWITCH SPLINE 5

## ===================================================================== ##

if (SWITCH_ROBUSTNESS) {
print("ROBUSTNESS")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$TIME_SQ <- as.double(df$TIME**2.)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME] + UNIT_ID[TIME_SQ], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_sqtrends.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_sqtrends.csv')

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_notrends.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_notrends.csv')

## ===================================================================== ##
## robustness: gdp

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gdp_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_gdp.csv')

} # END SWITCH ROBUSTNESS

## ===================================================================== ##

if (SWITCH_LAGS) {
print("LAGS")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]

## =============
library(dplyr)
df <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dummy = dplyr::lag(T_mean, n=5))
    )
dfz <- df[complete.cases(df[, c('T_mean', 'dependent', 'dummy')]), ]

## =============

model_fixest <- feols(dependent ~ l(T_mean, 0) + l(T_mean_2, 0) +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_0lags.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_0lags.csv')

model_fixest <- feols(dependent ~ l(T_mean, 0:2) + l(T_mean_2, 0:2) +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_2lags.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_2lags.csv')

model_fixest <- feols(dependent ~ l(T_mean, 0:5) + l(T_mean_2, 0:5) +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_5lags.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_5lags.csv')

## =============

library(dplyr)
dfz <- data.frame(
    dfz %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dependent_l1 = dplyr::lag(dependent, n=1))
    )
dfz <- dfz[!is.na(dfz$dependent_l1), ]
dfz <- dfz[complete.cases(dfz[, c('T_mean', 'dependent')]), ]

model_fixest <- feols(dependent ~ l(T_mean, 0) + l(T_mean_2, 0) +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_0lags_dyn.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_0lags_dyn.csv')

model_fixest <- feols(dependent ~ l(T_mean, 0:2) + l(T_mean_2, 0:2) +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_2lags_dyn.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_2lags_dyn.csv')

model_fixest <- feols(dependent ~ l(T_mean, 0:5) + l(T_mean_2, 0:5) +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfz, cluster = ~iso3, weights=dfz$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic_subnational_5lags_dyn.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic_subnational_5lags_dyn.csv')

} # END SWITCH LAGS

## ===================================================================== ##

if (SWITCH_LAGS_SPLINE) {
print("LAGS_SPLINES")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]

library(dplyr)
df <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(T_l1 = dplyr::lag(T_mean, n=1)) %>%
    mutate(T_l2 = dplyr::lag(T_mean, n=2)) %>%
    mutate(T_l3 = dplyr::lag(T_mean, n=3)) %>%
    mutate(dependent_l1 = dplyr::lag(dependent, n=1))
    )
df <- df[complete.cases(df[, c('T_mean', 'dependent', 'T_l3', 'dependent_l1')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + 
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_l3cntrl.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_l3cntrl.csv')

knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_l1, knots=knots, degree=3) # knots = df - degree
splinebasisnames1 <- paste0('l1', 1:ncol(bsmat))
df[, splinebasisnames1] <- bsmat

knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_l2, knots=knots, degree=3) # knots = df - degree
splinebasisnames2 <- paste0('l2', 1:ncol(bsmat))
df[, splinebasisnames2] <- bsmat

knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_l3, knots=knots, degree=3) # knots = df - degree
splinebasisnames3 <- paste0('l3', 1:ncol(bsmat))
df[, splinebasisnames3] <- bsmat

model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + 
								l11 + l12 + l13 + l14 + l15 + l16 +
								l21 + l22 + l23 + l24 + l25 + l26 +
								l31 + l32 + l33 + l34 + l35 + l36 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_l3.csv')

meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2', splinebasisnames1, splinebasisnames2,
								splinebasisnames3)
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.

for (s in c(splinebasisnames1, splinebasisnames2, splinebasisnames3)) {
	for (v in s) {
		newdata[v] <- 0.
	}
}

newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_l3.csv')

## ===========

model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + 
								l11 + l12 + l13 + l14 + l15 + l16 +
								l21 + l22 + l23 + l24 + l25 + l26 +
								l31 + l32 + l33 + l34 + l35 + l36 +
								dependent_l1 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_l3gdp.csv')

meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2', splinebasisnames1, splinebasisnames2,
								splinebasisnames3, 'dependent_l1')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdata$dependent_l1 <- 0.

for (s in c(splinebasisnames1, splinebasisnames2, splinebasisnames3)) {
	for (v in s) {
		newdata[v] <- 0.
	}
}

newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_l3gdp.csv')

} # END SWITCH LAG_SPLINES

## ===================================================================== ##

if (SWITCH_DYNAMIC) {
print("DYNAMIC")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]

library(dplyr)
df <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dependent_l1 = dplyr::lag(dependent, n=1))
    )
df <- df[!is.na(df$dependent_l1), ]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]

library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + 
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_dynamic.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2', 'dependent_l1')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdata$dependent_l1 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_dynamic.csv')

} # END SWITCH DYNAMIC

## ===================================================================== ##

if (SWITCH_HETEROGENEITY) {
print("HETEROGENEITY")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ UNIT_ID:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-unit_subnational.csv')

for (unit in unique(df$UNIT_ID)) {
	meanvalue <- mean(df[df$UNIT_ID == unit, 'T_mean'])
	coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
	#newdata <- data.frame(list(T_mean=coords - meanvalue))
	newdata <- data.frame(list(P_mean = 0. * coords))
	newdata$P_mean_2 <- 0.
	for (var in names(coef(model_fixest))) {
		newdata[var] <- 0.
	}
	newdata[paste0('UNIT_ID', unit, ':T_mean')] <- coords - meanvalue
	try({
		pred <- data.frame(predict.fixest(model_fixest, newdata))
	}, silent = TRUE)
	pred$T_mean <- coords
	write.csv(pred, paste0('../results/predicted_linear-by-unit_subnational_', unit, '.csv'))
}

## ===================================================================== ##

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ iso3:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-country_subnational.csv')

for (iso3 in unique(df$iso3)) {
	meanvalue <- mean(df[df$iso3 == iso3, 'T_mean'])
	coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
	#newdata <- data.frame(list(T_mean=coords - meanvalue))
	newdata <- data.frame(list(P_mean = 0. * coords))
	newdata$P_mean_2 <- 0.
	for (var in names(coef(model_fixest))) {
		newdata[var] <- 0.
	}
	newdata[paste0('iso3', iso3, ':T_mean')] <- coords - meanvalue
	try({
		pred <- data.frame(predict.fixest(model_fixest, newdata))
	}, silent = TRUE)
	pred$T_mean <- coords
	write.csv(pred, paste0('../results/predicted_linear-by-country_subnational_', iso3, '.csv'))
}

## ================

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ iso3:T_mean +  iso3:T_mean_2 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic-by-country_subnational.csv')

for (iso3 in unique(df$iso3)) {
	meanvalue <- mean(df[df$iso3 == iso3, 'T_mean'])
	coords <- seq(min(df$T_mean), max(df$T_mean), by=1.)
	#newdata <- data.frame(list(T_mean=coords - meanvalue))
	newdata <- data.frame(list(P_mean = 0. * coords))
	newdata$P_mean_2 <- 0.
	for (var in names(coef(model_fixest))) {
		newdata[var] <- 0.
	}
	newdata[paste0('iso3', iso3, ':T_mean')] <- coords - meanvalue
	newdata[paste0('iso3', iso3, ':T_mean_2')] <- coords ** 2. - meanvalue ** 2.
	try({
		pred <- data.frame(predict.fixest(model_fixest, newdata))
	}, silent = TRUE)
	pred$T_mean <- coords
	write.csv(pred, paste0('../results/predicted_quadratic-by-country_subnational_', iso3, '.csv'))
}

} # END SWITCH HETEROGENEITY

## ===================================================================== ##

if (SWITCH_HETEROGENEITY_BY_INDUSTRY) {
print("HETEROGENEITY_BY_INDUSTRY")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")

for (industry in c("total", "a", "b.e", "f", "g.j", "k.n", "o.u")) {
print(industry)

if (industry == "total") {
df["dependent"] <- df["g_gva_pc"]
} else {
df["dependent"] <- df[paste0("g_gva_", industry, "_pc")]
}
df["weight"] <- df[paste0("weight_", industry)]
dfr <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
dfr$UNIT_ID <- as.factor(dfr$UNIT_ID)
dfr$TIME_FE <- as.factor(dfr$TIME_FE)
dfr$TIME <- as.double(dfr$TIME)
dfr$iso3 <- as.factor(dfr$iso3)
model_fixest <- feols(dependent ~ UNIT_ID:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfr, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), paste0('../results/coeffs_linear-by-unit_subnational_', industry, '.csv'))

## ===========

model_fixest <- feols(dependent ~ iso3:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfr, cluster = ~iso3, weights=dfr$weight)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), paste0('../results/coeffs_linear-by-country_subnational_', industry, '.csv'))

}

## ===================================================================== ##
## dynamic specification

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")

for (industry in c("total", "a", "b.e", "f", "g.j", "k.n", "o.u")) {
print(industry)

if (industry == "total") {
df["dependent"] <- df["g_gva_pc"]
} else {
df["dependent"] <- df[paste0("g_gva_", industry, "_pc")]
}

library(dplyr)
dfl <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dependent_l1 = dplyr::lag(dependent, n=1))
    )
dfl <- dfl[!is.na(dfl$dependent_l1), ]

dfl["weight"] <- dfl[paste0("weight_", industry)]
dfr <- dfl[complete.cases(dfl[, c('T_mean', 'dependent')]), ]
dfr$UNIT_ID <- as.factor(dfr$UNIT_ID)
dfr$TIME_FE <- as.factor(dfr$TIME_FE)
dfr$TIME <- as.double(dfr$TIME)
dfr$iso3 <- as.factor(dfr$iso3)
model_fixest <- feols(dependent ~ UNIT_ID:T_mean +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfr, cluster = ~iso3)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), paste0('../results/coeffs_linear-by-unit_subnational_', industry, '_dynamic.csv'))

## ===========

model_fixest <- feols(dependent ~ iso3:T_mean +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfr, cluster = ~iso3, weights=dfr$weight)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), paste0('../results/coeffs_linear-by-country_subnational_', industry, '_dynamic.csv'))

}

} # END SWITCH HETEROGENEITY BY INDUSTRY

## ===================================================================== ##

if (SWITCH_HETEROGENEITY_BY_INDUSTRY_SEASONAL) {
print("HETEROGENEITY_BY_INDUSTRY_SEASONAL")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)

for (industry in c("total", "a", "b.e", "f", "g.j", "k.n", "o.u")) {

if (industry == "total") {
df["dependent"] <- df["g_gva_pc"]
} else {
df["dependent"] <- df[paste0("g_gva_", industry, "_pc")]
}
df["weight"] <- df[paste0("weight_", industry)]
dfr <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
model_fixest <- feols(dependent ~ iso3:T_DJF + iso3:T_JJA + iso3:T_MAM + iso3:T_SON +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], dfr, cluster = ~iso3, weights=dfr$weight)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), paste0('../results/coeffs_linear-by-country_subnational_', industry, '_SEAS.csv'))

}

} # END SWITCH SEASONAL

## ===================================================================== ##

if (SWITCH_BALANCED) {
print("BALANCED")

library(fixest)
df <- read.csv("../data/finaldata_subnational_balanced.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat
model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_balanced.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, 'P_mean', 'P_mean_2')
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata$P_mean <- 0.
newdata$P_mean_2 <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_balanced.csv')

} # END SWITCH BALANCED

## ===================================================================== #

if (SWITCH_BINS_BYREGION) {
print("BINS_BY_REGION")

regions <- c('ALB', 'AUT', 'BEL', 'BGR', 'CZE', 'DEU', 'DNK',
						'EST', 'GRC', 'ESP', 'FIN', 'FRA', 'HRV', 'HUN', 'IRL',
						'ITA', 'LTU', 'LVA', 'MKD', 'NLD', 'NOR', 'POL', 'PRT',
						'ROU', 'SWE', 'SVN', 'SVK', 'GBR', 'TUR')

library(fixest)

for (region in regions) {

	## ==============
	
	df <- read.csv(paste0("../data/finaldata_subnational_daily_F4_", region, ".csv"))

	independent_vars <- setdiff(names(df), c('g_gva_pc', 'UNIT_ID', 'TIME', 'TIME_FE', 'iso3', 'bin29'))

	df$UNIT_ID <- as.factor(df$UNIT_ID)
	df$TIME_FE <- as.factor(df$TIME_FE)
	df$TIME <- as.double(df$TIME)
	df$iso3 <- as.factor(df$iso3)
	df["dependent"] <- df["g_gva_pc"]
	df <- df[complete.cases(df[, c('dependent')]), ]
	formula_str <- paste('dependent ~', paste(independent_vars, collapse = ' + '), ' | UNIT_ID + TIME_FE + UNIT_ID[TIME]')
	print(formula_str)

	model_fixest <- feols(as.formula(formula_str), df, cluster = ~UNIT_ID)
	coeffs <- data.frame(coef(model_fixest))
	coeffs$se <- se(model_fixest)
	coeffs$p <- pvalue(model_fixest)
	write.csv(data.frame(coeffs), paste0("../results/coeffs_binned_subnational_F4_", region, ".csv"))

}

} # END SWITCH BINS BYREGION

## ===================================================================== #

if (SWITCH_PRECIPITATION_CONTROLS) {
print("PRECIPITATION_CONTROLS")

library(fixest)
df <- read.csv("../data/finaldata_subnational_precipitation.csv")
precipitation_vars <- setdiff(names(df), c('g_gva_pc', 'UNIT_ID', 'TIME', 'TIME_FE', 'iso3', 'weight_total', 'T_mean'))
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat

dfc <- data.frame()
for (precip in precipitation_vars) {
	formula_str <- paste('dependent ~ b1 + b2 + b3 + b4 + b5 + b6 +', precip, ' | UNIT_ID + TIME_FE + UNIT_ID[TIME]')
	print(formula_str)
	model_fixest <- feols(as.formula(formula_str), df, cluster=~iso3, weights=df$weight_total)
	meanvalue <- 283.15
	predvars <- c(splinebasisnames, precip)
	coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
	newdata <- data.frame(list(T_mean=coords))
	bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
	splinebasisnames <- paste0('b', 1:ncol(bsmat))
	newdata[, splinebasisnames] <- bsmat
	newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
	newdata <- newdata[1:(nrow(newdata)-1), ]
	newdata[[precip]] <- 0.
	newdataX <- newdata[, predvars]
	pred <- data.frame(predict.fixest(model_fixest, newdataX))
	pred$T_mean <- newdata$T_mean + meanvalue
	pred$precip <- precip
	dfc <- rbind(dfc, pred)
}
write.csv(dfc, '../results/predicted_splines_subnational_precipitation.csv')

dfc <- data.frame()
for (precip in precipitation_vars) {
	formula_str <- paste('dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + iso3:', precip, ' | UNIT_ID + TIME_FE + UNIT_ID[TIME]')
	print(formula_str)
	model_fixest <- feols(as.formula(formula_str), df, cluster=~iso3, weights=df$weight_total)
	meanvalue <- 283.15
	allvars <- names(coef(model_fixest))
	pvars <- setdiff(allvars, c('dependent', 'UNIT_ID', 'TIME', 'TIME_FE', splinebasisnames))
	predvars <- c(splinebasisnames, pvars)
	coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
	newdata <- data.frame(list(T_mean=coords))
	bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
	splinebasisnames <- paste0('b', 1:ncol(bsmat))
	newdata[, splinebasisnames] <- bsmat
	newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
	newdata <- newdata[1:(nrow(newdata)-1), ]
	newdata[pvars] <- 0.
	newdataX <- newdata[, predvars]
	pred <- data.frame(predict.fixest(model_fixest, newdataX))
	pred$T_mean <- newdata$T_mean + meanvalue
	pred$precip <- precip
	dfc <- rbind(dfc, pred)
}
write.csv(dfc, '../results/predicted_splines_subnational_precipitation-by-country.csv')

dfc <- data.frame()
for (precip in precipitation_vars) {
	formula_str <- paste('dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + UNIT_ID:', precip, ' | UNIT_ID + TIME_FE + UNIT_ID[TIME]')
	print(formula_str)
	model_fixest <- feols(as.formula(formula_str), df, cluster=~iso3, weights=df$weight_total)
	meanvalue <- 283.15
	allvars <- names(coef(model_fixest))
	pvars <- setdiff(allvars, c('dependent', 'UNIT_ID', 'TIME', 'TIME_FE', splinebasisnames))
	predvars <- c(splinebasisnames, pvars)
	coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
	newdata <- data.frame(list(T_mean=coords))
	bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
	splinebasisnames <- paste0('b', 1:ncol(bsmat))
	newdata[, splinebasisnames] <- bsmat
	newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
	newdata <- newdata[1:(nrow(newdata)-1), ]
	newdata[pvars] <- 0.
	newdataX <- newdata[, predvars]
	pred <- data.frame(predict.fixest(model_fixest, newdataX))
	pred$T_mean <- newdata$T_mean + meanvalue
	pred$precip <- precip
	dfc <- rbind(dfc, pred)
}
write.csv(dfc, '../results/predicted_splines_subnational_precipitation-by-unit.csv')

} # END SWITCH PRECIPITATION CONTROLS

## ===================================================================== ##

if (SWITCH_PRECIPITATION_SPLINE) {
print("PRECIPITATION_SPLINE")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]
library(splines)
knots <- c(277.15, 283.15, 289.15)
bsmat <- bs(df$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
df[, splinebasisnames] <- bsmat

knots2 <- quantile(df$P_mean, probs = c(0.25, 0.5, 0.75))
bsmat <- bs(df$P_mean, knots=knots2, degree=3) # knots = df - degree
splinebasisnames2 <- paste0('p', 1:ncol(bsmat))
df[, splinebasisnames2] <- bsmat

model_fixest <- feols(dependent ~ b1 + b2 + b3 + b4 + b5 + b6 + 
												p1 + p2 + p3 + p4 + p5 + p6 | UNIT_ID + TIME_FE + UNIT_ID[TIME], df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_splines_subnational_Pspline.csv')
meanvalue <- 283.15
predvars <- c(splinebasisnames, splinebasisnames2)
coords <- c(seq(min(df$T_mean), max(df$T_mean), by=0.1), meanvalue)
newdata <- data.frame(list(T_mean=coords))
bsmat <- bs(newdata$T_mean, knots=knots, degree=3) # knots = df - degree
splinebasisnames <- paste0('b', 1:ncol(bsmat))
newdata[, splinebasisnames] <- bsmat
newdata <- newdata - newdata[rep(nrow(newdata), nrow(newdata)), ]
newdata <- newdata[1:(nrow(newdata)-1), ]
newdata[splinebasisnames2] <- 0.
newdataX <- newdata[, predvars]
pred <- data.frame(predict.fixest(model_fixest, newdataX))
pred$T_mean <- newdata$T_mean + meanvalue
write.csv(pred, '../results/predicted_splines_subnational_Pspline.csv')

} # END SWITCH PRECIPITATION_SPLINE

## ===================================================================== ##

if (SWITCH_HETEROGENEITY_MULTIPLE) {

print("HETEROGENEITY MULTIPLE")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]

df_results <- data.frame()

for (unit in unique(df$UNIT_ID)) {
	dfr <- df[df$UNIT_ID == unit, ]
	model_fixest <- feols(dependent ~ T_mean +
									P_mean + P_mean_2 + TIME, dfr, vcov='NW', panel.id = ~ UNIT_ID + TIME)
	summary(model_fixest)
	coeffs <- data.frame(coef(model_fixest))
	coeffs$se <- se(model_fixest)
	coeffs$p <- pvalue(model_fixest)
	coeffs$unit <- unit

	df_results <- rbind(df_results, coeffs)
}

write.csv(data.frame(df_results), '../results/coeffs_linear-by-unit_subnational_multiple.csv')

} # END SWITCH_HETEROGENEITY_MULTIPLE

## ===================================================================== ##

if (SWITCH_ROBUSTNESS_UK) {

print("ROBUSTNESS_UK")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)

df$T_DJF <- df$T_DJF - 273.15
df$T_MAM <- df$T_MAM - 273.15
df$T_SON <- df$T_SON - 273.15
df$T_JJA <- df$T_JJA - 273.15

df$T_DJF_2 <- df$T_DJF ** 2.
df$T_MAM_2 <- df$T_MAM ** 2.
df$T_SON_2 <- df$T_SON ** 2.
df$T_JJA_2 <- df$T_JJA ** 2.

df$P_DJF_2 <- df$P_DJF ** 2.
df$P_MAM_2 <- df$P_MAM ** 2.
df$P_SON_2 <- df$P_SON ** 2.
df$P_JJA_2 <- df$P_JJA ** 2.

df["dependent"] <- df["g_gva_pc"]

dfr <- df[complete.cases(df[, c('T_DJF', 'T_JJA', 'dependent', 'P_DJF')]), ]

model_fixest <- feols(dependent ~ iso3:T_DJF + iso3:T_JJA + iso3:T_MAM + iso3:T_SON + iso3:T_DJF_2 + iso3:T_JJA_2 + iso3:T_MAM_2 + iso3:T_SON_2 +
								P_mean + P_mean_2 | UNIT_ID + UNIT_ID[TIME], dfr, cluster=dfr$iso3, weights=dfr$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_quadratic-by-country_seasonal_subnational.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_quadratic-by-country_seasonal_subnational.csv')

} # END SWITCH ROBUSTNESS UK

## ===================================================================== ##

if (SWITCH_ROBUSTNESS_SURPRISES) {

print("ROBUSTNESS_SURPRISES")

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]

model_fixest <- feols(T_mean ~ iso3:l(T_mean, 1:3) | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
df$T_surprise <- NA_real_
df$T_surprise[obs(model_fixest)] <- resid(model_fixest)
df$T_mean[is.na(df$T_surprise)] <- NA_real_

df$T_mean_clim <- df$T_mean_clim  - 273.15
df$b1 <- as.factor(df$T_mean_clim <= 0)
df$b2 <- as.factor(df$T_mean_clim > 0 & df$T_mean_clim <= 5)
df$b3 <- as.factor(df$T_mean_clim > 5 & df$T_mean_clim <= 10)
df$b4 <- as.factor(df$T_mean_clim > 10 & df$T_mean_clim <= 15)
df$b5 <- as.factor(df$T_mean_clim > 15 & df$T_mean_clim <= 20)
df$b6 <- as.factor(df$T_mean_clim > 20)

model_fixest <- feols(dependent ~ b1:T_surprise + b2:T_surprise + b3:T_surprise + b4:T_surprise + b5:T_surprise + b6:T_surprise +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_surprises.csv')

model_fixest <- feols(dependent ~ b1:T_mean + b2:T_mean + b3:T_mean + b4:T_mean + b5:T_mean + b6:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total)
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_surprises_control.csv')

} # END SWITCH ROBUSTNESS SURPRISES

## ===================================================================== ##

if (SWITCH_DYNAMIC_INTERVAL) {

library(fixest)
df <- read.csv("../data/finaldata_subnational.csv")
df$UNIT_ID <- as.factor(df$UNIT_ID)
df$TIME_FE <- as.factor(df$TIME_FE)
df$TIME <- as.double(df$TIME)
df$iso3 <- as.factor(df$iso3)
df["dependent"] <- df["g_gva_pc"]
df <- df[complete.cases(df[, c('T_mean', 'dependent')]), ]

model_fixest <- feols(T_mean ~ iso3:l(T_mean, 1:3) | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
df$T_surprise <- NA_real_
df$T_surprise[obs(model_fixest)] <- resid(model_fixest)
df$T_mean[is.na(df$T_surprise)] <- NA_real_

## =============

library(dplyr)
df <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dependent_l1 = dplyr::lag(dependent, n=1))
    )
df <- df[!is.na(df$dependent_l1), ]

## =============
library(dplyr)
df <- data.frame(
    df %>%
    arrange(TIME) %>%
    group_by(UNIT_ID) %>%
    mutate(dummy = dplyr::lag(T_mean, n=5))
    )
df <- df[complete.cases(df[, c('T_mean', 'dependent', 'dummy')]), ]

## =============

df$T_mean_clim <- df$T_mean_clim  - 273.15
df$b1 <- as.factor(df$T_mean_clim <= 0)
df$b2 <- as.factor(df$T_mean_clim > 0 & df$T_mean_clim <= 5)
df$b3 <- as.factor(df$T_mean_clim > 5 & df$T_mean_clim <= 10)
df$b4 <- as.factor(df$T_mean_clim > 10 & df$T_mean_clim <= 15)
df$b5 <- as.factor(df$T_mean_clim > 15 & df$T_mean_clim <= 20)
df$b6 <- as.factor(df$T_mean_clim > 20)

## =============

model_fixest <- feols(dependent ~ b1:T_mean + b2:T_mean + b3:T_mean + b4:T_mean + b5:T_mean + b6:T_mean +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total)#, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_0lags.csv')

model_fixest <- feols(dependent ~ b1:l(T_mean,0:2) + b2:l(T_mean,0:2) + b3:l(T_mean,0:2) + b4:l(T_mean,0:2) + b5:l(T_mean,0:2) + b6:l(T_mean,0:2) +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_2lags.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_linear-by-interval_subnational_Tmean_2lags.csv')

model_fixest <- feols(dependent ~ b1:l(T_mean,0:5) + b2:l(T_mean,0:5) + b3:l(T_mean,0:5) + b4:l(T_mean,0:5) + b5:l(T_mean,0:5) + b6:l(T_mean,0:5) +
								P_mean + P_mean_2 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_5lags.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_linear-by-interval_subnational_Tmean_5lags.csv')

## =============

model_fixest <- feols(dependent ~ b1:T_mean + b2:T_mean + b3:T_mean + b4:T_mean + b5:T_mean + b6:T_mean +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total)#, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_0lags_dynamic.csv')

model_fixest <- feols(dependent ~ b1:l(T_mean,0:2) + b2:l(T_mean,0:2) + b3:l(T_mean,0:2) + b4:l(T_mean,0:2) + b5:l(T_mean,0:2) + b6:l(T_mean,0:2) +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_2lags_dynamic.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_linear-by-interval_subnational_Tmean_2lags_dynamic.csv')

model_fixest <- feols(dependent ~ b1:l(T_mean,0:5) + b2:l(T_mean,0:5) + b3:l(T_mean,0:5) + b4:l(T_mean,0:5) + b5:l(T_mean,0:5) + b6:l(T_mean,0:5) +
								P_mean + P_mean_2 + dependent_l1 | UNIT_ID + TIME_FE, df, cluster = ~iso3, weights=df$weight_total, panel.id=c('UNIT_ID', 'TIME'))
summary(model_fixest, cluster = ~iso3)
coeffs <- data.frame(coef(model_fixest))
coeffs$se <- se(model_fixest)
coeffs$p <- pvalue(model_fixest)
write.csv(data.frame(coeffs), '../results/coeffs_linear-by-interval_subnational_Tmean_5lags_dynamic.csv')
write.csv(data.frame(vcov(model_fixest)), '../results/vcov_linear-by-interval_subnational_Tmean_5lags_dynamic.csv')

} # END SWITCH DYNAMIC INTERVAL
