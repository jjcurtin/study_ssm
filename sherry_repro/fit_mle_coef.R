# This script generates MLE coefficients for prior construction
# Fit each participant once using the full time series

# Relevant libraries
suppressPackageStartupMessages({
  library("KFAS")
  library("MASS", exclude = c("select"))
  library("MARSS")
})

# Source helper files
source('sherry_repro/helper_functions.R') # from eric's 
source('sherry_repro/mle_fit/mle_coef_fit.R') # from eric's

#--------------------------------------------------
# Read processed data
#--------------------------------------------------

raw_data <- read.csv(
  "S:/ssm_capstone/data_processed/filtered_features_ema_ssm_1x_day_24h.csv"
)

subid_list <- unique(raw_data$subid)

#--------------------------------------------------
# Model setup
#--------------------------------------------------

mod <- list()

# Dimensions
dims <- list()

# Observation equation
n <- g <- 10
dims["n"] <- n
dims["g"] <- g

# Transition equation
m <- h <- 2
dims["m"] <- m
dims["h"] <- h

mod[["dims"]] <- dims

# Settings
settings <- list()
settings[["tinit"]] <- 1

mod[["settings"]] <- settings

# Initial parameters
mod[["par"]] <- init_par(mod[["dims"]])

# Zero priors for MLE fitting
mod[["priors"]] <- make_zero_priors(mod)
zero_priors_bool <- TRUE

#--------------------------------------------------
# Define observation columns
#--------------------------------------------------

obs_cols <- c(
  "ema_2.p0.l0.rrecent_response",
  "ema_3.p0.l0.rrecent_response",
  "ema_4.p0.l0.rrecent_response",
  "ema_5.p0.l0.rrecent_response",
  "ema_6.p0.l0.rrecent_response",
  "ema_7.p0.l0.rrecent_response",
  "ema_8.p0.l0.rrecent_response",
  "ema_9.p0.l0.rrecent_response",
  "ema_10.p0.l0.rrecent_response",
  "lapse"
)

#--------------------------------------------------
# MLE coefficient generation
#--------------------------------------------------

coef_out <- data.frame()

base_mod <- mod

iters <- 15000
conv_tol <- 0.0001

for (subid in subid_list) {
  
  print(paste("Subject:", subid))
  
  # Current participant
  data_i <- raw_data[raw_data$subid == subid, ]
  data_i <- data_i[order(data_i$day), ]
  
  # Observation matrix: 10 x T
  Y <- t(as.matrix(data_i[, obs_cols]))
  Tfinal <- ncol(Y)
  
  # Start from the initial model
  local_mod <- base_mod
  
  # Participant information
  local_mod$settings[["subid"]] <- subid
  local_mod$settings[["mema_count"]] <- Tfinal
  
  # Data horizon
  local_mod$dims[["T"]] <- Tfinal
  local_mod$dims[["TT"]] <- Tfinal
  
  # Attach full time series
  local_mod[["data"]] <- Y
  
  # Fit model
  local_mod <- run_kf(local_mod)
  
  fit_obj <- run_em(
    local_mod,
    iters,
    conv_tol,
    zero_priors_bool
  )
  
  local_mod <- fit_obj[["model"]]
  
  # Extract MLE coefficients
  need_flip <- check_mle_flip(local_mod$par)
  
  coef_i <- make_mle_coef_frame(
    local_mod,
    need_flip,
    FALSE
  )
  
  # Store coefficients
  coef_out <- rbind(coef_out, coef_i)
}

#--------------------------------------------------
# Save MLE coefficients
#--------------------------------------------------

write.csv(
  coef_out,
  "S:/ssm_capstone/data_processed/mle_coef_fits.csv",
  row.names = FALSE
)
