# This script is to fit SSM on all patient's data using prior
# and predict day8 - end
# and run it on chtc
# Relevant libraries
suppressPackageStartupMessages({
  library("KFAS")
  library("MASS",exclude=c('select'))
  library('MARSS')
  
  # Libraries for prior construction
  library("fitdistrplus")
  library("truncnorm")
  library("invgamma")
})

# Source helper files
source('helper_functions.R') # from eric's 
source('mle_coef_fit.R') # from eric's

# get args
args <- commandArgs(trailingOnly = TRUE)
job_num_arg <- args[1]
subid_arg <- args[2]
subid <- as.integer(subid_arg)


#--------------------------------------------------
# Read participants
raw_data <- read.csv("data.csv")
# Read MLE coefficients for prior construction
raw_prior <- read.csv("mle_coef_fits.csv")

#--------------------------------------------------
# Define Matrix
#--------------------------------------------------

# # # # # # # # # # # # # # # # # # # # #
#             MODEL SETUP               #
# # # # # # # # # # # # # # # # # # # # #
# Initialize list for model
mod <- list()

# # # # # # # # # # # #
#     Dimensions      #
# # # # # # # # # # # #

# Set up dimensions for model (stored in mod-list)
dims <- list()

#Y_t = aX_t + c + v_t (observation equation)
# Fix observation dimension to 9 EMA + lapse (10 total)
# n:= dimension of observation vector
# g:= dimension of observation noise coefficient matrix v
n <- g <- 10
dims['n'] <- n
dims['g'] <- g

#X_t+1 = bX_t + d + w_t (transition equation)
# Fix hidden state dimension at 2
# m:= dimension of latent state vector
# h:= dimension of latent state noise coefficient matrix w
m <- h <- 2
dims['m'] <- m
dims['h'] <- h 

# Store in mod
mod[['dims']] <- dims

# # # # # # # # # # # #
#     Settings        #
# # # # # # # # # # # #
# Miscellaneous settings
settings<-list()
settings[['tinit']]=1

mod[['settings']]<-settings


# # # # # # # # # # # #
# Initial Parameters  #
# # # # # # # # # # # #
mod[['par']] <- init_par(mod[['dims']])

# create Observation Matrix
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

# # # # # # # # # # # # # # # # # # # # #
#             MODEL FITTING             #
# # # # # # # # # # # # # # # # # # # # #

#--------------------------------------------------
# Construct fixed priors
#--------------------------------------------------

priors <- make_priors(
  mod,
  raw_prior,
  subid,
  included_format = FALSE,
  bound = TRUE
)

mod[["priors"]] <- priors
zero_priors_bool <- FALSE

# Store predictions
pred_out <- data.frame(
  subid = integer(),
  day = integer(),
  pred = numeric(),
  actual = numeric(),
  converged = logical(),
  error = integer()
)

base_mod <- mod
  
# Current participant
data_i <- raw_data[raw_data$subid == subid, ]

# Observation matrix: 10 x T
Y <- t(as.matrix(data_i[, obs_cols]))
Tfinal <- ncol(Y)

# Final length of this participant's study period
# current processed timeline starts at Day 1
participant_mod <- base_mod
participant_mod$dims[["T"]] <- Tfinal

iters <- 15000
conv_tol <- 0.0001

# Predict Day 8 through last day
for (pred_day in 8:Tfinal) {
  
  # For expanding window starting at Day 1,
  # window length = prediction day
  TT <- pred_day
  
  # Start every window from the initial model
  local_mod <- participant_mod
  local_mod$dims[["TT"]] <- TT
  
  # Day 1 through prediction day
  raw_datamat <- Y[, 1:TT, drop = FALSE]
  
  # Save true lapse
  act_0 <- raw_datamat[10, TT]
  
  # Mask lapse on prediction day
  masked_datamat <- raw_datamat
  masked_datamat[10, TT] <- NA
  local_mod[["data"]] <- masked_datamat
  
  # Fit model
  local_mod <- run_kf(local_mod)
  fit_obj <- run_em(local_mod, iters, conv_tol, zero_priors_bool)
  local_mod <- fit_obj[["model"]]
  
  # Prediction for masked lapse
  pred_0 <- local_mod$kf_proc$ytT[10, TT]
  
  pred_out <- rbind(
    pred_out,
    data.frame(
      subid = subid,
      day = pred_day,
      pred = pred_0,
      actual = act_0,
      converged = fit_obj[["converged"]],
      error = fit_obj[["error"]]
    )
  )
}

# # #
# Above model fitting part basicaly came from 
# function run_mle_fit() in mle_coef_fit.R
# # #


write.csv(
  pred_out,
  paste0("results_", job_num_arg, ".csv"),
  row.names = FALSE
)

