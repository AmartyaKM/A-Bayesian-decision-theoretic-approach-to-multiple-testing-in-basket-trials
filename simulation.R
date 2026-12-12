
library(basket)
library(xtable)
library(runjags)
library(rjags)

# Basic Transforms
expit = function(x){
  return( 1 - 1 / (1 + exp(x)) )
}

logit = function(x){
  return( log(x / (1-x)) )
}

# Helper for EXNEX MCMC: get logit(theta0) from theta0
## Inputs:
##   theta0 : scalar or length-J vector of null response rates
##   J   : number of baskets
get_logit_theta0 = function(theta0, J){
  
  if (length(theta0) != 1 && length(theta0) != J) {
    stop("Length of theta0 must either be 1 or match with the length of n and r.")
  }
  
  logit_theta0 = logit(theta0)
  logit_theta0[logit_theta0 < -10] = -10
  logit_theta0[logit_theta0 >  10] =  10
  
  if (length(theta0) == 1) {
    logit_theta0 = rep(logit_theta0, J)
  }
  
  return(logit_theta0)
}

# BHM Model
BHM_jags <-
"
model {
  mu ~ dnorm(0, 1/100)
  sigma ~ dt(0,1/25,1)T(0, )
  prec_tau <- 1 / pow(sigma, 2)
  for(j in 1:J) {
    logit_theta[j] ~ dnorm(mu, prec_tau)
    logit(theta[j]) <- logit_theta[j] + logit_theta0[j]
    r[j] ~ dbin(theta[j], n[j])
  }
}
"

# EXNEX JAGS Model
EXNEX_jags <-
"
model {
  for(c in 1:C){
    mu_EX[c] ~ dnorm(0, 1 / mu_EX_prior_var)
    tau_EX[c] ~ dnorm(0, 1) I(0.0001, )
    prec_tau_EX[c] <- pow(tau_EX[c], -2)
  }
  for(j in 1:J) {
    logit_theta[j] ~ dnormmix(c(mu_EX, mu_NEX[j]), c(prec_tau_EX, prec_tau_NEX[j]), w)
    logit(theta[j]) <- logit_theta[j] + logit_theta0[j]
    r[j] ~ dbin(theta[j], n[j])
  }
}
"

#BHM MCMC Wrapper
BHM_MCMC = function(n, r, theta0, niter, burnin = 2000, thin = 2){
  
  J = length(n)
  logit_theta0 = get_logit_theta0(theta0, J)
  jags_input = list(J = J, n = n, r = r, logit_theta0 = logit_theta0)
  invisible(capture.output(jagsfit_BHM <- run.jags(model = BHM_jags, monitor = c("logit_theta"), 
                                                   data = jags_input, adapt = ceiling(burnin/2), 
                                                   burnin = ceiling(burnin/2), sample = niter, n.chains = 1,
                                                   thin = thin, summarise = FALSE)))
  logit_theta_spls = t(as.matrix(jagsfit_BHM$mcmc[[1]]))
  theta_spls = expit(logit_theta_spls + logit_theta0)
  return(theta_spls)
}

# EXNEX MCMC Wrapper
EXNEX_MCMC = function(n, r, theta0, niter, burnin = 2000, thin = 2, 
                      C = 2, w = c(0.25, 0.25, 0.5)){
  
  # INPUT
  # n: length J vector, n[j]: number of patients in basket j
  # r: length J vector, r[j]: number of responses in basket j
  # theta0: length J vector, theta0[j]: target response rate in basket j; 
  #      or theta0 is a number, meaning all baskets have the same target response rate theta0 
  # niter: number of MCMC iteration for EXNEX
  # burnin: number of burn-in samples
  # thin: thin the MCMC chain
  # C: number of EX components; default 2
  # w: length C+1 vector, weights of the C EX components plus weight of one NEX component; default (0.25, 0.25, 0.5)
  
  # RETURN
  # theta_spls: a (J * niter) matrix. 
  #          The j-th row is the MCMC samples of the response rate in basket j 
  #          (MCMC samples of theta[j])
  
  J = length(n)
  
  logit_theta0 = get_logit_theta0(theta0, J)
  if(length(theta0) == 1) { theta0 = rep(theta0, J) }
  
  # prec_tau_NEX and mu_EX_prior_var are chosen so that the prior variance 
  # corresponds to approximately one observatioon
  jags_input = list(J = J, C = C, n = n, r = r, logit_theta0 = logit_theta0, w = w, 
                    mu_EX_prior_var = mean(1/theta0 + 1/(1-theta0) - 1),
                    mu_NEX = rep(0, J), prec_tau_NEX = 1 /(1/theta0 + 1/(1-theta0)) )
  
  invisible(capture.output(jagsfit_EXNEX <- run.jags(model = EXNEX_jags, monitor = c("logit_theta"), 
                                                     data = jags_input, adapt = ceiling(burnin/2), 
                                                     burnin = ceiling(burnin/2), sample = niter, n.chains = 1,
                                                     thin = thin, modules = "mix", 
                                                     factories = "mix::TemperedMix sampler off",
                                                     summarise = FALSE)))
  
  logit_theta_spls = t(as.matrix(jagsfit_EXNEX$mcmc[[1]]))
  theta_spls = expit(logit_theta_spls + logit_theta0)
  return(theta_spls)
}


MCMC = function(n, r, theta0,
                 model  = "BHM",
                 niter  = 1000,
                 burnin = 2000,
                 thin   = 2) {
  
  if (model == "BHM") {
    
    theta_spls = BHM_MCMC(n, r, theta0, niter = niter, burnin = burnin, thin = thin)
    
  } else if (model == "EXNEX3_025_025_05") {
    # 2 EX: 0.25, 0.25; 1 NEX: 0.50
    theta_spls = EXNEX_MCMC(n, r, theta0,
                             niter = niter, burnin = burnin, thin = thin,
                             C = 2, w = c(0.25, 0.25, 0.50))
    
  } else if (model == "EXNEX3_0375_0375_025") {
    # 2 EX: 0.375, 0.375; 1 NEX: 0.25
    theta_spls = EXNEX_MCMC(n, r, theta0,
                          niter = niter, burnin = burnin, thin = thin,
                          C = 2, w = c(0.375, 0.375, 0.25))
    
  } else if (model == "EXNEX2_025_075") {
    # 1 EX: 0.25; 1 NEX: 0.75
    theta_spls = EXNEX_MCMC(n, r, theta0,
                             niter = niter, burnin = burnin, thin = thin,
                             C = 1, w = c(0.25, 0.75))
    
  } else if (model == "EXNEX2_05_05") {
    # 1 EX: 0.50; 1 NEX: 0.50
    theta_spls = EXNEX_MCMC(n, r, theta0,
                          niter = niter, burnin = burnin, thin = thin,
                          C = 1, w = c(0.50, 0.50))
    
  } else if (model =="EXNEX2_075_025") {
    # 1 EX: 0.75; 1 NEX: 0.25
    theta_spls = EXNEX_MCMC(n, r, theta0,
                          niter = niter, burnin = burnin, thin = thin,
                          C = 1, w = c(0.75, 0.25))
  } else {
    stop("Unknown 'model'. Use one of: 'EXNEX3_0375_0375_025',
         'EXNEX2_05_05', 'EXNEX3_025_025_05', 'EXNEX2_025_075', 'EXNEX2_075_025'.")
  }
  
  return(theta_spls)
}

EXNEX_posterior_theta_samples = function(y_matrix, n, theta0,
                                       model  = "EXNEX3_025_025_05",  # <- pick one of your presets
                                       niter  = 5000,
                                       burnin = 500,
                                       thin   = 2,
                                       seed   = 1945) {
  
  J    = nrow(y_matrix)
  nrep = ncol(y_matrix)
  
  # output: J x niter x nrep
  theta_spls_models_reps = array(0, c(J, niter, nrep))
  
  print(sprintf("Posterior theta samples calculation using EXNEX started. Date: %s.", Sys.time()))
  
  # set master seed for reproducibility across full run
  set.seed(seed)
  
  for (rr in seq_len(nrep)) {
    # per-replicate deterministic seed (so re-runs reproduce exactly)
    set.seed(seed + rr - 1)
    
    y = y_matrix[, rr]
    
    # ---- call your preset-switching MCMC() here ----
    theta_spls_models_reps[, , rr] = MCMC(n = n, r = y, theta0 = theta0,
                                        model  = model,
                                        niter  = niter,
                                        burnin = burnin,
                                        thin   = thin)
    
    # progress printer (≈50 updates max)
    if (nrep <= 20L || (rr %% max(1L, round(nrep / 20))) == 0L) {
      print(sprintf("%.2f %% calculations finished. Date: %s.", round(rr / nrep * 100, 2), Sys.time()))
    }
  }
  
  message(sprintf("EXNEX '%s' posterior sampling finished | %s", model, Sys.time()))
  return(theta_spls_models_reps)
}

# General Helpers
## Function to generate full simulation data matrix
generate_full_simulation_data = function(n, theta, nrep = 1000, seed = 1945) {
  J = length(n)
  set.seed(seed)
  
  y_matrix = matrix(0, nrow = J, ncol = nrep)
  
  print(sprintf("Simulation started. Date: %s.", Sys.time()))
  
  for (r in 1:nrep) {
    y_matrix[, r] = rbinom(J, size = n, prob = theta)
    
    if (nrep <= 50) {
      print(sprintf("%.2f %% simulations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
    } else {
      if ((r %% round(nrep / 50)) == 0) {
        print(sprintf("%.2f %% simulations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
      }
    }
  }
  
  print(sprintf("Simulation finished. Date: %s.", Sys.time()))
  
  return(y_matrix)
}

## Function to calculate p-values from full data matrix
calculate_p_values = function(y_matrix, n, theta0) {
  J = nrow(y_matrix)
  nrep = ncol(y_matrix)
  
  p_values_reps = matrix(0, nrow = J, ncol = nrep)
  
  for (r in 1:nrep) {
    y = y_matrix[, r]
    
    for (j in 1:J) {
      p_values_reps[j, r] = binom.test(y[j], n[j], theta0[j], alternative = "greater")$p.value
    }
  }
  
  return(p_values_reps)
}
## Function to calculate posterior probabilities
calculate_posterior_probabilities = function(y_matrix, n, a, b, theta0, seed = 1945) {
  J = nrow(y_matrix)
  nrep = ncol(y_matrix)
  set.seed(seed)
  
  posterior_probabilities = matrix(0, nrow = J, ncol = nrep)
  
  print(sprintf("Posterior probabilities calculation started. Date: %s.", Sys.time()))
  
  for (r in 1:nrep) {
    y = y_matrix[, r]
    
    for (j in 1:J) {
      # Use theta0[j] for each element of the vector
      samples = rbeta(2000, a + y[j], b + n[j] - y[j])
      posterior_probabilities[j, r] = mean(samples > theta0[j])
    }
    
    if (nrep <= 50) {
      print(sprintf("%.2f %% calculations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
    } else {
      if ((r %% round(nrep / 50)) == 0) {
        print(sprintf("%.2f %% calculations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
      }
    }
  }
  
  print(sprintf("Posterior probabilities calculation finished. Date: %s.", Sys.time()))
  
  return(posterior_probabilities)
}
## Function to calculate posterior theta samples
calculate_posterior_theta_samples = function(y_matrix, n, a, b, niter = 2000, seed = 1945) {
  J = nrow(y_matrix)
  nrep = ncol(y_matrix)
  set.seed(seed)
  
  theta_spls_models_reps = array(0, c(J, niter, nrep))
  
  print(sprintf("Posterior theta samples calculation started. Date: %s.", Sys.time()))
  
  for (r in 1:nrep) {
    y = y_matrix[, r]
    
    for (j in 1:J) {
      theta = rbeta(niter, a + y[j], b + n[j] - y[j])
      theta_spls_models_reps[j, , r] = theta
    }
    
    if (nrep <= 50) {
      print(sprintf("%.2f %% calculations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
    } else {
      if ((r %% round(nrep / 50)) == 0) {
        print(sprintf("%.2f %% calculations finished. Date: %s.", round(r / nrep * 100, 2), Sys.time()))
      }
    }
  }
  
  print(sprintf("Posterior theta samples calculation finished. Date: %s.", Sys.time()))
  
  return(theta_spls_models_reps)
}

# Functions for loss functions

g1 = function(mat, k1 = 1) {
  if (!is.matrix(mat)) stop("Input must be a matrix")
  n = nrow(mat); p = ncol(mat)
  sapply(1:n, function(i) mean(((n - colSums(mat))^k1) * (1 - mat[i, ])))
}

g2 = function(mat, k2 = 1) {
  if (!is.matrix(mat)) stop("Input must be a matrix")
  n = nrow(mat); p = ncol(mat)
  sapply(1:n, function(i) mean((colSums(mat)^k2) * mat[i, ]))
}

## Generalized loss
optimal_decision_gen = function(v_spls, c, g1,g2, k1 = 1, k2 = 1) {
  
  if (!is.matrix(v_spls)) stop("Input must be a matrix")
  
  g1_values = c*g1(v_spls, k1)  # Compute g1 values with k1
  g2_values = (1-c)*g2(v_spls, k2)  # Compute g2 values with k2
  
  return(as.numeric(g1_values < g2_values))  # Element-wise comparison 
  
}

## Loss using pi samples
optimal_decision_2 = function(v_spls, gamma) {
  
  # RETURN: J vector of optimal decisions
  PE_v = rowMeans(v_spls)
  
  return(as.numeric(PE_v > gamma))
  
}

## Posterior probabilities cutoff
optimal_decision_2_post= function(q, gamma) {
  # RETURN: J vector of optimal decisions 
  return(as.numeric(q > gamma))
}

## Posterior cutoff for L(1,1)
optimal_decision_3_post = function(q, beta) {
  # RETURN: J vector of optimal decisions 
  
  n = length(q)
  binary_values = numeric(n) # Initialize a vector to store the binary values
  
  for (i in 1:n) {
    sum_ex = sum(q[-i])
    num = beta * (n - sum_ex)
    denom = (n + 1) * beta + (1 - 2 * beta) * (1 + sum_ex)
    cutoff = num / denom
    binary_values[i] = as.numeric(q[i] > cutoff)
  }
  
  return(binary_values)
}

## Posterior cutoff for L(0,1)
optimal_decision_4_post = function(q, beta1) {
  # RETURN: J vector of optimal decisions 
  
  n = length(q)
  binary_values = numeric(n) # Initialize a vector to store the binary values
  
  for (i in 1:n) {
    sum_ex = sum(q[-i])
    num = beta1
    denom = beta1 + (1 - beta1) * (1 + sum_ex)
    cutoff = num / denom
    binary_values[i] = as.numeric(q[i] > cutoff)
  }
  
  return(binary_values)
}


## Bonferroni method
bonferroni_method = function(p_values, alpha = 0.05) {
  J = nrow(p_values)
  nrep = ncol(p_values)
  
  decisions = matrix(0, J, nrep)
  bonferroni_alpha = alpha / J
  
  for (r in 1:nrep) {
    decisions[, r] = ifelse(p_values[, r] <= bonferroni_alpha, 1, 0)
  }
  
  return(decisions)
}




## Realized sample sizes (Scen 1-16)

gen_simu_table5_realized = function() {
  scen = matrix(NA_real_, nrow = 16, ncol = 11)
  colnames(scen) = c("J", paste0("p", 1:5), paste0("n", 1:5))
  scen[, "J"] = 5
  
  # True response-rate scenarios (p1..p5)
  rates = rbind(
    c(0.15, 0.15, 0.15, 0.15, 0.15),  # S1
    c(0.45, 0.15, 0.15, 0.15, 0.15),  # S2
    c(0.45, 0.45, 0.15, 0.15, 0.15),  # S3
    c(0.45, 0.45, 0.45, 0.15, 0.15),  # S4
    c(0.45, 0.45, 0.45, 0.45, 0.15),  # S5
    c(0.45, 0.45, 0.45, 0.45, 0.45),  # S6
    c(0.35, 0.15, 0.15, 0.15, 0.15),  # S7
    c(0.35, 0.35, 0.35, 0.15, 0.15),  # S8
    c(0.45, 0.35, 0.35, 0.15, 0.15),  # S9
    c(0.45, 0.45, 0.35, 0.35, 0.15),  # S10
    c(0.15, 0.15, 0.15, 0.15, 0.45),  # S11
    c(0.15, 0.15, 0.45, 0.15, 0.45),  # S12
    c(0.15, 0.45, 0.45, 0.15, 0.45),  # S13
    c(0.15, 0.45, 0.45, 0.45, 0.45),  # S14
    c(0.45, 0.15, 0.15, 0.15, 0.45),  # S15
    c(0.45, 0.15, 0.45, 0.15, 0.45)   # S16
  )
  scen[, 2:6] = rates
  
  # Sample sizes: (20, 10, 8, 18, 7) for baskets 1..5
  scen[, 7:11] = rep(c(20, 10, 8, 18, 7), each = nrow(scen))
  scen
}

## Operating characteristics calculation
operating_characteristics = function(delta_reps, theta, theta0) {
  
  J = dim(delta_reps)[1]
  nrep = dim(delta_reps)[2]
  
  # the index of the true nulls / true alternatives
  index_null = (1:J)[theta <= theta0]
  index_alt = (1:J)[theta > theta0]
  n_null = length(index_null)
  n_alt = length(index_alt)
  
  p_rej = apply(delta_reps, 1, mean)
  
  fwer_reps = rep(0, nrep)
  fwp_d_reps = rep(0, nrep)
  fwp_c_reps = rep(0, nrep)
  
  for(r in 1:nrep){
    
    index_rej = (1:J)[delta_reps[ , r] == 1]
    
    if(n_null > 0){
      if(length(intersect(index_rej, index_null)) > 0){
        fwer_reps[r] = 1
      }
    }
    
    if(n_alt > 0){
      if(length(intersect(index_rej, index_alt)) > 0){
        fwp_d_reps[r] = 1
      }
      if(all(index_alt %in% index_rej)){
        fwp_c_reps[r] = 1
      }
    }
    
  }
  
  
  fwer = mean(fwer_reps)
  fwp_d = mean(fwp_d_reps)
  fwp_c = mean(fwp_c_reps)
  
  oc = c(p_rej, fwer, fwp_d, fwp_c)
  names(oc) = c(paste0("p_rej_", 1:J), "fwer", "fwp_d", "fwp_c")
  
  return(oc)
  
}



#### 1. SETUP ####

# Simulation table
simu_table = gen_simu_table5_realized()
num_scen   = nrow(simu_table)

# Number of replications per scenario
nrep_vec = rep(20, num_scen)   # use 2000 in final runs
nrep_vec[1] = 50             # global null # use 5000 in final runs

# Seeds
data_seed_base = 1945
mcmc_seed      = 1945

# EXNEX variants
exnex_labels = c(
  "EXNEX3_025_025_05",
  "EXNEX3_0375_0375_025",
  "EXNEX2_025_075",
  "EXNEX2_05_05"
)

# EXNEX MCMC parameters
niter_theta  = 5000
burnin_theta = 500
thin_theta   = 2



#### 2. GENERATE DATA + RUN EXNEX ####


# Simulated data: list of length num_scen
# each element: J x nrep matrix
Y_list = vector("list", num_scen)

# EXNEX results: one list per EXNEX model
# each element: list of length num_scen
# each scenario: J x niter x nrep array
EXNEX_samples = setNames(
  vector("list", length(exnex_labels)),
  exnex_labels
)

for (lab in exnex_labels) {
  EXNEX_samples[[lab]] = vector("list", num_scen)
}

# Setting scn_id to 6 for demonstration; change to seq_len(num_scen)
for (scn_id in 6) {
  
  message(sprintf(" Scenario %02d ", scn_id))
  
  ## ---- scenario parameters ----
  J = simu_table[scn_id, "J"]
  theta = as.numeric(simu_table[scn_id, 1 + (1:J)])       # p1..pJ
  n = as.numeric(simu_table[scn_id, 1 + J + (1:J)])   # n1..nJ
  theta0 = rep(0.15, J)
  
  ## ---- generate Y ----
  y_seed = data_seed_base + scn_id - 1L
  ymat = generate_full_simulation_data(
    n     = n,
    theta     = theta,
    nrep  = nrep_vec[scn_id],
    seed  = y_seed
  )
  
  # store Y
  Y_list[[scn_id]] = ymat
  
  ## ---- run EXNEX models ----
  for (lab in exnex_labels) {
    
    message(sprintf("  Running %s ...", lab))
    
    EXNEX_samples[[lab]][[scn_id]] =
      EXNEX_posterior_theta_samples(
        y_matrix = ymat,
        n        = n,
        theta0   = theta0,
        model    = lab,
        niter    = niter_theta,
        burnin   = burnin_theta,
        thin     = thin_theta,
        seed     = mcmc_seed + scn_id
      )
  }
  
  message(sprintf(" Scenario %02d complete ", scn_id))
}





#### 3. ANALYSES OF SIMULATION RESULTS ####
#We maintain an FWER of 10%
a = 0.5
b = 0.5
gamma_pos = 0.978

beta_from_c = function(c) c / (c + 1)
c_l_11 = beta_from_c(50)
c_l_01 = beta_from_c(135.8)
c_l_21 = beta_from_c(17.25)
c_l_12 = beta_from_c(174)

gamma_exnex3_0375_0375_025 = 0.9513
gamma_exnex2_05_05 = 0.951
gamma_exnex3_025_025_05 = 0.9568
gamma_exnex2_025_075 = 0.9605

# gamma_basket = 0.956

all_results_realized = list()
for (scn_id in 6) {
  simu_table = gen_simu_table5_realized()
  
  J = simu_table[scn_id, "J"]
  theta = as.numeric(simu_table[scn_id, 1 + (1:J)])       # p1..pJ
  n = as.numeric(simu_table[scn_id, 1 + J + (1:J)])   # n1..nJ
  y_seed = data_seed_base + scn_id - 1L
  theta0 = rep(0.15, J)
  nrep = nrep_vec[scn_id]  # Use different nrep for
  labs = letters[1:J]
  
  # Generate full simulation data
  y_matrix = Y_list[[scn_id]]
  stopifnot(nrow(y_matrix) == J, ncol(y_matrix) == nrep)
  
  # Read pre-generated EXNEX posterior samples
  EXNEX3_025_025_05 = EXNEX_samples[["EXNEX3_025_025_05"]][[scn_id]]
  EXNEX3_0375_0375_025 = EXNEX_samples[["EXNEX3_0375_0375_025"]][[scn_id]]
  EXNEX2_025_075 = EXNEX_samples[["EXNEX2_025_075"]][[scn_id]]
  EXNEX2_05_05 = EXNEX_samples[["EXNEX2_05_05"]][[scn_id]]
  
  # Calculate posterior probabilities
  posterior_probabilities = calculate_posterior_probabilities(y_matrix, n, theta0 = theta0,
                                                               a = a, b = b)
  # Calculate posterior pi samples
  theta_spls_reps = calculate_posterior_theta_samples(y_matrix, n, a, b, niter = 5000, seed = 1945)
  
  # Calculate p-values
  p_values_reps = calculate_p_values(y_matrix, n, theta0)
  
  # Apply Bonferroni methods for alpha = 0.1
  decisions_bonferroni = bonferroni_method(p_values_reps, alpha = 0.1)
  
  # Evaluate optimal decisions using posterior probabilities for FWER = 0.1
  delta_reps_l_00 = matrix(0, J, nrep)
  delta_reps_l_01 = matrix(0, J, nrep)
  delta_reps_l_11 = matrix(0, J, nrep)
  
  for (r in 1:nrep) {
    delta_reps_l_00[, r] = optimal_decision_2_post(posterior_probabilities[, r], gamma_pos)
    delta_reps_l_01[, r] = optimal_decision_4_post(posterior_probabilities[, r], c_l_01)
    delta_reps_l_11[, r] = optimal_decision_3_post(posterior_probabilities[, r], c_l_11)
  }
  
  # Evaluate optimal decisions using EXNEX posterior samples for FWER = 0.1
  delta_exnex3_025_025_05 = matrix(0, J, nrep)
  delta_exnex3_0375_0375_025 = matrix(0, J, nrep)
  delta_exnex2_025_075 = matrix(0, J, nrep)
  delta_exnex2_05_05 = matrix(0, J, nrep)
  
  for (r in 1:nrep) {
    if (nrep <= 50L || (r %% max(1L, round(nrep/50))) == 0L) {
      print(sprintf("EXNEX decisions: %.2f %% (%d / %d)", 100 * r / nrep, r, nrep))
    }
    
    EX = EXNEX3_025_025_05[, , r]
    v_spls = (EX > theta0) + 0
    delta_exnex3_025_025_05[, r] = optimal_decision_2(v_spls, gamma_exnex3_025_025_05)
    
    EX = EXNEX3_0375_0375_025[, , r]
    v_spls = (EX > theta0) + 0
    delta_exnex3_0375_0375_025[, r] = optimal_decision_2(v_spls, gamma_exnex3_0375_0375_025)
    
    EX = EXNEX2_025_075[, , r]
    v_spls = (EX > theta0) + 0
    delta_exnex2_025_075[, r] = optimal_decision_2(v_spls, gamma_exnex2_025_075)
    
    EX = EXNEX2_05_05[, , r]
    v_spls = (EX > theta0) + 0
    delta_exnex2_05_05[, r] = optimal_decision_2(v_spls, gamma_exnex2_05_05)
  }
  
  # basket samples decision (commented out here due to being too slow)
  # delta_basket = matrix(0, J, nrep)
  # basket_postprob = vapply(
  #   seq_len(nrep),
  #   function(r) {
  #     if (r %% 10L == 0L || r == nrep) {
  #       print(sprintf("Rep %d / %d  (%.2f%%)", r, nrep, 100 * r / nrep))
  #     }
  #     # fit basket model for replicate r
  #     fit = mem_exact(y_matrix[, r], n, name = labs, p0 = theta0)
  #     fit$basket$post_prob
  #   },
  #   numeric(J)
  # )
  # rownames(basket_postprob) = labs
  # delta_basket= apply(basket_postprob, 2, function(q) optimal_decision_2_post(q, gamma = gamma_basket))
  # delta_basket = matrix(delta_basket, nrow = J, ncol = nrep)
  
  # Evaluate optimal decisions using k1=2 and k2=1 method for FWER = 0.1
  delta_reps_l_12 = matrix(0, J, nrep)
  delta_reps_l_21 = matrix(0, J, nrep)
  
  for (r in 1:nrep) {
    if (nrep <= 50L || (r %% max(1L, round(nrep/50))) == 0L) {
      print(sprintf("k1/k2 decisions: %.2f %% (%d / %d)", 100 * r / nrep, r, nrep))
    }
    theta_spls = theta_spls_reps[, , r]
    v_spls = (theta_spls > theta0) + 0
    
    # k1 = 1, k2 = 2 with c_l_12
    delta_reps_l_12[, r] = optimal_decision_gen(v_spls, c = c_l_12,
                                                 g1 = g1, g2 = g2,
                                                 k1 = 1, k2 = 2)
    # k1 = 2, k2 = 1 with c_l_21
    delta_reps_l_21[, r] = optimal_decision_gen(v_spls, c = c_l_21,
                                                g1 = g1, g2 = g2,
                                                k1 = 2, k2 = 1)
  }
  

  # Calculate operating characteristics for alpha = 0.1 and multiply results by 100
  result_bonferroni = 100 * operating_characteristics(decisions_bonferroni, theta, theta0)
  
  result_l00 = 100 * operating_characteristics(delta_reps_l_00, theta, theta0)
  result_l01 = 100 * operating_characteristics(delta_reps_l_01, theta, theta0)
  result_l11 = 100 * operating_characteristics(delta_reps_l_11, theta, theta0)
  result_l12 = 100 * operating_characteristics(delta_reps_l_12, theta, theta0)
  result_l21 = 100 * operating_characteristics(delta_reps_l_21, theta, theta0)
  
  result_exnex3_025_025_05 = 100 * operating_characteristics(delta_exnex3_025_025_05, theta, theta0)
  result_exnex3_0375_0375_025 = 100 * operating_characteristics(delta_exnex3_0375_0375_025, theta, theta0)
  result_exnex2_025_075 = 100 * operating_characteristics(delta_exnex2_025_075, theta, theta0)
  result_exnex2_05_05 = 100 * operating_characteristics(delta_exnex2_05_05, theta, theta0)
  
  # result_basket = 100 * operating_characteristics(delta_basket, theta, theta0)
  
  # Prepare a temporary data frame for the current scenario results
  results_table_realized = data.frame(
    Scenario = scn_id,
    Bon = format(round(result_bonferroni, 2), nsmall = 2),
    L00 = format(round(result_l00, 2), nsmall = 2),
    L01 = format(round(result_l01, 2), nsmall = 2),
    L11 = format(round(result_l11, 2), nsmall = 2),
    L12 = format(round(result_l12, 2), nsmall = 2),
    L21 = format(round(result_l21, 2), nsmall = 2),
    EXNEX3_025_025_05 = format(round(result_exnex3_025_025_05, 2), nsmall = 2),
    EXNEX3_0375_0375_025 = format(round(result_exnex3_0375_0375_025, 2), nsmall = 2),
    EXNEX2_025_075 = format(round(result_exnex2_025_075, 2), nsmall = 2),
    EXNEX2_05_05 = format(round(result_exnex2_05_05, 2), nsmall = 2)
    # Basket = format(round(result_basket, 2), nsmall = 2)
  )
  
  results_table_realized = as.data.frame(t(results_table_realized))
  # Append the current scenario results to the list
  all_results_realized[[scn_id]] = results_table_realized
  print(paste("Scenario:", scn_id, "is done"))
}

all_results_realized[[6]]

