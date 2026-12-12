################################################################
# L(k1, k2) analysis
################################################################
## INPUT
# y: length J vector, y[j] is number of responses for basket j
# n: length J vector, n[j] is sample size for basket j
# lambda: scalar, shape1 parameter for beta distribution prior for theta
# eta: scalar, shape2 parameter for beta distribution prior for theta
# theta0: scalar or length J vector, reference response rate
# M: number of Monte Carlo samples for theta (when needed)
# c: scalar, tuning parameter in the loss function
# g1: function, tuning parameter in the loss function
# g2: function, tuning parameter in the loss function

## INTERMEDIATE OUTOUT (input for some functions)
# q: length J vector, q[j] is posterior probability of the jth null hypotheses, theta[j] <= theta0[j]
# v_spls: J * M matrix, v[j, ] is posterior samples of v[j], indicator of theta[j] > theta0[j]

## OUTPUT
# a: length J vector, a[j] is optimal Bayes decision for basket j

## FUNCTIONS
# calculate q
calc_q = function(y, n, lambda, eta, theta0) {
  q = pbeta(theta0, lambda + y, eta + n - y)
  return(q)
}

# generate posterior samples of v
calc_v_spls = function(y, n, lambda, eta, theta0, M = 5000) {
  
  J = length(y)
  theta_spls = matrix(NA, J, M)
  
  for(j in 1:J) {
    theta_spls[j, ] = rbeta(M, lambda + y[j], eta + n[j] - y[j])
  }
  
  v_spls = (theta_spls > theta0) + 0
  
  return(v_spls)
}


# decision rule for L(0, 0) as a function of q and c
decision_L_0_0 = function(q, c){
  a = q < 1 - c
  a = a + 0
  return(a)
}

# decision rule for L(0, 1) as a function of q and c
decision_L_0_1 = function(q, c) {
  J = length(q)
  sum_ex = sapply(1:J, function(j) sum(1 - q[-j]))
  a = q < 1 - c / (c + (1 - c) * (1 + sum_ex))
  a = a + 0
  return(a)
}

# decision rule for L(1, 1) as a function of q and c
decision_L_1_1 = function(q, c) {
  J = length(q)
  sum_ex = sapply(1:J, function(j) sum(1 - q[-j]))
  a = q < 1 - c * (J - sum_ex) / ((J + 1) * c + (1 - 2 * c) * (1 + sum_ex))
  a = a + 0
  return(a)
}

# decision rule for the general L(g1, g2) which utilizes Monte Carlo integration
decision_L_g1_g2 = function(v_spls, c, g1, g2) {
  J = nrow(v_spls)
  
  g1_spls = g1(J - apply(v_spls, 2, sum))
  e1_spls = sweep(1 - v_spls, MARGIN = 2, g1_spls, `*`)
  e1 = apply(e1_spls, 1, mean)
  
  g2_spls = g2(apply(v_spls, 2, sum))
  e2_spls = sweep(v_spls, MARGIN = 2, g2_spls, `*`)
  e2 = apply(e2_spls, 1, mean)
  
  a = c * e1 < (1 - c) * e2
  a = a + 0
  return(a)
}


## DATA from vemurafenib trial
y = c(8, 0, 1, 6, 2)
n = c(20, 10, 8, 18, 7)
theta0 = 0.15

## DATA from imatinib trial
# y = c(2, 0, 1, 6, 7, 3, 5, 1, 0, 3)
# n = c(15, 13, 12, 28, 29, 29, 26, 5, 2, 20)
# theta0 = 0.3

lambda = 0.5
eta = 0.5

# vemurafenib: weak control of FWER at 10%
c_L_0_0 = 0.9780
c_L_0_1 = 0.9927
c_L_1_1 = 0.9804
c_L_1_2 = 0.9943
c_L_2_1 = 0.9452

# imatinib: weak control of FWER at 10%
# c_L_0_0 = 0.9905
# c_L_0_1 = 0.9982
# c_L_1_1 = 0.9907
# c_L_1_2 = 0.9984
# c_L_2_1 = 0.9504

q = calc_q(y, n, lambda, eta, theta0)
decision_L_0_0(q, c_L_0_0)
decision_L_0_1(q, c_L_0_1)
decision_L_1_1(q, c_L_1_1)

v_spls = calc_v_spls(y, n, lambda, eta, theta0)

g1 = function(x) x
g2 = function(x) x^2
decision_L_g1_g2(v_spls, c_L_1_2, g1, g2)

g1 = function(x) x^2
g2 = function(x) x
decision_L_g1_g2(v_spls, c_L_2_1, g1, g2)



################################################################
# EXNEX analysis
################################################################
library(runjags)
library(rjags)

# expit transformation
expit = function(x){
  return( 1 - 1 / (1 + exp(x)) )
}

# logit transformation
logit = function(x){
  return( log(x / (1-x)) )
}

# get logit(theta0) from theta0
get_logit_theta0 <- function(theta0, J){
  
  if (length(theta0) != 1 && length(theta0) != J) {
    stop("Length of theta0 must either be 1 or match with the length of n and r.")
  }
  
  logit_theta0 <- logit(theta0)
  logit_theta0[logit_theta0 < -10] <- -10
  logit_theta0[logit_theta0 >  10] <-  10
  
  if (length(theta0) == 1) {
    logit_theta0 <- rep(logit_theta0, J)
  }
  
  return(logit_theta0)
}

# EXNEX JAGS Model
EXNEX_jags =
"
model {
  for(d in 1:D){
    mu_EX[d] ~ dnorm(0, 1 / mu_EX_prior_var)
    tau_EX[d] ~ dnorm(0, 1) I(0.0001, )
    prec_tau_EX[d] <- pow(tau_EX[d], -2)
  }
  for(j in 1:J) {
    logit_theta[j] ~ dnormmix(c(mu_EX, mu_NEX[j]), c(prec_tau_EX, prec_tau_NEX[j]), w)
    logit(theta[j]) <- logit_theta[j] + logit_theta0[j]
    y[j] ~ dbin(theta[j], n[j])
  }
}
"

# EXNEX MCMC Wrapper
EXNEX_MCMC = function(y, n, theta0, niter, burnin = 2000, thin = 2, 
                      D = 2, w = c(0.25, 0.25, 0.5)){
  
  # INPUT
  # y: length J vector, y[j]: number of responses in basket j
  # n: length J vector, n[j]: number of patients in basket j
  # theta0: length J vector, theta0[j]: target response rate in basket j; 
  #      or theta0 is a number, meaning all baskets have the same target response rate theta0 
  # niter: number of MCMC iteration for EXNEX
  # burnin: number of burn-in samples
  # thin: thin the MCMC chain
  # D: number of EX components; default 2
  # w: length D+1 vector, weights of the D EX components plus weight of one NEX component; default (0.25, 0.25, 0.5)
  
  # RETURN
  # theta_spls: a (J * niter) matrix. 
  #          The j-th row is the MCMC samples of the response rate in basket j 
  #          (MCMC samples of theta[j])
  
  J = length(n)
  
  logit_theta0 = get_logit_theta0(theta0, J)
  if(length(theta0) == 1) { theta0 = rep(theta0, J) }
  
  # prec_tau_NEX and mu_EX_prior_var are chosen so that the prior variance 
  # corresponds to approximately one observatioon
  jags_input = list(J = J, D = D, n = n, y = y, logit_theta0 = logit_theta0, w = w, 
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


## DATA from vemurafenib trial
y = c(8, 0, 1, 6, 2)
n = c(20, 10, 8, 18, 7)
theta0 = 0.15

## DATA from imatinib trial
# y = c(2, 0, 1, 6, 7, 3, 5, 1, 0, 3)
# n = c(15, 13, 12, 28, 29, 29, 26, 5, 2, 20)
# theta0 = 0.3

# vemurafenib: weak control of FWER at 10%
gamma_EXNEX_025_025 = 0.9568
gamma_EXNEX_0375_0375 = 0.9513

# imatinib: weak control of FWER at 10%
# gamma_EXNEX_025_025 = 0.9750
# gamma_EXNEX_0375_0375 = 0.9665

theta_spls_EXNEX_025_025 = EXNEX_MCMC(y, n, theta0, niter = 5000, 
                                      burnin = 1000, thin = 1,
                                      D = 2, w = c(0.25, 0.25, 0.5))

theta_spls_EXNEX_0375_0375 = EXNEX_MCMC(y, n, theta0, niter = 5000, 
                                        burnin = 1000, thin = 1,
                                        D = 2, w = c(0.375, 0.375, 0.25))

q_EXNEX_025_025 = apply(theta_spls_EXNEX_025_025, 1, function(x) mean(x < theta0))
q_EXNEX_0375_0375 = apply(theta_spls_EXNEX_0375_0375, 1, function(x) mean(x < theta0))

q_EXNEX_025_025 < 1 - gamma_EXNEX_025_025
q_EXNEX_0375_0375 < 1 - gamma_EXNEX_0375_0375
