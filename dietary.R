library(MASS)

## INPUT
# y: length n vector of patient responses in a specific basket
# X: n * p matrix, design matrix for a specific basket (usually p = 2, intercept and treatment indicator)
# mu: length p vector, prior mean for regression coefficients 
# Psi: p * p matrix, prior precision for regression coefficients
# lambda: scalar, prior shape parameter for regression error variance
# eta: scalar, prior rate parameter for regression error variance
# theta0: scalar, reference response rate for a specific basket
# M: number of Monte Carlo samples for theta (when needed)
# c: scalar, tuning parameter in the loss function
# g1: function, tuning parameter in the loss function
# g2: function, tuning parameter in the loss function

## INTERMEDIATE OUTOUT (input for some functions)
# q_j: scalar, posterior probability of the jth null hypotheses, theta[j] <= theta0[j]
# v_j_spls: length M vector, posterior samples of v[j], indicator of theta[j] > theta0[j]

## OUTPUT
# a: length J vector, a[j] is optimal Bayes decision for basket j

## FUNCTIONS
# calculate q[j]
calc_q_j = function(y, X, mu, Psi, lambda, eta, theta0) {
  
  n = nrow(X)
  p = ncol(X) # treatment indicator should be last column of X
  
  Psi_star = Psi + t(X) %*% X
  Psi_star_inv = ginv(Psi_star)
  mu_star = Psi_star_inv %*% (Psi %*% mu + t(X) %*% y)
  lambda_star = lambda + n / 2
  eta_star = as.numeric(eta + 0.5 * (t(y) %*% y + t(mu) %*% Psi %*% mu - t(mu_star) %*% Psi_star %*% mu_star))
  
  scale_mat = (eta_star / lambda_star) * Psi_star_inv
  
  q_j = pt((theta0 - mu_star[p]) / sqrt(scale_mat[p, p]), df = 2 * lambda_star)
  return(q_j)
}

# generate posterior samples of v[j]
calc_v_j_spls = function(y, X, mu, Psi, lambda, eta, theta0, M = 5000) {
  
  n = nrow(X)
  p = ncol(X) # treatment indicator should be last column of X
  
  Psi_star = Psi + t(X) %*% X
  Psi_star_inv = ginv(Psi_star)
  mu_star = Psi_star_inv %*% (Psi %*% mu + t(X) %*% y)
  lambda_star = lambda + n / 2
  eta_star = as.numeric(eta + 0.5 * (t(y) %*% y + t(mu) %*% Psi %*% mu - t(mu_star) %*% Psi_star %*% mu_star))
  
  scale_mat = (eta_star / lambda_star) * Psi_star_inv
  
  theta_j_spls = rt(M, df = 2 * lambda_star) * sqrt(scale_mat[p, p]) + mu_star[p]
  v_j_spls = (theta_j_spls > theta0) + 0
  
  return(v_j_spls)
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


## DATA from dietary intervention study
#  downloaded from https://github.com/oondijo/RandBasketTrials
data = readRDS("./exercise_diet_pulse.rds")
J = max(unique(data$Module))
theta0 = 3

mu = rep(0, 2)
Psi = diag(2)*(0.001)^2
lambda = 0.001
eta = 0.001
M = 5000

# weak control of FWER at 5%
c_L_0_0 = 0.9886
c_L_0_1 = 0.9942
c_L_1_1 = 0.9896
c_L_1_2 = 0.9954
c_L_2_1 = 0.9792

q = rep(NA, J)
for(j in 1:J) {
  y = data$y[data$Module == j]
  t = data$Trt[data$Module == j]
  X = cbind(1, t)
  q[j] = calc_q_j(y, X, mu, Psi, lambda, eta, theta0)
}

decision_L_0_0(q, c_L_0_0)
decision_L_0_1(q, c_L_0_1)
decision_L_1_1(q, c_L_1_1)

v_spls = matrix(NA, J, M)
for(j in 1:J) {
  y = data$y[data$Module == j]
  t = data$Trt[data$Module == j]
  X = cbind(1, t)
  v_spls[j, ] = calc_v_j_spls(y, X, mu, Psi, lambda, eta, theta0, M)
}

g1 = function(x) x
g2 = function(x) x^2
decision_L_g1_g2(v_spls, c_L_1_2, g1, g2)

g1 = function(x) x^2
g2 = function(x) x
decision_L_g1_g2(v_spls, c_L_2_1, g1, g2)
