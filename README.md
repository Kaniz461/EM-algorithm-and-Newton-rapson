# EM-algorithm-and-Newton-rapson
# Load necessary libraries
library(survival)
library(maxLik)
library(dplyr)

# Step 1: Generate synthetic survival dataset
set.seed(123)
n <- 400
survival_data <- data.frame(
  futime = round(rexp(n, rate = 0.02)),            # Time to event
  status2 = sample(0:1, n, replace = TRUE),        # Event status (0 = censored, 1 = event)
  age = round(rnorm(n, mean = 60, sd = 10)),       # Age
  blood_pressure = round(rnorm(n, mean = 130, sd = 20)), # Blood pressure
  heart_rate = round(rnorm(n, mean = 75, sd = 12)),      # Heart rate
  drug = sample(c("A", "B"), n, replace = TRUE)    # Drug treatment group
)

# Step 2: Ensure no missing values for clean analysis
survival_data <- survival_data[complete.cases(survival_data), ]

# Step 3: Fit a Cox proportional hazards model
cox_model <- coxph(Surv(futime, status2) ~ age + blood_pressure + heart_rate + drug, data = survival_data, x = TRUE)
summary(cox_model)

# Step 4: Define log-likelihood for survival data
logLik_surv <- function(params, data) {
  beta <- params[-1]  # Coefficients for covariates
  lambda <- params[1] # Baseline hazard
  X <- as.matrix(data[, c("age", "blood_pressure", "heart_rate")])
  lin_pred <- X %*% beta
  event <- data$status2
  
  # Log-likelihood calculation
  logL <- sum(event * (log(lambda) + lin_pred) - lambda * exp(lin_pred) * data$futime)
  return(logL)
}

# Step 5: EM Algorithm for parameter estimation
em_algorithm <- function(data, max_iter = 100, tol = 1e-6) {
  params <- c(0.02, rep(0, 4))  # Initialize lambda and betas
  for (iter in 1:max_iter) {
   
    data$expected <- data$futime * exp(as.matrix(data[, c("age", "blood_pressure", "heart_rate")]) %*% params[-1])
    
   
    new_lambda <- sum(data$status2) / sum(data$expected)
    new_beta <- coef(lm(log(data$futime + 1) ~ age + blood_pressure + heart_rate  - 1, data = data))
    
    # Convergence check
    error <- max(abs(c(new_lambda, new_beta) - params))
    if (error < tol) break
    
    # Update parameters
    params <- c(new_lambda, new_beta)
  }
  return(params)
}

# Run EM Algorithm
em_params <- em_algorithm(survival_data)
cat("EM Algorithm Estimates:\n", em_params, "\n")

# Step 6: Newton-Raphson Method with SE and CI
newton_raphson <- function(data, start, tol = 1e-6, max_iter = 100) {
  params <- start
  hess <- NULL  # To store the final Hessian for SE calculation
  for (iter in 1:max_iter) {
    # Gradient calculation
    beta <- params[-1]
    lambda <- params[1]
    X <- as.matrix(data[, c("age", "blood_pressure", "heart_rate")])
    lin_pred <- X %*% beta
    
    grad_lambda <- sum(data$status2) - lambda * sum(exp(lin_pred) * data$futime)
    grad_beta <- t(X) %*% (data$status2 - lambda * exp(lin_pred) * data$futime)
    gradient <- c(grad_lambda, grad_beta)
    
    # Hessian calculation
    hess_lambda <- -sum(exp(lin_pred) * data$futime)
    hess_beta <- -t(X) %*% diag(as.vector(lambda * exp(lin_pred) * data$futime)) %*% X
    hess <- rbind(c(hess_lambda, rep(0, length(beta))), cbind(rep(0, length(beta)), hess_beta))
    
    # Update parameters
    params_new <- params - solve(hess) %*% gradient
    error <- max(abs(params_new - params))
    if (error < tol) break
    params <- params_new
  }
  
  # Standard Errors and Confidence Intervals
  cov_matrix <- solve(-hess)  # Variance-Covariance matrix
  se <- sqrt(diag(cov_matrix))
  ci <- cbind(params - 1.96 * se, params + 1.96 * se)
  return(list(params = params, se = se, ci = ci, hess = hess))
}

# Run Newton-Raphson Method
nr_result <- newton_raphson(survival_data, start = c(0.02, rep(0, 4)))

# Extract Results
nr_params <- nr_result$params
nr_se <- nr_result$se
nr_ci <- nr_result$ci
nr_hess <- nr_result$hess

# Step 7: Calculate SE and CI for EM estimates using numerical Hessian approximation
approx_hessian <- function(params, logLik_fun, data) {
  epsilon <- 1e-5
  k <- length(params)
  hess <- matrix(0, nrow = k, ncol = k)
  for (i in 1:k) {
    for (j in 1:k) {
      delta_i <- rep(0, k)
      delta_j <- rep(0, k)
      delta_i[i] <- epsilon
      delta_j[j] <- epsilon
      hess[i, j] <- (logLik_fun(params + delta_i + delta_j, data) -
                     logLik_fun(params + delta_i, data) -
                     logLik_fun(params + delta_j, data) +
                     logLik_fun(params, data)) / (epsilon^2)
    }
  }
  return(hess)
}

em_hess <- approx_hessian(em_params, logLik_surv, survival_data)
em_cov_matrix <- solve(-em_hess)
em_se <- sqrt(diag(em_cov_matrix))
em_ci <- cbind(em_params - 1.96 * em_se, em_params + 1.96 * em_se)

# Step 8: Compare Results with SE and CI
comparison <- data.frame(
  Parameter = c("Lambda", "Beta_Age", "Beta_BP", "Beta_HR"),
  EM_Estimates = em_params,
  EM_SE = em_se,
  EM_CI_Lower = em_ci[, 1],
  EM_CI_Upper = em_ci[, 2],
  NR_Estimates = nr_params,
  NR_SE = nr_se,
  NR_CI_Lower = nr_ci[, 1],
  NR_CI_Upper = nr_ci[, 2]
)

# Display Comparison Table
print(comparison)
