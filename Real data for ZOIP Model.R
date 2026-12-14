# ============================================================
# Ridge, JR, and MJR Estimators in Zero-and-one-inflated Poisson model
# Adapted for DoctorVisits data from AER package
# With parameter estimates and standard deviations
# ============================================================

rm(list = ls(all = TRUE))
set.seed(100)

library(AER)
library(COUNT)
library(mvtnorm)
library(maxLik)

# ---------------- Load and Prepare Data ----------------
data("DoctorVisits", package = "AER")

# Select relevant variables
dat <- DoctorVisits[, c("visits", "age", "income", "illness", "reduced", "health")]
dat <- na.omit(dat)

# ---------------- Simulation parameters ----------------
nsim   <- 1000          # Number of replications
p1     <- 5             # Number of parameters in the count component
p2     <- 1             
p3     <- 1             
pp     <- p1
n_boot <- 300           # Bootstrap sample size

# True parameters for the count component (used for MSE/Bias calculation)
b1 <- rep(0.1, p1)      
b2 <- c(0)              
b3 <- c(0)              

# ---------------- Storage matrices for coefficients ----------------
Beta_ML       <- matrix(0, nsim, p1)
Beta1_R_count <- matrix(0, nsim, p1)
Beta2_R_count <- matrix(0, nsim, p1)
Beta3_R_count <- matrix(0, nsim, p1)
Beta4_R_count <- matrix(0, nsim, p1)
Beta5_R_count <- matrix(0, nsim, p1)
Beta6_R_count <- matrix(0, nsim, p1)
Beta_JR_1     <- matrix(0, nsim, p1)
Beta_JR_2     <- matrix(0, nsim, p1)
Beta_JR_3     <- matrix(0, nsim, p1)
Beta_JR_4     <- matrix(0, nsim, p1)
Beta_JR_5     <- matrix(0, nsim, p1)
Beta_JR_6     <- matrix(0, nsim, p1)
Beta_MJR_1    <- matrix(0, nsim, p1)
Beta_MJR_2    <- matrix(0, nsim, p1)
Beta_MJR_3    <- matrix(0, nsim, p1)
Beta_MJR_4    <- matrix(0, nsim, p1)
Beta_MJR_5    <- matrix(0, nsim, p1)
Beta_MJR_6    <- matrix(0, nsim, p1)

# ---------------- Storage matrices for standard errors (empirical) ----------------
SE_ML       <- matrix(0, nsim, p1)
SE1_R_count <- matrix(0, nsim, p1)
SE2_R_count <- matrix(0, nsim, p1)
SE3_R_count <- matrix(0, nsim, p1)
SE4_R_count <- matrix(0, nsim, p1)
SE5_R_count <- matrix(0, nsim, p1)
SE6_R_count <- matrix(0, nsim, p1)
SE_JR_1     <- matrix(0, nsim, p1)
SE_JR_2     <- matrix(0, nsim, p1)
SE_JR_3     <- matrix(0, nsim, p1)
SE_JR_4     <- matrix(0, nsim, p1)
SE_JR_5     <- matrix(0, nsim, p1)
SE_JR_6     <- matrix(0, nsim, p1)
SE_MJR_1    <- matrix(0, nsim, p1)
SE_MJR_2    <- matrix(0, nsim, p1)
SE_MJR_3    <- matrix(0, nsim, p1)
SE_MJR_4    <- matrix(0, nsim, p1)
SE_MJR_5    <- matrix(0, nsim, p1)
SE_MJR_6    <- matrix(0, nsim, p1)

# ---------------- Cross-validation settings ----------------
V_cv      <- 10
k_grid_cv <- exp(seq(log(1e-4), log(10), length.out = 50))

# ---------------- Simulation loop ----------------
for (i in 1:nsim) {

  # ---- Bootstrap sampling ----
  boot_idx <- sample(1:nrow(dat), n_boot, replace = TRUE)
  dat_boot <- dat[boot_idx, ]

  y <- dat_boot$visits
  X <- as.matrix(dat_boot[, c("age", "income", "illness", "reduced", "health")])
  colnames(X) <- c("age", "income", "illness", "reduced", "health")
  
  n <- nrow(dat_boot)

  I_0 <- as.numeric(y == 0)
  I_1 <- as.numeric(y == 1)
  I_2 <- as.numeric(y >= 2)

  # ---- ZOIP log-likelihood ----
  ll <- function(be) {
    mu_i <- exp(X %*% be)
    p0 <- 0.5 * 0.5 + 0.5 * exp(-mu_i)
    p1 <- 0.5 * 0.5 + 0.5 * mu_i * exp(-mu_i)
    ly <- numeric(n)
    for (k in 1:n) {
      if (y[k] >= 2) {
        ly[k] <- 0.5 * dpois(y[k], mu_i[k], log = TRUE)
      } else {
        ly[k] <- 0
      }
    }
    loglik <- sum(I_0 * log(p0) + I_1 * log(p1) + I_2 * ly)
    return(-loglik)
  }

  start_beta <- rep(0.01, p1)

  ml <- tryCatch(
    optim(start_beta, ll, method = "BFGS", hessian = TRUE,
          control = list(maxit = 1000, reltol = 1e-10)),
    error = function(e) list(par = start_beta, hessian = diag(p1))
  )
  beta_count <- as.matrix(ml$par)
  Beta_ML[i, ] <- beta_count

  # ---- Standard error of ML (theoretical from Hessian) ----
  # The Hessian of the negative log-likelihood is the observed information matrix
  # We use the inverse of the Hessian to get the covariance matrix
  H_ML <- ml$hessian
  if (is.null(H_ML) || any(is.na(H_ML)) || any(!is.finite(H_ML))) {
    # Fallback: use XtWX if Hessian is not available
    mu_tmp <- as.vector(exp(X %*% beta_count))
    H_ML <- t(X) %*% diag(mu_tmp) %*% X
  }
  cov_ML <- tryCatch(solve(H_ML), error = function(e) diag(p1))
  SE_ML[i, ] <- sqrt(diag(cov_ML))

  # ---- Weight matrix and information matrix ----
  mu_hat    <- as.vector(exp(X %*% beta_count))
  W_hat     <- diag(mu_hat)
  sigma_hat <- sum((y - mu_hat)^2) / (n - p1 - 1)

  U_1 <- t(X) %*% W_hat %*% X
  U_2 <- eigen(U_1)
  U_3 <- U_2$vectors
  U_4 <- U_2$values
  U   <- t(U_3) %*% beta_count

  # ---- Ridge parameters k1-k5 ----
  k_1 <- as.vector(1 / (t(beta_count) %*% beta_count))
  k_2 <- as.vector(p1 / (t(beta_count) %*% beta_count))
  Q   <- U_4 / ((n - p1) * sigma_hat + U_4 * U^2)
  k_3 <- as.vector(median(Q))
  k_4 <- as.vector(median(1 / Q))
  k_5 <- as.vector(max(Q))

  # ============================================================
  # k6: Cross-Validation
  # ============================================================
  fold_id <- sample(rep(1:V_cv, length.out = n))
  cv_error <- numeric(length(k_grid_cv))

  for (v in 1:V_cv) {
    test_idx  <- which(fold_id == v)
    train_idx <- which(fold_id != v)

    X_train <- X[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    X_test  <- X[test_idx,  , drop = FALSE]
    y_test  <- y[test_idx]

    n_train <- length(train_idx)
    n_test  <- length(test_idx)

    I0_tr <- as.numeric(y_train == 0)
    I1_tr <- as.numeric(y_train == 1)
    I2_tr <- as.numeric(y_train >= 2)

    ll_train <- function(be) {
      mu_tr <- exp(X_train %*% be)
      p0_tr <- 0.5 * 0.5 + 0.5 * exp(-mu_tr)
      p1_tr <- 0.5 * 0.5 + 0.5 * mu_tr * exp(-mu_tr)
      ly_tr <- numeric(n_train)
      for (k in 1:n_train) {
        if (y_train[k] >= 2) {
          ly_tr[k] <- 0.5 * dpois(y_train[k], mu_tr[k], log = TRUE)
        } else {
          ly_tr[k] <- 0
        }
      }
      loglik_tr <- sum(I0_tr * log(p0_tr) + I1_tr * log(p1_tr) + I2_tr * ly_tr)
      return(-loglik_tr)
    }

    start_beta_tr <- rep(0.01, p1)
    ml_train <- tryCatch(
      optim(start_beta_tr, ll_train, method = "BFGS",
            control = list(maxit = 1000, reltol = 1e-10)),
      error = function(e) list(par = start_beta_tr)
    )
    beta_train <- ml_train$par

    mu_train <- as.vector(exp(X_train %*% beta_train))
    W_train  <- diag(mu_train)

    XtWX_train <- t(X_train) %*% W_train %*% X_train
    XtWX_beta  <- XtWX_train %*% beta_train

    for (j in seq_along(k_grid_cv)) {
      k_val <- k_grid_cv[j]
      beta_ridge <- tryCatch(
        solve(XtWX_train + k_val * diag(p1)) %*% XtWX_beta,
        error = function(e) beta_train
      )
      mu_test <- as.vector(exp(X_test %*% beta_ridge))
      dev <- 0
      for (m in 1:n_test) {
        if (y_test[m] == 0) {
          dev <- dev + 2 * mu_test[m]
        } else {
          dev <- dev + 2 * (y_test[m] * log(y_test[m] / mu_test[m]) -
                            (y_test[m] - mu_test[m]))
        }
      }
      cv_error[j] <- cv_error[j] + dev
    }
  }

  cv_error <- cv_error / V_cv
  k_6 <- k_grid_cv[which.min(cv_error)]

  # ============================================================
  # Ridge matrices
  # ============================================================
  I_p1  <- diag(1, p1)
  XtWX  <- t(X) %*% W_hat %*% X
  XtWXb <- XtWX %*% beta_count

  beta1_ridge_count <- solve(XtWX + k_1 * I_p1) %*% XtWXb
  beta2_ridge_count <- solve(XtWX + k_2 * I_p1) %*% XtWXb
  beta3_ridge_count <- solve(XtWX + k_3 * I_p1) %*% XtWXb
  beta4_ridge_count <- solve(XtWX + k_4 * I_p1) %*% XtWXb
  beta5_ridge_count <- solve(XtWX + k_5 * I_p1) %*% XtWXb
  beta6_ridge_count <- solve(XtWX + k_6 * I_p1) %*% XtWXb

  S1_mat <- XtWX + k_1 * I_p1
  S2_mat <- XtWX + k_2 * I_p1
  S3_mat <- XtWX + k_3 * I_p1
  S4_mat <- XtWX + k_4 * I_p1
  S5_mat <- XtWX + k_5 * I_p1
  S6_mat <- XtWX + k_6 * I_p1

  Sinv1 <- solve(S1_mat); Sinv2 <- solve(S2_mat); Sinv3 <- solve(S3_mat)
  Sinv4 <- solve(S4_mat); Sinv5 <- solve(S5_mat); Sinv6 <- solve(S6_mat)

  # ---- JR estimator ----
  beta_JR_1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*% (I_p1 - k_1 * Sinv1) %*% beta_count
  beta_JR_2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*% (I_p1 - k_2 * Sinv2) %*% beta_count
  beta_JR_3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*% (I_p1 - k_3 * Sinv3) %*% beta_count
  beta_JR_4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*% (I_p1 - k_4 * Sinv4) %*% beta_count
  beta_JR_5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*% (I_p1 - k_5 * Sinv5) %*% beta_count
  beta_JR_6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*% (I_p1 - k_6 * Sinv6) %*% beta_count

  # ---- MJR estimator ----
  beta_MJR_1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*% (I_p1 - k_1 * Sinv1) %*% (I_p1 - k_1 * Sinv1) %*% beta_count
  beta_MJR_2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*% (I_p1 - k_2 * Sinv2) %*% (I_p1 - k_2 * Sinv2) %*% beta_count
  beta_MJR_3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*% (I_p1 - k_3 * Sinv3) %*% (I_p1 - k_3 * Sinv3) %*% beta_count
  beta_MJR_4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*% (I_p1 - k_4 * Sinv4) %*% (I_p1 - k_4 * Sinv4) %*% beta_count
  beta_MJR_5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*% (I_p1 - k_5 * Sinv5) %*% (I_p1 - k_5 * Sinv5) %*% beta_count
  beta_MJR_6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*% (I_p1 - k_6 * Sinv6) %*% (I_p1 - k_6 * Sinv6) %*% beta_count

  # ---- Theoretical standard errors for ridge-type estimators ----
  # Covariance of ridge: Cov(beta_R) = S^{-1} XtWX S^{-1} (using ML weight)
  # For JR and MJR, we approximate by using the transformation matrix:
  # JR: A_JR = (I - k^2 S^{-2})(I - k S^{-1})
  # MJR: A_MJR = (I - k^2 S^{-2})(I - k S^{-1})^2
  # Cov(beta_est) = A * Cov(beta_ML) * A'
  
  # Covariance of ML (using XtWX^{-1})
  cov_ML_approx <- tryCatch(solve(XtWX), error = function(e) diag(p1))
  
  # Ridge
  A1 <- Sinv1 %*% XtWX
  A2 <- Sinv2 %*% XtWX
  A3 <- Sinv3 %*% XtWX
  A4 <- Sinv4 %*% XtWX
  A5 <- Sinv5 %*% XtWX
  A6 <- Sinv6 %*% XtWX
  
  SE1_R_count[i, ] <- sqrt(diag(Sinv1 %*% XtWX %*% Sinv1))
  SE2_R_count[i, ] <- sqrt(diag(Sinv2 %*% XtWX %*% Sinv2))
  SE3_R_count[i, ] <- sqrt(diag(Sinv3 %*% XtWX %*% Sinv3))
  SE4_R_count[i, ] <- sqrt(diag(Sinv4 %*% XtWX %*% Sinv4))
  SE5_R_count[i, ] <- sqrt(diag(Sinv5 %*% XtWX %*% Sinv5))
  SE6_R_count[i, ] <- sqrt(diag(Sinv6 %*% XtWX %*% Sinv6))
  
  # JR: A = (I - k^2 S^{-2})(I - k S^{-1})
  A_JR1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*% (I_p1 - k_1 * Sinv1)
  A_JR2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*% (I_p1 - k_2 * Sinv2)
  A_JR3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*% (I_p1 - k_3 * Sinv3)
  A_JR4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*% (I_p1 - k_4 * Sinv4)
  A_JR5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*% (I_p1 - k_5 * Sinv5)
  A_JR6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*% (I_p1 - k_6 * Sinv6)
  
  SE_JR_1[i, ] <- sqrt(diag(A_JR1 %*% cov_ML_approx %*% t(A_JR1)))
  SE_JR_2[i, ] <- sqrt(diag(A_JR2 %*% cov_ML_approx %*% t(A_JR2)))
  SE_JR_3[i, ] <- sqrt(diag(A_JR3 %*% cov_ML_approx %*% t(A_JR3)))
  SE_JR_4[i, ] <- sqrt(diag(A_JR4 %*% cov_ML_approx %*% t(A_JR4)))
  SE_JR_5[i, ] <- sqrt(diag(A_JR5 %*% cov_ML_approx %*% t(A_JR5)))
  SE_JR_6[i, ] <- sqrt(diag(A_JR6 %*% cov_ML_approx %*% t(A_JR6)))
  
  # MJR: A = (I - k^2 S^{-2})(I - k S^{-1})^2
  A_MJR1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*% (I_p1 - k_1 * Sinv1) %*% (I_p1 - k_1 * Sinv1)
  A_MJR2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*% (I_p1 - k_2 * Sinv2) %*% (I_p1 - k_2 * Sinv2)
  A_MJR3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*% (I_p1 - k_3 * Sinv3) %*% (I_p1 - k_3 * Sinv3)
  A_MJR4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*% (I_p1 - k_4 * Sinv4) %*% (I_p1 - k_4 * Sinv4)
  A_MJR5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*% (I_p1 - k_5 * Sinv5) %*% (I_p1 - k_5 * Sinv5)
  A_MJR6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*% (I_p1 - k_6 * Sinv6) %*% (I_p1 - k_6 * Sinv6)
  
  SE_MJR_1[i, ] <- sqrt(diag(A_MJR1 %*% cov_ML_approx %*% t(A_MJR1)))
  SE_MJR_2[i, ] <- sqrt(diag(A_MJR2 %*% cov_ML_approx %*% t(A_MJR2)))
  SE_MJR_3[i, ] <- sqrt(diag(A_MJR3 %*% cov_ML_approx %*% t(A_MJR3)))
  SE_MJR_4[i, ] <- sqrt(diag(A_MJR4 %*% cov_ML_approx %*% t(A_MJR4)))
  SE_MJR_5[i, ] <- sqrt(diag(A_MJR5 %*% cov_ML_approx %*% t(A_MJR5)))
  SE_MJR_6[i, ] <- sqrt(diag(A_MJR6 %*% cov_ML_approx %*% t(A_MJR6)))

  # ---- Store coefficients ----
  Beta1_R_count[i, ] <- beta1_ridge_count
  Beta2_R_count[i, ] <- beta2_ridge_count
  Beta3_R_count[i, ] <- beta3_ridge_count
  Beta4_R_count[i, ] <- beta4_ridge_count
  Beta5_R_count[i, ] <- beta5_ridge_count
  Beta6_R_count[i, ] <- beta6_ridge_count
  Beta_JR_1[i, ]  <- beta_JR_1
  Beta_JR_2[i, ]  <- beta_JR_2
  Beta_JR_3[i, ]  <- beta_JR_3
  Beta_JR_4[i, ]  <- beta_JR_4
  Beta_JR_5[i, ]  <- beta_JR_5
  Beta_JR_6[i, ]  <- beta_JR_6
  Beta_MJR_1[i, ] <- beta_MJR_1
  Beta_MJR_2[i, ] <- beta_MJR_2
  Beta_MJR_3[i, ] <- beta_MJR_3
  Beta_MJR_4[i, ] <- beta_MJR_4
  Beta_MJR_5[i, ] <- beta_MJR_5
  Beta_MJR_6[i, ] <- beta_MJR_6

  if (i %% 100 == 0) cat("Simulation", i, "of", nsim, "\n")
}

# ============================================================
# Computation of MSE, Bias, and Variance
# ============================================================

calc_metrics <- function(Beta_mat, b_true) {
  p <- ncol(Beta_mat)
  MSE  <- 0
  Bias <- 0
  for (u in 1:p) {
    MSE  <- MSE  + mean((Beta_mat[, u] - b_true[u])^2, na.rm = TRUE)
    Bias <- Bias + (mean(Beta_mat[, u], na.rm = TRUE) - b_true[u])^2
  }
  Var <- MSE - Bias
  return(list(MSE = MSE, Bias = Bias, Var = Var))
}

res_ML  <- calc_metrics(Beta_ML, b1)
res_R   <- lapply(list(Beta1_R_count, Beta2_R_count, Beta3_R_count,
                       Beta4_R_count, Beta5_R_count, Beta6_R_count),
                  calc_metrics, b_true = b1)
res_JR  <- lapply(list(Beta_JR_1, Beta_JR_2, Beta_JR_3,
                       Beta_JR_4, Beta_JR_5, Beta_JR_6),
                  calc_metrics, b_true = b1)
res_MJR <- lapply(list(Beta_MJR_1, Beta_MJR_2, Beta_MJR_3,
                       Beta_MJR_4, Beta_MJR_5, Beta_MJR_6),
                  calc_metrics, b_true = b1)

# ---- MSE table ----
MSE_table <- rbind(
  ML  = rep(res_ML$MSE, 6),
  R   = sapply(res_R,   function(x) x$MSE),
  JR  = sapply(res_JR,  function(x) x$MSE),
  MJR = sapply(res_MJR, function(x) x$MSE)
)
colnames(MSE_table) <- c("K1", "K2", "K3", "K4", "K5", "K6")
rownames(MSE_table) <- c("ML", "Ridge", "JR", "MJR")
cat("\n===== MSE Table =====\n")
print(round(MSE_table, 4))

# ---- Squared Bias table ----
Bias_table <- rbind(
  ML  = rep(res_ML$Bias, 6),
  R   = sapply(res_R,   function(x) x$Bias),
  JR  = sapply(res_JR,  function(x) x$Bias),
  MJR = sapply(res_MJR, function(x) x$Bias)
)
colnames(Bias_table) <- c("K1", "K2", "K3", "K4", "K5", "K6")
rownames(Bias_table) <- c("ML", "Ridge", "JR", "MJR")
cat("\n===== Squared Bias (SB) Table =====\n")
print(round(Bias_table, 6))

# ---- Variance table ----
Var_table <- rbind(
  ML  = rep(res_ML$Var, 6),
  R   = sapply(res_R,   function(x) x$Var),
  JR  = sapply(res_JR,  function(x) x$Var),
  MJR = sapply(res_MJR, function(x) x$Var)
)
colnames(Var_table) <- c("K1", "K2", "K3", "K4", "K5", "K6")
rownames(Var_table) <- c("ML", "Ridge", "JR", "MJR")
cat("\n===== Variance Table =====\n")
print(round(Var_table, 6))

# ---- SRE table ----
SRE_table <- MSE_table[1, ] / MSE_table[2:4, ]
cat("\n===== SRE Table (ratio of ML MSE to other estimators) =====\n")
print(round(SRE_table, 4))

# ============================================================
# Parameter estimates and standard deviations
# ============================================================

# Helper function to compute mean and SD across simulations for each parameter
calc_mean_sd <- function(Beta_mat, SE_mat) {
  p <- ncol(Beta_mat)
  mean_est <- colMeans(Beta_mat, na.rm = TRUE)
  # Use theoretical SE averaged across simulations, and also empirical SD
  mean_SE <- colMeans(SE_mat, na.rm = TRUE)
  emp_SD  <- apply(Beta_mat, 2, sd, na.rm = TRUE)
  return(list(mean = mean_est, mean_SE = mean_SE, emp_SD = emp_SD))
}

# Collect results for all estimators
estimators <- list(
  ML       = list(beta = Beta_ML,       se = SE_ML),
  Ridge_K1 = list(beta = Beta1_R_count, se = SE1_R_count),
  Ridge_K2 = list(beta = Beta2_R_count, se = SE2_R_count),
  Ridge_K3 = list(beta = Beta3_R_count, se = SE3_R_count),
  Ridge_K4 = list(beta = Beta4_R_count, se = SE4_R_count),
  Ridge_K5 = list(beta = Beta5_R_count, se = SE5_R_count),
  Ridge_K6 = list(beta = Beta6_R_count, se = SE6_R_count),
  JR_K1    = list(beta = Beta_JR_1,     se = SE_JR_1),
  JR_K2    = list(beta = Beta_JR_2,     se = SE_JR_2),
  JR_K3    = list(beta = Beta_JR_3,     se = SE_JR_3),
  JR_K4    = list(beta = Beta_JR_4,     se = SE_JR_4),
  JR_K5    = list(beta = Beta_JR_5,     se = SE_JR_5),
  JR_K6    = list(beta = Beta_JR_6,     se = SE_JR_6),
  MJR_K1   = list(beta = Beta_MJR_1,    se = SE_MJR_1),
  MJR_K2   = list(beta = Beta_MJR_2,    se = SE_MJR_2),
  MJR_K3   = list(beta = Beta_MJR_3,    se = SE_MJR_3),
  MJR_K4   = list(beta = Beta_MJR_4,    se = SE_MJR_4),
  MJR_K5   = list(beta = Beta_MJR_5,    se = SE_MJR_5),
  MJR_K6   = list(beta = Beta_MJR_6,    se = SE_MJR_6)
)

# Build tables: rows = parameters, columns = estimators
param_names <- c("age", "income", "illness", "reduced", "health")

# Mean estimates table
Mean_table <- sapply(estimators, function(x) colMeans(x$beta, na.rm = TRUE))
rownames(Mean_table) <- param_names
cat("\n===== Mean Parameter Estimates =====\n")
print(round(Mean_table, 6))

# Average theoretical standard error table
SE_theory_table <- sapply(estimators, function(x) colMeans(x$se, na.rm = TRUE))
rownames(SE_theory_table) <- param_names
cat("\n===== Average Theoretical Standard Errors =====\n")
print(round(SE_theory_table, 6))

# Empirical standard deviation table (across bootstrap simulations)
SD_emp_table <- sapply(estimators, function(x) apply(x$beta, 2, sd, na.rm = TRUE))
rownames(SD_emp_table) <- param_names
cat("\n===== Empirical Standard Deviations (across simulations) =====\n")
print(round(SD_emp_table, 6))

# Also print MSE, Bias, Variance tables again for completeness
cat("\n===== MSE Table =====\n")
print(round(MSE_table, 4))
cat("\n===== Squared Bias (SB) Table =====\n")
print(round(Bias_table, 6))
cat("\n===== Variance Table =====\n")
print(round(Var_table, 6))




