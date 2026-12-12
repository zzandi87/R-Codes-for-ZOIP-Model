# ============================================================
# Ridge, JR, and MJR Estimators in Zero-and-one-inflated Poisson model
# Corrected version with Cross-Validation for k6
# ============================================================

rm(list = ls(all = TRUE))
set.seed(100)

library(COUNT)
library(mvtnorm)
library(maxLik)

# ---------------- Simulation parameters ----------------
nsim <- 1000           # Number of replications (test: 100; final: 1000)
p1   <- 3               # Number of parameters in the count component
p2   <- 1               # Number of parameters in the zero component
p3   <- 1               # Number of parameters in the one component
pp   <- p1
n    <- 100             # Sample size
ru   <- 0.5             # Correlation level (multicollinearity)

b1 <- rep(0.1, p1)      # True parameters of the count component
b2 <- c(0)              # True parameters of the zero component
b3 <- c(0)              # True parameters of the one component

# ---------------- Storage matrices ----------------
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

# ---------------- Cross-validation settings ----------------
V_cv      <- 10                          # Number of CV folds
k_grid_cv <- exp(seq(log(1e-4), log(10), length.out = 50))  # Candidate k grid

# ---------------- Simulation loop ----------------
for (i in 1:nsim) {

  # ---- Generate correlated predictor variables ----
  P  <- p1
  S1 <- matrix(rnorm(n * P), n, P)
  X  <- matrix(0, n, P)
  for (j1 in 1:n) {
    for (j2 in 1:P) {
      X[j1, j2] <- sqrt(1 - ru^2) * S1[j1, j2] + ru * S1[j1, P]
    }
  }

  # ---- Generate the count component ----
  b_x <- X %*% b1
  mu  <- exp(b_x)

  # ---- Generate zero and one components ----
  Z1   <- as.matrix(rnorm(n))
  b_z1 <- Z1 %*% b2
  Z2   <- as.matrix(rnorm(n))
  b_z2 <- Z2 %*% b3

  p_z <- exp(b_z1) / (1 + exp(b_z1))
  p_o <- exp(b_z2) / (1 + exp(b_z2))

  B_1 <- rbinom(n, 1, p_z)
  B_2 <- rbinom(n, 1, p_o)
  V   <- rpois(n, mu)

  # ---- Generate ZOIP response ----
  y <- numeric(n)
  for (t in 1:n) {
    if ((V[t] == 0 && B_1[t] == 0) || (B_1[t] == 1 && B_2[t] == 1)) {
      y[t] <- 0
    } else if ((V[t] == 1 && B_1[t] == 0) || (B_1[t] == 1 && B_2[t] == 0)) {
      y[t] <- 1
    } else if (V[t] > 1 && B_1[t] == 0) {
      y[t] <- V[t]
    } else {
      y[t] <- 0
    }
  }

  # ---- Indicator variables ----
  I_0 <- as.numeric(y == 0)
  I_1 <- as.numeric(y == 1)
  I_2 <- as.numeric(y >= 2)

  # ---- ZOIP log-likelihood function (with tau = eta = 0.5) ----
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

  ml <- tryCatch(
    optim(b1, ll, method = "BFGS", hessian = TRUE,
          control = list(maxit = 1000, reltol = 1e-10)),
    error = function(e) list(par = b1)
  )
  beta_count <- as.matrix(ml$par)
  Beta_ML[i, ] <- beta_count

  # ---- Weight matrix and information matrix ----
  mu_hat    <- as.vector(exp(X %*% beta_count))
  W_hat     <- diag(mu_hat)
  sigma_hat <- sum((y - mu_hat)^2) / (n - p1 - 1)

  U_1 <- t(X) %*% W_hat %*% X
  U_2 <- eigen(U_1)
  U_3 <- U_2$vectors
  U_4 <- U_2$values
  U   <- t(U_3) %*% beta_count

  # ---- Estimation of ridge parameters k1-k5 ----
  # k1: Hoerl-Kennard
  k_1 <- as.vector(1 / (t(beta_count) %*% beta_count))
  # k2: Kibria
  k_2 <- as.vector(p1 / (t(beta_count) %*% beta_count))
  # k3: median(Q)
  Q   <- U_4 / ((n - p1) * sigma_hat + U_4 * U^2)
  k_3 <- as.vector(median(Q))
  # k4: median(1/Q)
  k_4 <- as.vector(median(1 / Q))
  # k5: max(Q)
  k_5 <- as.vector(max(Q))

  # ============================================================
  # k6: Cross-Validation based estimation
  # ============================================================
  # Step 1: Create balanced fold assignments
  fold_id <- sample(rep(1:V_cv, length.out = n))

  # Step 2: Storage for CV errors
  cv_error <- numeric(length(k_grid_cv))

  # Step 3: Cross-validation loop
  for (v in 1:V_cv) {

    # Train/test split
    test_idx  <- which(fold_id == v)
    train_idx <- which(fold_id != v)

    X_train <- X[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    X_test  <- X[test_idx,  , drop = FALSE]
    y_test  <- y[test_idx]

    n_train <- length(train_idx)
    n_test  <- length(test_idx)

    # Local indicator variables for training set
    I0_tr <- as.numeric(y_train == 0)
    I1_tr <- as.numeric(y_train == 1)
    I2_tr <- as.numeric(y_train >= 2)

    # Local log-likelihood for training data (ZOIP with tau = eta = 0.5)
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

    # Fit ML on training data
    ml_train <- tryCatch(
      optim(b1, ll_train, method = "BFGS",
            control = list(maxit = 1000, reltol = 1e-10)),
      error = function(e) list(par = b1)
    )
    beta_train <- ml_train$par

    # Weight matrix on training data
    mu_train <- as.vector(exp(X_train %*% beta_train))
    W_train  <- diag(mu_train)

    # Pre-compute the ridge numerator (same for all k)
    XtWX_train <- t(X_train) %*% W_train %*% X_train
    XtWX_beta  <- XtWX_train %*% beta_train

    # Loop over k grid
    for (j in seq_along(k_grid_cv)) {
      k_val <- k_grid_cv[j]

      # Ridge estimate on training data
      beta_ridge <- tryCatch(
        solve(XtWX_train + k_val * diag(p1)) %*% XtWX_beta,
        error = function(e) beta_train
      )

      # Predict on test data
      mu_test <- as.vector(exp(X_test %*% beta_ridge))

      # Prediction error: Poisson deviance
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

  # Step 4: Average CV error over folds
  cv_error <- cv_error / V_cv

  # Step 5: Optimal k6
  k_6 <- k_grid_cv[which.min(cv_error)]

  # ============================================================
  # End of k6 Cross-Validation
  # ============================================================

  # ---- Ridge matrices ----
  I_p1  <- diag(1, p1)
  XtWX  <- t(X) %*% W_hat %*% X
  XtWXb <- XtWX %*% beta_count

  beta1_ridge_count <- solve(XtWX + k_1 * I_p1) %*% XtWXb
  beta2_ridge_count <- solve(XtWX + k_2 * I_p1) %*% XtWXb
  beta3_ridge_count <- solve(XtWX + k_3 * I_p1) %*% XtWXb
  beta4_ridge_count <- solve(XtWX + k_4 * I_p1) %*% XtWXb
  beta5_ridge_count <- solve(XtWX + k_5 * I_p1) %*% XtWXb
  beta6_ridge_count <- solve(XtWX + k_6 * I_p1) %*% XtWXb

  # ---- S matrices: S = XtWX + kI ----
  S1_mat <- XtWX + k_1 * I_p1
  S2_mat <- XtWX + k_2 * I_p1
  S3_mat <- XtWX + k_3 * I_p1
  S4_mat <- XtWX + k_4 * I_p1
  S5_mat <- XtWX + k_5 * I_p1
  S6_mat <- XtWX + k_6 * I_p1

  Sinv1 <- solve(S1_mat); Sinv2 <- solve(S2_mat); Sinv3 <- solve(S3_mat)
  Sinv4 <- solve(S4_mat); Sinv5 <- solve(S5_mat); Sinv6 <- solve(S6_mat)

  # ---- JR estimator ----
  # delta_JR = (I - k^2 S^{-2})(I - k S^{-1}) delta_ML
  beta_JR_1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*%
               (I_p1 - k_1 * Sinv1) %*% beta_count
  beta_JR_2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*%
               (I_p1 - k_2 * Sinv2) %*% beta_count
  beta_JR_3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*%
               (I_p1 - k_3 * Sinv3) %*% beta_count
  beta_JR_4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*%
               (I_p1 - k_4 * Sinv4) %*% beta_count
  beta_JR_5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*%
               (I_p1 - k_5 * Sinv5) %*% beta_count
  beta_JR_6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*%
               (I_p1 - k_6 * Sinv6) %*% beta_count

  # ---- MJR estimator ----
  # delta_MJR = (I - k^2 S^{-2})(I - k S^{-1})^2 delta_ML
  beta_MJR_1 <- (I_p1 - k_1^2 * Sinv1 %*% Sinv1) %*%
                (I_p1 - k_1 * Sinv1) %*% (I_p1 - k_1 * Sinv1) %*% beta_count
  beta_MJR_2 <- (I_p1 - k_2^2 * Sinv2 %*% Sinv2) %*%
                (I_p1 - k_2 * Sinv2) %*% (I_p1 - k_2 * Sinv2) %*% beta_count
  beta_MJR_3 <- (I_p1 - k_3^2 * Sinv3 %*% Sinv3) %*%
                (I_p1 - k_3 * Sinv3) %*% (I_p1 - k_3 * Sinv3) %*% beta_count
  beta_MJR_4 <- (I_p1 - k_4^2 * Sinv4 %*% Sinv4) %*%
                (I_p1 - k_4 * Sinv4) %*% (I_p1 - k_4 * Sinv4) %*% beta_count
  beta_MJR_5 <- (I_p1 - k_5^2 * Sinv5 %*% Sinv5) %*%
                (I_p1 - k_5 * Sinv5) %*% (I_p1 - k_5 * Sinv5) %*% beta_count
  beta_MJR_6 <- (I_p1 - k_6^2 * Sinv6 %*% Sinv6) %*%
                (I_p1 - k_6 * Sinv6) %*% (I_p1 - k_6 * Sinv6) %*% beta_count

  # ---- Store results ----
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

# Helper function to compute metrics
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
  R   = sapply(res_R,   function(x) x$Bias),
  JR  = sapply(res_JR,  function(x) x$Bias),
  MJR = sapply(res_MJR, function(x) x$Bias)
)
colnames(Bias_table) <- c("K1", "K2", "K3", "K4", "K5", "K6")
rownames(Bias_table) <- c("Ridge", "JR", "MJR")
cat("\n===== Squared Bias (SB) Table =====\n")
print(round(Bias_table, 6))

# ---- Variance table ----
Var_table <- rbind(
  R   = sapply(res_R,   function(x) x$Var),
  JR  = sapply(res_JR,  function(x) x$Var),
  MJR = sapply(res_MJR, function(x) x$Var)
)
colnames(Var_table) <- c("K1", "K2", "K3", "K4", "K5", "K6")
rownames(Var_table) <- c("Ridge", "JR", "MJR")
cat("\n===== Variance Table =====\n")
print(round(Var_table, 6))

# ---- SRE table ----
SRE_table <- MSE_table[1, ] / MSE_table[2:4, ]
cat("\n===== SRE Table (ratio of ML MSE to other estimators) =====\n")
print(round(SRE_table, 4))



print(round(MSE_table, 4))


print(round(Bias_table, 6))


print(round(Var_table, 6))




