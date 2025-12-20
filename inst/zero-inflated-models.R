## ----setup, include = FALSE---------------------------------------------------
library(SA24204189)
library(ggplot2)
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.align = "center",
  out.width = "100%",
  fig.width = 7,
  fig.height = 5,
  dpi = 150,
  warning = FALSE,
  message = FALSE
)

## ----eval=FALSE---------------------------------------------------------------
# # Install development version
# devtools::install_github("kaoeliane/SA24204189")

## ----eval=FALSE---------------------------------------------------------------
# library(SA24204189)  # Replace with your actual package name
# library(ggplot2)      # For visualization

## -----------------------------------------------------------------------------
# Set parameters
n <- 500
pi_true <- 0.30    # 30% structural zeros
lambda_true <- 2.5  # Poisson mean for count component

# Generate data
set.seed(123)
dat_zip <- SA24204189::sim_cross_count_cpp(
  n = n,
  scenario = "ZIP",
  pi_true = pi_true,
  lambda_true = lambda_true
)

# Examine the data
head(dat_zip)

## -----------------------------------------------------------------------------
# Summary statistics
cat("Sample size:", nrow(dat_zip), "\n")
cat("Number of zeros:", sum(dat_zip$n_count == 0), "\n")
cat("Proportion of zeros:", mean(dat_zip$n_count == 0), "\n")
cat("Mean count:", mean(dat_zip$n_count), "\n")
cat("Variance:", var(dat_zip$n_count), "\n")
cat("Var/Mean ratio:", var(dat_zip$n_count) / mean(dat_zip$n_count), "\n")

## ----fig.width=7, fig.height=4------------------------------------------------
# Create frequency table
freq_table <- as.data.frame(table(dat_zip$n_count))
names(freq_table) <- c("Count", "Frequency")
freq_table$Count <- as.numeric(as.character(freq_table$Count))
freq_table$Proportion <- freq_table$Frequency / sum(freq_table$Frequency)

# Plot
ggplot(freq_table, aes(x = Count, y = Proportion)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  scale_x_continuous(breaks = 0:max(freq_table$Count)) +
  labs(title = "Distribution of ZIP Data",
       subtitle = sprintf("n = %d, π = %.2f, λ = %.2f", n, pi_true, lambda_true),
       x = "Count", y = "Proportion") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

## -----------------------------------------------------------------------------
# ZINB parameters
pi_true_nb <- 0.25
mu_true <- 3.0
theta_true <- 1.5  # Lower theta = more overdispersion

# Generate ZINB data
set.seed(456)
dat_zinb <- sim_cross_count_cpp(
  n = n,
  scenario = "ZINB",
  pi_true = pi_true_nb,
  lambda_true = mu_true,    # This is mu in ZINB
  dispersion = theta_true
)

# Compare characteristics
cat("ZINB Data Summary:\n")
cat("Proportion of zeros:", mean(dat_zinb$n_count == 0), "\n")
cat("Mean:", mean(dat_zinb$n_count), "\n")
cat("Variance:", var(dat_zinb$n_count), "\n")
cat("Overdispersion ratio:", var(dat_zinb$n_count) / mean(dat_zinb$n_count), "\n")

## -----------------------------------------------------------------------------
# Fit ZIP model
fit_zip <- EM_zip(dat_zip, y_col = "n_count", verbose = FALSE)

# Display results
print(fit_zip)

## -----------------------------------------------------------------------------
# Compare estimates to true values
cat("\n=== Parameter Recovery (ZIP) ===\n")
cat(sprintf("π:      True = %.3f, Est = %.3f (SE = %.3f)\n", 
            pi_true, fit_zip$estimates$pi, fit_zip$estimates$se_pi))
cat(sprintf("lambda: True = %.3f, Est = %.3f (SE = %.3f)\n",
            lambda_true, fit_zip$estimates$lambda, fit_zip$estimates$se_lambda))

## ----fig.width=7, fig.height=5------------------------------------------------
# Use the built-in plot method
plot(fit_zip)

## ----fig.width=7, fig.height=4------------------------------------------------
# Plot log-likelihood trajectory
ll_history <- data.frame(
  Iteration = 1:length(fit_zip$obj_hist),
  LogLikelihood = fit_zip$obj_hist
)

ggplot(ll_history, aes(x = Iteration, y = LogLikelihood)) +
  geom_line(color = "darkblue", size = 1) +
  geom_point(color = "darkblue", size = 2) +
  labs(title = "EM Algorithm Convergence",
       subtitle = "Log-Likelihood Over Iterations",
       x = "Iteration", y = "Log-Likelihood") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

## -----------------------------------------------------------------------------
# Fit ZINB model
fit_zinb <- EM_zinb(dat_zinb, y_col = "n_count", verbose = FALSE)

# Display results
print(fit_zinb)

## -----------------------------------------------------------------------------
cat("\n=== Parameter Recovery (ZINB) ===\n")
cat(sprintf("π:     True = %.3f, Est = %.3f (SE = %.3f)\n",
            pi_true_nb, fit_zinb$estimates$pi, fit_zinb$estimates$se_pi))
cat(sprintf("mu:    True = %.3f, Est = %.3f (SE = %.3f)\n",
            mu_true, fit_zinb$estimates$mu, fit_zinb$estimates$se_mu))
cat(sprintf("theta: True = %.3f, Est = %.3f (SE = %.3f)\n",
            theta_true, fit_zinb$estimates$theta, fit_zinb$estimates$se_theta))

## ----fig.width=7, fig.height=5------------------------------------------------
plot(fit_zinb)

## -----------------------------------------------------------------------------
# Fit both models to ZINB data
fit_zip_wrong <- EM_zip(dat_zinb, y_col = "n_count")
fit_zinb_correct <- EM_zinb(dat_zinb, y_col = "n_count")

# Compare log-likelihoods
ll_zip <- tail(fit_zip_wrong$obj_hist, 1)
ll_zinb <- tail(fit_zinb_correct$obj_hist, 1)

cat("\n=== Model Comparison ===\n")
cat(sprintf("Log-likelihood (ZIP):  %.2f\n", ll_zip))
cat(sprintf("Log-likelihood (ZINB): %.2f\n", ll_zinb))
cat(sprintf("Difference:            %.2f\n", ll_zinb - ll_zip))

## ----fig.width=10, fig.height=4-----------------------------------------------
# Get plot data
p1 <- plot(fit_zip_wrong)$plot + 
  ggtitle("ZIP Model (Inadequate)") +
  theme(plot.title = element_text(color = "red"))

p2 <- plot(fit_zinb_correct)$plot +
  ggtitle("ZINB Model (Appropriate)") +
  theme(plot.title = element_text(color = "darkgreen"))

# Side-by-side comparison
gridExtra::grid.arrange(p1, p2, ncol = 2)

## -----------------------------------------------------------------------------
# Function to assess overdispersion
check_overdispersion <- function(fit, model_name) {
  Y <- fit$raw_data
  obs_mean <- mean(Y)
  obs_var <- var(Y)
  
  if (fit$model == "ZIP") {
    pi <- fit$estimates$pi
    lambda <- fit$estimates$lambda
    pred_mean <- (1 - pi) * lambda
    pred_var <- (1 - pi) * lambda * (1 + pi * lambda)
  } else {
    pi <- fit$estimates$pi
    mu <- fit$estimates$mu
    theta <- fit$estimates$theta
    pred_mean <- (1 - pi) * mu
    pred_var <- (1 - pi) * mu * (1 + pi * mu + mu / theta)
  }
  
  cat(sprintf("\n=== %s ===\n", model_name))
  cat(sprintf("Observed: Mean = %.3f, Var = %.3f, Var/Mean = %.3f\n",
              obs_mean, obs_var, obs_var / obs_mean))
  cat(sprintf("Predicted: Mean = %.3f, Var = %.3f, Var/Mean = %.3f\n",
              pred_mean, pred_var, pred_var / pred_mean))
}

check_overdispersion(fit_zip_wrong, "ZIP Model")
check_overdispersion(fit_zinb_correct, "ZINB Model")

## ----eval=FALSE---------------------------------------------------------------
# # Increase maximum iterations
# fit <- EM_zip(dat, maxit = 500)
# 
# # Monitor convergence with verbose output
# fit <- EM_zip(dat, verbose = TRUE)
# 
# # Adjust convergence tolerance
# fit <- EM_zip(dat, tol = 1e-5)  # Less strict

## -----------------------------------------------------------------------------
# Extract posterior probabilities for zero observations
zeros_idx <- which(dat_zip$n_count == 0)
posterior_probs <- fit_zip$gamma_final[zeros_idx]

cat("Posterior probability of structural zeros:\n")
cat("  Mean:", mean(posterior_probs), "\n")
cat("  Range: [", min(posterior_probs), ",", max(posterior_probs), "]\n")

# Classify zeros
threshold <- 0.5
likely_structural <- sum(posterior_probs > threshold)
likely_sampling <- sum(posterior_probs <= threshold)

cat(sprintf("\nZero classification (threshold = %.2f):\n", threshold))
cat("  Likely structural:", likely_structural, "\n")
cat("  Likely sampling:", likely_sampling, "\n")

## -----------------------------------------------------------------------------
sessionInfo()

## ----eval=FALSE---------------------------------------------------------------
# sim_cross_count_cpp(n, scenario, pi_true, lambda_true, dispersion, seed)

## ----eval=FALSE---------------------------------------------------------------
# # ZIP model
# EM_zip(dat, y_col = "n_count", tol = 1e-6, maxit = 200, verbose = FALSE)
# 
# # ZINB model
# EM_zinb(dat, y_col = "n_count", tol = 1e-6, maxit = 200, verbose = FALSE)

## ----eval=FALSE---------------------------------------------------------------
# print(fit)            # Display parameter estimates
# plot(fit)             # Visualize observed vs. fitted
# fit$estimates         # Access parameter estimates
# fit$converged         # Check convergence
# fit$gamma_final       # Posterior probabilities

