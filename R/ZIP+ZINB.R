## ================================================================
## Zero-Inflated Poisson (ZIP) model via EM algorithm
## User-level function for an R package
## ================================================================


#' Fit Zero-Inflated Poisson (ZIP) Model
#' 
#' @description 
#' Fits a Zero-Inflated Poisson (ZIP) model using the Expectation-Maximization (EM) algorithm.
#' The ZIP model is a two-component mixture model that accounts for excess zeros in count data.
#' 
#' @details
#' The ZIP model assumes that the response variable \eqn{Y} follows a mixture distribution:
#' \deqn{P(Y = y) = \begin{cases}
#' \pi + (1-\pi) e^{-\lambda}, & y = 0 \\
#' (1-\pi) \frac{\lambda^y e^{-\lambda}}{y!}, & y > 0
#' \end{cases}}
#' 
#' where:
#' \itemize{
#'   \item \eqn{\pi} is the probability of structural zeros (always-zero state)
#'   \item \eqn{\lambda} is the Poisson mean parameter for the count component
#' }
#' 
#' The EM algorithm alternates between:
#' \enumerate{
#'   \item \strong{E-step}: Computing posterior probabilities that each zero 
#'         observation comes from the structural zero component
#'   \item \strong{M-step}: Updating parameter estimates \eqn{\pi} and \eqn{\lambda}
#'         based on these probabilities
#' }
#' 
#' Standard errors are computed using Louis' (1982) method for observed information.
#' 
#' @param dat A data.frame containing the count data
#' @param y_col Character string specifying the name of the count column in \code{dat}. 
#'   Default is \code{"n_count"}
#' @param tol Numeric convergence tolerance. The algorithm stops when the maximum 
#'   absolute parameter change is less than \code{tol}. Default is \code{1e-6}
#' @param maxit Integer maximum number of EM iterations. Default is \code{200}
#' @param verbose Logical; if \code{TRUE}, prints iteration details including 
#'   objective function value and parameter changes. Default is \code{FALSE}
#'
#' @return An object of class \code{c("zip_em", "zi_count_em")}, which is a list containing:
#' \describe{
#'   \item{\code{estimates}}{A list with parameter estimates:
#'     \itemize{
#'       \item \code{pi}: Estimated structural zero probability
#'       \item \code{se_pi}: Standard error of \eqn{\pi}
#'       \item \code{lambda}: Estimated Poisson mean
#'       \item \code{se_lambda}: Standard error of \eqn{\lambda}
#'     }
#'   }
#'   \item{\code{obj_hist}}{Numeric vector of log-likelihood values at each iteration}
#'   \item{\code{iter}}{Number of iterations performed}
#'   \item{\code{converged}}{Logical indicating whether the algorithm converged}
#'   \item{\code{gamma_final}}{Numeric vector of posterior probabilities that each 
#'     zero observation is from the structural zero component}
#'   \item{\code{raw_data}}{The original count data vector}
#'   \item{\code{model}}{Character string "ZIP"}
#' }
#' 
#' @references 
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to 
#'   defects in manufacturing. \emph{Technometrics}, 34(1), 1-14.
#'   
#' Louis, T. A. (1982). Finding the observed information matrix when using the 
#'   EM algorithm. \emph{Journal of the Royal Statistical Society: Series B}, 44(2), 226-233.
#'
#' @seealso 
#' \code{\link{EM_zinb}} for Zero-Inflated Negative Binomial model
#' \code{\link{plot.zi_count_em}} for plotting fitted models
#' \code{\link{print.zi_count_em}} for printing model summaries
#' \code{\link{sim_cross_count_cpp}} for simulating zero-inflated count data
#'
#' @examples
#' \dontrun{
#' # Simulate ZIP data
#' library(Rcpp)
#' dat <- sim_cross_count_cpp(n = 500, scenario = "ZIP", 
#'                            pi_true = 0.3, lambda_true = 2.5, 
#'                            seed = 123)
#' 
#' # Fit ZIP model
#' fit <- EM_zip(dat, y_col = "n_count")
#' 
#' # View results
#' print(fit)
#' 
#' # Visualize fit
#' plot(fit)
#' 
#' # Access estimates
#' fit$estimates$pi      # Structural zero probability
#' fit$estimates$lambda  # Poisson mean
#' 
#' # Check convergence
#' fit$converged
#' fit$iter
#' }
#' 
#' @export
EM_zip <- function(dat,
                   y_col = "n_count",
                   tol = 1e-6,
                   maxit = 200,
                   verbose = FALSE) {
  
  ## Check required column
  if (!is.data.frame(dat)) {
    stop("`dat` must be a data.frame.")
  }
  if (!y_col %in% names(dat)) {
    stop("Data must contain column: ", y_col)
  }
  
  Y <- dat[[y_col]]
  if (!is.numeric(Y)) stop("`", y_col, "` must be numeric.")
  if (any(!is.finite(Y))) stop("`", y_col, "` contains non-finite values.")
  if (any(Y < 0)) stop("`", y_col, "` must be non-negative.")
  if (any(abs(Y - round(Y)) > 0)) stop("`", y_col, "` must be integer-like counts.")
  
  eps <- 1e-12
  
  ## Initialize parameters
  pi_hat <- min(0.9, max(0.1, mean(Y == 0) - 0.05))
  lambda_hat <- if (any(Y > 0)) mean(Y[Y > 0]) else 0.5
  
  ## ZIP log-likelihood
  loglik_zip <- function(pi, lambda, Y) {
    pi <- min(1 - eps, max(eps, pi))
    lambda <- max(eps, lambda)
    
    idx0 <- (Y == 0)
    idxp <- (Y > 0)
    
    p0 <- pi + (1 - pi) * exp(-lambda)
    ll0 <- if (any(idx0)) sum(log(p0 + eps)) else 0
    
    llp <- if (any(idxp)) {
      sum(
        log(1 - pi + eps) - lambda +
          Y[idxp] * log(lambda + eps) -
          lgamma(Y[idxp] + 1)
      )
    } else 0
    
    ll0 + llp
  }
  
  ## EM algorithm
  obj_hist <- numeric()
  it <- 0
  
  repeat {
    it <- it + 1
    
    ## E-step
    gamma <- numeric(length(Y))
    idx0 <- which(Y == 0)
    if (length(idx0) > 0) {
      denom <- pi_hat + (1 - pi_hat) * exp(-lambda_hat)
      gamma[idx0] <- pi_hat / pmax(denom, eps)
    }
    w <- 1 - gamma
    
    ## M-step
    pi_hat_new <- mean(gamma)
    pi_hat_new <- min(1 - 1e-8, max(1e-8, pi_hat_new))
    
    sw <- sum(w)
    lambda_hat_new <- if (sw > 0) sum(w * Y) / sw else lambda_hat
    lambda_hat_new <- max(lambda_hat_new, eps)
    
    ## Check convergence
    pars_old <- c(pi_hat, lambda_hat)
    pars_new <- c(pi_hat_new, lambda_hat_new)
    delta <- max(abs(pars_new - pars_old), na.rm = TRUE)
    
    obj <- loglik_zip(pi_hat_new, lambda_hat_new, Y)
    obj_hist <- c(obj_hist, obj)
    
    if (verbose) {
      cat(sprintf(
        "Iter %3d  obj=%s  |delta|=%.3e\n",
        it,
        ifelse(is.na(obj), "NA", sprintf("%.4f", obj)),
        delta
      ))
    }
    
    pi_hat <- pi_hat_new
    lambda_hat <- lambda_hat_new
    
    if (delta < tol || it >= maxit) break
  }
  
  ## Compute standard errors
  gamma_final <- numeric(length(Y))
  if (any(Y == 0)) {
    denom <- pi_hat + (1 - pi_hat) * exp(-lambda_hat)
    gamma_final[Y == 0] <- pi_hat / pmax(denom, eps)
  }
  w_final <- 1 - gamma_final
  
  se_lambda <- sqrt((lambda_hat + eps) / (sum(w_final) + eps))
  
  info_pi <- sum(
    gamma_final / (pi_hat^2 + eps) +
      (1 - gamma_final) / ((1 - pi_hat)^2 + eps)
  )
  se_pi <- sqrt(1 / pmax(info_pi, eps))
  
  ## Return results
  out <- list(
    estimates = list(
      pi = pi_hat,
      se_pi = se_pi,
      lambda = lambda_hat,
      se_lambda = se_lambda
    ),
    obj_hist = obj_hist,
    iter = it,
    converged = it < maxit,
    gamma_final = gamma_final,
    raw_data = Y
  )
  
  out$model <- "ZIP"
  class(out) <- c("zip_em", "zi_count_em")
  out
}


## ================================================================
## Zero-Inflated Negative Binomial (ZINB) model via EM algorithm
## ================================================================

# Score and Hessian for theta under weighted NB2
S_theta <- function(theta, mu, y, w)
  sum(w * (digamma(y + theta) - digamma(theta) +
             log(theta) - log(theta + mu) + 1 - theta / (theta + mu)))

H_theta <- function(theta, mu, y, w)
  sum(w * (psigamma(y + theta, deriv = 1) - psigamma(theta, deriv = 1) +
             1 / theta - 1 / (theta + mu) - mu / (theta + mu)^2))

# Update theta (dispersion) using Newton-Raphson
update_theta <- function(theta0, mu, y, w, maxit = 50, tol = 1e-8) {
  theta <- max(theta0, 1e-6)
  for (t in 1:maxit) {
    s <- S_theta(theta, mu, y, w)
    if (!is.finite(s) || abs(s) < tol) break
    h <- H_theta(theta, mu, y, w)
    if (!is.finite(h) || h == 0) {
      theta_new <- max(theta / 2, 1e-6)
    } else {
      theta_new <- theta - s / h
      if (!is.finite(theta_new) || theta_new <= 1e-8)
        theta_new <- max(theta / 2, 1e-6)
    }
    if (abs(theta_new - theta) / (theta + 1e-12) < tol) {
      theta <- theta_new
      break
    }
    theta <- theta_new
  }
  theta
}


#' Fit Zero-Inflated Negative Binomial (ZINB) Model
#'
#' @description
#' Fits a Zero-Inflated Negative Binomial (ZINB) model using the EM algorithm.
#' The ZINB model extends the ZIP model to handle overdispersed count data.
#'
#' @details
#' The ZINB model assumes:
#' \deqn{P(Y = y) = \begin{cases}
#' \pi + (1-\pi) \left(\frac{\theta}{\theta+\mu}\right)^\theta, & y = 0 \\
#' (1-\pi) \frac{\Gamma(y+\theta)}{\Gamma(\theta)\Gamma(y+1)} 
#'   \left(\frac{\theta}{\theta+\mu}\right)^\theta
#'   \left(\frac{\mu}{\theta+\mu}\right)^y, & y > 0
#' \end{cases}}
#' 
#' where:
#' \itemize{
#'   \item \eqn{\pi} is the structural zero probability
#'   \item \eqn{\mu} is the mean of the negative binomial component
#'   \item \eqn{\theta} is the dispersion parameter (larger \eqn{\theta} means less overdispersion)
#' }
#' 
#' The variance is \eqn{Var(Y) = \mu + \mu^2/\theta}, which reduces to the Poisson 
#' variance when \eqn{\theta \to \infty}.
#' 
#' The algorithm uses Newton-Raphson iterations within the M-step to update \eqn{\theta}.
#' 
#' @param dat A data.frame containing the count data
#' @param y_col Character string specifying the name of the count column. 
#'   Default is \code{"n_count"}
#' @param tol Numeric convergence tolerance. Default is \code{1e-6}
#' @param maxit Integer maximum number of EM iterations. Default is \code{200}
#' @param verbose Logical; if \code{TRUE}, prints iteration details. Default is \code{FALSE}
#'
#' @return An object of class \code{c("zinb_em", "zi_count_em")}, which is a list containing:
#' \describe{
#'   \item{\code{estimates}}{A list with parameter estimates:
#'     \itemize{
#'       \item \code{pi}: Estimated structural zero probability
#'       \item \code{se_pi}: Standard error of \eqn{\pi}
#'       \item \code{mu}: Estimated negative binomial mean
#'       \item \code{se_mu}: Standard error of \eqn{\mu}
#'       \item \code{theta}: Estimated dispersion parameter
#'       \item \code{se_theta}: Standard error of \eqn{\theta}
#'     }
#'   }
#'   \item{\code{obj_hist}}{Numeric vector of log-likelihood values at each iteration}
#'   \item{\code{iter}}{Number of iterations performed}
#'   \item{\code{converged}}{Logical indicating convergence}
#'   \item{\code{gamma_final}}{Posterior probabilities of structural zeros}
#'   \item{\code{raw_data}}{The original count data vector}
#'   \item{\code{model}}{Character string "ZINB"}
#' }
#'
#' @references
#' Ridout, M., Hinde, J., & Demétrio, C. G. (2001). A score test for testing a 
#'   zero-inflated Poisson regression model against zero-inflated negative binomial 
#'   alternatives. \emph{Biometrics}, 57(1), 219-223.
#'
#' @seealso
#' \code{\link{EM_zip}} for Zero-Inflated Poisson model
#' \code{\link{plot.zi_count_em}} for plotting
#' \code{\link{print.zi_count_em}} for printing
#' \code{\link{sim_cross_count_cpp}} for data simulation
#'
#' @examples
#' \dontrun{
#' # Simulate ZINB data with overdispersion
#' dat <- sim_cross_count_cpp(n = 500, scenario = "ZINB",
#'                            pi_true = 0.25, lambda_true = 3.0,
#'                            dispersion = 1.5, seed = 456)
#' 
#' # Fit ZINB model
#' fit <- EM_zinb(dat, y_col = "n_count")
#' 
#' # View results
#' print(fit)
#' plot(fit)
#' 
#' # Check for overdispersion
#' var_y <- fit$estimates$mu + fit$estimates$mu^2 / fit$estimates$theta
#' overdispersion_ratio <- var_y / fit$estimates$mu
#' cat("Overdispersion ratio:", overdispersion_ratio, "\n")
#' }
#'
#' @export
EM_zinb <- function(dat,
                    y_col = "n_count",
                    tol = 1e-6,
                    maxit = 200,
                    verbose = FALSE) {
  
  if (!is.data.frame(dat))
    stop("`dat` must be a data.frame.")
  if (!y_col %in% names(dat))
    stop("Data must contain column: ", y_col)
  
  Y <- dat[[y_col]]
  if (any(Y < 0) || any(abs(Y - round(Y)) > 0))
    stop("Counts must be non-negative integers.")
  
  n   <- length(Y)
  eps <- 1e-12
  
  ## NB P(Y=0)
  nb0 <- function(mu, theta)
    (theta / (theta + mu))^theta
  
  ## ZINB log-likelihood
  loglik_zinb <- function(pi, mu, theta, Y) {
    pi    <- min(1 - eps, max(eps, pi))
    mu    <- max(eps, mu)
    theta <- max(eps, theta)
    
    idx0 <- (Y == 0)
    idxp <- (Y > 0)
    
    ll0 <- if (any(idx0)) {
      sum(log(pi + (1 - pi) * nb0(mu, theta) + eps))
    } else 0
    
    llp <- if (any(idxp)) {
      y <- Y[idxp]
      lgNB <- lgamma(y + theta) - lgamma(theta) - lgamma(y + 1) +
        theta * (log(theta) - log(theta + mu)) +
        y * (log(mu) - log(theta + mu))
      sum(log(1 - pi + eps) + lgNB)
    } else 0
    
    ll0 + llp
  }
  
  ## Initialization
  pi_hat <- min(0.9, max(0.1, mean(Y == 0) - 0.05))
  mu_hat <- if (any(Y > 0)) mean(Y[Y > 0]) else 0.5
  mu_hat <- max(mu_hat, 1e-6)
  
  vY <- stats::var(Y)
  theta_hat <- if (is.na(vY) || vY <= mu_hat) 10 else mu_hat^2 / (vY - mu_hat)
  theta_hat <- max(theta_hat, 1e-3)
  
  ## EM loop
  obj_hist <- numeric()
  it <- 0
  
  repeat {
    it <- it + 1
    
    ## E-step
    gamma <- numeric(n)
    if (any(Y == 0)) {
      denom <- pi_hat + (1 - pi_hat) * nb0(mu_hat, theta_hat)
      gamma[Y == 0] <- pi_hat / pmax(denom, eps)
    }
    w <- 1 - gamma
    
    ## M-step
    pi_new <- min(1 - 1e-8, max(1e-8, mean(gamma)))
    mu_new <- if (sum(w) > 0) sum(w * Y) / sum(w) else mu_hat
    mu_new <- max(mu_new, 1e-8)
    theta_new <- update_theta(theta_hat, mu_new, Y, w)
    
    ## Convergence check
    delta <- max(abs(c(pi_new - pi_hat,
                       mu_new - mu_hat,
                       theta_new - theta_hat)))
    
    obj <- loglik_zinb(pi_new, mu_new, theta_new, Y)
    obj_hist <- c(obj_hist, obj)
    
    if (verbose) {
      cat(sprintf(
        "Iter %3d  obj=%.4f  |delta|=%.3e  pi=%.4f  mu=%.4f  th=%.4f\n",
        it, obj, delta, pi_new, mu_new, theta_new
      ))
    }
    
    pi_hat <- pi_new
    mu_hat <- mu_new
    theta_hat <- theta_new
    
    if (delta < tol || it >= maxit) break
  }
  
  ## SE approximation
  gamma_final <- numeric(n)
  if (any(Y == 0)) {
    denom <- pi_hat + (1 - pi_hat) * nb0(mu_hat, theta_hat)
    gamma_final[Y == 0] <- pi_hat / pmax(denom, eps)
  }
  
  info_pi <- sum(gamma_final / (pi_hat^2 + eps) +
                   (1 - gamma_final) / ((1 - pi_hat)^2 + eps))
  se_pi <- sqrt(1 / pmax(info_pi, eps))
  
  info_mu <- sum((1 - gamma_final) *
                   (Y / mu_hat^2 - (Y + theta_hat) / (mu_hat + theta_hat)^2),
                 na.rm = TRUE)
  se_mu <- sqrt(1 / pmax(info_mu, eps))
  
  info_theta <- sum((1 - gamma_final) *
                      (psigamma(Y + theta_hat, 1) -
                         psigamma(theta_hat, 1) +
                         1 / theta_hat -
                         1 / (mu_hat + theta_hat) -
                         mu_hat / (mu_hat + theta_hat)^2),
                    na.rm = TRUE)
  se_theta <- sqrt(1 / pmax(info_theta, eps))
  
  out <- list(
    estimates = list(
      pi = pi_hat, se_pi = se_pi,
      mu = mu_hat, se_mu = se_mu,
      theta = theta_hat, se_theta = se_theta
    ),
    obj_hist = obj_hist,
    iter = it,
    converged = it < maxit,
    gamma_final = gamma_final,
    raw_data = Y
  )
  
  out$model <- "ZINB"
  class(out) <-  c("zinb_em", "zi_count_em") 
  out
}


#' Print Method for Zero-Inflated Count Models
#'
#' @description
#' Prints a summary of fitted ZIP or ZINB models, including parameter estimates 
#' and standard errors.
#'
#' @param x An object of class \code{"zi_count_em"}, typically returned by 
#'   \code{\link{EM_zip}} or \code{\link{EM_zinb}}
#' @param ... Additional arguments (currently unused)
#'
#' @return Invisibly returns the input object \code{x}
#'
#' @details
#' The print method displays:
#' \itemize{
#'   \item Model type (ZIP or ZINB)
#'   \item Convergence status and number of iterations
#'   \item Parameter estimates with standard errors for:
#'     \itemize{
#'       \item Zero-inflation component (\eqn{\pi})
#'       \item Count component (\eqn{\lambda} for ZIP, \eqn{\mu} and \eqn{\theta} for ZINB)
#'     }
#'   \item For ZINB: the implied variance \eqn{Var(Y) = \mu + \mu^2/\theta}
#' }
#'
#' @seealso \code{\link{EM_zip}}, \code{\link{EM_zinb}}, \code{\link{plot.zi_count_em}}
#'
#' @examples
#' \dontrun{
#' dat <- sim_cross_count_cpp(n = 300, scenario = "ZIP")
#' fit <- EM_zip(dat)
#' print(fit)  # Or simply: fit
#' }
#'
#' @export
print.zi_count_em <- function(x, ...) {
  
  ## Identify model type
  model <- NULL
  
  if (!is.null(x$model)) {
    model <- toupper(x$model)
  } else if (inherits(x, "zip_em")) {
    model <- "ZIP"
  } else if (inherits(x, "zinb_em")) {
    model <- "ZINB"
  } else {
    stop("Unknown model type for print method.")
  }
  
  ## Header
  cat(sprintf("\n=== %s Model Results (EM) ===\n", model))
  cat("Converged:", x$converged, "| Iterations:", x$iter, "\n")
  cat("\n")
  
  ## Common parameters
  est <- x$estimates
  
  cat("--- Zero-inflation part ---\n")
  cat(sprintf("pi (structural zero prob) = %.4f (SE = %.4f)\n",
              est$pi, est$se_pi))
  
  ## Model-specific part
  if (model == "ZIP") {
    
    cat("\n--- Count part (Poisson) ---\n")
    cat(sprintf("lambda (Poisson mean)    = %.4f (SE = %.4f)\n",
                est$lambda, est$se_lambda))
    
  } else if (model == "ZINB") {
    
    cat("\n--- Count part (NegBin) ---\n")
    cat(sprintf("mu     (NB mean)         = %.4f (SE = %.4f)\n",
                est$mu, est$se_mu))
    cat(sprintf("theta  (dispersion)      = %.4f (SE = %.4f)\n",
                est$theta, est$se_theta))
    cat(sprintf("Var(Y) = mu + mu^2/theta = %.4f\n",
                est$mu + est$mu^2 / est$theta))
  }
  
  invisible(x)
}



#' Plot Method for Zero-Inflated Count Models
#'
#' @description
#' Creates a ggplot2 visualization comparing observed and fitted frequency distributions
#' for ZIP or ZINB models.
#'
#' @param x An object of class \code{"zi_count_em"}, returned by \code{\link{EM_zip}} 
#'   or \code{\link{EM_zinb}}
#' @param max_count Integer specifying the maximum count value to display. 
#'   If \code{NULL} (default), automatically determined as the minimum of the 
#'   maximum observed count and the 99th percentile
#' @param ... Additional arguments (currently unused)
#'
#' @return Invisibly returns a list with components:
#' \describe{
#'   \item{\code{counts}}{Vector of count values (0 to max_count)}
#'   \item{\code{observed}}{Vector of observed frequencies}
#'   \item{\code{fitted}}{Vector of fitted frequencies from the model}
#'   \item{\code{plot}}{The ggplot2 object}
#' }
#'
#' @details
#' The plot displays:
#' \itemize{
#'   \item Blue bars: Observed frequencies in the data
#'   \item Red line with points: Fitted frequencies from the model
#' }
#' 
#' This visualization allows quick assessment of model fit. Large discrepancies 
#' between observed and fitted frequencies may indicate model misspecification.
#'
#' @note This function requires the \pkg{ggplot2} package.
#'
#' @seealso \code{\link{EM_zip}}, \code{\link{EM_zinb}}, \code{\link{print.zi_count_em}}
#'
#' @examples
#' \dontrun{
#' # Simulate and fit ZIP model
#' dat <- sim_cross_count_cpp(n = 500, scenario = "ZIP", seed = 123)
#' fit <- EM_zip(dat)
#' 
#' # Plot fit
#' plot(fit)
#' 
#' # Customize range
#' plot(fit, max_count = 10)
#' 
#' # Extract numerical results
#' results <- plot(fit)
#' head(data.frame(
#'   Count = results$counts,
#'   Observed = results$observed,
#'   Fitted = results$fitted
#' ))
#' }
#'
#' @export
plot.zi_count_em <- function(x, max_count = NULL, ...) {
  
  # Check ggplot2
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 required. Install with: install.packages('ggplot2')")
  }
  
  # Get data
  if (is.null(x$raw_data)) {
    stop("No raw_data in model object")
  }
  Y <- x$raw_data
  n <- length(Y)
  
  # Range
  if (is.null(max_count)) {
    max_count <- min(max(Y), quantile(Y, 0.99))
  }
  counts <- 0:max_count
  
  # Observed
  obs_freq <- sapply(counts, function(k) sum(Y == k) / n)
  
  # Fitted
  est <- x$estimates
  if (x$model == "ZIP") {
    pi <- est$pi
    lambda <- est$lambda
    fitted_freq <- sapply(counts, function(k) {
      if (k == 0) pi + (1 - pi) * exp(-lambda)
      else (1 - pi) * dpois(k, lambda)
    })
  } else {
    pi <- est$pi
    mu <- est$mu
    theta <- est$theta
    fitted_freq <- sapply(counts, function(k) {
      if (k == 0) pi + (1 - pi) * (theta / (theta + mu))^theta
      else (1 - pi) * dnbinom(k, size = theta, mu = mu)
    })
  }
  
  # Plot
  plot_data <- data.frame(
    Count = counts,
    Observed = obs_freq,
    Fitted = fitted_freq
  )
  
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Count)) +
    ggplot2::geom_col(ggplot2::aes(y = Observed, fill = "Observed"), 
                      alpha = 0.6, width = 0.7) +
    ggplot2::geom_line(ggplot2::aes(y = Fitted, color = "Fitted"), 
                       linewidth = 1.2) +
    ggplot2::geom_point(ggplot2::aes(y = Fitted, color = "Fitted"), 
                        size = 3) +
    ggplot2::scale_fill_manual(values = c("Observed" = "steelblue"), name = NULL) +
    ggplot2::scale_color_manual(values = c("Fitted" = "red"), name = NULL) +
    ggplot2::labs(
      title = paste(x$model, "Model: Observed vs Fitted"),
      x = "Count", y = "Frequency"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "top",
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14),
      panel.grid.minor = ggplot2::element_blank()
    )
  
  print(p)
  
  invisible(list(
    counts = counts, 
    observed = obs_freq, 
    fitted = fitted_freq,
    plot = p
  ))
}