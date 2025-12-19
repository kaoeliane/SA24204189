#include <Rcpp.h>
using namespace Rcpp;

//' @title Generate Zero-Inflated Count Data
//' @description
//' Generates cross-sectional count data from Zero-Inflated Poisson (ZIP) or 
//' Zero-Inflated Negative Binomial (ZINB) distributions. This function is 
//' implemented in C++ for computational efficiency and is useful for simulation 
//' studies, testing model performance, and educational purposes.
//' 
//' @details
//' The function generates data from two-component mixture models:
//' 
//' **ZIP Model:**
//' 
//' Each observation \eqn{Y_i} is generated as:
//' \enumerate{
//'   \item Draw \eqn{Z_i \sim \text{Bernoulli}(\pi)} to determine if observation is a structural zero
//'   \item If \eqn{Z_i = 1}: Set \eqn{Y_i = 0} (structural zero)
//'   \item If \eqn{Z_i = 0}: Draw \eqn{Y_i \sim \text{Poisson}(\lambda)}
//' }
//' **ZINB Model:**
//' 
//' Similar to ZIP, but non-structural zeros follow a Negative Binomial distribution:
//' \enumerate{
//'   \item Draw \eqn{Z_i \sim \text{Bernoulli}(\pi)}
//'   \item If \eqn{Z_i = 1}: Set \eqn{Y_i = 0}
//'   \item If \eqn{Z_i = 0}: Draw \eqn{Y_i \sim \text{NB}(\mu, \theta)}
//' }
//' 
//' where the Negative Binomial has mean \eqn{\mu} and dispersion \eqn{\theta}.
//' Note: R's \code{rnbinom} parameterization uses \code{size} = \eqn{\theta} and 
//' \code{prob} = \eqn{\theta/(\theta + \mu)}.
//' 
//' **Output Structure:**
//' 
//' The returned DataFrame includes:
//' \itemize{
//'   \item \code{ID}: Sequential identifier (1 to n)
//'   \item \code{n_count}: The generated count values
//'   \item \code{true_zero_source}: Indicator of zero type (1 = structural, 0 = not)
//' }
//' 
//' Additionally, two attributes are attached:
//' \itemize{
//'   \item \code{scenario}: Character string ("ZIP" or "ZINB")
//'   \item \code{true_params}: List containing the true parameter values used for generation
//' }
//' 
//' @param n Integer sample size. Must be positive
//' @param scenario Character string specifying the model type. Must be either 
//'   \code{"ZIP"} or \code{"ZINB"}
//' @param pi_true Numeric structural zero probability. Must be in \[0, 1\]. 
//'   Represents the proportion of observations that are always zero
//' @param lambda_true Numeric mean parameter. For ZIP, this is the Poisson mean. 
//'   For ZINB, this is the negative binomial mean \eqn{\mu}. Must be positive
//' @param dispersion Numeric dispersion parameter for ZINB model. Larger values 
//'   indicate less overdispersion. Only used when \code{scenario = "ZINB"}. 
//'   Must be positive. Default is 2.0
//' @param seed Integer random seed for reproducibility. If \code{seed > 0}, the 
//'   seed is set before generation. If \code{seed = -1} (default), no seed is set
//'
//' @return A DataFrame with the following columns:
//' \describe{
//'   \item{\code{ID}}{Integer vector: sequential observation identifiers (1 to n)}
//'   \item{\code{n_count}}{Integer vector: the generated count values}
//'   \item{\code{true_zero_source}}{Integer vector: true zero type indicator
//'     \itemize{
//'       \item 1 = structural zero (from the inflation component)
//'       \item 0 = from the count component (may still be zero due to sampling)
//'     }
//'   }
//' }
//' 
//' The DataFrame has two attributes accessible via \code{attr()}:
//' \describe{
//'   \item{\code{scenario}}{Character: "ZIP" or "ZINB"}
//'   \item{\code{true_params}}{List: contains \code{pi}, \code{lambda}, and 
//'     \code{dispersion} (NULL for ZIP)}
//' }
//'
//' @section Implementation Notes:
//' \itemize{
//'   \item Uses R's built-in random number generators (\code{runif}, \code{rpois}, 
//'         \code{rnbinom}) for consistency with R
//'   \item Compiled with Rcpp for speed - typically 10-100x faster than pure R for 
//'         large n
//'   \item The \code{true_zero_source} indicator allows researchers to evaluate 
//'         how well models identify structural zeros
//' }
//'
//' @section Parameter Validation:
//' The function performs comprehensive input validation:
//' \itemize{
//'   \item \code{n > 0}
//'   \item \code{0 ≤ pi_true ≤ 1}
//'   \item \code{lambda_true > 0}
//'   \item \code{dispersion > 0}
//'   \item \code{scenario} must be "ZIP" or "ZINB"
//' }
//' 
//' @references
//' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to 
//'   defects in manufacturing. \emph{Technometrics}, 34(1), 1-14.
//'
//' @seealso 
//' \code{\link{EM_zip}} for fitting ZIP models to generated data
//' \code{\link{EM_zinb}} for fitting ZINB models
//'
//' @examples
//' \dontrun{
//' # Example 1: Generate ZIP data
//' dat_zip <- sim_cross_count_cpp(
//'   n = 500,
//'   scenario = "ZIP",
//'   pi_true = 0.30,
//'   lambda_true = 2.5,
//'   seed = 123
//' )
//' head(dat_zip)
//' # Access true parameters
//' attr(dat_zip, "true_params")
//' 
//' # Check zero types
//' table(dat_zip$true_zero_source)
//' 
//' # Example 2: Generate ZINB data with overdispersion
//' dat_zinb <- sim_cross_count_cpp(
//'   n = 1000,
//'   scenario = "ZINB",
//'   pi_true = 0.25,
//'   lambda_true = 3.0,
//'   dispersion = 1.5,  # Lower = more overdispersion
//'   seed = 456
//' )
//' 
//' # Compare variance to mean (should be > 1)
//' var(dat_zinb$n_count) / mean(dat_zinb$n_count)
//' 
//' # Example 3: Use in simulation study
//' # Generate data and fit model
//' true_pi <- 0.35
//' true_lambda <- 2.0
//' 
//' dat <- sim_cross_count_cpp(n = 500, scenario = "ZIP",
//'                            pi_true = true_pi, 
//'                            lambda_true = true_lambda,
//'                            seed = 789)
//' 
//' fit <- EM_zip(dat, y_col = "n_count")
//' 
//' # Check parameter recovery
//' cat("True pi:", true_pi, "Estimated:", fit$estimates$pi, "\n")
//' cat("True lambda:", true_lambda, "Estimated:", fit$estimates$lambda, "\n")
//' 
//' # Example 4: Study effect of sample size
//' sample_sizes <- c(100, 500, 1000, 5000)
//' results <- lapply(sample_sizes, function(n) {
//'   dat <- sim_cross_count_cpp(n = n, scenario = "ZIP",
//'                              pi_true = 0.3, lambda_true = 2.0)
//'   fit <- EM_zip(dat, y_col = "n_count")
//'   c(n = n, 
//'     pi_est = fit$estimates$pi,
//'     pi_se = fit$estimates$se_pi)
//' })
//' do.call(rbind, results)
//' }
//'
//' @export
// [[Rcpp::export]]
DataFrame sim_cross_count_cpp(
     int n = 600,
     String scenario = "ZIP",
     double pi_true = 0.35,
     double lambda_true = 1.50,
     double dispersion = 2.0,
     int seed = -1
 ) {
   
   // Parameter validation
   if (n <= 0) stop("n must be positive");
   if (pi_true < 0.0 || pi_true > 1.0) stop("pi_true must be in [0, 1]");
   if (lambda_true <= 0.0) stop("lambda_true must be positive");
   if (dispersion <= 0.0) stop("dispersion must be positive");
   if (scenario != "ZIP" && scenario != "ZINB") {
     stop("scenario must be ZIP or ZINB");
   }
   
   // Set random seed if provided
   if (seed > 0) {
     Environment base_env("package:base");
     Function set_seed_r = base_env["set.seed"];
     set_seed_r(seed);
   }
   
   // Initialize vectors
   IntegerVector ID = seq_len(n);
   IntegerVector n_count(n);
   IntegerVector true_zero_source(n);
   
   // Generate data based on scenario
   if (scenario == "ZIP") {
     // Zero-Inflated Poisson
     for (int i = 0; i < n; i++) {
       // Generate structural zero indicator
       double u = R::runif(0.0, 1.0);
       int Z = (u < pi_true) ? 1 : 0;
       true_zero_source[i] = Z;
       
       // Generate count
       if (Z == 1) {
         n_count[i] = 0;
       } else {
         n_count[i] = R::rpois(lambda_true);
       }
     }
   } else {
     // Zero-Inflated Negative Binomial
     for (int i = 0; i < n; i++) {
       // Generate structural zero indicator
       double u = R::runif(0.0, 1.0);
       int Z = (u < pi_true) ? 1 : 0;
       true_zero_source[i] = Z;
       
       // Generate count
       if (Z == 1) {
         n_count[i] = 0;
       } else {
         // R uses parameterization: rnbinom(size, prob)
         // where prob = size / (size + mu)
         double prob = dispersion / (dispersion + lambda_true);
         n_count[i] = R::rnbinom(dispersion, prob);
       }
     }
   }
   
   // Create data frame
   DataFrame dat = DataFrame::create(
     Named("ID") = ID,
     Named("n_count") = n_count,
     Named("true_zero_source") = true_zero_source
   );
   
   // Store true parameters as attributes
   List true_params;
   if (scenario == "ZINB") {
     true_params = List::create(
       Named("pi") = pi_true,
       Named("lambda") = lambda_true,
       Named("dispersion") = dispersion
     );
   } else {
     true_params = List::create(
       Named("pi") = pi_true,
       Named("lambda") = lambda_true,
       Named("dispersion") = R_NilValue
     );
   }
   
   // Add attributes to data frame
   dat.attr("scenario") = scenario;
   dat.attr("true_params") = true_params;
   
   return dat;
 }