#include <Rcpp.h>
using namespace Rcpp;

double logpost_theta_cpp(double theta)
{
  if (theta <= 0.0 || theta >= 1.0)
  {
    return R_NegInf;
  }

  double n1 = 125.0;
  double n2 = 18.0;
  double n3 = 20.0;
  double n4 = 34.0;

  double p1 = 0.5 + theta / 4.0;
  double p2 = (1.0 - theta) / 4.0;
  double p3 = p2;
  double p4 = theta / 4.0;

  return n1 * std::log(p1) +
         n2 * std::log(p2) +
         n3 * std::log(p3) +
         n4 * std::log(p4);
}

//' @title Random-walk Metropolis sampler for theta
//' @description Run a random-walk Metropolis algorithm targeting the posterior of \eqn{\theta \in (0,1)}. The posterior log-density is implemented in C++ for speed.
//' @param n Integer. Number of MCMC iterations.
//' @param theta0 Numeric. Initial value of theta.
//' @param sigma Numeric. Proposal standard deviation of the Gaussian random walk.
//' @return A numeric vector of length \code{n} containing the Markov chain draws.
//' @examples
//' \dontrun{
//'   set.seed(1)
//'   th <- rw_theta_cpp(n = 1000, theta0 = 0.3, sigma = 0.1)
//'   plot(th, type = "l")
//' }
//' @export
// [[Rcpp::export]]
NumericVector rw_theta_cpp(int n, double theta0, double sigma)
{
  NumericVector out(n);
  out[0] = theta0;

  double cur = theta0;
  double lp_cur = logpost_theta_cpp(cur);

  for (int i = 1; i < n; ++i)
  {
    double prop = R::rnorm(cur, sigma);
    double lp_prop = logpost_theta_cpp(prop);

    double log_alpha = lp_prop - lp_cur;
    if (std::log(R::runif(0.0, 1.0)) < log_alpha)
    {
      cur = prop;
      lp_cur = lp_prop;
    }
    out[i] = cur;
  }
  return out;
}