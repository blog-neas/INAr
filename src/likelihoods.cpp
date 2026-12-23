#include <Rcpp.h>
using namespace Rcpp;

// Poisson INAR(1) log-likelihood computation for ML estimation
// [[Rcpp::export]]
double inar1_poi_loglik_cpp(const IntegerVector& x, double alpha, double lambda) {
    int n = x.size();
    if (n < 2) return NA_REAL;
    double ll = 0.0;

    for (int t = 1; t < n; t++) {
        int xt = x[t];
        int xprev = x[t - 1];
        if (xt < 0 || xprev < 0) return NA_REAL;

        int kmax = std::min(xt, xprev);
        std::vector<double> log_p(kmax + 1);

        for (int k = 0; k <= kmax; k++) {
            // dbinom handles zero successes at alpha = 0 without 0 * log(0).
            log_p[k] = R::dbinom(k, xprev, alpha, true) +
                       R::dpois(xt - k, lambda, true);
        }

        // log-sum-exp trick per stabilità numerica
        double m = -INFINITY;
        for (int k = 0; k <= kmax; k++) if (log_p[k] > m) m = log_p[k];
        if (!R_FINITE(m)) return R_NegInf;
        double sum_exp = 0.0;
        for (int k = 0; k <= kmax; k++) sum_exp += exp(log_p[k] - m);
        double log_p_xt = m + log(sum_exp);

        if (!R_finite(log_p_xt)) return -INFINITY;
        ll += log_p_xt;
    }
    return ll;
}

// Poisson INAR(1) log-likelihood computation for SP estimation
// [[Rcpp::export]]
double saddle_nll_cpp(const IntegerVector& x, double alpha, double lambda){
    int n = x.size();
    if (n < 2) return NA_REAL;
    double ll = 0.0;
    // The R objective negates this log likelihood and penalizes non-finite values.
    if (!(alpha >= 0 && alpha < 1 && lambda > 0) || !R_FINITE(lambda))
        return R_NegInf;

    for (int t = 1; t < n; t++) {
        int xt = x[t];
        int xprev = x[t - 1];
        if (xt < 0 || xprev < 0) return NA_REAL;

        if (xt == 0) {
            // exact formula: f_eps(0) * (1 - alpha)^{x_{t-1}}
            double logp = -lambda + xprev * std::log1p(-alpha);
            ll += logp;
            continue;
        }

        double a = lambda * alpha;
        double b = (xprev - xt) * alpha + lambda * (1.0 - alpha);
        double c = - (double)xt * (1.0 - alpha);
        double D = b * b - 4.0 * a * c;
        if (D < 0.0 || !R_FINITE(D)) return R_NegInf;

        // Rationalize the positive root when sqrt(D) is close to b.
        const double sqrtD = std::sqrt(D);
        const double z = b >= 0 ? -2.0 * c / (b + sqrtD)
                                : (sqrtD - b) / (2.0 * a);
        if (!R_FINITE(z) || z <= 0.0) return R_NegInf;

        double u = log(z);
        double Ae = alpha * z + (1.0 - alpha);
        double K = xprev * log(Ae) + lambda * (z - 1.0);
        double K2 = xprev * (alpha * (1.0 - alpha) * z) / (Ae * Ae) + lambda * z;
        if (K2 <= 0.0 || !R_finite(K2)) return R_NegInf;

        double logf_t = -0.5 * log(2.0 * M_PI * K2) + K - u * xt;
        if (!R_finite(logf_t)) return R_NegInf;

        ll += logf_t;
    }
    return ll;
}

