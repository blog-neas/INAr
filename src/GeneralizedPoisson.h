#ifndef INAR_GENERALIZED_POISSON_H
#define INAR_GENERALIZED_POISSON_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace inar {

// The GP parameters are fixed for the whole call. Extend the original log-CDF
// only as far as the uniforms actually require. All lgamma calls stay on the
// main thread (some math libraries use a shared signgam).
struct GeneralizedPoisson {
    double lambda = 0;
    double kappa = 0;
    double upper = std::numeric_limits<double>::infinity();
    double max_u = 0;
    std::vector<double> log_cdf;

    void fit(double mean, double variance, bool project) {
        max_u = 0;
        upper = std::numeric_limits<double>::infinity();
        const double ratio = std::sqrt(mean / variance);
        lambda = mean * ratio;
        kappa = 1 - ratio;
        // Preserve the moment-based mean and require lambda + 4*kappa > 0.
        const double low = mean < 2 ? -mean / (4 - mean) : -1;
        if (project && kappa <= low) {
            kappa = low + std::min(1e-3, -0.5 * low);
            lambda = mean * (1 - kappa);
        }
        if (!std::isfinite(lambda) || lambda <= 0 || !(kappa > -1 && kappa < 1))
            Rcpp::stop("Generalized Poisson requires finite lambda > 0 and -1 < kappa < 1.");
        if (kappa < 0) {
            upper = std::ceil(-lambda / kappa) - 1;
            if (!std::isfinite(upper) || upper < 4)
                Rcpp::stop("Underdispersed generalized Poisson requires a finite support upper bound of at least 4.");
        }
        log_cdf.assign(1, -lambda);
    }

    void extend(double u) {
        const double target = std::log(u);
        const double log_lambda = std::log(lambda);
        while (log_cdf.back() < target) {
            if (log_cdf.size() % 4096 == 0) Rcpp::checkUserInterrupt();
            const double j = static_cast<double>(log_cdf.size());
            if (j > upper)
                Rcpp::stop("Finite GP support exhausted: an explicit normalization policy is required.");
            const double z = lambda + kappa * j;
            if (!std::isfinite(z) || z <= 0)
                Rcpp::stop("Generalized Poisson inversion left its valid support.");
            const double log_factorial = std::lgamma(j + 1.0);
            // Avoid an unbounded table when cancellation in the log PMF
            // would already cost more than half of double precision.
            if (log_factorial > 1 / std::sqrt(std::numeric_limits<double>::epsilon()))
                Rcpp::stop("Count too large for reliable GP log-CDF inversion.");
            const double log_mass = log_lambda + (j - 1.0) * std::log(z) - z - log_factorial;
            const double prev = log_cdf.back();
            const double next = std::max(prev, log_mass) +
                std::log1p(std::exp(-std::abs(prev - log_mass)));
            if (!std::isfinite(log_mass) || !std::isfinite(next) || next <= prev)
                Rcpp::stop("Generalized Poisson cumulative probability stalled numerically.");
            log_cdf.push_back(next);
        }
    }

    // Read-only after uniforms() has covered the current batch.
    double quantile(double u) const {
        const auto it = std::lower_bound(log_cdf.begin(), log_cdf.end(), std::log(u));
        return static_cast<double>(it - log_cdf.begin());
    }

    Rcpp::NumericVector uniforms(int n) {
        Rcpp::NumericVector u = Rcpp::no_init(n);
        for (double& value : u) {
            value = R::runif(0, 1);
            // Stop at the same draw as the serial code on support exhaustion.
            if (value > max_u) {
                extend(value);
                max_u = value;
            }
        }
        return u;
    }
};

} // namespace inar

#endif
