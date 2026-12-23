// [[Rcpp::plugins(cpp14)]]

#include <Rcpp.h>
#include "GeneralizedPoisson.h"
#include <algorithm>
#include <cmath>
#include <future>
#include <limits>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

// Linked from INARboot.cpp, Xmoments.cpp and randvars.cpp. Main thread only.
Rcpp::NumericVector gen_boot(Rcpp::NumericVector x);
bool all_equal(Rcpp::NumericVector x);
Rcpp::NumericVector getPAR_cpp(double, double, double, std::string, double);
Rcpp::NumericVector rkatz(double, double, double, double);

namespace {

using Rcpp::NumericVector;
using std::size_t;

// Match the two-pass mean and the sample variance in Rcpp sugar. The order
// matters near the NB dispersion boundary and when deciding whether to retry.
double sample_mean(const double* x, size_t n) {
    const long double mean = std::accumulate(x, x + n, 0.0L) / n;
    long double correction = 0;
    for (size_t i = 0; i < n; ++i)
        correction += x[i] - mean;
    return static_cast<double>(mean + correction / n);
}

double sample_variance(const double* x, size_t n, double mean) {
    if (n < 2) return std::numeric_limits<double>::quiet_NaN();
    double sum = 0;
    for (size_t i = 0; i < n; ++i) {
        const double d = x[i] - mean;
        sum += d * d;
    }
    return sum / static_cast<double>(n - 1);
}

// SMC_Cpp allocates R objects and evaluates a normal tail. Workers only need
// its first component. Keep the four score formulas and lag ordering in sync.
double smc_score(const double* x, size_t n, unsigned int method,
                 std::vector<double>& g, double missing) {
    const double mu = sample_mean(x, n);
    const double var = sample_variance(x, n, mu);
    if (!(mu > 0) || !(var > 0)) return missing;

    double numerator = 0;
    if (method == 1) {
        for (size_t i = 1; i < n; ++i)
            numerator += (x[i] - mu) * (x[i - 1] - mu);
        return (numerator / mu) / std::sqrt(static_cast<double>(n));
    }

    const double sd = std::sqrt(var);
    if (method == 2) {
        if (var <= mu) return missing;
        const double r = mu * mu / (var - mu);
        const double p = (var - mu) / var;
        for (size_t i = 1; i < n; ++i)
            g[i - 1] = x[i] > 0 ? x[i] / ((r + x[i] - 1) * p) - 1 : -1;
    } else if (method == 3) {
        double lambda = std::sqrt(std::pow(mu, 3)) / sd;
        double kappa = 1 - std::sqrt(mu) / sd;
        const double xmax = *std::max_element(x, x + n);
        if (lambda + kappa * xmax <= 0) {
            kappa = -mu / (xmax + 1 - mu);
            lambda = mu * (1 - kappa);
        }
        const double multiplier = std::exp(kappa);
        for (size_t i = 1; i < n; ++i) {
            const double y = x[i];
            if (y == 0) {
                g[i - 1] = -1;
            } else {
                const double a = (y - 2) * std::log(lambda + kappa * (y - 1));
                const double b = (y - 1) * std::log(lambda + kappa * y);
                g[i - 1] = std::exp(a - b) * multiplier * y - 1;
            }
        }
    } else {
        double a = mu * mu / var;
        double b = 1 - mu / var;
        const double xmax = *std::max_element(x + 1, x + n);
        if (a + b * (xmax - 1) <= 0) {
            b = -mu / (xmax - mu);
            a = mu * (1 - b);
        }
        for (size_t i = 1; i < n; ++i)
            g[i - 1] = x[i] > 0 ? x[i] / (a - b + b * x[i]) - 1 : -1;
    }

    const double mean_g = sample_mean(g.data(), g.size());
    const double sd_g = std::sqrt(sample_variance(g.data(), g.size(), mean_g));
    // The negative binomial score in SMC_Cpp is not centered.
    const double center = method == 2 ? 0.0 : mean_g;
    for (size_t i = 0; i < g.size(); ++i)
        numerator += (g[i] - center) * (x[i] - mu);
    // Keep the original non-finite result on the last unsuccessful attempt.
    if (sd_g == 0)
        return numerator == 0 ? std::numeric_limits<double>::quiet_NaN()
                              : std::copysign(std::numeric_limits<double>::infinity(), numerator);
    return (numerator / (sd * sd_g)) / std::sqrt(static_cast<double>(n));
}

// Prepare parameters once, and use the same R RNG and generators as the
// serial code. For non-Poisson GP draws the workers invert the uniforms.
struct Sampler {
    NumericVector x;
    int n;
    unsigned int method;
    bool semipar;
    double a = 0, b = 0;
    inar::GeneralizedPoisson gp;
    static constexpr double tol = 1e-10; // getPAR_cpp and rkatz defaults

    Sampler(NumericVector data, unsigned int score, bool empirical, bool project_gp)
        : x(data), n(static_cast<int>(data.size())), method(score), semipar(empirical) {
        if (semipar) return;
        const double mu = Rcpp::mean(Rcpp::noNA(x));
        const double var = Rcpp::var(Rcpp::noNA(x));
        if (!std::isfinite(mu) || !std::isfinite(var) || mu <= 0 || var <= 0)
            Rcpp::stop("Positive finite mean and variance are required.");
        if (method == 3) {
            gp.fit(mu, var, project_gp);
            return;
        }
        const std::string family = method == 1 ? "poi" : method == 2 ? "negbin" : "katz";
        const NumericVector par = getPAR_cpp(mu, var, NA_REAL, family, tol);
        if (method == 1) {
            a = par["lambda"];
        } else if (method == 2) {
            a = par["gamma"];
            b = par["pi"];
        } else {
            a = par["a"];
            b = par["b"];
            if (b < 0) {
                const double size = std::max(std::round(-a / b), double(Rcpp::max(x)));
                const double p = mu / size;
                b = -p / (1 - p);
                a = -size * b;
            }
        }
    }

    NumericVector draw() {
        if (semipar) {
            // Constant resamples do not count towards the ten score attempts.
            NumericVector xb = gen_boot(x);
            while (all_equal(xb)) xb = gen_boot(x);
            return xb;
        }
        if (method == 1) return Rcpp::rpois(n, a);
        if (method == 2) return Rcpp::rnbinom(n, a, b);
        if (method == 4) return rkatz(n, a, b, tol);
        if (gp.kappa == 0) return Rcpp::rpois(n, gp.lambda);
        return gp.uniforms(n);
    }
};

NumericVector bootstrap(NumericVector x, int B, unsigned int method,
                        int n_threads, bool semipar, bool project_gp = false) {
    if (B < 0 || n_threads < 1)
        Rcpp::stop("B must be non-negative and n_threads must be positive.");
    if (method < 1 || method > 4)
        Rcpp::stop("Choose 1 (Poisson), 2 (negative binomial), 3 (generalized Poisson), or 4 (Katz).");
    if (B == 0) return NumericVector(0);
    if (x.size() < 2 || x.size() > std::numeric_limits<int>::max())
        Rcpp::stop("Invalid sample length.");
    for (double y : x)
        if (!std::isfinite(y) || y < 0 || std::floor(y) != y)
            Rcpp::stop("x must contain finite non-negative counts.");
    if (all_equal(x)) Rcpp::stop("A non-constant sample is required.");

    Sampler sampler(x, method, semipar, project_gp);
    const size_t n = x.size();
    const unsigned int workers = std::min<unsigned int>(
        std::min(B, n_threads), std::max(1u, std::thread::hardware_concurrency()));
    // Square-root blocking balances thread launches and live samples per
    // worker. The serial path only needs one candidate in memory.
    const size_t block = workers == 1 ? 1 :
        static_cast<size_t>(std::ceil(std::sqrt(static_cast<double>(B) / workers)));
    const size_t capacity = std::min<size_t>(B, workers * block);
    std::vector<NumericVector> buffers(capacity);
    std::vector<const double*> samples(capacity);
    std::vector<double> scores(capacity);
    const double missing = NA_REAL;
    const bool invert = sampler.gp.kappa != 0;
    const auto& gp = sampler.gp;
    NumericVector out(B);
    std::vector<std::vector<double>> weights(workers), draws(workers);
    std::vector<std::future<void>> pending;
    pending.reserve(workers - 1);

    // Only read materialized double arrays. No R objects, RNG, interrupts or
    // allocation through R in the worker. Each task owns its scratch space.
    auto score_range = [&](size_t t, size_t first, size_t last) {
        auto& g = weights[t];
        auto& counts = draws[t];
        if (method != 1) g.resize(n - 1);
        if (invert) counts.resize(n);
        for (size_t i = first; i < last; ++i) {
            const double* data = samples[i];
            if (invert) {
                for (size_t j = 0; j < n; ++j)
                    counts[j] = gp.quantile(data[j]);
                data = counts.data();
            }
            scores[i] = smc_score(data, n, method, g, missing);
        }
    };

    int completed = 0, attempts = 0, invalid = 0;
    while (completed < B) {
        Rcpp::checkUserInterrupt();
        // A draw can complete at most one replicate. This bound avoids drawing
        // past the last accepted score, even if a retry spans two batches.
        const size_t count = std::min<size_t>(capacity, B - completed);
        for (size_t i = 0; i < count; ++i) {
            buffers[i] = sampler.draw();
            samples[i] = buffers[i].begin();
        }

        const size_t tasks = std::min<size_t>(workers, count);
        pending.clear();
        for (size_t t = 1; t < tasks; ++t)
            pending.emplace_back(std::async(std::launch::async, score_range, t,
                                            count * t / tasks, count * (t + 1) / tasks));
        score_range(0, 0, count / tasks);
        for (auto& task : pending) task.get();

        // Consume candidates in RNG order, independently of scheduling.
        for (size_t i = 0; i < count; ++i) {
            ++attempts;
            if (!std::isfinite(scores[i])) {
                if (attempts < 10) continue;
                ++invalid;
            }
            out[completed++] = scores[i];
            attempts = 0;
        }
    }
    if (invalid > 0)
        Rcpp::warning("%d of %d bootstrap statistics are undefined.", invalid, B);
    return out;
}

} // namespace

// [[Rcpp::export]]
Rcpp::NumericVector SMC_semiparBOOT_parallel_Cpp(Rcpp::NumericVector x, int B,
                                                unsigned int method, int n_threads = 1) {
    return bootstrap(x, B, method, n_threads, true);
}

// [[Rcpp::export]]
Rcpp::NumericVector SMC_parBOOT_parallel_Cpp(Rcpp::NumericVector x, int B,
                                            unsigned int method, int n_threads = 1,
                                            bool project_gp = false) {
    return bootstrap(x, B, method, n_threads, false, project_gp);
}
