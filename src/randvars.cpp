// [[Rcpp::plugins(cpp14)]]
#include <Rcpp.h>
#include <cmath>
#include <limits>

// Native equivalents of R/katz.R. Parameters a and b are scalar; x, q and p
// are vectors. Small |b| is treated as Poisson using the same tolerance as
// the R implementation. For b < 0, -a/b must be a positive integer within
// tolerance: no automatic projection of moment estimates is performed.
// Random draws are returned as a NumericVector for use by other C++ code.

namespace {

enum class KatzType { degenerate, poisson, negative_binomial, binomial };

struct KatzParameters {
    KatzType type;
    double N;
};

KatzParameters check_parameters(double a, double b, double tol) {
    if (!R_FINITE(a) || !R_FINITE(b))
        Rcpp::stop("Katz parameters must be finite.");
    if (!R_FINITE(tol) || tol < 0)
        Rcpp::stop("tol must be finite and non-negative.");
    if (a < 0)
        Rcpp::stop("Katz parameter 'a' must be non-negative.");
    if (b >= 1)
        Rcpp::stop("Katz parameter 'b' must be smaller than 1.");

    if (a == 0) {
        if (b != 0)
            Rcpp::stop("Degenerate Katz distribution with a = 0 is only allowed with b = 0.");
        return {KatzType::degenerate, 0};
    }
    if (std::abs(b) <= tol)
        return {KatzType::poisson, R_PosInf};
    if (b > 0)
        return {KatzType::negative_binomial, R_PosInf};

    const double N_raw = -a / b;
    const double N = R::fround(N_raw, 0);
    if (!R_FINITE(N_raw) || N < 1 || std::abs(N_raw - N) > tol)
        Rcpp::stop("For b < 0, the Katz distribution has finite support and requires m = -a / b to be a positive integer.");
    return {KatzType::binomial, N};
}

// Keep the NA payload distinct from NaN by returning missing inputs intact.
bool missing(double x) {
    return std::isnan(x);
}

void check_interrupt(R_xlen_t i) {
    if (i % 8192 == 0) Rcpp::checkUserInterrupt();
}

void copy_distribution_attributes(const Rcpp::NumericVector& input,
                                  Rcpp::NumericVector& output,
                                  bool copy_most) {
    if (copy_most) {
        SHALLOW_DUPLICATE_ATTRIB(output, input);
        return;
    }
    output.attr("names") = input.attr("names");
    output.attr("dim") = input.attr("dim");
    output.attr("dimnames") = input.attr("dimnames");
}

} // namespace

// [[Rcpp::export]]
Rcpp::List check_katz_par_cpp(double a, double b, double tol = 1e-10) {
    const KatzParameters info = check_parameters(a, b, tol);
    switch (info.type) {
    case KatzType::degenerate:
        return Rcpp::List::create(
            Rcpp::Named("type") = "degenerate",
            Rcpp::Named("support") = Rcpp::IntegerVector::create(0),
            Rcpp::Named("N") = 0
        );
    case KatzType::poisson:
        return Rcpp::List::create(
            Rcpp::Named("type") = "poisson",
            Rcpp::Named("support") = R_NilValue,
            Rcpp::Named("N") = R_PosInf
        );
    case KatzType::negative_binomial:
        return Rcpp::List::create(
            Rcpp::Named("type") = "negative-binomial",
            Rcpp::Named("support") = R_NilValue,
            Rcpp::Named("N") = R_PosInf
        );
    case KatzType::binomial: {
        if (info.N >= static_cast<double>(R_XLEN_T_MAX))
            Rcpp::stop("Katz support is too large to materialize.");
        const R_xlen_t count = static_cast<R_xlen_t>(info.N) + 1;
        Rcpp::RObject support = R_NilValue;
        // Match R 0:N: integer support whenever its elements fit in int.
        if (info.N <= std::numeric_limits<int>::max()) {
            Rcpp::IntegerVector values(count);
            for (R_xlen_t i = 0; i < count; ++i) {
                check_interrupt(i);
                values[i] = static_cast<int>(i);
            }
            support = values;
        } else {
            Rcpp::NumericVector values(count);
            for (R_xlen_t i = 0; i < count; ++i) {
                check_interrupt(i);
                values[i] = static_cast<double>(i);
            }
            support = values;
        }
        return Rcpp::List::create(
            Rcpp::Named("type") = "binomial",
            Rcpp::Named("support") = support,
            Rcpp::Named("N") = info.N
        );
    }
    }
    Rcpp::stop("Unknown Katz distribution.");
    return Rcpp::List();
}

// [[Rcpp::export]]
Rcpp::NumericVector dkatz_cpp(const Rcpp::NumericVector& x,
                             double a, double b, bool log = false,
                             double tol = 1e-10) {
    const KatzParameters info = check_parameters(a, b, tol);
    Rcpp::NumericVector out(x.size());
    for (R_xlen_t i = 0; i < x.size(); ++i) {
        check_interrupt(i);
        const double y = x[i];
        if (missing(y)) {
            out[i] = y;
            continue;
        }
        double log_mass = R_NegInf;
        if (R_FINITE(y) && y >= 0 && y == std::floor(y)) {
            switch (info.type) {
            case KatzType::degenerate:
                log_mass = y == 0 ? 0 : R_NegInf;
                break;
            case KatzType::poisson:
                log_mass = R::dpois(y, a, true);
                break;
            case KatzType::negative_binomial:
                log_mass = R::dnbinom(y, a / b, 1 - b, true);
                break;
            case KatzType::binomial:
                log_mass = R::dbinom(y, info.N, b / (b - 1), true);
                break;
            }
        }
        // Match dkatz(): compute log masses first, then exponentiate.
        out[i] = log ? log_mass : std::exp(log_mass);
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector pkatz_cpp(const Rcpp::NumericVector& q,
                             double a, double b, bool lower_tail = true,
                             bool log_p = false, double tol = 1e-10) {
    const KatzParameters info = check_parameters(a, b, tol);
    Rcpp::NumericVector out(q.size());
    // Native p* functions preserve attributes; the degenerate R branch
    // uses ifelse(), which preserves only names/dimensions/dimnames.
    copy_distribution_attributes(q, out, info.type != KatzType::degenerate);
    for (R_xlen_t i = 0; i < q.size(); ++i) {
        check_interrupt(i);
        if (missing(q[i])) {
            out[i] = q[i];
            continue;
        }
        const double y = std::floor(q[i]);
        switch (info.type) {
        case KatzType::degenerate: {
            double probability = y < 0 ? 0 : 1;
            if (!lower_tail) probability = 1 - probability;
            out[i] = log_p ? std::log(probability) : probability;
            break;
        }
        case KatzType::poisson:
            out[i] = R::ppois(y, a, lower_tail, log_p);
            break;
        case KatzType::negative_binomial:
            out[i] = R::pnbinom(y, a / b, 1 - b, lower_tail, log_p);
            break;
        case KatzType::binomial:
            out[i] = R::pbinom(y, info.N, b / (b - 1), lower_tail, log_p);
            break;
        }
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector qkatz_cpp(const Rcpp::NumericVector& p,
                             double a, double b, bool lower_tail = true,
                             bool log_p = false, double tol = 1e-10) {
    const KatzParameters info = check_parameters(a, b, tol);
    // Validate the whole vector before evaluating the quantiles, as in R.
    for (R_xlen_t i = 0; i < p.size(); ++i) {
        check_interrupt(i);
        if (missing(p[i])) continue;
        if (log_p && p[i] > 0)
            Rcpp::stop("With log.p = TRUE, p must be <= 0.");
        if (!log_p && (p[i] < 0 || p[i] > 1))
            Rcpp::stop("p must be in [0, 1].");
    }
    Rcpp::NumericVector out(p.size());
    if (info.type != KatzType::degenerate)
        copy_distribution_attributes(p, out, true);
    for (R_xlen_t i = 0; i < p.size(); ++i) {
        check_interrupt(i);
        if (missing(p[i])) {
            out[i] = p[i];
            continue;
        }
        switch (info.type) {
        case KatzType::degenerate:
            out[i] = 0;
            break;
        case KatzType::poisson:
            out[i] = R::qpois(p[i], a, lower_tail, log_p);
            break;
        case KatzType::negative_binomial:
            out[i] = R::qnbinom(p[i], a / b, 1 - b, lower_tail, log_p);
            break;
        case KatzType::binomial:
            out[i] = R::qbinom(p[i], info.N, b / (b - 1), lower_tail, log_p);
            break;
        }
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector rkatz_cpp(double n, double a, double b,
                             double tol = 1e-10) {
    // Accept a double at the interface to reject fractional n instead of
    // silently truncating it during conversion to a C++ integer.
    if (!R_FINITE(n) || n < 0 || n != std::floor(n) ||
        n > static_cast<double>(R_XLEN_T_MAX))
        Rcpp::stop("n must be a non-negative integer within the supported vector length.");
    const KatzParameters info = check_parameters(a, b, tol);
    const R_xlen_t count = static_cast<R_xlen_t>(n);
    Rcpp::NumericVector out(count);
    for (R_xlen_t i = 0; i < count; ++i) {
        check_interrupt(i);
        switch (info.type) {
        case KatzType::degenerate:
            out[i] = 0;
            break;
        case KatzType::poisson:
            out[i] = R::rpois(a);
            break;
        case KatzType::negative_binomial:
            out[i] = R::rnbinom(a / b, 1 - b);
            break;
        case KatzType::binomial:
            out[i] = R::rbinom(info.N, b / (b - 1));
            break;
        }
    }
    return out;
}

// Native entry point for other translation units, e.g. INARboot.cpp.
// Only its declaration is needed there; normal package compilation links
// this definition. Rcpp::compileAttributes generates the R interfaces above,
// not a custom header. Call from an exported Rcpp function with RNGScope.
Rcpp::NumericVector rkatz(double n, double a, double b, double tol) {
    return rkatz_cpp(n, a, b, tol);
}
