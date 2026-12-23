#' Katz probability mass function
#'
#' @param x Vector of quantiles.
#' @param a Katz parameter, a >= 0.
#' @param b Katz parameter, b < 1.
#' @param log Logical; if TRUE, probabilities are returned on log scale.
#' @param tol Numerical tolerance.
#'
#' @details
#' The Katz family is defined by Sun and McCabe as:
#'
#' \deqn{p_{j+1} / p_j = (a + b j) / (j + 1), \quad j = 0, 1, 2, \ldots}
#'
#' with a > 0 and b < 1.
#'
#' Special cases:
#' - b < 0: Binomial, with m = -a / b and p = b / (b - 1);
#' - b = 0: Poisson, with lambda = a;
#' - 0 < b < 1: Negative Binomial, with `size = a / b` and `prob = 1 - b` in R.
#'
#' @export
dkatz <- function(x, a, b, log = FALSE, tol = 1e-10) {
    dkatz_cpp(x, a, b, log = log, tol = tol)
}

#' Katz cumulative distribution function
#'
#' @param q Vector of quantiles.
#' @param a Katz parameter.
#' @param b Katz parameter.
#' @param lower.tail Logical; if TRUE, returns P(X <= q).
#' @param log.p Logical; if TRUE, probabilities are returned on log scale.
#' @param tol Numerical tolerance.
#'
#' @export
pkatz <- function(q,
                  a,
                  b,
                  lower.tail = TRUE,
                  log.p = FALSE,
                  tol = 1e-10) {
    pkatz_cpp(q, a, b, lower_tail = lower.tail, log_p = log.p, tol = tol)
}

#' Katz quantile function
#'
#' @param p Vector of probabilities.
#' @param a Katz parameter.
#' @param b Katz parameter.
#' @param lower.tail Logical; if TRUE, probabilities are P(X <= x).
#' @param log.p Logical; if TRUE, probabilities are supplied on log scale.
#' @param tol Numerical tolerance.
#'
#' @export
qkatz <- function(p,
                  a,
                  b,
                  lower.tail = TRUE,
                  log.p = FALSE,
                  tol = 1e-10) {
    qkatz_cpp(p, a, b, lower_tail = lower.tail, log_p = log.p, tol = tol)
}

#' Random generation from the Katz distribution
#'
#' @param n Number of observations.
#' @param a Katz parameter.
#' @param b Katz parameter.
#' @param tol Numerical tolerance.
#'
#' @export
rkatz <- function(n, a, b, tol = 1e-10) {
    draws <- rkatz_cpp(n, a, b, tol = tol)
    # Match the original R generators: integer counts when representable,
    # double counts when a draw exceeds the integer range or is non-finite.
    if (all(is.finite(draws) & draws <= .Machine$integer.max)) {
        return(as.integer(draws))
    }
    draws
}

#' Check Katz parameters according to Sun and McCabe
#'
#' The Katz family is defined by the following recursive relationship:
#'
#' p_{j+1} / p_j = (a + b j) / (j + 1), j = 0, 1, 2, ...
#'
#' with a > 0 and b < 1.
#'
#' Special cases:
#' - b < 0: Binomial-type, finite support, underdispersion;
#' - b = 0: Poisson;
#' - 0 < b < 1: Negative-Binomial-type, overdispersion.
#'
#' @noRd
check_katz_par <- function(a, b, tol = 1e-10) {
    check_katz_par_cpp(a, b, tol = tol)
}

# # Esempi
# set.seed(1)
# b <- 0.4
# a <- 2
#
# x_over <- rkatz(10000, a = a, b = b)
#
# mean(x_over);var(x_over);var(x_over) / mean(x_over)
#
# X <- rkatz(10000, a = a, b = b)
# dens <- dkatz(0:max(X), a = a, b = b)
# plots <- data.frame(x = 0:max(X), dens = dens)
# plot(table(X) / length(X), type = "h")
# points(x = 0:max(X), y =table(X) / length(X), pch = 16)
# lines(plots, col = "red", lty = 2)
# points(plots, col = "red", pch = 16)
#
# #
# # RQEUI
# set.seed(1)
#
# b <- 0
# a <- 3
#
# x_poi <- rkatz(10000, a = a, b = b)
#
# mean(x_poi);var(x_poi);var(x_poi) / mean(x_poi)
#
# X <- rkatz(10000, a = a, b = b)
# dens <- dkatz(0:max(X), a = a, b = b)
# plots <- data.frame(x = 0:max(X), dens = dens)
# plot(table(X) / length(X), type = "h")
# points(x = 0:max(X), y =table(X) / length(X), pch = 16)
# lines(plots, col = "red", lty = 2)
# points(plots, col = "red", pch = 16)
#
# #
# # RUNDER
# N <- 10
# p <- 0.3
#
# b <- -p / (1 - p)
# a <- N * p / (1 - p)
#
# x_under <- rkatz(10000, a = a, b = b)
#
# mean(x_under);var(x_under);var(x_under) / mean(x_under)
#
# X <- rkatz(10000, a = a, b = b)
# dens <- dkatz(0:max(X), a = a, b = b)
# plots <- data.frame(x = 0:max(X), dens = dens)
# plot(table(X) / length(X), type = "h")
# points(x = 0:max(X), y =table(X) / length(X), pch = 16)
# lines(plots, col = "red", lty = 2)
# points(plots, col = "red", pch = 16)

