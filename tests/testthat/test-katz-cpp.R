# Independent references use the corresponding stats distributions, so these
# tests remain meaningful when the public Katz functions delegate to C++.
katz_cpp_function <- function(name) getFromNamespace(name, "INAr")

katz_stats_reference <- function(a, b) {
    if (abs(b) <= 1e-10) {
        list(d = function(x, lg) stats::dpois(x, a, log = lg),
             p = function(x, tail, lg) stats::ppois(x, a, lower.tail = tail, log.p = lg),
             q = function(x, tail, lg) stats::qpois(x, a, lower.tail = tail, log.p = lg),
             r = function(n) stats::rpois(n, a))
    } else if (b > 0) {
        list(d = function(x, lg) stats::dnbinom(x, a / b, 1 - b, log = lg),
             p = function(x, tail, lg) stats::pnbinom(x, a / b, 1 - b, lower.tail = tail, log.p = lg),
             q = function(x, tail, lg) stats::qnbinom(x, a / b, 1 - b, lower.tail = tail, log.p = lg),
             r = function(n) stats::rnbinom(n, a / b, 1 - b))
    } else {
        m <- round(-a / b)
        prob <- b / (b - 1)
        list(d = function(x, lg) stats::dbinom(x, m, prob, log = lg),
             p = function(x, tail, lg) stats::pbinom(x, m, prob, lower.tail = tail, log.p = lg),
             q = function(x, tail, lg) stats::qbinom(x, m, prob, lower.tail = tail, log.p = lg),
             r = function(n) stats::rbinom(n, m, prob))
    }
}

test_that("Katz functions agree with independent stats distributions", {
    x <- c(NA_real_, NaN, -Inf, -2, -0.5, 0:30, 1.5, Inf)
    cases <- list(c(2, 0), c(2, 0.4), c(2, -0.5), c(0, 0))
    for (ab in cases) {
        a <- ab[1]
        b <- ab[2]
        reference <- katz_stats_reference(a, b)
        expect_equal(katz_cpp_function("check_katz_par_cpp")(a, b),
                     katz_cpp_function("check_katz_par")(a, b))
        for (lg in c(FALSE, TRUE)) {
            actual <- katz_cpp_function("dkatz_cpp")(x, a, b, log = lg)
            expected <- suppressWarnings(reference$d(x, lg))
            expect_equal(actual, expected)
            expect_equal(INAr::dkatz(x, a, b, log = lg), expected)
            expect_identical(is.nan(actual), is.nan(expected))
        }
        for (tail in c(FALSE, TRUE)) for (lg in c(FALSE, TRUE)) {
            actual <- katz_cpp_function("pkatz_cpp")(x, a, b, tail, lg)
            expected <- reference$p(floor(x), tail, lg)
            expect_equal(actual, expected)
            expect_equal(INAr::pkatz(x, a, b, lower.tail = tail, log.p = lg), expected)
            expect_identical(is.nan(actual), is.nan(expected))
            p <- if (lg) c(NA_real_, NaN, -Inf, -1000, -100, -1, -1e-12, 0) else
                c(NA_real_, NaN, 0, 1e-30, 0.01, 0.5, 0.99, 1)
            actual <- katz_cpp_function("qkatz_cpp")(p, a, b, tail, lg)
            expected <- reference$q(p, tail, lg)
            expect_equal(actual, expected)
            expect_equal(INAr::qkatz(p, a, b, lower.tail = tail, log.p = lg), expected)
            expect_identical(is.nan(actual), is.nan(expected))
        }
    }
})

test_that("native Katz random generation preserves the RNG sequence", {
    for (ab in list(c(2, 0), c(2, 0.4), c(2, -0.5), c(0, 0))) {
        reference <- katz_stats_reference(ab[1], ab[2])
        for (n in c(0, 1000)) {
            set.seed(42)
            actual <- katz_cpp_function("rkatz_cpp")(n, ab[1], ab[2])
            state <- .Random.seed
            set.seed(42)
            expected <- reference$r(n)
            expect_equal(actual, as.numeric(expected))
            expect_identical(.Random.seed, state)
            set.seed(42)
            expect_identical(INAr::rkatz(n, ab[1], ab[2]), expected)
            expect_identical(.Random.seed, state)
        }
    }
})

test_that("native Katz functions satisfy the recurrence and moments", {
    density <- katz_cpp_function("dkatz_cpp")
    for (ab in list(c(2, 0), c(2, 0.4), c(2, -0.5))) {
        a <- ab[1]
        b <- ab[2]
        j <- if (b < 0) 0:(round(-a / b) - 1) else 0:40
        expect_equal(density(j + 1, a, b) / density(j, a, b),
                     (a + b * j) / (j + 1), tolerance = 1e-12)
        k <- if (b < 0) 0:round(-a / b) else 0:1000
        mass <- density(k, a, b)
        mu <- sum(k * mass)
        expect_equal(sum(mass), 1, tolerance = 1e-12)
        expect_equal(mu, a / (1 - b), tolerance = 1e-12)
        expect_equal(sum((k - mu)^2 * mass), a / (1 - b)^2,
                     tolerance = 1e-12)
    }
})

test_that("native Katz input checks reject invalid parameters", {
    check <- katz_cpp_function("check_katz_par_cpp")
    expect_error(check(-1, 0), "non-negative")
    expect_error(check(2, 1), "smaller than 1")
    expect_error(check(2, -0.3), "positive integer")
    expect_error(check(0, 0.2), "Degenerate")
    expect_error(check(NA_real_, 0), "finite")
    expect_error(check(2, 0, tol = -1), "tol")
    expect_error(check(2, 0, tol = NaN), "tol")
    expect_error(katz_cpp_function("qkatz_cpp")(1.1, 2, 0), "p must")
    expect_error(katz_cpp_function("qkatz_cpp")(0.1, 2, 0, log_p = TRUE),
                 "p must")
    for (n in c(-1, 1.5, NA_real_, NaN, Inf))
        expect_error(katz_cpp_function("rkatz_cpp")(n, 2, 0), "n must")
})

test_that("empty vectors and degenerate Katz cases are supported", {
    for (name in c("dkatz_cpp", "pkatz_cpp", "qkatz_cpp")) {
        fun <- katz_cpp_function(name)
        expect_length(fun(numeric(), 2, 0), 0)
        expect_length(fun(numeric(), 0, 0), 0)
    }
    missing <- c(NA_real_, NaN)
    for (name in c("dkatz_cpp", "pkatz_cpp", "qkatz_cpp")) {
        actual <- katz_cpp_function(name)(missing, 0, 0)
        expect_true(is.na(actual[1]))
        expect_false(is.nan(actual[1]))
        expect_true(is.nan(actual[2]))
    }
    expect_equal(katz_cpp_function("qkatz_cpp")(
        -100, 2, 0, lower_tail = FALSE, log_p = TRUE), 45)
})

test_that("CDFs and quantiles retain the R attribute conventions", {
    for (x in list(structure(c(zero = 0, uno = 1), tag = "example"),
                   matrix(c(0, 0.5, 1, 0.9), nrow = 2))) {
        for (ab in list(c(2, 0), c(0, 0))) {
            actual <- katz_cpp_function("pkatz_cpp")(x, ab[1], ab[2])
            expected <- INAr::pkatz(x, ab[1], ab[2])
            expect_identical(attributes(actual), attributes(expected))
            actual <- katz_cpp_function("qkatz_cpp")(x, ab[1], ab[2])
            expected <- INAr::qkatz(x, ab[1], ab[2])
            expect_identical(attributes(actual), attributes(expected))
        }
    }
})
