test_that("getMINN returns marginal moments under the independence null", {
    actual <- inar_internal("getMINN")(
        list(alphas = c(0, 0), meanX = 2, varX = 3, m3X = 4, R = NULL),
        "poi"
    )
    expect_equal(actual, list(mINN = 2, vINN = 3, m3INN = 4))
})

test_that("single-lag moment recovery agrees with factorial cumulants", {
    # Both the full series and its lagged prefix are symmetric (third moment 0).
    # This avoids imposing a particular finite-sample edge convention.
    x <- c(0, 2, 4, 2, 0, 2, 4, 2, 2)
    a <- 0.2
    mu <- mean(x)
    variance <- stats::var(x)
    third <- mean((x - mu)^3)
    actual <- inar_internal("getMINN")(
        list(alphas = a, meanX = mu, varX = variance, m3X = third, R = 1, X = x),
        "poi"
    )
    f1 <- (1 - a) * mu
    f2 <- (1 - a^2) * (variance - mu)
    f3 <- (1 - a^3) * (third - 3 * variance + 2 * mu)
    expect_equal(actual$mINN, f1)
    expect_equal(actual$vINN, f2 + f1)
    expect_equal(actual$m3INN, f3 + 3 * f2 + f1, tolerance = 1e-12)
})

test_that("multi-lag third moments include cross-lag cumulants", {
    x <- rep(c(0, 1, 4, 2, 3, 1, 5, 2, 0, 3), 6)
    for (a in list(c(0.2, 0.1), c(0.2, 0.1, 0.05))) {
        p <- length(a)
        tt <- seq.int(p + 1L, length(x))
        lagged <- vapply(seq_len(p), function(j) x[tt - j], numeric(length(tt)))
        R <- stats::cor(lagged)
        actual <- inar_internal("getMINN")(
            list(alphas = a, meanX = mean(x), varX = stats::var(x),
                 m3X = mean((x - mean(x))^3), R = R, X = x), "poi"
        )
        expect_equal(actual, inar_reference_moments(x, a, R), tolerance = 1e-12)
        expect_length(actual$m3INN, 1)
        expect_true(is.finite(actual$m3INN))
    }
})

test_that("getMINN does not use an X variable from its caller or global environment", {
    x <- rep(c(0, 2, 4, 2), 8)
    input <- list(alphas = c(0.2, 0.1), meanX = mean(x), varX = stats::var(x),
                  m3X = mean((x - mean(x))^3), R = diag(2), X = x)
    env <- new.env(parent = environment(inar_internal("getMINN")))
    env$X <- rep(1000, length(x))
    fun <- inar_internal("getMINN")
    environment(fun) <- env
    expect_equal(fun(input, "poi"), inar_internal("getMINN")(input, "poi"))
})

test_that("innovation moment conversion recovers known distribution parameters", {
    convert <- inar_internal("getPAR")
    expect_equal(convert(2, 2, NA_real_, "poi"), c(lambda = 2))
    expect_equal(convert(4.5, 11.25, 45, "negbin"),
                 c(gamma = 3, pi = 0.4), tolerance = 1e-12)
    expect_equal(convert(2.5, 2 / 0.8^3, NA_real_, "genpoi"),
                 c(lambda = 2, kappa = 0.2), tolerance = 1e-12)
    expect_equal(convert(2, 5, NA_real_, "zip"),
                 c(lambda = 3.5, sigma = 3 / 7), tolerance = 1e-12)
    expect_equal(convert(1.5, 3.75, NA_real_, "geom"), c(pi = 0.4))
    expect_equal(convert(2, 6, NA_real_, "dpoi"), c(mu = 2, sigma = 3))
    expect_equal(convert(2, 5, NA_real_, "katz"), c(a = 0.8, b = 0.6))
})

test_that("binomial and Katz projections preserve the mean on integer support", {
    convert <- inar_internal("getPAR")
    bin <- convert(2, 1.3, NA_real_, "bin")
    expect_equal(bin, c(n = 6, p = 1 / 3))
    expect_equal(unname(bin["n"] * bin["p"]), 2)
    katz <- convert(2, 1.3, NA_real_, "katz")
    expect_equal(katz, c(a = 3, b = -0.5))
    expect_equal(unname(-katz["a"] / katz["b"]), 6)
})

test_that("three theoretical ZINB moments identify the mixture parameters", {
    r <- 3
    prob <- 0.4
    nu <- 0.25
    t <- (1 - prob) / prob
    f1 <- (1 - nu) * r * t
    f2 <- (1 - nu) * r * (r + 1) * t^2
    f3 <- (1 - nu) * r * (r + 1) * (r + 2) * t^3
    variance <- f2 + f1 - f1^2
    third <- f3 + 3 * f2 + f1 - 3 * f1 * (f2 + f1) + 2 * f1^3
    expected <- c(gamma = r, pi = prob, nu = nu)
    expect_equal(inar_internal("getPAR")(f1, variance, third, "zinb"),
                 expected, tolerance = 1e-12)
    expect_equal(inar_internal("getPAR_cpp")(f1, variance, third, "zinb"),
                 expected, tolerance = 1e-12)
})

test_that("incompatible innovation moments are rejected", {
    convert <- inar_internal("getPAR")
    expect_error(convert(2, 1, NA_real_, "negbin"))
    expect_error(convert(2, 5, NA_real_, "bin"))
    expect_error(convert(2, 1, NA_real_, "zip"))
    expect_error(convert(5, 0.1, NA_real_, "genpoi"))
    expect_error(convert(0, 1, NA_real_, "negbin"))
    expect_error(convert(2, 5, NA_real_, "zinb"))
    expect_error(convert(2, 5, 0, "zinb"))
    expect_error(convert(2, 5, NA_real_, "unknown"))
})

