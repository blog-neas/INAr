test_that("Poisson likelihood equals independent transition convolutions", {
    likelihood <- inar_internal("inar1_poi_loglik_cpp")
    x <- as.integer(c(0, 1, 3, 0, 4, 2, 6))
    for (a in c(0.15, 0.5, 0.85)) {
        expected <- 0
        for (tt in 2:length(x)) {
            k <- 0:min(x[tt - 1], x[tt])
            mass <- sum(stats::dbinom(k, x[tt - 1], a) *
                        stats::dpois(x[tt] - k, 2.3))
            expected <- expected + log(mass)
        }
        expect_equal(likelihood(x, a, 2.3), expected, tolerance = 1e-12)
    }
})

test_that("the independent Poisson likelihood is valid at alpha zero", {
    x <- as.integer(c(0, 1, 2, 0, 3))
    expected <- sum(stats::dpois(x[-1], 2, log = TRUE))
    expect_equal(inar_internal("inar1_poi_loglik_cpp")(x, 0, 2), expected)
})

test_that("SP numerical failures do not become attractive negative penalties", {
    objective <- inar_internal("nll_transformed_inar1_poi_sp")(
        c(1L, 1L), c(stats::qlogis(1e-300), log(2))
    )
    expect_true(is.finite(objective) && objective >= 0)
})

