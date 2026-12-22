test_that("univariate thinning respects lag order and initialization", {
    eps <- rep(c(0, 2, 1, 4, 0, 3), 8)
    a <- c(0.65, 0.1)
    actual <- inar_with_seed(52, inar_internal("INARp_cpp")(eps, a))
    expected <- inar_with_seed(52, inar_reference_process(eps, a))
    expect_equal(actual, expected, tolerance = 0)
})

test_that("Poisson generation and burn-in match an independent R recursion", {
    actual <- inar_with_seed(1926, genINAR(80, c(0.5, 0.15), 2, "poi", burnout = 25))
    expected <- inar_with_seed(1926, {
        eps <- stats::rpois(105, 2)
        x <- inar_reference_process(eps, c(0.5, 0.15))
        data.frame(X = x[26:105], res = eps[26:105])
    })
    expect_equal(actual, expected)
})

generation_cases <- list(
    poi = 2, negbin = c(3, 0.6), genpoi = c(2, 0.2),
    katz = c(3, -0.5), geom = 0.4, bin = c(8, 0.3),
    dpoi = c(3, 1), zip = c(3, 0.2), zinb = c(3, 0.5, 0.2)
)
for (innovation in names(generation_cases)) {
    test_that(paste("generation returns valid counts for", innovation), {
        result <- inar_with_seed(43, genINAR(
            80, a = 0, par = generation_cases[[innovation]],
            inn = innovation, burnout = 10
        ))
        expect_named(result, c("X", "res"))
        inar_expect_counts(result$X, 80)
        inar_expect_counts(result$res, 80)
        expect_equal(result$X, result$res)
    })
}

test_that("custom innovations receive parameters and determine the process", {
    dgp <- function(n, count) rep(count, n)
    out <- genINAR(12, a = c(0, 0), inn = "custom",
                   custominn = list(dgp = dgp, par = list(count = 3)), burnout = 0)
    expect_equal(out$X, rep(3, 12))
    expect_equal(out$res, rep(3, 12))
})

test_that("invalid custom innovations are rejected before simulation", {
    for (dgp in list(
        function(n) rep(NA_real_, n),
        function(n) rep(-1, n),
        function(n) rep(0.5, n),
        function(n) "counts"
    )) {
        expect_error(genINAR(8, 0, inn = "custom",
                            custominn = list(dgp = dgp), burnout = 0))
    }
})

test_that("custom innovations must have exactly the requested vector shape", {
    expect_error(genINAR(8, 0, inn = "custom",
                        custominn = list(dgp = function(n) rep(1, n - 1)), burnout = 0))
    expect_error(genINAR(8, 0, inn = "custom",
                        custominn = list(dgp = function(n) matrix(1, n, 2)), burnout = 0))
})

test_that("generation rejects invalid lengths and thinning coefficients", {
    for (n in c(0, -1, 2.5, NA_real_)) {
        expect_error(genINAR(n, 0, 2, burnout = 0))
    }
    expect_error(genINAR(10, -0.1, 2))
    expect_error(genINAR(10, c(0.7, 0.4), 2))
    expect_error(genINAR(10, 0, 2, burnout = -1))
})
