gp_smc_boot <- function(x, B) {
    getFromNamespace("SMC_parBOOT_Cpp", "INAr")(x, B, 3L)
}

# Independent inverse CDF: evaluate the PMF directly, not from exp(-lambda)
# through a recurrence. Used only for non-negative kappa and moderate tails.
gp_reference_boot <- function(x, B) {
    mu <- mean(x)
    v <- var(x)
    lambda <- mu * sqrt(mu / v)
    kappa <- 1 - sqrt(mu / v)
    stopifnot(kappa >= 0)
    if (kappa > 0) {
        k <- 0:ceiling(mu + 40 * sqrt(v) + 100)
        z <- lambda + kappa * k
        log_mass <- log(lambda) + (k - 1) * log(z) - z - lgamma(k + 1)
        log_mass[1] <- -lambda
        cdf <- cumsum(exp(log_mass))
    }
    score <- getFromNamespace("SMC_Cpp", "INAr")
    out <- rep(NA_real_, B)
    for (i in seq_len(B)) {
        for (attempt in seq_len(10)) {
            if (kappa == 0) {
                xb <- stats::rpois(length(x), lambda)
            } else {
                xb <- vapply(stats::runif(length(x)), function(u) {
                    at <- which(cdf >= u)
                    stopifnot(length(at) > 0L)
                    at[1] - 1L
                }, integer(1))
            }
            value <- score(xb, 3L)[1]
            if (is.finite(value)) {
                out[i] <- value
                break
            }
        }
    }
    out
}

test_that("GP inversion works when exp(-lambda) underflows", {
    x <- c(965, 1000, 1035)
    lambda <- mean(x) * sqrt(mean(x) / var(x))
    expect_identical(exp(-lambda), 0)
    set.seed(71)
    actual <- gp_smc_boot(x, 20L)
    set.seed(71)
    expected <- gp_reference_boot(x, 20L)
    expect_length(actual, 20)
    expect_true(all(is.finite(actual)))
    expect_equal(actual, expected, tolerance = 1e-12)
})

test_that("log-scale GP inversion agrees with a direct PMF reference", {
    x <- rep(0:4, 20)
    set.seed(45)
    actual <- gp_smc_boot(x, 10L)
    set.seed(45)
    expected <- gp_reference_boot(x, 10L)
    expect_equal(actual, expected, tolerance = 1e-12)
})

test_that("the GP Poisson special case uses the Poisson generator", {
    x <- c(rep(0, 50), 1, rep(2, 50))
    expect_identical(mean(x), var(x))
    set.seed(39)
    actual <- gp_smc_boot(x, 10L)
    set.seed(39)
    expected <- gp_reference_boot(x, 10L)
    expect_equal(actual, expected, tolerance = 1e-12)
})

test_that("GP inversion stops when the finite support does not cover u", {
    x <- c(rep(1, 20), rep(2, 30), rep(3, 50))
    # The first uniform for this seed exceeds the total raw truncated mass.
    set.seed(514)
    expect_error(gp_smc_boot(x, 1L),
                 "Finite GP support exhausted:.*normalization policy")
})

test_that("GP inversion has a finite computational budget", {
    result <- inar_isolated({
        set.seed(1)
        getFromNamespace("SMC_parBOOT_Cpp", "INAr")(
            c(1e9 - 35000, 1e9, 1e9 + 35000), 1L, 3L
        )
    })
    expect_false(result$timed_out,
                 info = "Large-mean GP inversion exceeded the 15-second process limit.")
    if (!result$timed_out) {
        expect_equal(result$status, 0L, info = result$log)
        if (is.null(result$error)) {
            expect_length(result$value, 1)
            expect_true(all(is.finite(result$value)))
        } else {
            # An efficient generator may succeed; a bounded inversion may
            # instead explicitly refuse work above its computational budget.
            expect_match(result$error,
                         "(?i)iteration limit|budget|too large|not supported")
        }
    }
})

test_that("GP bootstrap rejects invalid moment parameters", {
    expect_error(gp_smc_boot(c(5, 5, 5, 6), 1L), "-1 < kappa < 1")
    expect_error(gp_smc_boot(rep(c(0, 1, 1, 2), 100), 1L),
                 "support upper bound of at least 4")
})

test_that("GP projection is explicit in native code and preserved by SMCtest", {
    serial <- inar_internal("SMC_parBOOT_Cpp")
    parallel_boot <- inar_internal("SMC_parBOOT_parallel_Cpp")
    for (x in list(c(5, 5, 5, 6), rep(c(0, 1, 1, 2), 100))) {
        expect_error(parallel_boot(x, 9L, 3L, 2L), "kappa|support")
        expect_error(SMCtest(x, "genpoi", 9L, "par", project_gp = FALSE),
                     "kappa|support")
        expected <- inar_with_seed(1, serial(x, 9L, 3L, project_gp = TRUE))
        expect_true(all(is.finite(expected)))
        expect_equal(inar_with_seed(1, parallel_boot(x, 9L, 3L, 2L, project_gp = TRUE)),
                     expected, tolerance = 1e-12)
        actual <- inar_with_seed(1, SMCtest(x, "genpoi", 9L, "par", saveboot = TRUE))
        expect_identical(actual$bootvec, expected)
    }
})
