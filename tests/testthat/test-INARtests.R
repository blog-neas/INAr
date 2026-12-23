test_that("Poisson SMC equals the independently computed score and upper tail", {
    x <- rep(c(0, 1, 2, 4, 3, 1), 10)
    mu <- mean(x)
    expected <- sum((x[-1] - mu) * (head(x, -1) - mu)) / (mu * sqrt(length(x)))
    actual <- SMCtest(x, inn = "poi")
    inar_expect_htest(actual)
    expect_equal(unname(actual$statistic), expected, tolerance = 1e-12)
    expect_equal(actual$p.value, stats::pnorm(expected, lower.tail = FALSE))
    expect_identical(actual$alternative, "greater")
})

test_that("the SMC innovation alias agrees with scoretype and rejects conflicts", {
    x <- rep(c(0, 1, 2, 5, 8), 10)
    expect_identical(SMCtest(x, inn = "katz"), SMCtest(x, scoretype = "katz"))
    expect_error(SMCtest(x, scoretype = "poi", inn = "katz"), "must agree")
    expect_error(SMCtest(x, B = 2.5, method = "par"))
    expect_error(SMCtest(c(0, 1, 1, 1), inn = "genpoi"), "statistic")
})

test_that("Katz SMC agrees with probability ratios from an independent NB PMF", {
    x <- rep(c(0, 1, 2, 5, 8), 8)
    mu <- mean(x)
    variance <- stats::var(x)
    size <- mu^2 / (variance - mu)
    prob <- mu / variance
    current <- x[-1]
    ratio <- stats::dnbinom(current - 1, size, prob) /
        stats::dnbinom(current, size, prob)
    g <- ratio - 1
    expected <- sum((head(x, -1) - mu) * (g - mean(g))) /
        (stats::sd(x) * stats::sd(g) * sqrt(length(x)))
    actual <- inar_internal("SMC_Cpp")(x, 4L)
    expect_equal(actual[1], expected, tolerance = 1e-12)
})

test_that("GP score handles zero counts without evaluating invalid logarithms", {
    x <- c(rep(0, 99), 10)
    mu <- mean(x)
    lambda <- mu * sqrt(mu / stats::var(x))
    kappa <- 1 - sqrt(mu / stats::var(x))
    pmf <- function(k) {
        out <- numeric(length(k))
        out[k == 0] <- exp(-lambda)
        positive <- k > 0
        z <- lambda + kappa * k[positive]
        out[positive] <- exp(log(lambda) + (k[positive] - 1) * log(z) -
                             z - lgamma(k[positive] + 1))
        out
    }
    g <- pmf(x[-1] - 1) / pmf(x[-1]) - 1
    expected <- sum((head(x, -1) - mu) * (g - mean(g))) /
        (stats::sd(x) * stats::sd(g) * sqrt(length(x)))
    actual <- inar_internal("SMC_Cpp")(x, 3L)
    expect_true(all(is.finite(actual)))
    expect_equal(actual[1], expected, tolerance = 1e-12)
})

test_that("bootstrap p-values use the observed statistic and saved upper tail", {
    x <- inar_fixture(n = 120, alphas = 0.2, lambda = 1.5)
    for (method in c("par", "semipar")) {
        result <- inar_with_seed(91, SMCtest(
            x, B = 19, method = method, saveboot = TRUE
        ))
        inar_expect_htest(result)
        expect_length(result$bootvec, 19)
        expect_true(all(is.finite(result$bootvec)))
        expect_gt(stats::sd(result$bootvec), 0)
        native_name <- if (method == "par") "SMC_parBOOT_Cpp" else "SMC_semiparBOOT_Cpp"
        native <- inar_with_seed(91, inar_internal(native_name)(x, 19L, 1L))
        expect_equal(result$bootvec, native)
        expected <- (1 + sum(result$bootvec >= result$statistic)) / 20
        expect_equal(result$p.value.boot, expected)
        expect_true(result$p.value.boot >= 1 / 20 && result$p.value.boot <= 1)
    }
})

test_that("saveboot controls retention rather than the bootstrap calculation", {
    x <- inar_fixture(n = 80)
    saved <- inar_with_seed(8, SMCtest(x, B = 9, method = "par", saveboot = TRUE))
    compact <- inar_with_seed(8, SMCtest(x, B = 9, method = "par", saveboot = FALSE))
    expect_null(compact$bootvec)
    expect_equal(compact$p.value.boot, saved$p.value.boot)
    expect_equal(compact$statistic, saved$statistic)
})

for (innovation in c("genpoi", "katz")) {
    test_that(paste("the public parametric SMC dispatcher reaches", innovation), {
        x <- rep(c(0, 1, 2, 5, 8), 10)
        result <- inar_with_seed(41, SMCtest(
            x, inn = innovation, method = "par", B = 9, saveboot = TRUE
        ))
        expect_length(result$bootvec, 9)
        expect_true(all(is.finite(result$bootvec)))
        expect_true(is.finite(result$p.value.boot))
    })
}

test_that("undefined NB bootstrap statistics are not silently used in a p-value", {
    result <- inar_with_seed(1, tryCatch(
        SMCtest(c(0, 1, 2, 3, 5), inn = "negbin", B = 40,
                method = "semipar", saveboot = TRUE), error = identity
    ))
    if (inherits(result, "error")) {
        expect_true(grepl("bootstrap|statistic|replic|attempt|finite",
                         conditionMessage(result), ignore.case = TRUE))
    } else {
        expect_true(all(is.finite(result$bootvec)))
        expect_true(is.finite(result$p.value.boot))
    }
})

test_that("HMC returns a right-tail test and a consistent bootstrap p-value", {
    x <- inar_fixture(n = 100, alphas = 0.2, lambda = 1)
    result <- inar_with_seed(18, HMCtest(x, B = 19, saveboot = TRUE))
    inar_expect_htest(result)
    expect_equal(result$p.value,
                 stats::pnorm(unname(result$statistic), lower.tail = FALSE))
    expect_length(result$bootvec, 19)
    expect_true(all(is.finite(result$bootvec)))
    expect_gt(stats::sd(result$bootvec), 0)
    expect_equal(result$p.value.boot,
                 (1 + sum(result$bootvec >= result$statistic)) / 20)
})

test_that("dispersion and zero-inflation APIs return valid test objects", {
    x <- inar_fixture(n = 800, alphas = 0.35, lambda = 1)
    for (result in list(DItest(x), ZItest(x, "pv"), ZItest(x, "vdb"),
                        ZIDItest(x, "pv"), ZIDItest(x, "vdb"))) {
        inar_expect_htest(result)
    }
})

test_that("test functions reject fractional and negative observations", {
    for (fun in list(SMCtest, HMCtest, DItest, ZItest, ZIDItest)) {
        expect_error(fun(c(0, 1, 2.5, 1, 0)))
        expect_error(fun(c(-1, 0, 1, 2, 1)))
    }
    expect_error(HMCtest(rep(0:3, 10), B = -1))
})

test_that("SMC rejects innovations with no implemented score", {
    for (innovation in c("geom", "bin", "dpoi", "zip")) {
        expect_error(SMCtest(rep(0:3, 10), inn = innovation))
    }
})

test_that("the empirical CDF agrees with stats even on a sparse evaluation grid", {
    x <- c(2, 0, 3, 1, 2, 4)
    at <- c(-1, 0, 2, 4)
    actual <- inar_internal("ecdfcpp")(at, x)
    expect_equal(actual$abscum, vapply(at, function(z) sum(x <= z), integer(1)))
    expect_equal(actual$relcum, stats::ecdf(x)(at))
    expect_equal(actual$probability,
                 vapply(at, function(z) mean(x == z), numeric(1)))
})

test_that("experimental IPtest handles constant inputs within a bounded time", {
    result <- inar_isolated(INAr::IPtest(rep(1L, 5), B1 = 1, B2 = 1))
    expect_false(result$timed_out,
                 info = "IPtest on a constant series exceeded the 15-second process limit.")
    if (!result$timed_out) {
        expect_equal(result$status, 0L, info = result$log)
        if (is.null(result$error)) {
            inar_expect_htest(result$value)
            expect_true(is.finite(result$value$p.value.boot) &&
                            result$value$p.value.boot >= 0 &&
                            result$value$p.value.boot <= 1)
        } else {
            expect_true(is.character(result$error) && length(result$error) == 1L)
        }
    }
})

