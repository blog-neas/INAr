for (method in c("YW", "CLS", "CML", "SP")) {
    test_that(paste(method, "fits a Poisson INAR1 with admissible parameters"), {
        x <- inar_fixture(n = 2000, alphas = 0.4, lambda = 2)
        fit <- INAR(x, p = 1, inn = "poi", method = method)
        expect_s3_class(fit, "INAR")
        expect_equal(fit$data, x)
        expect_length(fit$alphas, 1)
        expect_true(all(is.finite(fit$alphas)))
        expect_true(all(fit$alphas >= 0) && sum(fit$alphas) < 1)
        expect_true(abs(unname(fit$alphas) - 0.4) < 0.15)
        expect_true(abs(unname(fit$par[1]) - 2) < 0.6)
        expect_true(all(is.finite(c(fit$mINN, fit$vINN, fit$m3INN))))
        expect_length(fit$fitted.values, length(x))
        # A fitted Poisson conditional mean must use the reported lambda.
        expected <- unname(fit$par[1] + fit$alphas[1] * head(x, -1))
        expect_equal(unname(fit$fitted.values[-1]), expected, tolerance = 1e-10)
    })
}

test_that("multi-lag YW and CLS return finite moment estimates", {
    x <- inar_fixture(n = 1800, alphas = c(0.3, 0.15))
    for (method in c("YW", "CLS")) {
        fit <- INAR(x, p = 2, method = method)
        expect_length(fit$alphas, 2)
        expect_true(all(is.finite(fit$alphas)))
        expect_true(all(fit$alphas >= 0) && sum(fit$alphas) < 1)
        expect_true(all(is.finite(c(fit$mINN, fit$vINN, fit$m3INN))))
        expect_true(fit$mINN > 0 && fit$vINN > 0)
    }
})

test_that("NB YW parameters reproduce the estimated innovation moments", {
    x <- inar_with_seed(205, {
        innovations <- stats::rnbinom(3300, size = 3, prob = 0.6)
        inar_reference_process(innovations, 0.3)[301:3300]
    })
    fit <- INAR(x, p = 1, inn = "negbin", method = "YW")
    expect_s3_class(fit, "INAR")
    expect_true(abs(unname(fit$alphas) - 0.3) < 0.12)
    expect_true(abs(fit$mINN - 2) < 0.35)
    expect_true(abs(fit$vINN - 10 / 3) < 1)
    size <- unname(fit$par["gamma"])
    prob <- unname(fit$par["pi"])
    expect_true(size > 0 && prob > 0 && prob < 1)
    expect_equal(size * (1 - prob) / prob, fit$mINN, tolerance = 1e-12)
    expect_equal(size * (1 - prob) / prob^2, fit$vINN, tolerance = 1e-12)
})

test_that("underdispersed Katz YW estimates define an admissible integer support", {
    x <- inar_with_seed(206, {
        innovations <- stats::rbinom(3300, size = 4, prob = 0.4)
        inar_reference_process(innovations, 0.3)[301:3300]
    })
    fit <- INAR(x, p = 1, inn = "katz", method = "YW")
    a <- unname(fit$par["a"])
    b <- unname(fit$par["b"])
    expect_true(is.finite(a) && a > 0 && is.finite(b) && b < 0)
    expect_equal(-a / b, round(-a / b), tolerance = 1e-12)
    expect_equal(a / (1 - b), fit$mINN, tolerance = 1e-12)
    expect_true(abs(unname(fit$alphas) - 0.3) < 0.12)
})

test_that("model orders above the default ACF limit do not introduce missing moments", {
    x <- inar_fixture(n = 800, alphas = 0.2)
    for (method in c("YW", "CLS")) {
        fit <- INAR(x, p = 35, method = method)
        expect_length(fit$alphas, 35)
        expect_true(all(is.finite(fit$alphas)))
        expect_true(all(is.finite(c(fit$mINN, fit$vINN, fit$m3INN))))
    }
})

test_that("negative dependence cannot become negative binomial thinning", {
    result <- tryCatch(INAR(rep(0:1, 50), 1, method = "YW"), error = identity)
    if (inherits(result, "error")) {
        expect_true(grepl("admissib|thinning|coefficien|stationar",
                         conditionMessage(result), ignore.case = TRUE))
    } else {
        expect_true(all(result$alphas >= 0) && sum(result$alphas) < 1)
    }
})

test_that("explosive CLS estimates are constrained or explicitly rejected", {
    result <- tryCatch(INAR(2^(0:9), 1, method = "CLS"), error = identity)
    if (inherits(result, "error")) {
        expect_true(grepl("admissib|thinning|coefficien|stationar|variance",
                         conditionMessage(result), ignore.case = TRUE))
    } else {
        expect_true(all(result$alphas >= 0) && sum(result$alphas) < 1)
        expect_true(result$mINN >= 0 && result$vINN >= 0)
    }
})

test_that("fitting rejects invalid observations and unsupported likelihood methods", {
    expect_error(INAR(c(0, 1, 2.5, 3), 1))
    expect_error(INAR(c(-1, 0, 1, 2), 1))
    expect_error(INAR(c(0, 1, NA, 2), 1))
    x <- inar_fixture(n = 80)
    expect_error(INAR(x, 2, method = "CML"))
    expect_error(INAR(x, 1, inn = "negbin", method = "SP"))
})
