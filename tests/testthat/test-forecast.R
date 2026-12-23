test_that("conditional fitted values use observed lags", {
    model <- inar_model()
    x <- model$data
    a <- model$alphas
    actual <- inar_internal("INARfitted_cpp")(x, model$mINN, a)
    expected <- vapply(3:length(x), function(tt) {
        model$mINN + sum(a * x[tt - seq_along(a)])
    }, numeric(1))
    expect_equal(actual[3:length(x)], expected)
})

test_that("mean forecasts follow the conditional-mean recursion", {
    model <- inar_model()
    history <- model$data
    expected <- numeric(5)
    for (h in seq_along(expected)) {
        expected[h] <- model$mINN +
            sum(model$alphas * rev(tail(history, length(model$alphas))))
        history <- c(history, expected[h])
    }
    result <- predict(model, n.ahead = 5, type = "mean")
    expect_s3_class(result, "INARforecast")
    expect_equal(result$forecast, expected)
})

test_that("Poisson forecast paths have the conditional mean and variance", {
    x <- c(2, 3, 10)
    result <- inar_with_seed(18, inar_internal("INARforecast_cpp")(
        x, mINN = 2, a = 0.4, h = 2L, B = 5000L
    ))
    expect_equal(dim(result$paths), c(2L, 5000L))
    inar_expect_counts(as.numeric(result$paths), 10000L)
    expect_equal(result$forecast, rowMeans(result$paths))
    expect_true(abs(mean(result$paths[1, ]) - 6) < 0.2)
    expect_true(abs(stats::var(result$paths[1, ]) - 4.4) < 0.6)
})

test_that("forecast summaries and intervals match the simulated paths", {
    model <- inar_model()
    native <- inar_with_seed(22, inar_internal("INARforecast_cpp")(
        model$data, model$mINN, model$alphas, 3L, 300L
    ))
    result <- inar_with_seed(5, predict(
        model, n.ahead = 3, type = "bootstrap", B = 300, seed = 22, level = 0.9
    ))
    expect_equal(result$forecast, rowMeans(native$paths))
    expect_equal(result$forecastmedian, apply(native$paths, 1, stats::median))
    expect_equal(result$lower,
                 apply(native$paths, 1, stats::quantile, probs = 0.05))
    expect_equal(result$upper,
                 apply(native$paths, 1, stats::quantile, probs = 0.95))
    expect_true(all(result$lower <= result$upper))
})

test_that("non-Poisson forecasts use the specified law or explicitly reject it", {
    model <- inar_model(alphas = 0, inn = "negbin",
                        par = c(gamma = 1, pi = 1 / 3), mINN = 2, vINN = 6)
    result <- inar_with_seed(27, tryCatch(
        predict(model, type = "bootstrap", B = 4000, seed = 27),
        error = identity
    ))
    if (inherits(result, "error")) {
        expect_true(grepl("not supported|not implemented|only.*poisson",
                         conditionMessage(result), ignore.case = TRUE))
    } else {
        # With alpha=0, the predictive law is exactly the innovation law.
        expected <- stats::qnbinom(0.975, size = 1, prob = 1 / 3)
        expect_true(abs(unname(result$upper) - expected) <= 1)
    }
})

test_that("multi-step binomial forecasts propagate innovations through observed lags", {
    model <- inar_model(c(0.4, 0.2), "bin", c(n = 4, p = 0.5), 2, 1)
    result <- inar_with_seed(15, predict(model, 3, type = "bootstrap", B = 5000))
    expected <- predict(model, 3, type = "mean")$forecast
    expect_equal(length(result$forecast), 3L)
    expect_true(all(abs(result$forecast - expected) < 0.1))
    model$alphas <- 0
    independent <- inar_with_seed(16, predict(model, 3, type = "bootstrap", B = 5000))
    expect_equal(unname(independent$upper), rep(4, 3))
})

test_that("forecast input domains are checked without truncating horizons", {
    model <- inar_model()
    expect_error(predict(model, n.ahead = 1.5))
    expect_error(predict(model, n.ahead = 0))
    expect_error(predict(model, type = "bootstrap", B = 1))
    expect_error(predict(model, type = "bootstrap", B = 2.5))
    expect_error(predict(model, type = "bootstrap", level = 1.1, B = 9))
    expect_error(predict(model, type = "bootstrap", level = -0.1, B = 9))
})

