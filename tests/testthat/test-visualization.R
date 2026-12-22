test_that("forecast printing produces a table and invisibly returns the object", {
    forecast <- predict(inar_model(), n.ahead = 3, type = "mean")
    expect_output(result <- withVisible(print(forecast)), "INAR forecast")
    expect_false(result$visible)
    expect_identical(result$value, forecast)
    bootstrap <- inar_with_seed(13, predict(
        inar_model(), n.ahead = 2, type = "bootstrap", B = 30
    ))
    expect_output(print(bootstrap), "median.*lower.*upper")
})

test_that("ACF and PACF wrappers agree with stats and return ggplots", inar_with_graphics({
    x <- inar_fixture(n = 100)
    expect_equal(ggacf(x, lag.max = 8, plot = FALSE),
                 stats::acf(x, lag.max = 8, plot = FALSE))
    expect_equal(ggpacf(x, lag.max = 8, plot = FALSE),
                 stats::pacf(x, lag.max = 8, plot = FALSE))
    expect_s3_class(ggacf(x, lag.max = 8), "ggplot")
    expect_s3_class(ggpacf(x, lag.max = 8), "ggplot")
}))

test_that("bootstrap plots retain finite replicates and identify the KS comparison", inar_with_graphics({
    boot <- stats::qnorm(stats::ppoints(30))
    object <- structure(list(test = "smc", bootvec = boot), class = "INARtest")
    for (type in c("density", "ecdf")) {
        result <- plot(object, which = type)
        expect_s3_class(result, "ggplot")
        expect_equal(result$data$statistic, boot)
        expect_match(result$labels$subtitle, "Kolmogorov-Smirnov.*D =.*p-value")
        # Building layers detects unresolved functions or aesthetic mappings.
        expect_s3_class(ggplot2::ggplot_build(result), "ggplot_built")
    }
    object$bootvec <- c(boot, NA, Inf)
    expect_equal(plot(object)$data$statistic, boot)
    object$bootvec <- NULL
    expect_error(plot(object), "saveboot")
    object$bootvec <- c(NA, Inf, 1)
    expect_error(plot(object), "two finite")
}))

test_that("plot.INAR draws a plot or returns a drawable ggplot", inar_with_graphics({
    model <- inar_model()
    # Capture on an off-screen device: no Rplots.pdf or other persistent files.
    captured <- grid::grid.grabExpr({
        result <- plot(model)
        if (inherits(result, "ggplot")) print(result)
    })
    expect_false(is.null(captured),
                 info = "plot.INAR neither drew a grid plot nor returned a ggplot.")
}))

test_that("test printing exposes the bootstrap p-value and returns invisibly", {
    result <- inar_with_seed(17, SMCtest(
        rep(c(0, 1, 2, 4, 3, 1), 10), B = 9, method = "par"
    ))
    expect_output(printed <- withVisible(print(result)), "p-value bootstrap")
    expect_false(printed$visible)
    expect_identical(printed$value, result)
})

