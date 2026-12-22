# A[h, j] thins source h into destination j, matching the generator API.
minar_reference_process <- function(innovations, A) {
    x <- innovations
    p <- length(A)
    m <- ncol(x)
    for (tt in seq.int(p + 1L, nrow(x))) {
        for (j in seq_len(m)) {
            survivors <- 0
            for (k in seq_len(p)) {
                for (h in seq_len(m)) {
                    survivors <- survivors +
                        stats::rbinom(1, x[tt - k, h], A[[k]][h, j])
                }
            }
            x[tt, j] <- innovations[tt, j] + survivors
        }
    }
    x
}

test_that("MINAR thinning preserves the lag and source/destination order", {
    innovations <- matrix(rep(c(0, 2, 1, 4, 3), 20), ncol = 2)
    A <- list(matrix(c(0.2, 0.1, 0.35, 0.15), 2),
              matrix(c(0.05, 0.1, 0, 0.05), 2))
    expected <- inar_with_seed(88, minar_reference_process(innovations, A))
    actual <- inar_with_seed(88, inar_internal("MINARp_gen_cpp")(
        innovations, do.call(cbind, A)
    ))
    expect_equal(actual, expected)
    expect_equal(actual[1:2, ], innovations[1:2, ])
})

test_that("zero-thinning MINAR observations equal their innovations", {
    result <- inar_with_seed(19, genMINAR(
        n = 30, m = 2, A_list = list(matrix(0, 2, 2)),
        lambdas = c(1, 3), burnout = 5
    ))
    expect_equal(dim(result$X), c(30L, 2L))
    expect_equal(result$X, result$res)
    expect_equal(result$M, apply(result$X, 1, max))
    inar_expect_counts(as.numeric(result$X), 60)
})

test_that("one-dimensional MINAR retains its matrix shape", {
    result <- inar_with_seed(19, genMINAR(
        n = 10, m = 1, A_list = list(matrix(0.2, 1, 1)),
        lambdas = 2, burnout = 5
    ))
    expect_equal(dim(result$X), c(10L, 1L))
    expect_equal(dim(result$res), c(10L, 1L))
    expect_length(result$M, 10)
})

test_that("multivariate YW innovation means respect the thinning orientation", {
    A <- matrix(c(0.25, 0.05, 0.3, 0.15), 2)
    x <- inar_with_seed(64, {
        innovations <- cbind(stats::rpois(3300, 1), stats::rpois(3300, 3))
        minar_reference_process(innovations, list(A))[301:3300, ]
    })
    result <- estimMYW(x, p = 1)
    expect_length(result$alphas, 1)
    expect_equal(dim(result$alphas[[1]]), c(2L, 2L))
    expect_true(all(is.finite(result$alphas[[1]])))
    expected <- drop((diag(2) - t(result$alphas[[1]])) %*% colMeans(x))
    expect_equal(result$lambdas, expected, tolerance = 1e-12)
})

