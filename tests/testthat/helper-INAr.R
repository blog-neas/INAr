# Shared helpers use only R base/recommended packages and declared dependencies.
inar_internal <- function(name) getFromNamespace(name, "INAr")

inar_with_seed <- function(seed, code) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
        if (had_seed) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    })
    set.seed(seed)
    force(code)
}

# Independent, scalar R implementation of binomial thinning.
inar_reference_process <- function(innovations, alphas) {
    x <- as.numeric(innovations)
    p <- length(alphas)
    if (length(x) > p) {
        for (tt in seq.int(p + 1L, length(x))) {
            survivors <- 0
            for (j in seq_len(p)) {
                survivors <- survivors + stats::rbinom(1L, x[tt - j], alphas[j])
            }
            x[tt] <- innovations[tt] + survivors
        }
    }
    x
}

inar_fixture <- function(n = 1500L, alphas = 0.4, lambda = 2, seed = 942L) {
    inar_with_seed(seed, {
        burn <- 300L
        innovations <- stats::rpois(n + burn, lambda)
        x <- inar_reference_process(innovations, alphas)
        x[seq.int(burn + 1L, length(x))]
    })
}

inar_model <- function(alphas = c(0.4, 0.2), inn = "poi",
                       par = c(lambda = 2), mINN = 2, vINN = 2) {
    structure(list(
        data = c(2, 4, 1, 3, 5, 2),
        alphas = alphas, inn = inn, par = par, mINN = mINN, vINN = vINN,
        call = quote(INAR(example_data, p = 2))
    ), class = "INAR")
}

inar_expect_counts <- function(x, n) {
    expect_length(x, n)
    expect_true(is.numeric(x))
    expect_true(all(is.finite(x)))
    expect_true(all(x >= 0 & x == floor(x)))
}

inar_expect_htest <- function(x) {
    expect_s3_class(x, "INARtest")
    expect_length(x$statistic, 1L)
    expect_true(is.finite(unname(x$statistic)))
    expect_length(x$p.value, 1L)
    expect_true(is.finite(x$p.value) && x$p.value >= 0 && x$p.value <= 1)
}

inar_with_graphics <- function(code) {
    grDevices::pdf(file = NULL)
    device <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(which = device), add = TRUE)
    force(code)
}

# Third-moment reference expands the lag tensor explicitly. It does not use
# the implementation's moment of a weighted sum.
inar_reference_moments <- function(x, alphas, R) {
    p <- length(alphas)
    mu <- mean(x)
    variance <- stats::var(x) # n - 1, by design
    third <- mean((x - mu)^3)
    tt <- seq.int(p + 1L, length(x))
    lagged <- matrix(0, nrow = length(tt), ncol = p)
    for (j in seq_len(p)) lagged[, j] <- x[tt - j]
    centered <- sweep(lagged, 2L, colMeans(lagged))
    third_sum <- 0
    covariance <- 0
    quadratic <- 0
    for (i in seq_len(p)) {
        for (j in seq_len(p)) {
            quadratic <- quadratic + alphas[i] * alphas[j] * R[i, j]
            covariance <- covariance +
                variance * alphas[i] * alphas[j] * (1 - alphas[j]) * R[i, j]
            for (k in seq_len(p)) {
                third_sum <- third_sum + alphas[i] * alphas[j] * alphas[k] *
                    mean(centered[, i] * centered[, j] * centered[, k])
            }
        }
    }
    list(
        mINN = (1 - sum(alphas)) * mu,
        vINN = (1 - quadratic) * variance -
            mu * sum(alphas * (1 - alphas)),
        m3INN = third - third_sum - 3 * covariance -
            mu * sum(alphas * (1 - alphas) * (1 - 2 * alphas))
    )
}

# Run potentially unbounded native code in a separate R process. No callr
# dependency is needed. All files are temporary and removed on return.
inar_isolated <- function(code, data = list(), timeout = 15L) {
    expr <- substitute(code)
    if (.Platform$OS.type != "windows") {
        # A SIGTERM-based timeout is insufficient for C++ loops that never
        # check R's interrupt flag. A forked worker can be killed with SIGKILL.
        worker <- parallel::mcparallel({
            env <- list2env(data, parent = globalenv())
            tryCatch(list(value = eval(expr, env), error = NULL),
                     error = function(e) list(value = NULL, error = conditionMessage(e)))
        }, mc.set.seed = FALSE, silent = TRUE)
        collected <- FALSE
        on.exit({
            if (!collected) {
                tools::pskill(worker$pid, signal = 9L)
                suppressWarnings(parallel::mccollect(worker))
            }
        }, add = TRUE)
        started <- proc.time()[["elapsed"]]
        repeat {
            result <- parallel::mccollect(worker, wait = FALSE)
            if (!is.null(result)) {
                collected <- TRUE
                value <- result[[1L]]
                if (inherits(value, "try-error")) {
                    return(list(value = NULL, error = as.character(value),
                                status = 1L, timed_out = FALSE, log = as.character(value)))
                }
                return(c(value, list(status = 0L, timed_out = FALSE, log = "")))
            }
            if (proc.time()[["elapsed"]] - started >= timeout) {
                return(list(value = NULL, error = NULL, status = 124L,
                            timed_out = TRUE, log = "Worker exceeded its time budget."))
            }
            Sys.sleep(0.05)
        }
    }
    dir <- tempfile("inar-isolated-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    input <- file.path(dir, "input.rds")
    output <- file.path(dir, "output.rds")
    log <- file.path(dir, "worker.log")
    script <- file.path(dir, "worker.R")
    saveRDS(list(expr = expr, data = data, libpaths = .libPaths()), input)
    writeLines(c(
        "args <- commandArgs(trailingOnly = TRUE)",
        "context <- readRDS(args[1L])",
        ".libPaths(context$libpaths)",
        "suppressPackageStartupMessages(library(INAr))",
        "env <- list2env(context$data, parent = globalenv())",
        "result <- tryCatch(",
        "    list(value = eval(context$expr, env), error = NULL),",
        "    error = function(e) list(value = NULL, error = conditionMessage(e)))",
        "saveRDS(result, args[2L])"
    ), script)
    exe <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    status <- withCallingHandlers(
        system2(exe, c("--vanilla", shQuote(script), shQuote(input), shQuote(output)),
                stdout = log, stderr = log, timeout = timeout),
        warning = function(w) {
            if (grepl("timed out", conditionMessage(w), ignore.case = TRUE))
                invokeRestart("muffleWarning")
        }
    )
    transcript <- if (file.exists(log)) paste(readLines(log, warn = FALSE), collapse = "\n") else ""
    result <- if (file.exists(output)) readRDS(output) else list(value = NULL, error = NULL)
    c(result, list(status = status, timed_out = identical(as.integer(status), 124L),
                   log = transcript))
}

