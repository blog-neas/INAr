# Experimental functions for MINAR(p) models, with poisson innovations.

#' Generate MINAR(p) models with different innovations
#'
#' Experimental function
#'
#' @param n integer, number of observations, length of the series.
#' @param m integer, number of series, dimension of the process.
#' @param A_list vector, thinning parameters. The lenght of this vector defines the number of lags `p` of the MINAR(p) process.
#' @param lambdas vector, parameters of the innovation distribution.
#' @param inn character, innovation distribution. Default value is `"poi"`, alternative values are `"negbin"` for Negative Binomial, `"genpoi"` for Generalized Poisson and `"katz"` for the Katz family.
#' @param burnout integer, number of starting observations to discard. Set to 500 by default.
#'
#' @examples
#' # example
#' @export
genMINAR <- function(n, m, A_list, lambdas, inn="poi", burnout=500){
    check_integer(n, 1L)
    check_integer(m, 1L)
    check_integer(burnout)
    stopifnot(inn %in% c("poi"))
    s <- as.double(n) + burnout
    check_integer(s, 1L)
    stopifnot(is.list(A_list), length(A_list) > 0L)
    for (A in A_list) {
        stopifnot(is.matrix(A), is.numeric(A), all(dim(A) == m),
                  all(is.finite(A)), all(A >= 0 & A <= 1))
    }

    # Check for stationarity
    A_sum <- Reduce("+", A_list)
    rho <- max(Mod(eigen(A_sum)$values))
    A_mat <- do.call(cbind, A_list)
    if(rho >= 1){
        stop(paste("The resulting process is NOT stationary: specrtal radius =", round(rho, 3)))
    }

    stopifnot(length(lambdas) == m, all(is.finite(lambdas)), all(lambdas >= 0))
    resid_ <- matrix(0, nrow = s, ncol = m)
    for(j in seq_len(m)){
        resid_[,j] <- rpois(s, lambdas[j])
    }

    X <- MINARp_gen_cpp(resid_, A_mat)
    keep <- burnout + seq_len(n)
    X <- X[keep, , drop = FALSE]
    list(X = X, res = resid_[keep, , drop = FALSE], M = apply(X, 1, max))
}

# example
# n <- 1000
# m <- 3
# A1 <- matrix(c(0.3,0.1,0.2, 0.2,0.4,0.1, 0.1,0.2,0.3), nrow = m, byrow = TRUE)
# A2 <- matrix(c(0.1,0.05,0.1, 0.05,0.1,0.05, 0.1,0.05,0.1), nrow = m, byrow = TRUE)
# A_list <- list(A1, A2)
# lambdas <- c(2.5, 5, 1)
# set.seed(1234)
# sim_MINAR <- genMINAR(n, m, A_list, lambdas, inn = "poi", burnout = 500)
# sim_MINAR |> cor()
#
# x <- rpois(10000,2.5)
# y <- rpois(10000,5)
# z <- rpois(10000,1)
# RES <- cbind(x,y,z)
# A1 <- matrix(c(0.5,0,0,0,0.4,0,0,0,0.2),nrow=3,ncol=3)
# A2 <- matrix(c(0.2,0,0,0,0.3,0,0,0,0.4),nrow=3,ncol=3)
# A <- cbind(A1,A2)
# set.seed(1234)
# MINARp_gen_cpp(RES,A) |> cor()
# sim_MINAR <- genMINAR(10000, 3, list(A1,A2), c(2.5,5,1), inn = "poi", burnout = 500)
# sim_MINAR |> cor()



### DA INSERIRE SUCCESSIVAMENTE IN SCRIPT DEDICATO STIM MINAR
#' Yule-Walker for MINAR(p) alphas parameter estimation
#'
#' Experimental function
#'
#' @param X, matrix of m observed series
#' @param p, number of lags
#' @param inn, distribution of the innovation process
#' @param ..., additional parameters
#'
#' @importFrom stats acf
#' @importFrom stats var
#' @importFrom RcppML nnls
#'
#' @examples
#' # example
#'
#' @export
estimMYW <- function(X, p, inn = "poi", ...) {
    stopifnot(inn %in% c("poi","bvpoi"))

    X <- as.matrix(X)
    n <- nrow(X)
    m <- ncol(X)
    check_integer(p, 1L)
    stopifnot(p < n)

    # Media campionaria
    mu_hat <- colMeans(X)

    # Funzione per la covarianza campionaria a lag h
    Gamma_hat <- function(h) {
        X1 <- X[(h + 1):n, , drop = FALSE]
        X2 <- X[1:(n - h), , drop = FALSE]

        # calcolo scarti X1 - mu_hat e X2 - mu_hat per colonna
        X1c <- sweep(X1, 2, mu_hat)
        X2c <- sweep(X2, 2, mu_hat)

        t(X1c) %*% X2c / (n - h)
    }

    # Stima delle matrici Gamma(0), ..., Gamma(p)
    Gamma_list <- lapply(0:p, Gamma_hat)

    # Costruzione di Gamma = [Gamma(1) ... Gamma(p)]
    Gamma_mat <- do.call(cbind, Gamma_list[2:(p + 1)])

    # Costruzione della matrice Toeplitz a blocchi
    G_block <- matrix(0, nrow = m * p, ncol = m * p)

    for (i in 1:p) {
        for (j in 1:p) {
            # Cov(X[t-i], X[t-j]) = Gamma(j-i), with Gamma(-h) = t(Gamma(h)).
            block <- Gamma_list[[abs(i - j) + 1L]]
            G_block[((i - 1) * m + 1):(i * m),
                    ((j - 1) * m + 1):(j * m)] <- if (i > j) t(block) else block
        }
    }

    # Stima Yule-Walker
    A_hat <- Gamma_mat %*% solve(G_block)

    # Separazione delle matrici A_1, ..., A_p
    A_list <- vector("list", p)
    names(A_list) <- paste0("A", 1:p)

    # The generator indexes coefficients by source row and destination column.
    for (k in 1:p) {
        A_list[[k]] <- t(A_hat[, ((k - 1) * m + 1):(k * m), drop = FALSE])
    }

    # Stima lambda (innovazioni Poisson)
    if(inn == "poi") {
        stopifnot(length(mu_hat) == m)
        lambda_hat <- (diag(m) - t(Reduce("+", A_list))) %*% mu_hat
    } else if(inn == "bvpoi") {
        # check NON VA
        # a <- mu_hat[1] - A_list[[1]][1, ] %*% mu_hat
        # b <- mu_hat[2] - A_list[[1]][2, ] %*% mu_hat
        # c <- (var(X[, 1]) - A_list[[1]][1, ] %*% var(X)) + (var(X[, 2]) - A_list[[1]][2, ] %*% var(X)) - (cov(X[, 1], X[, 2]) - A_list[[1]][1, ] %*% cov(X))
        # lambda_hat <- c("a"=a,"b"=b,"c"=c)
    } else {
        stop("please specify one of the available distributions", call. = FALSE)
    }

    OUT <- list("alphas" = A_list,
                "lambdas" = as.vector(lambda_hat),
                "meanX" =  mu_hat, "varX" = apply(X,2,var)
    )
    return(OUT)
}


### DA INSERIRE SUCCESSIVAMENTE IN SCRIPT DEDICATO STIM MINAR
#' Maximum Likelihood for MINAR(p) parameter estimation
#'
#' Internal and EXPERIMENTAL function
#'
#' @param X, observed series
#' @param p, number of lags
#' @param inn, innovation distribution
#' @param control, list of control parameters for optim function
#'
#' @noRd
estimMCML <- function(X, p, inn, control = list()) {
    stopifnot(p==1)
    stopifnot(inn == "poi")

    if (is.null(control$init)){
        YW <- estimMYW(X, p, inn = inn)
        A0 <- YW$alphas[[1]]
        lambda0 <- YW$lambdas
        theta0 <- c(as.vector(A0), lambda0)
    }else{
        theta0 <- control$init
    }

    # starting parameter estimation via Yule-Walker
    if(p == 1 & inn == "poi"){
        opt <- optim(theta0, minar1_poi_ml, data = X, method = "BFGS", control = control) #, hessian = hessian)
        theta_hat <- opt$par
        A_hat <- matrix(theta_hat[1:(ncol(X)^2)], nrow = ncol(X))
        lambda_hat <- theta_hat[(ncol(X)^2 + 1):length(theta_hat)]
    }

    OUT <- list("alphas" = A_hat,
                "lambdas" = lambda_hat,
                "meanX" = colMeans(X), "varX" = apply(X,2,var)
                )
    return(OUT)
}


#' CML estimation of MINAR(1) Poisson model
#'
#' This function performs maximum likelihood estimation for the MINAR(1) Poisson model.
#'
#' @param data the observed time series
#' @param theta the parameters to be estimated
#'
#' @return the negative log-likelihood value
#'
#' @noRd
minar1_poi_ml <- function(data, theta) {
    # UNDER DEVELOPMENT
}

# example on the use of estimMYW
# set.seed(123)
# X <- matrix(rpois(10000000*3, lambda = 5), ncol = 3)
# estimMYW(X, p = 1, inn = "poi")
