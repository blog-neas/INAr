#' Conditional Nonnegative Least Squares for INAR(p) parameter estimation
#'
#' Internal function
#'
#' @param x vector, observed series
#' @param p integer, number of lags
#'
#' @importFrom stats var
#' @importFrom RcppML nnls
#'
#' @details
#' Reference alla procedura
#' @references
#'   \insertAllCited{}
#' @noRd
estimCLS <- function(X, p, inn) {
    n <- length(X)

    Yreg <- X[(p+1):n]
    Xreg <- lagmat(X,p)

    ## nnls::nnls
    # mod <- nnls(Xreg, Yreg)
    # alphas <- mod$x[-1]
    # attr(alphas, "names") <- paste0("a",1:p)
    #
    # mINN <- mod$x[1]
    # vINN <- mod$deviance/(n-(p+1))

    ## RcppML::nnls
    mod <- nnls(crossprod(Xreg), crossprod(Xreg, Yreg))

    alphas <- mod[-1]
    check_thinning(alphas)
    attr(alphas, "names") <- paste0("a",1:p)

    mINN <- mod[1] # media innovazioni = termine noto

    # OLD, MA ERRATO, VARIANCE INNOVAZIONI != VARIANCE RESIDUI
    # vINN <- sum((Yreg - Xreg%*%mod)^2)/(n-(p+1))


    # residui
    res <- as.numeric(Yreg - Xreg %*% mod)

    # var dei residui != var. innovazioni
    res_var <- mean(res^2)
    lag_means <- colMeans(Xreg[, -1, drop = FALSE]) # ottengo stima medie dei thinning laggati
    thinning_var <- sum(alphas * (1 - alphas) * lag_means)

    vINN <- res_var - thinning_var

    if(!is.finite(vINN) || vINN <= 0){
        stop("Estimated innovation variance must be finite and
             strictly positive.")
    }
    if(inn == "negbin" && (!is.finite(mINN) || vINN <= mINN)){
        stop("Negative-binomial innovations require estimated variance to be
             finite and strictly greater than the estimated mean.")
    }

    # momento terzo corretto
    m3INN <- mean((res - mean(res))^3) - sum(alphas * (1 - alphas) * (1 - 2 * alphas) * lag_means)
    par <- getPAR(mINN, vINN, m3INN, inn)

    # if(inn == "poi"){
    #     par <- c("lambda" = mINN)
    # }else if(inn == "negbin"){
    #     # CHECK!
    #     diffvarmu <- abs(vINN - mINN)
    #     gamma <- (mINN^2)/diffvarmu
    #     pi <- diffvarmu/vINN
    #
    #     par <- c("gamma" = gamma, "pi" = pi)
    # }else if(inn == "genpoi"){
    #     kappa <- 1 - sqrt(mINN/vINN)
    #     lambda <- mINN*sqrt(mINN/vINN)
    #
    #     par <- c("lambda" = lambda, "kappa" = kappa)
    # }else if(inn == "katz"){
    #     # TO DO
    # }else{
    #     stop("Innovation distribution not implemented yet.")
    # }

#     additional output:
    r <- acf(X, lag.max = p, plot = FALSE)$acf[2:(p+1)]
    R <- YW_cpp(r)

    OUT <- list("alphas" = alphas,
                "par" = par,
                "R" = R,
                "meanX" = mean(X), "varX" = var(X), "m3X" = mean((X-mean(X))^3),
                "mINN" = mINN, "vINN" = vINN, "m3INN" = m3INN
                )
    return(OUT)
}

