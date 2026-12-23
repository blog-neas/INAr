#' Perform Sun-McCabe INAR(1) tests.
#'
#' @param X vector, the observed series of counts.
#' @param scoretype character, the score test specification to be used in the test. The options are "poi", "negbin", "genpoi" and "katz".
#' @param B integer, the number of bootstrap samples to be generated. The default value is 0, corresponding to no bootstrap samples.
#' @param method character, the type of test to be performed, the alternatives are "par" or "semipar".
#' @param saveboot logical, if TRUE the bootstrap replicates are saved in the output object (only if B > 0).
#' @param inn Optional alias for `scoretype`. If both are supplied they must agree.
#' @param project_gp For parametric generalized Poisson bootstrap, project
#'   inadmissible moment estimates onto the admissible region. Set to `FALSE`
#'   to reject them instead.
#' @return An object of class `INARtest`.
#'
#' @details
#' The function performs the Sun-McCabe (SMC) tests for the INAR(1) model.
#' It is possible to run an exact (B = 0) or a bootstrap (B > 0) test.
#' SMC tests are based on Poisson, negative binomial and generalized Poisson
#' distributions, in all the considered cases, both parametric and semiparametric
#' methods are available.
#' @examples
#' # ....... examples .....
#' # SMCtest(X = rpois(100,2), type = "semiparametric", B = 0)
#'
#' @export
SMCtest <- function(X, scoretype = "poi", B = 0, method = NA, saveboot = FALSE,
                    inn = NULL, project_gp = TRUE){
    check_series(X)
    check_integer(B)
    if (!is.null(inn)) {
        if (!missing(scoretype) && !identical(scoretype, inn))
            stop("'inn' and 'scoretype' must agree.")
        scoretype <- inn
    }
    stopifnot(length(scoretype) == 1L, scoretype %in% info_inn$inn[which(info_inn$smc)],
              length(method) == 1L, is.na(method) || method %in% c("par","semipar"),
              is.logical(project_gp), length(project_gp) == 1L, !is.na(project_gp))
    if(B > 0 && is.na(method)) stop("Specify the method: 'par' or 'semipar'")
    if(scoretype == "negbin" && var(X) <= mean(X)){
        stop("Underdispersion detected: Negative Binomial test not applicable (var <= mean).\n Try switching to generalized Poisson distribution.");
    }

    OUT <- get_info(list(
        test = "smc",
        inn = scoretype,
        method = method,
        B = B
    ))

    OUT$data.name = deparse1(substitute(X)) # deparse(args(X))

    smc_est <- SMC_Cpp(X, OUT$inn_num)
    if (!all(is.finite(smc_est))) stop("The observed SMC statistic is undefined.")
    OUT$statistic <- c(S = smc_est[1])
    OUT$p.value <- smc_est[2]

    if(B > 0){
        # perform bootstrap test
        if(method == "par"){
            smc_boot <- SMC_parBOOT_Cpp(X, B, OUT$inn_num, project_gp = project_gp)
        }else if(method == "semipar"){
            smc_boot <- SMC_semiparBOOT_Cpp(X, B, OUT$inn_num)
        }else{
            stop("Specify a correct test type: 'par' or 'semipar'")
        }


        if (!all(is.finite(smc_boot))) stop("Undefined SMC bootstrap statistics.")
        OUT$statistic.boot <- c(Sb = mean(smc_boot))
        # Boot diagnostic
        # OUT$mean.boot <- c(mean_Sb = mean(smc_boot))
        # OUT$sd.boot <- c(sd_Sb = sd(smc_boot))

        # OUT$p.value.boot <- mean(abs(smc_boot) > abs(smc_est[1]), na.rm = TRUE)
        OUT$p.value.boot <- (1 + sum(smc_boot >= smc_est[1]))/(length(smc_boot) + 1)

        # add Boot results to OUT
        if(saveboot) OUT$bootvec <- smc_boot
    }

    return(OUT)
}

# example usage:
# SMCtest(rpois(1000,2), inn = "poi", B = 0)
# SMCtest(rpois(1000,2), inn = "katz", B = 0)
# SMCtest(rpois(1000,2), inn = "negbin", B = 0, method = "semipar")


#' Perform the over(under)-Dispersion Index test for the INAR(1) (Weiss et al, 2019)
#'
#' @param X vector, a series of counts.
#' @return ........
#'
#' @details
#' The function performs the zero inflation test for the INAR(1) model.
#' @importFrom stats pnorm
#' @examples
#' # ....... examples .....
#' # DItest(X = rpois(100,2))
#'
#' @export
DItest <- function(X){ # , inn = "poi"
    check_series(X)

    n <- length(X)
    est <- estimYW(X, p = 1)
    alpha <- abs(est$alphas)

    # sotto H0 ho sqrt(T)*(Id - 1)/s --> N(0,1)
    stderr <- sqrt(2 * (1 + alpha^2)/(1 - alpha^2))
    DIstat <- sqrt(n)*(est$varX / est$meanX - 1)/stderr

    pval <- 2 * (1 - pnorm(abs(DIstat)))

    OUT <- get_info(list(
        data.name = deparse1(substitute(X)),
        test = "di",
        statistic = c(S = unname(DIstat)),
        parameter = c("a1" = unname(alpha)),
        p.value = pval,
        method = NA,
        B = 0
    ))

    return(OUT)
}

# DItest(rpois(1000,2))
# DItest(genINAR(1000,a = 0.5, par = 2,inn = "poi")$X)
# DItest(genINAR(1000,a = 0.5, par = c(2,0.7),inn = "negbin")$X)


#' Perform the zero inflation test for the INAR(1) (Weiss et al, 2019)
#'
#' @param X vector, a series.
#' @param type character, one of the possible zero inflation tests, ... ("pv") or ... ("vdb").
#' @return ........
#'
#' @details
#' The function performs the zero inflation test for the INAR(1) model.
#' @importFrom stats pnorm
#' @examples
#' # ....... examples .....
#' # ZItest(X = rpois(100,2))
#'
#' @export
ZItest <- function(X,type = "pv"){ # , inn = "poi"
    stopifnot(type %in% c("pv","vdb"))
    check_series(X)
    # stopifnot(inn %in% info_inn$inn)

    n <- length(X)
    est <- estimYW(X, p = 1)
    alpha <- abs(est$alphas)
    p0 <- sum(X == 0) / n

    if(type == "pv"){
        ser1 <- series_varpv(est$meanX, alpha)
        se_pv <- sqrt((exp(est$meanX) - 1)/(est$meanX^2) - (1/est$meanX)*((1 + alpha)/(1 - alpha)) + (2/est$meanX^2)*ser1)
        ZIpv <- sqrt(n)*((1 + (log(p0)/est$meanX))/se_pv)
        stat <- ZIpv
        pval <- 2*(1 - pnorm(abs(ZIpv)))
    }else if(type == "vdb"){
        ser1 <- series_varpv(est$meanX, alpha)
        se_vdb <- sqrt(exp(est$meanX) - 1 - est$meanX*((1+alpha)/(1-alpha)) + 2*ser1)
        ZIvdb <- sqrt(n)*((p0*exp(est$meanX) - 1)/se_vdb)
        stat <- ZIvdb
        pval <- 2*(1 - pnorm(abs(ZIvdb)))
    }

    OUT <- get_info(list(
        data.name = deparse1(substitute(X)),
        test = paste("zi",type,sep="_"),
        statistic = c(S = unname(stat)),
        p.value = pval,
        parameter = c("a1" = unname(alpha)),
        inn = "none",
        method = NA,
        B = 0
    ))

    return(OUT)
}

# ZItest(rpois(1000,2),"pv")
# ZItest(rpois(1000,2),"vdb")
#
# ZItest(genINAR(1000,a = 0.5, par = 2,inn = "poisson")$X,"pv")
# ZItest(genINAR(1000,a = 0.5, par = 2,inn = "poisson")$X,"vdb")
# ZItest(genINAR(1000,a = 0.5, par = c(2,0.7),inn = "negbin")$X,"pv")
# ZItest(genINAR(1000,a = 0.5, par = c(2,0.7),inn = "negbin")$X,"vdb")


#
#' Joint test for zero-inflation and dispersion for the INAR(1) (Weiss et al, 2019)
#'
#' @param X vector, a series.
#' @param type character, one of the possible zero inflation tests, ... ("pv") or ... ("vdb").
#' @return ........
#'
#' @details
#' The function performs the zero inflation test for the INAR(1) model.
#' @importFrom stats pchisq
#' @examples
#' # ....... examples .....
#' # ZIDItest(X = rpois(100,2))
#'
#' @export
ZIDItest <- function(X, type = "pv"){
    stopifnot(type %in% c("pv","vdb"))
    check_series(X)
    # stopifnot(inn %in% info_inn$inn)

    n <- length(X)
    est <- estimYW(X, p = 1)
    alpha <- abs(est$alphas)
    p0 <- sum(X == 0) / n
    ser1 <- series_varpv(est$meanX, alpha)

    DIc <- est$varX / est$meanX - 1
    Sigma <- matrix(0,2,2)
    if(type == "pv"){
        var_pv <-(exp(est$meanX) - 1)/(est$meanX^2) - (1/est$meanX)*((1 + alpha)/(1 - alpha)) + (2/est$meanX^2)*ser1
        Sigma[1,1] <- var_pv
        Sigma[1,2] <- (1 + alpha^2)/(1 - alpha^2)
        ZIc <- 1 + log(p0)/est$meanX
    }else if(type == "vdb"){
        var_vdb <- exp(est$meanX) - 1 - est$meanX*((1+alpha)/(1-alpha)) + 2*ser1
        Sigma[1,1] <- var_vdb
        Sigma[1,2] <- est$meanX*((1 + alpha^2)/(1 - alpha^2))
        ZIc <- p0*exp(est$meanX) - 1
    }
    Sigma[2,1] <- Sigma[1,2]
    Sigma[2,2] <- 2 * (1 + alpha^2)/(1 - alpha^2)

    Ic <- matrix(c(ZIc, DIc), ncol = 1)
    stat <- n*t(Ic)%*%solve(Sigma)%*%Ic
    pval <- 1 - pchisq(stat, df = 2)

    OUT <- get_info(list(
        data.name = deparse1(substitute(X)),
        test = paste("zidi",type,sep="_"),
        statistic = c(S = stat),
        p.value = pval,
        parameter = c("a1" = unname(alpha)),
        inn = "none",
        method = NA,
        B = 0
    ))

    return(OUT)
}



#' Poissonity test for the presence of P-INAR(1) models based on the comparison of the  parametric and semiparametric bootstrap distributions of the SMC statistic.
#' Experimental function, the test statistic is not well-posed, TO DO FROM SCRATCH!
#'
#' @param X vector, a series.
#' @param B1 integer, the number of bootstrap samples to be generated in the first step of the test.
#' @param B2 integer, the number of bootstrap samples to be generated in the second
#' @param inn character, the innovation distribution to be used in the test. The options are "poi", "negbin" and "genpoi".
#' @param saveboot logical, if TRUE the bootstrap replicates are saved in the output object (only if B1 > 0 and B2 > 0).
#'
#' @return ........
#'
#' @importFrom stats ks.test
#' @details
#' This function performs the Sun-McCabe (SMC) test for the presence of P-INAR(1) models.
#' The test is based on a double bootstrap procedure, where:
#'   - in the first step B1 bootstrap samples are generated under the null hypothesis of a P-INAR(1) model,
#'   - in the second step B2 bootstrap samples are generated under the alternative hypothesis of a general INAR(1) model.
#' The test statistic is computed performing KS tests between the distribution of the test statistic under the null and the alternative hypothesis, obtained from the two bootstrap steps.
#' @examples
#' # ....... examples .....
#' # IPtest(X = rpois(100,2), B1 = 399, B2 = 99, inn = "poi")
#'
#' @export
IPtest <- function(X, B1 = 399, B2 = 399, inn = "poi", saveboot = FALSE) {
    check_series(X)
    check_integer(B1, 1L)
    check_integer(B2, 2L)

    OUT <- get_info(list(
        test = "ip",
        inn = inn,
        method = NA,
        B = c(B1,B2)
        ))
    OUT$data.name = deparse1(substitute(X))

    smc_est <- SMC_Cpp(X, OUT$inn_num)
    if (!all(is.finite(smc_est))) stop("The observed SMC statistic is undefined.")
    OUT$statistic <- c(S = smc_est[1])
    OUT$p.value <- smc_est[2]

    Sdb <- SMC_doubleBOOT_Cpp(X,B1, B2, OUT$inn_num)
    if (!all(is.finite(Sdb$z))) stop("Undefined double bootstrap statistics.")
    OUT$statistic.boot <- c(Sb = mean(Sdb$z))
    # EXPERIMENTAL: the test statistic is not well-posed, TO DO FROM SCRATCH!
    OUT$p.value.boot <- mean(abs(Sdb$z) > abs(smc_est[1]), na.rm = TRUE)
    # if(saveboot) OUT$bootvec <- Sdb

    # OUT$statistic <- c("mean(D)" = mean(apply(Sb$S_comb, 1, function(x)suppressWarnings(ks.test(x,Sb$s1)$stat))))
    # OUT$p.value <- mean(apply(Sb$S_comb, 1, function(x)suppressWarnings(ks.test(x,Sb$s1)$p.value)) < 0.05)
    #
    # the test statistic is not well-posed, TO DO!
    # add Boot results to OUT
    # OUT$statistic.boot <- c(Sb = mean(smc_boot))
    # OUT$p.value.boot <- mean(abs(smc_boot) > abs(smc_est[1]), na.rm = TRUE)
    # if(saveboot) OUT$bootvec <- smc_boot

     if(saveboot) OUT$bootvec <- list("z" = Sdb$z,"s1" = Sdb$s1,"s2" = Sdb$S_comb)
     return(OUT)
}

# ZIDItest(rpois(1000,2),"pv")
# ZIDItest(rpois(1000,2),"vdb")
#
# ZIDItest(genINAR(1000,a = 0.5, par = 2,inn = "poisson")$X,"pv")
# ZIDItest(genINAR(1000,a = 0.5, par = 2,inn = "poisson")$X,"vdb")
# ZIDItest(genINAR(1000,a = 0.5, par = c(2,0.9),inn = "negbin")$X,"pv")
# ZIDItest(genINAR(1000,a = 0.5, par = c(2,0.1),inn = "negbin")$X,"vdb")
#
# IPtest(X = rpois(1000,2), B1 = 399, B2 = 99, inn = "poi")
# IPtest(X = rnbinom(1000,21,0.5), B1 = 399, B2 = 99, inn = "poi")
# IPtest(X = genINAR(1000,0.4,2,"poi")$X, B1 = 399, B2 = 99, inn = "poi")
# IPtest(X = genINAR(1000,0.4,c(2,0.5),"negbin")$X, B1 = 399, B2 = 99, inn = "poi")
# IPtest(X = genINAR(1000,0.4,c(2,0.5),"bin")$X, B1 = 399, B2 = 99, inn = "poi")

#' Perform Harris-McCabe INAR(1) test.
#'
#' @param X vector, the observed series of counts.
#' @param B integer, the number of bootstrap samples to be generated.
#' @param saveboot logical, if TRUE the bootstrap replicates are saved in the output object (only if B > 0).
#' The default value is 0, corresponding to no bootstrap samples.
#' @return A number.
#'
#' @details
#' The function performs the Harris-McCabe (HMC) tests for the INAR
#' model. It is possible to perform the exact test using the original data (B=0)
#' or using bootstrap samples (B > 0).
#' @examples
#' # ....... examples .....
#' # HMCtest(X = rpois(100,2), B = 0)
#'
#' @export
HMCtest <- function(X, B = 0, saveboot = FALSE){
    check_series(X)
    check_integer(B)

    OUT <- get_info(list(
        test = "hmc",
        inn = "none",
        method = NA,
        B = B
    ))

    OUT$data.name = deparse1(substitute(X)) # deparse(args(X))

    hmc_est <- HMC_Cpp(X)
    if (!all(is.finite(hmc_est))) stop("The observed HMC statistic is undefined.")
    OUT$statistic <- c(S = hmc_est[1])
    OUT$p.value <- hmc_est[2]

    if(B > 0){
        hmc_boot <- HMC_BOOT_Cpp(X, B)
        if (!all(is.finite(hmc_boot))) stop("Undefined HMC bootstrap statistics.")


        # DA CAMBIARE SIA QUI CHE IN PRINT
        OUT$statistic.boot <- c(Sb = mean(hmc_boot))
        # Boot diagnostic
        # OUT$mean.boot <- c(mean_Sb = mean(hmc_boot))
        # OUT$sd.boot <- c(sd_Sb = sd(hmc_boot))

        # OUT$p.value.boot <- mean(abs(hmc_boot) > abs(hmc_est[1]), na.rm = TRUE)
        OUT$p.value.boot <- (1 + sum(hmc_boot >= hmc_est[1]))/(length(hmc_boot) + 1)

        # add Boot results to OUT
        if(saveboot) OUT$bootvec <- hmc_boot
    }

    return(OUT)
}


# HMCtest(rpois(1000,2), B = 0)
# HMCtest(rpois(1000,2), B = 399)
