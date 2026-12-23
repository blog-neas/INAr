#include <Rcpp.h>
#include "GeneralizedPoisson.h"
#include <algorithm>
#include <cmath>
#include <string>

using namespace Rcpp;


// [[Rcpp::export]]
NumericVector getKatzParameters(double mINN, double vINN, double tol = 1e-10) {

    if(vINN <= 0 || mINN < 0 || !R_FINITE(mINN) || !R_FINITE(vINN)){
        stop("Positive finite innovation moments are required.");
    }

    if (!R_FINITE(tol) || tol < 0) {
        stop("tol must be positive and non-negative.");
    }

    // Caso generale: suppongo b > 0
    double a = mINN * (mINN / vINN);
    double b = 1.0 - mINN / vINN;

    if (std::abs(b) <= tol) {
        // Limite Poisson, coerente con il trattamento in rkatz().
        a = mINN;
        b = 0.0;

    } else if (b < 0.0) {
        // Caso binomiale: il supporto deve essere intero.
        const double m_raw = mINN / (1.0 - vINN / mINN);

        const double m = std::max(
            std::round(m_raw),
            std::floor(mINN) + 1.0
        );

        // Mantiene esattamente la media richiesta.
        const double p = mINN / m;

        if (!R_FINITE(m) || !(p > 0.0 && p < 1.0)) {
            stop("Invalid binomial projection.");
        }

        // correggo a e b rispetto ad m intero
        b = -p / (1.0 - p);
        a = -m * b;

        // Controllo coerente con quello effettuato da rkatz().
        const double size = -a / b;
        if (!R_FINITE(size) || std::abs(size - R::fround(size, 0.0)) > tol) {
            stop("Projected Katz support fails the numerical integer check.");
        }
    }

    return NumericVector::create(
        _["a"] = a,
        _["b"] = b
    );
}



// [[Rcpp::export]]
NumericVector getPAR_cpp(double mINN, double vINN,  double m3INN, std::string inn, double tol = 1e-10) {
    if (!R_FINITE(mINN) || !R_FINITE(vINN) || mINN <= 0 || vINN <= 0) {
        stop("Innovation mean and variance must be finite and positive.");
    }

    if (!R_FINITE(tol) || tol < 0) {
        stop("tol must be positive and non-negative.");
    }

    // // casi degeneri con mINN == 0
    // if(mINN == 0){
    //     if (inn == "poi") {
    //         return NumericVector::create(_["lambda"] = 0);
    //     } else if (inn == "negbin") {
    //         return NumericVector::create(_["gamma"] = 0, _["pi"] = 0);
    //     } else if (inn == "genpoi") {
    //         return NumericVector::create(_["lambda"] = 0, _["kappa"] = 1);
    //     } else if (inn == "katz") {
    //         return NumericVector::create(_["a"] = 0, _["b"] = 0);
    //     } else if (inn == "zip") {
    //         return NumericVector::create(_["lambda"] = 0, _["sigma"] = 1);
    //     } else {
    //         stop("Innovation distribution not implemented.");
    //     }
    // }

    // se non c'è presenza INAR, allora mINN = mX e vINN = vX
    // ma questo va impostato direttamente nell'input
    // o al più va specificato il caso "degenere" in getMINN()

    if (inn == "poi") {
        return NumericVector::create(_["lambda"] = mINN);
    } else if (inn == "negbin") {
        if (vINN <= mINN) {
            stop("Negative binomial moments require variance > mean (overdispersion).");
        }

        const double gamma = mINN*(mINN/(vINN - mINN));
        const double pi = mINN/vINN;
        // double pi_compl = 1 - pi; // R parametrization

        // return NumericVector::create(_["gamma"] = gamma, _["pi"] = pi_compl);
        return NumericVector::create(_["gamma"] = gamma, _["pi"] = pi);
    } else if (inn == "genpoi") {

        inar::GeneralizedPoisson gp;
        gp.fit(mINN, vINN, false);
        return NumericVector::create(_["lambda"] = gp.lambda, _["kappa"] = gp.kappa);
    } else if (inn == "katz") {
        return getKatzParameters(mINN, vINN, tol);
    } else if (inn == "zip") {
        if (vINN < mINN) stop("ZIP moments require variance >= mean.");
        const double lambda = mINN + (vINN/mINN - 1.0);
        const double sigma = 1.0 - mINN/lambda;

        return NumericVector::create(_["lambda"] = lambda, _["sigma"] = sigma);
    } else if (inn == "zinb") {

        if (!R_FINITE(m3INN)) {
            stop("A finite central third moment is required for ZINB.");
        }

        const double f2 = vINN + mINN * (mINN - 1.0);

        const double f3 = m3INN + 3.0 * (mINN - 1.0) * vINN + mINN * (mINN - 1.0) * (mINN - 2.0);

        if (!R_FINITE(f2) || !R_FINITE(f3) ||
            f2 <= 0.0 || f3 <= 0.0) {
            stop("Moments incompatible with a non-degenerate ZINB.");
        }
        // p = 1/(1+b-a); gamma = (2a-b)/(b-a); nu = 1 - m/(2a-b)

        const double a = f2 / mINN;
        const double b = f3 / f2;

        const double gamma = (2.0 * a - b) / (b - a);
        const double pi = 1.0 / (1.0 + b - a);
        double nu = 1.0 - mINN / (2.0 * a - b);

        if (!R_FINITE(gamma) || !R_FINITE(pi) || !R_FINITE(nu) ||
            gamma <= 0.0 || !(pi > 0.0 && pi < 1.0) ||
            nu < -tol || nu >= 1.0) {
            stop("Estimated ZINB parameters are not admissible.");
        }

        // pulisce piccoli errori numerici di approx vicino a zero.
        if (nu < 0.0) nu = 0.0;
        return NumericVector::create(_["gamma"] = gamma, _["pi"] = pi, _["nu"] = nu);
    } else if (inn == "bin") {
        if (vINN >= mINN) stop("Binomial moments require variance < mean.");
        const double n_raw = mINN / (1.0 - vINN / mINN);
        const double n = std::max(std::round(n_raw), std::floor(mINN) + 1.0);
        const double p = mINN / n;
        if (!R_FINITE(n) || !(p > 0.0 && p < 1.0)) {
            Rcpp::stop("Invalid binomial moment projection.");
        }
        return NumericVector::create(_["n"] = n, _["p"] = p);
    } else if (inn == "geom") {
        // CHECK
        return NumericVector::create(
            _["pi"] = 1.0 / (1.0 + mINN)
        );
        } else if (inn == "dpoi") {
        // to do
        // Conversione approssimata, come nell'approccio attuale.
        // Nella parametrizzazione gamlss.dist:
        // E[X] circa mu; Var(X) circa mu * sigma.
        return NumericVector::create(
                _["mu"] = std::max(mINN, tol),
                _["sigma"] = std::max(vINN / mINN, tol)
            );
    } else {
        stop("Innovation distribution estimation not yet implemented.");
    }
}


// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------

//
// #' INAR(p) innovation estimation
// #'
// #' Internal function
// #'
// #' @param est list, containing alphas, meanX and varX, output of a estimation procedure (YW, CLS, CML, SP)
// #' @param inn character, distribution of the innovation process
// #'
// #' @details
// #' Function that estimates the parameters of the innovation process given
// #' the estimated alphas and the moments of the observed series. It is used
// #' within the YW procedure to get the innovation parameters, and is also used
// #' as initial values for the other estimation procedures (CML, SP).
// #'
// #' @noRd
// getMINN <- function(est, inn){
// # est = output di un metodo di stima (es. YW, CLS, CML, SP)
//     stopifnot(inn %in% info_inn$inn)
//
//     alphas <- est$alphas
//     mX <- est$meanX
//     vX <- est$varX
//     R <- est$R
//
// # innovation moments from X moments and alphas
// # if(is.na(mINN)) mINN <- (1 - sum(alphas))*mX
// # if(is.na(vINN)) vINN <- vX*(1 - sum(alphas^2)) - mX*sum(alphas*(1-alphas))
//     mINN <- (1 - sum(alphas))*mX
//     if(length(alphas) > 1){
//         vINN <- vX*(1 - t(alphas)%*%R%*%alphas) - mX*sum(alphas*(1-alphas))
//     }else{
//         vINN <- vX*(1 - sum(alphas^2)) - mX*sum(alphas*(1-alphas))
//     }
//
// # OLD
// # if(inn == "poi"){
// #     par <- c("lambda" = mINN)
// # }else if(inn == "negbin"){
// #     diffvarmu <- abs(vINN - mINN)
// #     gamma <- (mINN^2)/diffvarmu
// #     pi <- diffvarmu/vINN
// #
// #     par <- c("gamma" = gamma, "pi" = pi)
// # }else if(inn == "genpoi"){
// #     # CHECK
// #     kappa <- 1 - sqrt(mINN/vINN)
// #     lambda <- mINN*sqrt(mINN/vINN)
// #
// #     par <- c("lambda" = lambda, "kappa" = kappa)
// # }else if(inn == "katz"){
// #     # TO DO
// # }else{
// #     stop("Innovation distribution not implemented yet.")
// # }
//
//     OUT <- list("mINN" = mINN, "vINN" = vINN)
//         return(OUT)
// }
//
//
//
// //
// // ----------------
// //
//
//
// #' INAR(p) innovation parameters estimation procedures
// #'
// #' Internal function
// #'
// #' @param mINN numeric, mean of the innovation process
// #' @param vINN numeric, variance of the innovation process
// #' @param inn character, distribution of the innovation process
// #' @param eps numeric, small positive value to avoid numerical issues
// #'
// #' @details
// #' Function that estimates the parameters of the innovation process given
// #' the estimated alphas and the moments of the observed series. It is used
// #' within some estimation procedures (YW, CLS).
// #'
// #' Parameter estimates are obtained from scientific papers and references, according to the respective parametrization of the innovation distribution used in this package. The main references are:
// #' - Poisson, see ...
// #' - Negative Binomial, see  ...
// #' - Generalized Poisson, see  ...
// #' - Katz, see  ...
// #' - Zero-Inflated Poisson \insertCite{piancastelli2019inferential}{INAr}.
// #' - Zero-Inflated Negative Binomial, see  ...
// #' - Double Poisson, see ...
// #' - Geometric, see ...
// #' - Binomial, see ...
// #' @references
// #'   \insertAllCited{}
// #' @return A vector of parameter estimates.
// #' @noRd
// getPAR <- function(mINN, vINN, inn, eps = 1e-8) {
//     if(inn == "poi"){
//         par <- c("lambda" = mINN)
//     }else if(inn == "negbin") {
//         diffvarmu <- abs(vINN - mINN)
//         gamma <- (mINN^2)/diffvarmu
// # pi <- diffvarmu/vINN
// # gamma <- mINN^2/abs(vINN - mINN)
//         pi <- mINN/vINN
//
// # p = mu/s2
// # r = mu^2/ (s2 - mu)
//
//
//         par <- c("gamma" = gamma, "pi" = pi)
//     }else if(inn == "genpoi") {
//         kappa <- 1 - sqrt(mINN/vINN)
//         lambda <- mINN*sqrt(mINN/vINN)
//
//         par <- c("lambda" = lambda, "kappa" = kappa)
//     }else if(inn == "katz") {
// #
//         if (mINN == 0) {
//             return(c(a = 0, b = 0))
//         }
//         if (vINN == 0) {
//             stop("A non-degenerate Katz distribution cannot have positive mean and zero variance.")
//         }
//
//         a <- mINN^2 / vINN
//         b <- 1 - mINN / vINN
//
//         if (b < 0) {
//             m_raw <- -a / b
//             m <- round(m_raw)
//
//             if (m < 1 || abs(m_raw - m) > tol) {
// # Projection to the closest binomial-type Katz distribution.
// #
// # For Bin(m, p):
// # mean = m p
// # var  = m p (1 - p)
// #
// # Katz parameters:
// # a = m p / (1 - p)
// # b = -p / (1 - p)
// #
// # From moments:
// # var / mean = 1 - p
// # p = 1 - var / mean
// #
// # m = mean / p
//
//                 p <- 1 - vINN / mINN
//                 p <- min(max(p, tol), 1 - tol)
//
//                 m <- max(1L, round(mINN / p))
//
//                 p <- min(max(mINN / m, tol), 1 - tol)
//
//                 a <- m * p / (1 - p)
//                 b <- -p / (1 - p)
//             }
//         }
//
//         par <- c("a" = a, "b" = b)
//     }else if(inn == "zip"){
//         cvINN <- vINN/mINN
//         lambda <- cvINN + mINN - 1
// # sigma = mixing parameter
//         sigma <- 1 - mINN/lambda
//
//         par <- c("lambda" = lambda, "sigma" = sigma)
//     }else if(inn == "zinb"){
// # TO DO
//
//     }else if(inn == "dpoi"){
//         mu <- max(mINN, eps)
//         sigma <- max(vINN / mINN, eps)
//
//         par <- c("mu" = mu, "sigma" = sigma)
//     }else if (inn == "geom") {
// # Geometrica con supporto {0,1,2,...}: mean = (1-pi)/pi
// # Allora: pi = 1 / (1 + mean)
//         pi <- 1 / (1 + mINN)
//
//         par <- c("pi" = pi)
//     }else if (inn == "bin") {
// # binomiale con supporto {0,1,...,n}: mean = n*pi
// # Binomial(size, prob): mean = size*prob, variance = size*prob*(1-prob)
// # From moments: prob = 1 - variance/mean, size = mean/prob.
//
//         if (vINN < 0 || vINN > mINN) {
//             stop("Binomial innovations require overdispersed data: estimated variance between 0 and the estimated mean.")
//         }
//
// # For rbinom() size must be an integer.
// # Moment estimates will generally not give an exact integer.
//         pi <- 1 - vINN / mINN
//         enne <- mINN / pi
//
// # CORREZIONI:
// # enne_adj <- max(1L, as.integer(round(mINN / pi)))
// # # Refit prob after rounding size, keeping mean approximately equal.
// # pi_adj <- min(max(mINN / enne_adj, 0), 1)
//
//         par <- c("n" = enne, "p" = pi)
//     }else{
//         stop("Innovation distribution not implemented yet.")
//     }
//     return(par)
// }


/*** R
# aa <- c(0.1,0.2,0.4)
# asd <- Xmoments(rpois(10000,2),aa)
# asd$meanX;asd$varX
# asd$meanINN;asd$varINN;
# # asd$meanINN2;asd$varINN2
# plot(asd$resid,type = "l")
# abline(h=0,col="red")
# plot(asd$stdresid,type = "l")
# abline(h=0,col="red")
#
# es INAR(p)
# x <- 1:10
# p <- 3
# aa <- c(0.2,0.4,0.1)
# Xresid(x,aa)
# for(t in (p+1):10){
#     i <- x[t] - x[(t-1):(t-p)]%*%aa
#     cat(i,"\n")
# }
*/
