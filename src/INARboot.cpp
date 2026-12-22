// [[Rcpp::plugins(cpp14)]]
// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppArmadilloExtensions/sample.h>
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>

// Implemented within the package
Rcpp::NumericVector rkatz(double n, double a, double b, double tol = 1e-10);
Rcpp::NumericVector getPAR_cpp(double mINN, double vINN, double m3INN, std::string inn, double tol = 1e-10);

using namespace Rcpp;
// #include <PoissonBinomial.h>
// #include "INAr.h"
// using namespace RcppParallel;
// using namespace PoissonBinomial;

// //' Autocorrelation rho test statistic to test for unit root in an integer autoregressive process
// //' @param x NumericVector
// //' @details
// //' This is an internal function, it will be excluded in future versions.
// //' @noRd
// // [[Rcpp::export]]
// NumericVector RHO_Cpp(NumericVector x){
//      int n = x.length();
//      NumericVector out(2);
//      int lag = 1; // to compute acf at lag 1
//
//      NumericVector x_scaled = x - mean(noNA(x));
//      NumericVector xsum = x_scaled[Range(lag,n-1)];
//      NumericVector xsum_1 = x_scaled[Range(0,n-lag-1)];
//
//      double NUM = sum(xsum*xsum_1);
//      double DEN = sum(pow(x_scaled,2));
//
//      double stat = NUM/DEN; // rho_1
//
//      out[0] = stat * sqrt(n);
//      out[1] = 1 - R::pnorm(out[0],0.0, 1.0, 1, 0);
//
//      return out;
// }


// //' Autocorrelation bootstrap test.
// //' @param x NumericVector
// //' @param B int
// //' @details
// //' This is an internal function, it will be excluded in future versions.
// //' @noRd
// // [[Rcpp::export]]
// NumericVector RHO_BOOT_Cpp(NumericVector x, int B){
//      int n = x.length();
//      unsigned int niter;
//      NumericVector s_temp(B);
//
//      for(int i = 0; i < B; i++){
//
//          NumericVector xb(n);
//          niter = 0;
//          // print(xb);
//
//          // check!
//          LogicalVector id(n);
//          do {
//              id = xb==xb[0];
//
//              while(Rcpp::all(id).is_true()) {
//                  xb = RcppArmadillo::sample(x,n,true);
//                  id = xb==xb[0];
//              }
//
//              s_temp[i] = RHO_Cpp(xb)[0];
//
//              niter += 1;
//
//              // con false esce, con true resta
//          } while ( std::isnan(s_temp[i]) & (niter < 10) );
//
//      }
//
//      return s_temp;
// }




// testing the possibility to use a parallel version of the bootstrap
// WARNING: compilation error on Mac OS X
//
// // [[Rcpp::plugins(openmp)]]
// #include <omp.h>
//
// // [[Rcpp::export]]
// NumericVector RHO_BOOT_Cpp_Parallel(NumericVector x, int B, int num_threads = 2) {
//     int n = x.length();
//     NumericVector s_temp(B);
//
//         // Set the number of threads (optional, default is usually the number of cores)
//         if(num_threads > 1 & num_threads <= omp_get_max_threads()){
//             omp_set_num_threads(num_threads);
//         }else{
//             num_threads = 1;
//         }
//
// #pragma omp parallel num_threads(num_threads)
// {
//     // Each thread needs its own RNG
//     RNGScope scope;
//
// #pragma omp for
//     for(int i = 0; i < B; i++) {
//         // simplified version for testing, to update using the correct do while loop
//         NumericVector xb = RcppArmadillo::sample(x, n, true);
//         s_temp[i] = RHO_Cpp(xb)[0];
//     }
// }
//
// return s_temp;
// }


// #include <omp.h>
//
// // Placeholder for the RHO_Cpp function, which you need to provide
// NumericVector RHO_Cpp(NumericVector x);
//
// // [[Rcpp::export]]
// NumericVector RHO_BOOT_Cpp_Parallel(NumericVector x, int B, int threads = 0) {
//     int n = x.length();
//     NumericVector s_temp(B);
//
//     // Set the number of threads (optional, default is usually the number of cores)
//     if(threads > 0 & threads <= omp_get_max_threads()){
//         omp_set_num_threads(threads);
//     }else{
//         omp_set_num_threads(1);
//     }
//
// #pragma omp parallel for
//     for(int i = 0; i < B; i++) {
//         NumericVector xb = RcppArmadillo::sample(x, n, true);
//         s_temp[i] = RHO_Cpp(xb)[0];
//     }
//
//     return s_temp;
// }


//
//  ----------------------------------------------------------------------------
//  ----------------------------------------------------------------------------
//  ----------------------------------------------------------------------------
//


//' Sun-McCabe score statistic to test for dependence in an integer autoregressive process
//' @param x NumericVector
//' @param method unsigned int
//' @details
//' This is an internal function.
//' @noRd
// [[Rcpp::export]]
NumericVector SMC_Cpp(const NumericVector& x, unsigned int method){
    int n = x.length();
    double mu_x, var_x, sd_x, stat;
    mu_x = mean(noNA(x));
    var_x = var(noNA(x));
    sd_x = sd(noNA(x));

    NumericVector out(2, NA_REAL);
    // controllo per evitare serie degeneri con valori tutti uguali
    if (!(mu_x > 0) || !(var_x > 0)) return out;

    // Range idx = seq(1,n-1); // delete and use Range(..)
    // Range idx_1 = seq(0,n-2); // delete and use Range(..)

    NumericVector xsum = x[Range(1,n-1)];
    NumericVector xsum_1 =  x[Range(0,n-2)];

    if(method == 1){
        // poisson case
        NumericVector xsumL = xsum - mu_x;
        NumericVector xsumL1 = xsum_1 - mu_x;
        NumericVector NUM = xsumL*xsumL1;

        stat = sum(NUM)/mu_x;

        // out[0] = stat/std::sqrt(static_cast<double>(n));
        // out[1] = 1 - R::pnorm(out[0],0.0, 1.0, 1, 0);
    }
    else if(method == 2){
        // negbin case

        // check underdispersion
        // printf("1) %f, %f %f \n",mu_x,var_x,std::abs(var_x-mu_x));
        // printf("2) %f, %f \n",pow(mu_x,2),var_x-mu_x);
        if(var_x <= mu_x) return out;

        // CHECK!
        double r_hat = pow(mu_x,2)/(var_x - mu_x);
        double p_hat = (var_x - mu_x)/var_x; // = p del paper, non è la prob di rnbinom

        NumericVector ind_val = ifelse(xsum > 0, xsum/((r_hat+xsum-1)*p_hat), 0);

        // for(int i=0; i<asd.length(); ++i){
        //   Rprintf("the value of v[%i] : %f | xsum[%i] : %f  | (%f) \n", i, asd[i], i, xsum[i],xsum[i]/((r_hat+xsum[i]-1)*p_hat));
        // }

        NumericVector xsumL = ind_val - 1;
        NumericVector xsumL1 = xsum_1 - mu_x;
        NumericVector NUM = xsumL*xsumL1;

        double sd_g = sd(xsumL); // era sd(ghat)

        stat = sum(NUM)/(sd_x*sd_g);
    }
    else if(method == 3){
        // genpoi case

        double lambda_hat = sqrt(pow(mu_x,3))/sd_x;
        double kappa_hat = 1 - sqrt(mu_x)/sd_x;

        // FIX: with underdispersed data kappa_hat < 0
        // then the generalized Poisson support is truncated where lambda + kappa*x <= 0
        // If an observed value lies outside the support, log(lambda + kappa*x) is NaN
        // Only in that case, project kappa so that the support ends at max(x)+1,
        // keeping the mean: lambda = mu*(1-kappa) (=> lambda + kappa*max(x) > 0).
        double xmax = max(x);
        if (lambda_hat + kappa_hat * xmax <= 0) {
            kappa_hat = -mu_x / (xmax + 1.0 - mu_x);
            lambda_hat = mu_x * (1.0 - kappa_hat);
        }

        // printf("%f, %f \n",lambda_hat,kappa_hat);

        NumericVector xsumL1 = xsum_1 - mu_x;

        // OLD
        // NumericVector ltmp1 = (xsum - 2)*log(lambda_hat + kappa_hat*(xsum-1));
        // NumericVector ltmp2 = (xsum - 1)*log(lambda_hat + kappa_hat*(xsum));
        // NumericVector tmp3 = exp(kappa_hat)*xsum;
        //
        // NumericVector g_hat = exp(ltmp1-ltmp2)*tmp3 - 1;
        // double mu_g = mean(g_hat);
        // double sd_g = sd(g_hat);

        // NEW
        int nn = xsum.length();
        NumericVector g_hat(nn);
        for (int i = 0; i < nn; i++) {
            double xi = xsum[i];
            if (xi == 0) {
                g_hat[i] = -1.0;
            } else {
                double ltmp1 = (xi - 2)*log(lambda_hat + kappa_hat*(xi - 1));
                double ltmp2 = (xi - 1)*log(lambda_hat + kappa_hat*xi);
                g_hat[i] = exp(ltmp1 - ltmp2)*exp(kappa_hat)*xi - 1;
            }
        }
        double mu_g = mean(g_hat);
        double sd_g = sd(g_hat);


        // for(int i=0; i < ltmp1.length(); ++i){
        //   Rprintf("the value of tmp1[%i] : %f \n", i, ltmp1[i]);
        //   Rprintf("the value of tmp2[%i] : %f \n", i, ltmp2[i]);
        //   Rprintf("the value of tmp3[%i] : %f \n", i, tmp3[i]);
        //   Rprintf("the value of ghat[%i] : %f \n", i, g_hat[i]);
        // }

        NumericVector xsumL = g_hat - mu_g;

        NumericVector NUM = xsumL*xsumL1;

        stat = sum(NUM)/(sd_x*sd_g);
    }
    else if(method == 4){
        // katz case

        double a_hat = pow(mu_x,2)/var_x;
        double b_hat = 1 - mu_x/var_x;

        // with underdispersed data b_hat < 0 (binomial-type Katz) and
        // a + b*(x-1) <= 0 for values beyond the support
        // the denominator below is zero (Inf -> NaN statistic) or negative (meaningless weights).
        // Only in that case, project onto the Katz/binomial law with
        // size = max(x) and the same mean: b = -mu/(max(x)-mu), a = mu*(1-b).
        double xmax = max(xsum);
        if (a_hat + b_hat * (xmax - 1.0) <= 0) {
            b_hat = -mu_x / (xmax - mu_x);
            a_hat = mu_x * (1.0 - b_hat);
        }

        NumericVector ind_val = ifelse(xsum > 0, xsum/(a_hat-b_hat+b_hat*xsum), 0);

        NumericVector g_hat = ind_val - 1;
        double mu_g = mean(g_hat);
        double sd_g = sd(g_hat);

        NumericVector xsumL = g_hat - mu_g;
        NumericVector xsumL1 = xsum_1 - mu_x;
        NumericVector NUM = xsumL*xsumL1;

        stat = sum(NUM)/(sd_x*sd_g);
    }
    else{
        Rcpp::stop("Invalid method. Please choose 1 (Poisson), 2 (Negative Binomial), 3 (Generalized Poisson), or 4 (Katz).");
    }

    out[0] = stat/std::sqrt(static_cast<double>(n));
    // pnorm arguments: q, mean, sd, lower_tail, log_p
    out[1] = 1 - R::pnorm(out[0],0.0, 1.0, 1, 0);

    return out;
}



//' Semiparametric bootstrap version of the Sun-McCabe score test.
//' @param x NumericVector
//' @param B int
//' @param method unsigned int
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
// [[Rcpp::export]]
NumericVector SMC_semiparBOOT_Cpp(NumericVector x, int B, unsigned int method){
    int n = x.length();
    int invalid = 0;
    unsigned int niter;
    NumericVector s_boot(B);

    for(int i = 0; i < B; i++){

        NumericVector xb(n);
        niter = 0;
        // print(xb);

        // check!
        LogicalVector id(n);
        do {
            Rcpp::checkUserInterrupt();

            // reset xb
            std::fill(xb.begin(), xb.end(), 0.0);
            id = xb==xb[0];

            while(Rcpp::all(id).is_true()) {
                xb = RcppArmadillo::sample(x,n,true);
                id = xb==xb[0];
            }

            s_boot[i] = SMC_Cpp(xb,method)[0];

            niter += 1;

            // con false esce, con true resta
        } while (!R_FINITE(s_boot[i])  && niter < 10);
        if (!R_FINITE(s_boot[i])) ++invalid;
    }
    // print the number of invalid bootstrap statistics
    if (invalid > 0) Rcpp::warning("%d of %d bootstrap statistics are undefined.",invalid, B);

    return s_boot;
}



//' Parametric bootstrap version of the Sun-McCabe score test.
//' @param x NumericVector
//' @param B int
//' @param method unsigned int
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
// [[Rcpp::export]]
NumericVector SMC_parBOOT_Cpp(NumericVector x, int B, unsigned int method){
    int n = x.length();
    int invalid = 0;
    unsigned int niter;
    double mean_x = mean(noNA(x));
    double var_x = var(noNA(x));
    NumericVector s_boot(B, NA_REAL);

    if (!R_FINITE(mean_x) || !R_FINITE(var_x) || mean_x <= 0 || var_x <= 0) {
        Rcpp::stop("Positive finite mean and variance are required.");
    }

    if(method==1){
        // POISSON
        NumericVector par = getPAR_cpp(mean_x, var_x, NA_REAL, "poi"); // check moments

        invalid = 0;
        for(int i = 0; i < B; i++){
            niter = 0;
            do {
                Rcpp::checkUserInterrupt();

                NumericVector xb = Rcpp::rpois(n,par["lambda"]);
                s_boot[i] = SMC_Cpp(xb,method)[0];
                ++niter;
            } while (!R_FINITE(s_boot[i]) && niter < 10);
            if (!R_FINITE(s_boot[i])) ++invalid;
        }

    }
    if(method==2){
        // NEGBIN
        NumericVector par = getPAR_cpp(mean_x, var_x, NA_REAL, "negbin"); // check moments
        if (var_x <= mean_x) {
            Rcpp::stop("For negative binomial bootstrap, variance must be greater than mean (overdispersion).");
        }

        // double diffvarmu = var_x - mean_x; // # trick, uso VAL ASS DIFF
        // double gamma_x = pow(mean_x,2)/diffvarmu;
        // double pcompl_x = 1 - diffvarmu/var_x;

        invalid = 0;
        for(int i = 0; i < B; i++){
            niter = 0;
            do {
                Rcpp::checkUserInterrupt();

                // NumericVector xb = Rcpp::rnbinom(n, gamma_x, pcompl_x);
                NumericVector xb = Rcpp::rnbinom(n, par["gamma"],par["pi"]);
                s_boot[i] = SMC_Cpp(xb,method)[0];
                ++niter;
            } while (!R_FINITE(s_boot[i]) && niter < 10);
            if (!R_FINITE(s_boot[i])) ++invalid;
        }
    }
    if(method==3){
        // GENPOI
        invalid = 0;

        const double ratio = std::sqrt(mean_x / var_x);
        double lambda = mean_x * ratio;
        double kappa = 1.0 - ratio;

        const double k_low = (mean_x < 4.0)
            ? std::max(-1.0, -mean_x / (4.0 - mean_x))
                : -1.0;

        if (kappa <= k_low) {

            // Adaptive margin to avoid crossing zero
            // when the sample mean is very small.
            const double margin = std::min(
                1e-3,
                -0.5 * k_low
            );

            kappa = k_low + margin;
            lambda = mean_x * (1.0 - kappa);
        }

        if (!R_FINITE(lambda) || lambda <= 0 ||
            !R_FINITE(kappa) || kappa <= -1 || kappa >= 1) {
            Rcpp::stop(
                "Generalized Poisson requires finite lambda > 0 "
                "and -1 < kappa < 1."
            );
        }

        const double log_lambda = std::log(lambda);
        double m = R_PosInf;

        if (kappa < 0.0) {

            // Massimo intero tale che lambda + kappa*m > 0.
            m = std::ceil(-lambda / kappa) - 1.0;

            if (!R_FINITE(m) || m < 4) {
                Rcpp::stop(
                    "The underdispersed generalized Poisson "
                    "requires a finite support upper bound of at least 4."
                );
            }
        }

        invalid = 0;
        for(int i = 0; i < B; i++){
            niter = 0;
            do {
                Rcpp::checkUserInterrupt();

                NumericVector xb(n);

                if (kappa == 0.0) {

                    // La GP coincide con una Poisson.
                    xb = Rcpp::rpois(n, lambda);

                } else {
                    for (int j = 0; j < n; ++j) {

                    const double log_u = std::log(R::runif(0.0, 1.0));
                    // log(P(X = 0)) = -lambda
                    double log_cdf = -lambda;
                    int xx = 0;

                    // calcolo log p_kap = log_lam +(k-1)log(lam+kap*k) -(lam+kap*k) -logGamma(k+1).
                    while (log_u > log_cdf) {

                        // non dovrebbe mai succedere
                        if (kappa < 0.0 && static_cast<double>(xx) >= m) {
                            Rcpp::stop(
                                "Finite GP support exhausted: "
                                "an explicit normalization policy is required."
                            );
                        }

                        ++xx;

                        const double z = lambda + kappa * xx;

                        if (!R_FINITE(z) || z <= 0.0) {
                            Rcpp::stop(
                                "Generalized Poisson inversion "
                                "left its valid support."
                            );
                        }

                        const double log_mass = log_lambda + (xx - 1.0) * std::log(z) - z - std::lgamma(xx + 1.0);

                        if (!R_FINITE(log_mass)) {
                            Rcpp::stop(
                                "Non-finite generalized Poisson log probability."
                            );
                        }

                        // Somma delle probabilità in scala logaritmica.
                        const double larger = std::max(log_cdf, log_mass);

                        const double smaller = std::min(log_cdf, log_mass);

                        const double next_cdf = larger + std::log1p(std::exp(smaller - larger));

                        if (!R_FINITE(next_cdf) || next_cdf <= log_cdf) {
                            Rcpp::stop(
                                "Generalized Poisson cumulative probability "
                                "stalled numerically."
                            );
                        }

                        log_cdf = next_cdf;
                    }

                    xb[j] = xx;
                }
            }

                // OLD SYSTEM:
                // for(int j = 0; j < n; j++){
                //     double mys = exp(-lambda);
                //     double myp = mys;
                //     int xx = 0;
                //     double u = R::runif(0,1);
                //     while(u > mys){
                //         xx++;
                //         double myc = lambda + kappa * (xx - 1);
                //         myp = w * myc * pow(1 + kappa/myc, xx - 1) * myp * pow(xx,-1);
                //         mys = mys + myp;
                //     }
                //     xb[j] = xx;
                // }

                s_boot[i] = SMC_Cpp(xb,method)[0];
                ++niter;
            } while (!R_FINITE(s_boot[i]) && niter < 10);
            if (!R_FINITE(s_boot[i])) ++invalid;
        }

        // for(int i = 0; i < B; i++){
        //     niter = 0;
        //     NumericVector xb(n);
        //     LogicalVector id(n);
        //     do {
        //         id = xb==xb[0];
        //
        //
        //         while(Rcpp::all(id).is_true()) {
        //             // SOLO CASO GENPOI
        //             double lambda = sqrt(pow(mean_x,3)/var_x); // is theta in genUniGpois()
        //             double kappa = 1 - sqrt(mean_x/var_x); // is lambda in genUniGpois()
        //             double w = exp(-kappa);
        //             // NumericVector myset(n);
        //             for(int j = 0; j < n; j++){
        //                 double mys = exp(-lambda);
        //                 double myp = mys;
        //                 int xx = 0;
        //                 double u = R::runif(0,1);
        //                 while(u > mys){
        //                     xx++;
        //                     double myc = lambda + kappa * (xx - 1);
        //                     myp = w * myc * pow(1 + kappa/myc, xx - 1) * myp * pow(xx,-1);
        //                     mys = mys + myp;
        //                 }
        //                 xb[j] = xx;
        //             }
        //             id = xb==xb[0];
        //         }
        //
        //         s_boot[i] = SMC_Cpp(xb,method)[0];
        //
        //         niter += 1;
        //         // con false esce, con true resta
        //     } while ( std::isnan(s_boot[i]) & (niter < 10) );
        // }

    }
    if(method==4){
        // KATZ
        // const double a_hat = mean_x * (mean_x / var_x);
        // const double b_hat = 1.0 - mean_x / var_x;
        NumericVector par = getPAR_cpp(mean_x, var_x, NA_REAL, "katz");

        double a_hat = par["a"];
        double b_hat = par["b"];

        if (b_hat < 0.0) {
            // devo "arrotondare" M in modo che sia intera
            // Supporto intero massimale delle obs
            const double M = std::max(
                std::round(-a_hat / b_hat),
                static_cast<double>(Rcpp::max(x))
            );

            // conservo media campionaria (è la varianza che si approx)
            const double p_hat = mean_x / M;

            b_hat = -p_hat / (1.0 - p_hat);
            a_hat = -M * b_hat;
        }

        invalid = 0;
        for(int i = 0; i < B; i++){
            niter = 0;

            do {
                Rcpp::checkUserInterrupt();

                NumericVector xb = rkatz(n, a_hat, b_hat);
                s_boot[i] = SMC_Cpp(xb,method)[0];
                ++niter;
            } while (!R_FINITE(s_boot[i])  && niter < 10);
            if (!R_FINITE(s_boot[i])) ++invalid;
        }
    }

    // print the number of invalid bootstrap statistics
    if (invalid > 0) Rcpp::warning("%d of %d bootstrap statistics are undefined.",invalid, B);

    return s_boot;
}



//' Retry sampling if all values in the sample are equal
//' which can cause issues for the test statistic.
//' @param x NumericVector
//' @details
//' This is an internal function.
//' @noRd
// [[Rcpp::export]]
bool all_equal(NumericVector x) {
    int n = x.length();

    if (n <= 1) {
        return true;
    }

    for (int i = 1; i < n; i++) {
        if (x[i] != x[0]) {
            return false;
        }
    }

    return true;
}



//' Perform parametric bootstrap sampling from a Poisson distribution with given mean and variance.
//' @param n int
//' @param mean_x double
//' @details
//' This is an internal function.
//' @noRd
// [[Rcpp::export]]
NumericVector gen_boot_poisson(int n, double mean_x) {
    int niter = 0;
    NumericVector xb(n);
    Rcpp::checkUserInterrupt();

    do {
        xb = Rcpp::rpois(n, mean_x);
        niter++;
    } while (all_equal(xb) && niter < 10);

    return xb;
}



//' Perform non-parametric bootstrap sampling
//' @param n int
//' @details
//' This is an internal function.
//' @noRd
// [[Rcpp::export]]
NumericVector gen_boot(NumericVector x) {
    int n = x.length();
    int niter = 0;
    NumericVector xb(n);
    Rcpp::checkUserInterrupt();

    do {
        xb = RcppArmadillo::sample(x,n,true);
        niter++;
    } while (all_equal(xb) && niter < 10);

    return xb;
}



//' Double bootstrap version of the Sun-McCabe score test.
//' @param x NumericVector
//' @param B1 int
//' @param B2 int
//' @param method unsigned int
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
// [[Rcpp::export]]
Rcpp::List SMC_doubleBOOT_Cpp(NumericVector x, int B1, int B2, unsigned int method){
    int n = x.length();
    unsigned int niter;
    double mean_xb1;
    NumericVector s1_temp(B1);
    NumericVector z(B1);
    NumericMatrix S_comb(B1,B2);

    for(int i = 0; i < B1; i++){
        // 1mo BOOT: GENERO BOOTSTRAP NON-PARAMETRICO
        NumericVector xb1(n);
        NumericVector s2_temp(B2);
        niter = 0;
        // print(xb);

        LogicalVector id(n);
        do {
            xb1 = gen_boot(x);
            s1_temp[i] = SMC_Cpp(xb1,method)[0];

            niter++;
            // con false esce, con true resta
        } while ( std::isnan(s1_temp[i]) & (niter < 10) );

        mean_xb1 = mean(noNA(xb1));
        for(int j = 0; j < B2; j++){
            // 2do BOOT: GENERO BOOTSTRAP PARAMETRICO POISSON

            niter = 0;
            do {
                NumericVector xb2 = gen_boot_poisson(n,mean_xb1);

                // method = POISSON
                s2_temp[j] = SMC_Cpp(xb2, 1)[0];

                niter++;

            } while (std::isnan(s2_temp[j]) && niter < 10);
        }
        S_comb(i,_) = s2_temp;
        z[i] = (s1_temp[i] - mean(s2_temp))/sd(s2_temp);
    }

    return List::create(
        _["z"] = z,
        _["s1"] = s1_temp,
        _["S_comb"] = S_comb
    );
}


// //' Function to generate generalized Poisson random variables
//  //' @param n int
//  //' @param lambda double
//  //' @param kappa double
//  //' @details
//  //' This is an internal function, it will be excluded in future versions.
//  //' @export
//  // [[Rcpp::export]]
// NumericVector rgenpois(int n, double lambda, double kappa){
//     NumericVector result(n);
//     double w = exp(-kappa);
//     for(int j = 0; j < n; j++){
//         double mys = exp(-lambda);
//         double myp = mys;
//         int xx = 0;
//         double u = R::runif(0,1);
//         while(u > mys){
//             xx++;
//             double myc = lambda + kappa * (xx - 1);
//             myp = w * myc * pow(1 + kappa/myc, xx - 1) * myp * pow(xx,-1);
//             mys = mys + myp;
//         }
//         result[j] = xx;
//     }
//     return result;
// }



//' PIT bootstrap version of the Sun-McCabe score test.
//' @param x NumericVector
//' @param B int
//' @param method unsigned int
//' @details
//' This is an internal function, it will be excluded in future versions.
//' !!!!! DA IMPLEMENTARE !!!!!
//' @noRd
// [[Rcpp::export]]
NumericVector SMC_pitBOOT_Cpp(NumericVector x, int B, unsigned int method){
    int n = x.length();
    unsigned int niter;
    double mean_x = mean(noNA(x));
    double var_x = var(noNA(x));

    NumericVector s_temp(B);
    if(method==1){
        // POISSON
        for(int i = 0; i < B; i++){
            NumericVector ub(n);
            NumericVector xb(n);
            DoubleVector q(n);
            DoubleVector u(n);
            LogicalVector id(n);

            niter = 0;
            do {
                id = xb==xb[0];

                while(Rcpp::all(id).is_true()) {
                    // SOLO CASO POISSON
                    // lambda_x = mean_x
                    // xb = Rcpp::rpois(n,mean_x);
                    // id = xb==xb[0];

                    q = Rcpp::runif(n);
                    u = q*Rcpp::ppois(x, mean_x) + (1-q)*Rcpp::ppois(x-1, mean_x);

                    ub = RcppArmadillo::sample(u,n,true);
                    xb = Rcpp::qpois(ub, mean_x);
                    id = xb==xb[0];

                }

                s_temp[i] = SMC_Cpp(xb,method)[0];

                niter += 1;
                // con false esce, con true resta
            } while ( std::isnan(s_temp[i]) & (niter < 10) );
        }
    }
    if(method==2){
        // NEGBIN
        for(int i = 0; i < B; i++){
            NumericVector ub(n);
            NumericVector xb(n);
            DoubleVector q(n);
            DoubleVector u(n);
            LogicalVector id(n);

            niter = 0;
            do {
                id = xb==xb[0];

                while(Rcpp::all(id).is_true()) {
                    // SOLO CASO NEGBIN
                    double diffvarmu = std::fabs(var_x - mean_x); // # trick, uso VAL ASS DIFF
                    double gamma_x = pow(mean_x,2)/diffvarmu;
                    double pcompl_x = 1 - diffvarmu/var_x;

                    q = Rcpp::runif(n);
                    u = q*Rcpp::pnbinom(x, gamma_x, pcompl_x) + (1-q)*Rcpp::pnbinom(x-1, gamma_x, pcompl_x);

                    ub = RcppArmadillo::sample(u,n,true);
                    xb = Rcpp::qnbinom(ub, gamma_x, pcompl_x);
                    id = xb==xb[0];
                }

                // controllo implementato in suMC_Cpp
                // if(var(xb) <= mean(xb)){
                // s_temp[i] = nan();
                // }
                s_temp[i] = SMC_Cpp(xb,method)[0];


                niter += 1;
                // con false esce, con true resta
            } while ( std::isnan(s_temp[i]) & (niter < 10) );

        }
    }

    return s_temp;
}


/*** R
# x <- rpois(5000,2)
# B <- 1000
# method <- 1
# # test 1:
# S <- SMC_Cpp(x,method)
# Sb <- SMC_semiparBOOT_Cpp(x,B,method)
# mean(S[1] > Sb) # pval boot
# S[2] # pval normale
# x <- rpois(100,3)
# Pb <- SMC_parBOOT_Cpp(x,99,3)
# set.seed(1913)
# x <- rnbinom(1000, 5, 0.5)
# ok <- SMC_doubleBOOT_Cpp(x,399,99,1)
# asd1 <- apply(ok$S_comb, 1, function(x)ks.test(x,ok$s1)$p.value)
# mean(asd1 < 0.05)
# #
# x <- rpois(1000,3)
# ok <- SMC_doubleBOOT_Cpp(x,399,99,1)
# plot(density(ok$z))
# asd1 <- apply(ok$S_comb, 1, function(x)ks.test(x,ok$s1)$p.value)
# asd2 <- apply(ok$S_comb, 1, function(x)ks.test(x,ok$s1)$stat)
# plot(density(asd1))
# plot(density(asd2))
*/



//
// PARTE Script Harris-McCabe
//



//' Sort and remove duplicates from a numeric vector
//' @param v NumericVector
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
//[[Rcpp::export]]
NumericVector sortunique(NumericVector v) {
     NumericVector sv = Rcpp::unique(v);
     std::sort(sv.begin(), sv.end());
     return sv;
}

//' Compute the empirical cumulative distribution function of a numeric vector
//' @param eval NumericVector
//' @param x NumericVector
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
//[[Rcpp::export]]
DataFrame ecdfcpp(Rcpp::NumericVector eval,
                        Rcpp::NumericVector x) {

    // if (x.size() == 0)
    //     Rcpp::stop("x must not be empty.");

    // if (x.size() > std::numeric_limits<int>::max())
    //     Rcpp::stop("x is too long for integer cumulative counts.");

    for (double v : x)
        if (!R_FINITE(v))
            Rcpp::stop("x must contain only finite values.");

    for (double v : eval)
        if (std::isnan(v))
            Rcpp::stop("eval must not contain NA or NaN.");

    Rcpp::NumericVector sorted_x = Rcpp::clone(x);
    std::sort(sorted_x.begin(), sorted_x.end());

    Rcpp::NumericVector points = Rcpp::unique(eval);
    std::sort(points.begin(), points.end());

    const double m = static_cast<double>(x.size());
    const R_xlen_t n = points.size();

    Rcpp::IntegerVector abscum(n);
    Rcpp::NumericVector probability(n), relcum(n), fallback(n);

    double last_positive = 0.0;

    for (R_xlen_t i = 0; i < n; ++i) {
        if (i % 4096 == 0)
            Rcpp::checkUserInterrupt();

        const auto lo = std::lower_bound(
            sorted_x.begin(), sorted_x.end(), points[i]);

        const auto hi = std::upper_bound(
            sorted_x.begin(), sorted_x.end(), points[i]);

        abscum[i] = static_cast<int>(hi - sorted_x.begin());
        relcum[i] = abscum[i] / m;
        probability[i] = static_cast<double>(hi - lo) / m;

        if (probability[i] > 0.0)
            last_positive = probability[i];

        fallback[i] = last_positive;
    }

    return Rcpp::DataFrame::create(
        Rcpp::Named("value") = points,
        Rcpp::Named("abscum") = abscum,
        Rcpp::Named("relcum") = relcum,
        Rcpp::Named("probability") = probability,
        Rcpp::Named("fallback") = fallback
    );
}


// vecchia versione (by me)
// DataFrame ecdfcpp(NumericVector eval, NumericVector x) {
//      // Valori unici ordinati in eval
//      NumericVector samp = sortunique(eval);
//
//      int n = samp.size();
//      int m = x.size();
//      int count = 0;
//
//      for (double v : x) if (!R_FINITE(v)) Rcpp::stop("x must contain only finite values.");
//
//
//      IntegerVector abs(n); // Vettore per le frequenze cumulate
//      NumericVector probs(n); // Vettore per le probabilità puntuali
//      NumericVector relcum(n); // Vettore per le frequenze cumulate relative
//      NumericVector fallback_probs(n); // Vettore per la probabilità di fallback
//
//      // Calcola la probabilità relativa cumulata e la probabilità di fallback
//      double min_prob = probs[0];
//      relcum[0] = probs[0];
//
//      for (int i = 0; i < n; ++i){
//          // frequenze assolute cumulate step
//          abs[i] = std::lower_bound(x.begin(), x.end(), samp[i]) - x.begin();
//          count = 0;
//          for (int j = 0; j < m; ++j){
//              if (x[j] == samp[i]) {
//                  count++;
//              }
//          }
//
//          // frequenze relative cumulate step
//          probs[i] = (double)count / m;
//
//          // relcum step
//          relcum[i] = relcum[i - 1] + probs[i];
//          // fallback step
//          if (probs[i] == 0) {
//              fallback_probs[i] = min_prob;
//          } else {
//              fallback_probs[i] = probs[i];
//          }
//          if (probs[i] > 0) {
//              min_prob = probs[i];
//          }
//      }
//
//      return DataFrame::create(
//          Named("value") = samp,
//          Named("abscum") = abs,
//          Named("relcum") = relcum,
//          Named("probability") = probs,
//          Named("fallback") = fallback_probs
//      );
// }


//' Harris-McCabe score statistic to test for dependence in an integer autoregressive process
//' @param x NumericVector
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
// [[Rcpp::export]]
NumericVector HMC_Cpp(NumericVector x) {
     int n = x.length();
     double mean_x = mean(noNA(x));
     double sd_x = sd(noNA(x));
     LogicalVector id(n);
     LogicalVector id_1(n);

     NumericVector out(2);
     Range idx = seq(1,n-1);
     Range idx_1 = seq(0,n-2);

     NumericVector  xsum = x[idx];
     NumericVector  xsum_1 = x[idx_1];

     // NumericVector x2 = xsum-1;
     NumericVector x2 = x-1;

     NumericVector x_full(x.size() + x2.size());

     // Merge the vectors using the merge function
     std::merge(x.begin(), x.end(), x2.begin(), x2.end(),
                x_full.begin());
     // std::cout << x_full << std::endl;

     NumericVector eval = sortunique(x_full);
     // std::cout << eval << std::endl;
     DataFrame TAB = ecdfcpp(eval, x);
     NumericVector values = TAB["value"];
     NumericVector relfreq = TAB["fallback"]; // improved estimate of probs. (check!)

     NumericVector pi_hat(n-1);
     NumericVector pi_hat_L1(n-1);

     for (int j = 0; j < n-1; j++){

         id = values==xsum[j];
         id_1 = values==xsum[j]-1;
         // std::cout << id << std::endl;

         NumericVector tmp = relfreq[id];
         // std::cout << tmp << std::endl;

         pi_hat[j] = as<double>(relfreq[id]);
         pi_hat_L1[j] = as<double>(relfreq[id_1]);
         // Rprintf("x[j] is: %f, pi_hat[j] is: %f, pi_hat_L1[j] is: %f and the ratio is %f \n", x[j], pi_hat[j], pi_hat_L1[j], pi_hat_L1[j]/pi_hat[j]);
     }

     NumericVector g_t = pi_hat_L1/pi_hat;
     // std::cout << x << std::endl;
     // std::cout << pi_hat_L1 << std::endl;
     // std::cout << pi_hat << std::endl;
     // std::cout << g_t << std::endl;

     double sd_g = sd(g_t);

     NumericVector xsumL = xsum_1 - mean_x;

     double NUM = sum(xsumL*(g_t-1));
     double stat = NUM/(sd_x*sd_g);

     out[0] = stat/sqrt(n);
     out[1] = 1 - R::pnorm(out[0],0.0, 1.0, 1, 0);
     // std::cout << out[0] << std::endl;

     return out;
}


//' Bootstrap version of the Harris-McCabe score test.
//' @param x NumericVector
//' @param B int
//' @details
//' This is an internal function, it will be excluded in future versions.
//' @noRd
// [[Rcpp::export]]
NumericVector HMC_BOOT_Cpp(NumericVector x, int B) {
     int n = x.length();
     unsigned int niter;

     NumericVector s_temp(B);
     for(int i = 0; i < B; i++){

         NumericVector xb(n);
         niter = 0;
         // print(xb);

         LogicalVector id(n);
         do {
             id = xb==xb[0];

             while(Rcpp::all(id).is_true()) {
                 xb = RcppArmadillo::sample(x,n,true);
                 id = xb==xb[0];
             }

             s_temp[i] = HMC_Cpp(xb)[0];

             niter += 1;

             // con false esce, con true resta
         } while ( std::isnan(s_temp[i]) & (niter < 10) );
     }

     // std::cout << s_temp << std::endl;
     return s_temp;
}


/*** R
# set.seed(1913)
# x <- rpois(500,1)
# HMC_Cpp(x)
# x <- c(1, 2, 12, 0, 2, 3, 2, 3, 4, 0, 1, 1, 2, 2, 4)
# HMC_Cpp(seq(0,20,by=2))
# B <- 21
# # test 1:
# S <- HMC_Cpp(x)
# set.seed(1432)
# Sb <- HMC_semiparBOOT_Cpp(x,B)
# mean(S[1] > Sb) # pval boot
# S[2] # pval normale
# # test 2: FUNZIONE FINALE WRAPPED
# set.seed(1432)
# HMCtest_boot(x,B)
# ecdf_cpp(1,x);x
# cpplb(0,x);x
# ecdf_cpp(-3,x);sum(x <= -3)
# ecdf_cpp(5,x)/length(x);sum(x <= 5)/length(x)
# ecdf_cpp(5,x) - ecdf_cpp(4,x)
# cpplb(unique(sort(seq(-1,20))),x)
# ecdfcpp(seq(-1,16),x)
# ecdfcpp(unique(x),x)
#
# x <- c(1.1, 2.2, 3.3, 2.2, 1.1, 4.4, 3.3, 2.2)
# eval <- c(1.1, 2.2, 3.3, 5.5)
#
# # Utilizzo della funzione ecdfcpp
# ecdfcpp(eval, x)
# x <- rpois(100,2)
# microbenchmark::microbenchmark(
#     RHO_BOOT_Cpp(x,399),
#     RHO_BOOT_Cpp_Parallel(x,399),
#     RHO_BOOT_Cpp_Parallel(x,399,2),
#     RHO_BOOT_Cpp_Parallel(x,399,3),
#     RHO_BOOT_Cpp_Parallel(x,399,4),
#     RHO_BOOT_Cpp_Parallel(x,399,5),
#     RHO_BOOT_Cpp_Parallel(x,399,6),
#     RHO_BOOT_Cpp_Parallel(x,399,7),
#     times = 100
# )
# RHO_BOOT_Cpp_Parallel(x,99,4)
*/
