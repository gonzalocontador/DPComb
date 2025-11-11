# This file contains functions for calculating the adjusted Z statistics and their mean and variance.  
# Created by ZWu 2025-02-10 

#' @title Calculate Adjusted Z Statistic and Its Moments
#' @description Calculates the adjusted Z statistic and its mean and variance corresponding to an observed p-value and the distribution of the p-value (which is fully characterized by its support vector).
#' @param p An observed p-value.
#' @param p_support A valid p-value support vector containing increasingly sorted possible p-values.
#' @param method The p-value combination method, one of "fisher_mean" (default), "fisher_median", "pearson", "edgington", "stouffer", or "george".
#' @return A list with the following elements:
#'   \item{Z}{The adjusted Z statistic corresponding to the observed p-value.}
#'   \item{Zmean}{The mean of the adjusted Z statistic.}
#'   \item{Zvar}{The variance of the adjusted Z statistic.}
#' @details
#'    The input `p` should be in `p_support`. If not, the `p_support` element closest to `p` will be used to calculate `Z`, with a warning message. `Zmean` and `Zvar` are calculated based on `p_support`. The adjustment is made based on a specific p-value combination method.
#' @examples
#' # Example usage:
#' methods <- c("fisher_mean", "fisher_median", "pearson", "george", "stouffer", "edgington")
#' p_support <- seq(0.01, 1, length.out = 100)
#' sapply(methods, function(m) adjZ_moments(p_support[10], p_support, m))
#' sapply(methods, function(m) adjZ_moments(0.105, p_support, m)) # Warning if p is not in p_support.
#' @export
adjZ_moments <- function(p, p_support, method="fisher_mean") {
    # Find the index in p_support corresponding to the observed p-value
    idx <- which.min(abs(p_support - p)) # Find the index of the closest match
    if (abs(p_support[idx] - p) > 1e-8) {
        warning("The closest p_support value differs from p by more than 1e-8.")
    }

  # Find the previous p-value less than the given p-value
  p_prev <- if (idx == 1) 0 else p_support[idx-1]

  Z = computeZ(f=p, f_prev=p_prev, method=method) 
  # Compute the mean and variance of the adjusted Z statistic
  mts = computeZmoment(p_support=p_support, method=method)

  return(list(Z = Z, Zmean = mts$Zmean, Zvar = mts$Zvar))
}


#' @title Compute Adjusted Z Statistic
#'
#' @description This core function computes the combination method-related adjusted Z statistic for a given observed discrete p-value.
#' @param f A given legitimate discrete p-value. It should be > 0 and <= 1.
#' @param f_prev The next smaller p-value (i.e., the previous element in the p-value support vector). It is zero if \code{f} is the smallest possible p-value in its support.
#' @param method The combination method that the adjusted Z statistic is related to. One of "fisher_mean", "fisher_median", "pearson", "george", "stouffer", or "edgington".
#' @return The adjusted Z statistic.
#' @details
#' The following are the formulas for the adjusted Z statistic when the p-value \eqn{P=F_i}. 
#' Notations: \eqn{\overline{F_i} \equiv 1-F_i}; \eqn{K_i \equiv (2\pi)^{-1/2}\exp [-\Phi^{-1}(F_i)^2/2]}, where \eqn{\Phi} is the cumulative distribution function of the standard normal distribution.
#' 
#' \tabular{lccc}{
#' \strong{Method} \tab \strong{Statistic} \tab \strong{Value when \eqn{P=F_i}} \cr
#' Fisher \tab \eqn{Z_F} \tab \eqn{2-2(F_i-F_{i-1})^{-1}(F_i\log F_i -F_{i-1}\log F_{i-1})} \cr
#' Pearson \tab \eqn{Z_P} \tab \eqn{2-2(F_i-F_{i-1})^{-1}(\overline{F_{i-1}}\log \overline{F_{i-1}}-\overline{F_i}\log \overline{F_i})} \cr
#' George \tab \eqn{Z_G} \tab \eqn{(Z_P-Z_F)/2} \cr
#' Stouffer \tab \eqn{Z_S} \tab \eqn{(F_i-F_{i-1})^{-1}\left[K_{i-1}-K_i\right]} \cr
#' Edgington \tab \eqn{Z_E} \tab \eqn{(F_i+F_{i-1})/2} \cr
#' }
#'
#' @examples
#' methods = c("fisher_mean", "fisher_median", "pearson", "george", "stouffer", "edgington")
#' sapply(methods, function(m) computeZ(0.1, 0.05, m))
#' sapply(methods, function(m) computeZ(0.1, 0, m)) # f_prev = 0
#' sapply(methods, function(m) computeZ(1, 0.9, m)) # f = 1
#' sapply(methods, function(m) computeZ(0.1, 0.1 - 1e-10, m)) # f - f_prev is small
#' @export
computeZ <- function(f, f_prev, method) {
    #stop if f or f_prev is > 1
    if (f > 1 || f_prev > 1) stop("Detected p-value > 1, which is invalid.")
        
    eps <- 1e-10 # small value for numerical stability
    d <- f - f_prev #the difference is also the probability for p-value = f

    if (method == "fisher_mean") {
        if (f_prev == 0) {
            return(2 * (1 - log(f))) #Simplify formula to avoid log(f_prev) if f_prev = 0
        } 
        if (d < eps) {
            return(-2 * log((f + f_prev) / 2)) #use midP to avoid division by d.
        } else {
            return(2 * (1 - (f * log(f) - f_prev * log(f_prev)) / d))
        }

    } else if (method == "fisher_median") {
        return(-2 * log((f + f_prev) / 2))

    } else if (method == "pearson") {
        if (f > 1 - eps) { #f == 1 case, but include eps for numerical stability
            return(2 * (1 - log(1-f_prev))) #Simplify formula to avoid log(1-f) if f = 1
        }
        if (d < eps) {
            return(-2 * log(((1 - f) + (1 - f_prev)) / 2))  #use 1-midP if to avoid division by d.
        } else {
            return(2 - 2 * ((1 - f_prev) * log(1 - f_prev) - (1 - f) * log(1 - f)) / d)
        }

    } else if (method == "george") {
        return( (computeZ(f, f_prev, "pearson") - computeZ(f, f_prev, "fisher_mean") ) / 2)

    } else if (method == "edgington") {
        return((f + f_prev)/2)

    } else if (method == "stouffer") { 
        if (d < eps) {
            return( pnorm((qnorm(f)+qnorm(f_prev))/2)/sqrt(2*pi) ) #use midP to avoid division by d.  
        } else {
            return( (-dnorm(qnorm(f)) + dnorm(qnorm(f_prev)))/(f - f_prev) ) #This formula allows f_prev = 0. It is same as (-exp(-qnorm(f)^2/2)+exp(-qnorm(f_prev)^2/2))/(f-f_prev)/sqrt(2*pi) in Gonzalo's code.
        }
    } else {
        stop ("Invalid method. Choose one of 'fisher_mean', 'fisher_median', 'pearson', 'george', 'stouffer', or 'edgington'.")
    }
}


#' @title Compute Moments of Adjusted Z Statistic
#' @description This function calculates the moments (mean and variance) of the adjusted Z statistic based on a given p-value support vector and a specified combination method.
#' @param p_support A numeric vector of p-values. Its elements must be nonnegative, nondecreasing, and not larger than 1.
#' @param method The combination method that the adjusted Z statistic is related to. One of "fisher_mean" (default), "fisher_median", "pearson", "george", "stouffer", or "edgington".
#' @return A list containing the mean (`Zmean`) and variance (`Zvar`) of the adjusted Z statistic.
#' @details
#' This function relies on the `computeZ` function to calculate the adjusted Z statistic for each element in `p_support`. The mean and variance are then computed based on these Z statistic values and their corresponding probabilities.
#' @examples
#' methods <- c("fisher_mean", "fisher_median", "pearson", "george", "stouffer", "edgington")
#' 
#' # Toy example
#' p_support <- c(0.1, 0.2, 0.5, 1)
#' sapply(methods, function(m) computeZmoment(p_support, m))
#' 
#' # Example for p_support containing many 0's and 1's due to numerical limitations.
#' p_support <- pbinom(0:100000, size = 100000, prob = 0.7)
#' sapply(methods, function(m) computeZmoment(p_support, m))
#' @export
computeZmoment  <- function(p_support, method="fisher_mean") {
    # Validate all elements in p_support are strictly larger than 0, increasingly ordered, and contain 1 (adjusted for numerical stability)
    if (any(p_support < -1e-8) || any(diff(p_support) < -1e-8) || any(p_support > 1 + 1e-8)) {
        stop("Invalid p_support vector. Its elements must be nonnegative, nondecreasing, and not larger than 1.")
    }
    
    # Compute mean and variance of the adjusted Z statistic
    p_support_prev <- c(0, p_support[1:(length(p_support) - 1)]) # Previous p-value for each p-value in p_support
    Zvals <- mapply(computeZ, f = p_support, f_prev = p_support_prev, method = method)
    probs <- p_support - p_support_prev #Probability of each p-value in p_support

    #Remove 0 probabilities or Inf Z values, for numerical stability (0*Inf = NaN in R)
    validIdx = which(probs > 0 & Zvals < Inf)
    Zvals <- Zvals[validIdx]
    probs <- probs[validIdx]
    Zmean <- sum(probs * Zvals)
    Zvar <- sum(probs * (Zvals - Zmean)^2)
    
    return(list(Zmean = Zmean, Zvar = Zvar))
}
