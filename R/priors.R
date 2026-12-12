#' Prior distribution of the number of clusters
#'
#' For the home-host clustering prior \eqn{p(\zeta) \propto r^{N-K}},
#' \eqn{r = p_c/(1-p_c)}, the prior on the number of clusters \eqn{K} is
#' \deqn{p(K) \propto \binom{N}{K} K^{N-K} r^{N-K},}
#' with normalizing constant
#' \eqn{Z(r) = \sum_{K=1}^{N} \binom{N}{K} K^{N-K} r^{N-K}} (Proposition 1 of the
#' paper). For a Dirichlet-process mixture with concentration \eqn{\kappa},
#' \eqn{p(K) = \kappa^K |s(N, K)| \Gamma(\kappa)/\Gamma(\kappa + N)}, where
#' \eqn{|s(N, K)|} are the unsigned Stirling numbers of the first kind.
#' Give exactly one of \code{clust_prob} and \code{kappa}.
#'
#' @param N Number of patients.
#' @param clust_prob Clustering probability \eqn{p_c} of the home-host prior
#'   (\eqn{0 \le p_c \le 1}).
#' @param kappa Concentration of a Dirichlet-process prior (\eqn{\kappa > 0}).
#' @return A list with \code{prob} (the prior probabilities of \eqn{K = 1, \dots, N}),
#'   \code{mean} (the prior mean of \eqn{K}) and, for the home-host prior,
#'   \code{log_Z} (\eqn{\log Z(r)}, \code{NA} for \eqn{p_c} equal to 0 or 1).
#' @examples
#' # prior mean number of clusters for N = 10 and p_c = 0.1, 0.3, 0.5, 0.9
#' sapply(c(0.1, 0.3, 0.5, 0.9), function(pc) prior_n_clusters(10, clust_prob = pc)$mean)
#' prior_n_clusters(38, clust_prob = 0.3)$mean
#' prior_n_clusters(10, kappa = calibrate_dp_kappa(10))$mean
#' @seealso \code{\link{calibrate_dp_kappa}}.
#' @export
prior_n_clusters <- function(N, clust_prob = NULL, kappa = NULL) {
  if (!is.numeric(N) || length(N) != 1L || N < 1 || N != round(N)) stop("N must be a positive integer.")
  if (is.null(clust_prob) == is.null(kappa)) stop("give exactly one of clust_prob and kappa.")
  K <- seq_len(N)
  if (!is.null(clust_prob)) {
    if (!is.numeric(clust_prob) || length(clust_prob) != 1L || clust_prob < 0 || clust_prob > 1)
      stop("clust_prob must be in [0, 1].")
    if (clust_prob == 0) return(list(prob = as.numeric(K == N), mean = N, log_Z = NA_real_))
    if (clust_prob == 1) return(list(prob = as.numeric(K == 1), mean = 1, log_Z = NA_real_))
    lw <- lchoose(N, K) + (N - K) * log(K) + (N - K) * log(clust_prob / (1 - clust_prob))
    mx <- max(lw); w <- exp(lw - mx)
    return(list(prob = w / sum(w), mean = sum(K * w) / sum(w), log_Z = mx + log(sum(w))))
  }
  if (!is.numeric(kappa) || length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) stop("kappa must be positive.")
  ls <- log_stirling1_unsigned(N)                    # log |s(N, K)|, K = 1..N
  lw <- K * log(kappa) + ls + lgamma(kappa) - lgamma(kappa + N)
  p <- exp(lw - max(lw)); p <- p / sum(p)
  list(prob = p, mean = sum(kappa / (kappa + 0:(N - 1))))
}

#' Calibrate the concentration of a Dirichlet-process mixture
#'
#' Finds the concentration \eqn{\kappa} for which the prior mean number of
#' clusters of a Dirichlet-process mixture, \eqn{\sum_{i=0}^{N-1} \kappa/(\kappa + i)},
#' equals that of the home-host clustering prior with clustering probability
#' \code{clust_prob} (the DP-cal model of the paper). For the paper's values
#' (\eqn{p_c = 0.3}) this gives \eqn{\kappa = 3.93}, 6.05 and 9.12 for \eqn{N = 10},
#' 20 and 38.
#'
#' @param N Number of patients.
#' @param clust_prob Clustering probability of the home-host prior, strictly
#'   between 0 and 1.
#' @return The calibrated concentration.
#' @examples
#' calibrate_dp_kappa(10)
#' calibrate_dp_kappa(38, clust_prob = 0.3)
#' @seealso \code{\link{dp_sampler}}, \code{\link{prior_n_clusters}}.
#' @export
calibrate_dp_kappa <- function(N, clust_prob = 0.3) {
  if (!is.numeric(clust_prob) || length(clust_prob) != 1L || clust_prob <= 0 || clust_prob >= 1)
    stop("clust_prob must be strictly between 0 and 1.")
  if (!is.numeric(N) || length(N) != 1L || N < 2 || N != round(N)) stop("N must be an integer of at least 2.")
  # the computation used for the paper (same root-finding settings, so the same value)
  EK_homehost <- function(N, pc) { r <- pc / (1 - pc); K <- 1:N
    lw <- lchoose(N, K) + (N - K) * log(K) + (N - K) * log(r); w <- exp(lw - max(lw)); sum(K * w) / sum(w) }
  EK_dp <- function(N, kappa) sum(kappa / (kappa + 0:(N - 1)))
  stats::uniroot(function(k) EK_dp(N, k) - EK_homehost(N, clust_prob), c(1e-3, 1e4))$root
}

# log of the unsigned Stirling numbers of the first kind |s(N, K)|, K = 1..N
log_stirling1_unsigned <- function(N) {
  ls <- 0                                            # |s(1, 1)| = 1
  if (N > 1) for (n in 1:(N - 1)) {                  # |s(n+1, k)| = n |s(n, k)| + |s(n, k-1)|
    a <- c(log(n) + ls, -Inf)                        # k = 1..n+1, first term
    b <- c(-Inf, ls)                                 # second term
    m <- pmax(a, b)
    ls <- m + log(exp(a - m) + exp(b - m))
  }
  ls
}
