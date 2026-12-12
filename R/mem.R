#' Two-stage multisource exchangeability model (MEM) for series of N-of-1 trials
#'
#' Multisource exchangeability models (Kaizer et al., 2018) work from summary
#' estimates, so they are fitted in two stages.
#' \enumerate{
#'   \item The outcome model of the package, with the baselines, the treatment
#'     effects and the time, block and period effects all as fixed effects, is
#'     fitted by generalized least squares, with AR(1) errors that restart in every
#'     treatment period (Prais-Winsten transformation; \eqn{\rho} by maximum
#'     profile likelihood over \eqn{(-0.95, 0.95)}) or with independent errors.
#'     This gives each patient's estimate \eqn{\hat\beta_i} and standard error
#'     \eqn{s_i}.
#'   \item Each patient in turn is the primary source and the others are
#'     supplementary sources. A Gaussian MEM with known variances \eqn{s_i^2}, flat
#'     priors on the source means and prior probability \code{prior_ex} that each
#'     source is exchangeable with the primary one averages in closed form over all
#'     sets of exchangeable sources. If there are more than \code{max_sources}
#'     sources, the iterated MEM of Brown et al. (2021) keeps the
#'     \code{max_sources} sources with the largest marginal posterior probability of
#'     exchangeability (each from the MEM with the primary source and that source
#'     alone).
#' }
#' No random numbers are used. The posterior of each patient's effect is a
#' mixture of normal distributions; its 95\% interval is computed from the
#' mixture distribution function.
#'
#' @inheritParams hierarchical_sampler
#' @param ar1 Logical; AR(1) errors within each treatment period in the first stage
#'   (default \code{TRUE}, as in the paper).
#' @param max_sources Maximum number of supplementary sources kept for each
#'   patient (iterated MEM); the paper uses 10.
#' @param prior_ex Prior probability that a source is exchangeable with the
#'   primary source.
#' @return A list with
#'   \item{subject_summary}{for each patient, the MEM posterior mean of
#'     \eqn{\beta_i}, its 95\% interval and the posterior probabilities that
#'     \eqn{\beta_i > 0} and \eqn{\beta_i < 0};}
#'   \item{first_stage}{the first-stage estimates, standard errors, intervals
#'     \eqn{\hat\beta_i \pm 1.96 s_i} and normal-approximation probabilities;}
#'   \item{sources}{for each patient, the supplementary sources kept and their
#'     posterior probabilities of exchangeability with the primary source;}
#'   \item{rho, sigma_sq}{the first-stage autocorrelation and error variance;}
#'   \item{settings}{the arguments used.}
#' @references
#' Kaizer, A. M., Koopmeiners, J. S. and Hobbs, B. P. (2018). Bayesian hierarchical
#' modeling based on multisource exchangeability. \emph{Biostatistics} 19, 169--184.
#'
#' Brown, R., Fan, Y., Das, K. and Wolfson, J. (2021). Iterated multisource
#' exchangeability models for individualized inference with an application to
#' mobile sensor data. \emph{Biometrics} 77, 401--412.
#' @examples
#' d <- nof1_example
#' fit <- mem_fit(ID = d$ID, Y = d$Y, A = d$A, t = d$t, B = d$B, P = d$P)
#' fit$subject_summary
#' fit$first_stage
#' @seealso \code{\link{nof1_fit}}.
#' @export
mem_fit <- function(ID, Y, A, t, B, P, ar1 = TRUE, max_sources = 10, prior_ex = 0.5) {
  n <- length(Y)
  if (any(lengths(list(ID, A, t, B, P)) != n)) stop("ID, Y, A, t, B and P must have the same length.")
  if (anyNA(ID) || anyNA(Y) || anyNA(A) || anyNA(t) || anyNA(B) || anyNA(P)) stop("missing values are not allowed.")
  if (length(unique(A)) != 2L) stop("A must take exactly two values (control and active treatment).")
  if (!is.numeric(max_sources) || length(max_sources) != 1L || max_sources < 1)
    stop("max_sources must be a positive integer.")
  if (!is.numeric(prior_ex) || length(prior_ex) != 1L || prior_ex <= 0 || prior_ex >= 1)
    stop("prior_ex must be strictly between 0 and 1.")
  A01 <- as.numeric(A == sort(unique(A))[2])        # lowest value = control, as in the samplers
  fs <- mem_first_stage(ID, Y, A01, t, B, P, ar1 = ar1)
  b <- fs$b; s <- fs$s; N <- length(b); ids <- sort(unique(ID))
  sm <- matrix(NA_real_, N, 4, dimnames = list(NULL, c("mean", "lo", "hi", "p_pos")))
  src <- vector("list", N)
  for (i in seq_len(N)) {
    o <- setdiff(seq_len(N), i)
    if (length(o) > max_sources) {
      sc <- mem_marginal(b[i], s[i], b[o], s[o], prior_ex)
      o <- o[order(-sc)][seq_len(max_sources)]
    }
    m <- mem_full(b[i], s[i], b[o], s[o], prior_ex)
    sm[i, ] <- mem_mix_summary(m)
    src[[i]] <- data.frame(source = ids[o], Pr_exchangeable = unname(m$p_incl), row.names = NULL)
  }
  names(src) <- as.character(ids)
  list(subject_summary = data.frame(ID = ids, beta = sm[, "mean"], lower_95 = sm[, "lo"], upper_95 = sm[, "hi"],
                                    Pr_positive = sm[, "p_pos"], Pr_negative = 1 - sm[, "p_pos"]),
       first_stage = data.frame(ID = ids, estimate = b, se = s, lower_95 = b - 1.96 * s, upper_95 = b + 1.96 * s,
                                Pr_positive = stats::pnorm(b / s), Pr_negative = stats::pnorm(-b / s)),
       sources = src, rho = fs$rho, sigma_sq = fs$sigma2,
       settings = list(ar1 = ar1, max_sources = max_sources, prior_ex = prior_ex))
}

# ---------------------------------------------------------------------------------
# Internal functions (the code used for the MEM results of the paper).
# ---------------------------------------------------------------------------------

# Stage 1: generalized least squares with patient means and effects as fixed effects;
# AR(1) errors restart in every treatment period (Prais-Winsten), rho by profile likelihood.
mem_first_stage <- function(ID, Y, A, t, B, P, ar1 = TRUE) {
  id <- factor(ID); N <- nlevels(id)
  Bf <- factor(B); P01 <- as.numeric(P != sort(unique(P))[1])
  X <- cbind(stats::model.matrix(~ id - 1), stats::model.matrix(~ id:A - 1), t = t,
             if (nlevels(Bf) > 1) stats::model.matrix(~ Bf)[, -1, drop = FALSE] else NULL, P = P01)
  first <- c(TRUE, (ID[-1] != ID[-length(ID)]) | (B[-1] != B[-length(B)]) | (P[-1] != P[-length(P)]))
  npers <- sum(first)
  pw <- function(v, rho) { out <- v - rho * c(0, v[-length(v)]); out[first] <- sqrt(1 - rho^2) * v[first]; out }
  fit_rho <- function(rho) { Xs <- apply(X, 2, pw, rho = rho); ys <- pw(Y, rho); f <- stats::lm.fit(Xs, ys); list(f = f, Xs = Xs) }
  prof <- function(rho) { f <- fit_rho(rho)$f; n <- length(Y); -0.5 * n * log(sum(f$residuals^2) / n) + 0.5 * npers * log(1 - rho^2) }
  rho <- if (ar1) stats::optimize(prof, c(-0.95, 0.95), maximum = TRUE)$maximum else 0
  ff <- fit_rho(rho); f <- ff$f
  p <- f$rank; s2 <- sum(f$residuals^2) / (length(Y) - p)
  XtXi <- chol2inv(qr.R(f$qr))[order(f$qr$pivot), order(f$qr$pivot)]
  bi <- (N + 1):(2 * N)
  list(b = unname(f$coefficients[bi]), s = unname(sqrt(s2 * diag(XtXi)[bi])), rho = rho, sigma2 = s2)
}

.mem_cache <- new.env(parent = emptyenv())
mem_configs <- function(H) {
  key <- as.character(H)
  if (is.null(.mem_cache[[key]])) .mem_cache[[key]] <- as.matrix(expand.grid(rep(list(0:1), H)))
  .mem_cache[[key]]
}

# full MEM for the primary source (bp, sp) and sources (bh, sh): mixture weights, means, sds
mem_full <- function(bp, sp, bh, sh, prior = 0.5) {
  H <- length(bh); C <- mem_configs(H); wp <- 1 / sp^2; wh <- 1 / sh^2
  W  <- wp + drop(C %*% wh); S1 <- wp * bp + drop(C %*% (wh * bh)); S2 <- wp * bp^2 + drop(C %*% (wh * bh^2))
  k <- rowSums(C)
  logm <- -0.5 * k * log(2 * pi) - log(sp) - drop(C %*% log(sh)) - 0.5 * log(W) - 0.5 * (S2 - S1^2 / W)
  logp <- logm + k * log(prior) + (H - k) * log(1 - prior)
  w <- exp(logp - max(logp)); w <- w / sum(w)
  list(w = w, mean = S1 / W, sd = sqrt(1 / W), p_incl = drop(crossprod(C, w)))
}

# marginal posterior probability that source h alone is exchangeable with the primary source
mem_marginal <- function(bp, sp, bh, sh, prior = 0.5) {
  W <- 1 / sp^2 + 1 / sh^2
  lm1 <- -0.5 * log(2 * pi) - log(sp) - log(sh) - 0.5 * log(W) - 0.5 * (bp - bh)^2 / (sp^2 + sh^2)   # E = {h}
  lm0 <- -log(sp) - 0.5 * log(1 / sp^2)                                                           # E = {} : = 0
  1 / (1 + exp(lm0 + log(1 - prior) - lm1 - log(prior)))
}

# mean, 95% interval (from the mixture distribution function) and P(beta > 0)
mem_mix_summary <- function(m) {
  mn <- sum(m$w * m$mean)
  cdf <- function(x) sum(m$w * stats::pnorm(x, m$mean, m$sd))
  lo <- min(m$mean - 8 * m$sd); hi <- max(m$mean + 8 * m$sd)
  q <- function(p) stats::uniroot(function(x) cdf(x) - p, c(lo, hi), tol = 1e-9)$root
  c(mean = mn, lo = q(0.025), hi = q(0.975), p_pos = 1 - cdf(0))
}
