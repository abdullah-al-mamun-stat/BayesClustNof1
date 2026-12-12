#' Fit any model of the package to a series of N-of-1 trials
#'
#' A single interface to all models of the paper. The data are given as a data
#' frame; the function calls \code{\link{clustering_sampler}},
#' \code{\link{hierarchical_sampler}}, \code{\link{dp_sampler}},
#' \code{\link{exnex_sampler}} or \code{\link{mem_fit}} and returns their output,
#' with the model and its settings in \code{$model}. The defaults are the
#' recommendations of the paper: AR(1) errors within treatment periods, 20,000
#' iterations and, for the clustering model, the clustering probabilities
#' estimated with \eqn{Beta(1, 1)} priors.
#'
#' \tabular{ll}{
#'   \code{model} \tab model fitted \cr
#'   \code{"clustering"} \tab home-host clustering model; \code{clust_prob = "estimate"}
#'     (default) estimates \eqn{p_c}, a number fixes it \cr
#'   \code{"hierarchical"} \tab hierarchical model (global borrowing) \cr
#'   \code{"dp"} \tab Dirichlet-process mixture; \code{kappa = "gamma"} (default) gives
#'     \eqn{\kappa \sim Gamma(1, 1)}, \code{"calibrated"} the concentration with the prior
#'     mean number of clusters of the clustering model with \eqn{p_c = 0.3} (or
#'     \code{clust_prob}, if a number), and a number fixes it \cr
#'   \code{"exnex"} \tab exchangeability-nonexchangeability model \cr
#'   \code{"mem"} \tab two-stage multisource exchangeability model (no MCMC) \cr
#'   \code{"no_pooling"} \tab hierarchical model with the between-patient variances
#'     fixed at 25 (reference with essentially no pooling) \cr
#'   \code{"complete_pooling"} \tab clustering model with \eqn{p_c = 1}: one baseline and
#'     one treatment effect for all patients
#' }
#'
#' @param data A data frame with one row per observation, sorted by patient and
#'   time, with the columns named in \code{columns}.
#' @param model The model; see Details.
#' @param clust_prob For \code{model = "clustering"}: \code{"estimate"} (default)
#'   or a fixed clustering probability between 0 and 1 (inclusive).
#' @param kappa For \code{model = "dp"}: \code{"gamma"} (default),
#'   \code{"calibrated"} or a fixed positive concentration.
#' @param iter Total number of MCMC iterations; the first half is burn-in.
#' @param ar1 Logical; AR(1) errors within treatment periods (default \code{TRUE}).
#' @param seed If not \code{NULL}, the random seed set before fitting.
#' @param columns Names of the columns of \code{data} holding the patient
#'   identifier (\code{ID}), outcome (\code{Y}), treatment (\code{A}), day within
#'   the period (\code{t}), block (\code{B}) and period within the block (\code{P}).
#' @param ... Further arguments passed to the function that fits the model.
#' @return The output of the function that fits the model (see its help page),
#'   of class \code{"nof1_fit"}, with \code{$model} added. Use
#'   \code{\link{patient_effects}} for the patient-specific treatment effects.
#' @examples
#' fit <- nof1_fit(nof1_example, model = "clustering", iter = 2000, seed = 1)
#' fit
#' patient_effects(fit)
#' \donttest{
#' # all models of the paper on the same data
#' models <- c("hierarchical", "clustering", "dp", "exnex", "mem")
#' fits <- lapply(models, function(m) nof1_fit(nof1_example, model = m, iter = 4000, seed = 1))
#' names(fits) <- models
#' sapply(fits, function(f) round(patient_effects(f)$mean, 2))
#' }
#' @export
nof1_fit <- function(data, model = c("clustering", "hierarchical", "dp", "exnex", "mem",
                                     "no_pooling", "complete_pooling"),
                     clust_prob = "estimate", kappa = "gamma", iter = 20000, ar1 = TRUE, seed = NULL,
                     columns = c(ID = "ID", Y = "Y", A = "A", t = "t", B = "B", P = "P"), ...) {
  model <- match.arg(model)
  if (!is.data.frame(data)) stop("data must be a data frame.")
  need <- c("ID", "Y", "A", "t", "B", "P")
  if (is.null(names(columns)) || !all(need %in% names(columns)))
    stop("columns must name the columns for ID, Y, A, t, B and P, e.g. c(ID = \"patient\", Y = \"score\", ...).")
  miss <- setdiff(unname(columns[need]), names(data))
  if (length(miss)) stop("column(s) not found in data: ", paste(miss, collapse = ", "))
  v <- lapply(columns[need], function(nm) data[[nm]]); names(v) <- need
  if (anyNA(unlist(v, use.names = FALSE))) stop("data contain missing values in the model columns.")
  runs <- rle(as.character(v$ID))$values
  if (anyDuplicated(runs)) stop("the rows of each patient must be contiguous: sort data by patient and time.")
  N <- length(unique(v$ID))
  if (!is.null(seed)) set.seed(seed)
  base <- list(iter = iter, ID = v$ID, Y = v$Y, A = v$A, t = v$t, B = v$B, P = v$P, ar1 = ar1)
  settings <- list(iter = iter, ar1 = ar1, seed = seed)
  fit <- switch(model,
    clustering = {
      if (identical(clust_prob, "estimate")) {
        settings$clust_prob <- "estimated, Beta prior"
        do.call(clustering_sampler, c(base, list(clust_prob = 0.3, estimate_pc = TRUE), list(...)))
      } else {
        if (!is.numeric(clust_prob)) stop("clust_prob must be \"estimate\" or a number in [0, 1].")
        settings$clust_prob <- clust_prob
        do.call(clustering_sampler, c(base, list(clust_prob = clust_prob), list(...)))
      }
    },
    hierarchical = do.call(hierarchical_sampler, c(base, list(...))),
    no_pooling = do.call(hierarchical_sampler, c(base, list(sigma_sq_mu = 25, sigma_sq_beta = 25), list(...))),
    complete_pooling = do.call(clustering_sampler, c(base, list(clust_prob = 1), list(...))),
    dp = {
      if (identical(kappa, "gamma")) {
        settings$kappa <- "estimated, Gamma prior"
        do.call(dp_sampler, c(base, list(...)))
      } else {
        k <- if (identical(kappa, "calibrated")) {
          pc <- if (is.numeric(clust_prob)) clust_prob else 0.3
          calibrate_dp_kappa(N, pc)
        } else if (is.numeric(kappa)) kappa else stop("kappa must be \"gamma\", \"calibrated\" or a positive number.")
        settings$kappa <- k
        do.call(dp_sampler, c(base, list(kappa_mu = k, kappa_beta = k), list(...)))
      }
    },
    exnex = do.call(exnex_sampler, c(base, list(...))),
    mem = {
      settings$iter <- NULL; settings$seed <- NULL
      do.call(mem_fit, c(base[c("ID", "Y", "A", "t", "B", "P", "ar1")], list(...)))
    })
  fit$model <- c(list(name = model), settings)
  class(fit) <- c("nof1_fit", class(fit))
  fit
}

#' Patient-specific treatment effects from any fitted model
#'
#' Posterior mean, credible interval and posterior probabilities of a positive
#' and of a negative effect for each patient. Which sign is a benefit depends
#' on the outcome: if lower values are better (as for the Raynaud Condition
#' Score), a negative effect favors the active treatment.
#'
#' @param fit The output of \code{\link{nof1_fit}}, \code{\link{clustering_sampler}},
#'   \code{\link{hierarchical_sampler}}, \code{\link{dp_sampler}},
#'   \code{\link{exnex_sampler}} or \code{\link{mem_fit}}.
#' @param level Probability of the equal-tailed credible interval (for a MEM fit,
#'   only 0.95).
#' @return A data frame with columns \code{ID}, \code{mean}, \code{lower},
#'   \code{upper}, \code{Pr_positive} and \code{Pr_negative}.
#' @examples
#' fit <- nof1_fit(nof1_example, model = "hierarchical", iter = 2000, seed = 1)
#' patient_effects(fit)
#' @export
patient_effects <- function(fit, level = 0.95) {
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) stop("level must be in (0, 1).")
  if (!is.null(fit$first_stage)) {                     # mem_fit()
    if (abs(level - 0.95) > 1e-12) stop("for a MEM fit only level = 0.95 is available.")
    s <- fit$subject_summary
    return(data.frame(ID = s$ID, mean = s$beta, lower = s$lower_95, upper = s$upper_95,
                      Pr_positive = s$Pr_positive, Pr_negative = s$Pr_negative))
  }
  b <- fit$posterior_samples$beta
  if (is.null(b)) stop("fit does not contain posterior draws of the treatment effects.")
  a <- (1 - level) / 2
  q <- apply(b, 2, stats::quantile, probs = c(a, 1 - a), names = FALSE)
  data.frame(ID = fit$subject_summary$ID, mean = colMeans(b), lower = q[1, ], upper = q[2, ],
             Pr_positive = colMeans(b > 0), Pr_negative = colMeans(b < 0))
}

#' @export
print.nof1_fit <- function(x, ...) {
  m <- x$model
  cat("BayesClustNof1 fit: model =", m$name, "\n")
  st <- m[setdiff(names(m), "name")]
  st <- st[!vapply(st, is.null, logical(1))]
  if (length(st)) cat(paste0("  ", names(st), " = ", vapply(st, function(z) paste(format(z), collapse = ", "), ""),
                             collapse = "\n"), "\n", sep = "")
  pe <- patient_effects(x)
  cat("Patient-specific treatment effects (posterior mean, 95% interval):\n")
  print(data.frame(ID = pe$ID, mean = round(pe$mean, 3), lower = round(pe$lower, 3), upper = round(pe$upper, 3),
                   Pr_positive = round(pe$Pr_positive, 3), Pr_negative = round(pe$Pr_negative, 3)), row.names = FALSE)
  invisible(x)
}
