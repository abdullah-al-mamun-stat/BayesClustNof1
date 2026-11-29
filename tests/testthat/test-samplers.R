# small simulated N-of-1 dataset: 6 subjects, 3 blocks, 2 periods of 5 days
make_data <- function(seed = 1) {
  set.seed(seed)
  rows <- list()
  for (i in 1:6) for (b in 1:3) { ord <- sample(0:1)
    for (p in 1:2) rows[[length(rows) + 1]] <- data.frame(ID = i, B = b, P = p, t = 0:4, A = ord[p]) }
  d <- do.call(rbind, rows)
  beta_true <- c(0, 0, 0, 1.5, 1.5, 1.5)
  d$Y <- c(2, 4, 6, 3, 5, 7)[d$ID] + beta_true[d$ID] * d$A + rnorm(nrow(d), 0, 0.5)
  d
}

test_that("samplers run and return the documented components", {
  d <- make_data()
  for (f in list(hierarchical_sampler, clustering_sampler)) {
    fit <- f(400, d$ID, d$Y, d$A, d$t, d$B, d$P)
    expect_equal(nrow(fit$subject_summary), 6)
    expect_true(all(c("subject_summary", "other_summary", "alpha_summary", "gamma_summary",
                      "delta_summary", "posterior_samples") %in% names(fit)))
    expect_equal(nrow(fit$posterior_samples$beta), 200)
  }
})

test_that("same seed gives identical draws", {
  d <- make_data()
  set.seed(5); a <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5, ar1 = TRUE)
  set.seed(5); b <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5, ar1 = TRUE)
  expect_identical(a$raw$beta, b$raw$beta)
  expect_identical(a$raw$zeta_beta, b$raw$zeta_beta)
})

test_that("treatment effects are recovered and responders cluster together", {
  d <- make_data(2)
  set.seed(3); fit <- clustering_sampler(4000, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5)
  expect_lt(max(abs(fit$subject_summary$beta - c(0, 0, 0, 1.5, 1.5, 1.5))), 0.5)
  expect_gt(fit$coclustering_beta[4, 5], 0.5)
  expect_lt(fit$coclustering_beta[1, 4], 0.2)
})

test_that("partition estimate behaves", {
  L <- rbind(c(1, 1, 2, 2), c(1, 1, 2, 2), c(1, 2, 2, 2))
  expect_equal(estimate_partition(L, "Binder")$labels, c(1, 1, 2, 2))
  expect_equal(estimate_partition(L, "VI")$labels, c(1, 1, 2, 2))
})

test_that("included data sets have the documented structure", {
  expect_equal(dim(nof1_example), c(600L, 7L))
  expect_equal(length(unique(raynaud$ID)), 38L)
  expect_equal(nrow(raynaud), 1537L)
  expect_true(all(raynaud$A %in% 0:1) && all(raynaud$P %in% 1:2))
  expect_false(is.unsorted(raynaud$ID))
})

test_that("no-pooling reference (fixed variances) runs", {
  d <- make_data()
  fit <- hierarchical_sampler(400, d$ID, d$Y, d$A, d$t, d$B, d$P, sigma_sq_mu = 25, sigma_sq_beta = 25)
  expect_equal(nrow(fit$subject_summary), 6)
})

test_that("clust_prob = 0 gives the hierarchical model's structure; values outside [0, 1] are refused", {
  d <- make_data()
  set.seed(3)
  fit <- clustering_sampler(600, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0, ar1 = TRUE)
  N <- length(unique(d$ID))
  expect_true(all(apply(fit$raw$zeta_beta, 1, function(z) length(unique(z))) == N))
  expect_true(all(apply(fit$raw$zeta_mu,   1, function(z) length(unique(z))) == N))
  expect_false(any(is.na(unlist(fit$posterior_samples))))
  expect_false(any(is.na(unlist(fit$subject_summary[, -1]))))
  expect_equal(unname(fit$coclustering_beta), diag(N))
  expect_error(clustering_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 1.1))
  expect_error(clustering_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = -0.1))
  expect_error(clustering_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 1, sampler = "lone-home"))
})

test_that("clust_prob = 1 gives complete pooling (one cluster)", {
  d <- make_data()
  set.seed(4)
  fit <- clustering_sampler(600, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 1, ar1 = TRUE)
  K <- function(z) apply(z, 1, function(x) length(unique(x)))
  expect_true(all(K(fit$raw$zeta_beta)[101:600] == 1))
  expect_true(all(K(fit$raw$zeta_mu)[101:600] == 1))
  expect_true(all(apply(fit$posterior_samples$beta, 1, function(x) diff(range(x))) == 0))
  expect_false(any(is.na(unlist(fit$posterior_samples))))
})

test_that("the one-sweep moves are the default; sampler = 'lone-home' gives the 0.1.x moves", {
  d <- make_data()
  set.seed(6); a <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5, sampler = "lone-home")
  set.seed(6); b <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5)
  set.seed(6); c1 <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.5, sampler = "one-sweep")
  expect_identical(b$posterior_samples, c1$posterior_samples)
  expect_false(identical(a$posterior_samples$beta, b$posterior_samples$beta))
  expect_identical(a$hyperparameters$sampler, "lone-home"); expect_identical(b$hyperparameters$sampler, "one-sweep")
  expect_error(clustering_sampler(10, d$ID, d$Y, d$A, d$t, d$B, d$P, sampler = "split"))
})
