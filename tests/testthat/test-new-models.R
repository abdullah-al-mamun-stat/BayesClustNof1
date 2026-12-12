# Tests of the models added in version 0.4.0: estimated clustering probability, Dirichlet-process
# mixtures, EXNEX, two-stage MEM, the prior on the number of clusters and nof1_fit().

small_data <- function(seed = 1) {
  set.seed(seed)
  rows <- list()
  for (i in 1:6) for (b in 1:3) { ord <- sample(0:1)
    for (p in 1:2) rows[[length(rows) + 1]] <- data.frame(ID = i, B = b, P = p, t = 0:4, A = ord[p]) }
  d <- do.call(rbind, rows)
  beta_true <- c(0, 0, 0, 1.5, 1.5, 1.5)
  d$Y <- c(2, 4, 6, 3, 5, 7)[d$ID] + beta_true[d$ID] * d$A + rnorm(nrow(d), 0, 0.5)
  d
}

test_that("prior on the number of clusters matches Proposition 1 and brute-force enumeration", {
  m <- sapply(c(0.1, 0.3, 0.5, 0.9), function(pc) prior_n_clusters(10, clust_prob = pc)$mean)
  expect_equal(round(m, 2), c(6.91, 5.35, 4.53, 3.02))      # 5.34997: 5.3 to one decimal
  expect_equal(round(prior_n_clusters(20, clust_prob = 0.3)$mean, 1), 9.2)
  expect_equal(round(prior_n_clusters(38, clust_prob = 0.3)$mean, 1), 15.4)
  expect_lte(prior_n_clusters(10, clust_prob = 0.9)$prob[1], 0.002)
  # brute force for N = 4: all indicator vectors with zeta[zeta[i]] = zeta[i], weight r^(N - K)
  N <- 4; pc <- 0.4; r <- pc / (1 - pc)
  g <- as.matrix(expand.grid(rep(list(1:N), N)))
  ok <- apply(g, 1, function(z) all(z[z] == z))
  K <- apply(g[ok, ], 1, function(z) sum(z == seq_len(N)))
  w <- r^(N - K)
  pr <- prior_n_clusters(N, clust_prob = pc)
  expect_equal(pr$log_Z, log(sum(w)))
  expect_equal(pr$prob, as.numeric(tapply(w, factor(K, levels = 1:N), sum) / sum(w)))
  expect_equal(prior_n_clusters(5, clust_prob = 0)$mean, 5)
  expect_equal(prior_n_clusters(5, clust_prob = 1)$mean, 1)
  # Dirichlet process: Stirling numbers |s(4, k)| = 6, 11, 6, 1 and the mean sum kappa / (kappa + i)
  kap <- 1.7
  pd <- prior_n_clusters(4, kappa = kap)
  expect_equal(pd$prob, c(6, 11, 6, 1) * kap^(1:4) / prod(kap + 0:3))
  expect_equal(pd$mean, sum((1:4) * pd$prob))
  expect_error(prior_n_clusters(4))
  expect_error(prior_n_clusters(4, clust_prob = 0.3, kappa = 1))
})

test_that("calibrated DP concentrations are those of the paper", {
  expect_equal(round(sapply(c(10, 20, 38), calibrate_dp_kappa), 2), c(3.93, 6.05, 9.12))
  k <- calibrate_dp_kappa(20, 0.3)
  expect_equal(prior_n_clusters(20, kappa = k)$mean, prior_n_clusters(20, clust_prob = 0.3)$mean, tolerance = 1e-4)
})

test_that("clustering model with estimated p_c", {
  d <- small_data()
  set.seed(2)
  f <- clustering_sampler(600, d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE, estimate_pc = TRUE)
  expect_true(all(c("pc_mu", "pc_beta") %in% names(f$posterior_samples)))
  expect_true(all(f$posterior_samples$pc_beta > 0 & f$posterior_samples$pc_beta < 1))
  expect_true(all(c("pc_mu", "pc_beta") %in% f$other_summary$parameter))
  expect_gt(mean(f$raw$accept_pc_beta), 0)
  # a fixed p_c gives no p_c output (as in version 0.3.0)
  set.seed(2); g <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P)
  expect_null(g$raw$pc_beta); expect_null(g$posterior_samples$pc_beta)
  # a very concentrated prior keeps p_c near its centre
  set.seed(3)
  h <- clustering_sampler(800, d$ID, d$Y, d$A, d$t, d$B, d$P, estimate_pc = TRUE, pc_prior = c(30000, 70000))
  expect_lt(abs(mean(h$posterior_samples$pc_beta) - 0.3), 0.01)
  expect_error(clustering_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0, estimate_pc = TRUE))
  expect_error(clustering_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, estimate_pc = TRUE, pc_prior = c(1, -1)))
  set.seed(9); a <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, estimate_pc = TRUE)
  set.seed(9); b <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, estimate_pc = TRUE)
  expect_identical(a$raw, b$raw)
})

test_that("Dirichlet-process mixture", {
  d <- small_data()
  set.seed(4); f <- dp_sampler(600, d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE)
  expect_equal(nrow(f$subject_summary), 6)
  expect_true(all(f$posterior_samples$kappa_beta > 0))
  expect_gt(stats::var(f$posterior_samples$kappa_beta), 0)
  S <- f$coclustering_beta
  expect_equal(S, t(S)); expect_equal(unname(diag(S)), rep(1, 6))
  set.seed(4); g <- dp_sampler(400, d$ID, d$Y, d$A, d$t, d$B, d$P, kappa_mu = 2, kappa_beta = 2.5)
  expect_true(all(g$posterior_samples$kappa_beta == 2.5) && all(g$posterior_samples$kappa_mu == 2))
  # each patient's value is that of its cluster
  B <- g$posterior_samples$beta; L <- g$posterior_samples$c_beta
  expect_true(all(sapply(seq_len(nrow(B)), function(s) all(tapply(B[s, ], L[s, ], function(x) diff(range(x))) == 0))))
  expect_error(dp_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, kappa_beta = -1))
  set.seed(9); a <- dp_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P)
  set.seed(9); b <- dp_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P)
  expect_identical(a$raw, b$raw)
})

test_that("EXNEX model", {
  d <- small_data()
  set.seed(5); f <- exnex_sampler(600, d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE)
  ex <- f$exchangeability_summary
  expect_equal(nrow(ex), 6)
  expect_true(all(ex$Pr_EX_beta >= 0 & ex$Pr_EX_beta <= 1))
  expect_true(all(f$posterior_samples$ex_beta %in% 0:1))
  # with prior probability of exchangeability close to 1 every patient is exchangeable
  set.seed(5); g <- exnex_sampler(400, d$ID, d$Y, d$A, d$t, d$B, d$P, pi_ex = 1 - 1e-9)
  expect_true(all(g$exchangeability_summary$Pr_EX_beta == 1))
  expect_error(exnex_sampler(100, d$ID, d$Y, d$A, d$t, d$B, d$P, pi_ex = 1))
  set.seed(9); a <- exnex_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P)
  set.seed(9); b <- exnex_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P)
  expect_identical(a$raw, b$raw)
})

test_that("two-stage MEM: first stage, closed form and source selection", {
  d <- small_data()
  # with independent errors the first stage is ordinary least squares
  f0 <- mem_fit(d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = FALSE)
  ols <- stats::lm(Y ~ 0 + factor(ID) + factor(ID):A + t + factor(B) + I(P == 2), data = d)
  b_ols <- unname(stats::coef(ols)[grep(":A", names(stats::coef(ols)))])
  expect_equal(f0$first_stage$estimate, b_ols, tolerance = 1e-10)
  expect_equal(f0$rho, 0)
  # closed-form mixture weights equal numerical integration of the likelihood
  bp <- 0.3; sp <- 0.4; bh <- c(0.1, 1.2); sh <- c(0.5, 0.3)
  m <- BayesClustNof1:::mem_full(bp, sp, bh, sh, 0.5)
  C <- BayesClustNof1:::mem_configs(2)
  marg <- apply(C, 1, function(e) {
    lik <- function(th) sapply(th, function(x) stats::dnorm(bp, x, sp) * prod(stats::dnorm(bh[e == 1], x, sh[e == 1])))
    stats::integrate(lik, -Inf, Inf, rel.tol = 1e-10)$value   # non-exchangeable sources: factor 1 (flat prior)
  })
  expect_equal(m$w, marg / sum(marg), tolerance = 1e-7)
  # iterated MEM keeping all sources equals the full MEM
  fa <- mem_fit(d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE, max_sources = 5)
  fb <- mem_fit(d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE, max_sources = 50)
  expect_equal(fa$subject_summary, fb$subject_summary)
  fc <- mem_fit(d$ID, d$Y, d$A, d$t, d$B, d$P, ar1 = TRUE, max_sources = 2)
  expect_true(all(vapply(fc$sources, nrow, 1L) == 2L))
  expect_true(all(fc$subject_summary$lower_95 < fc$subject_summary$upper_95))
  expect_error(mem_fit(d$ID, d$Y, rep(1, nrow(d)), d$t, d$B, d$P))
})

test_that("nof1_fit() fits every model and patient_effects() summarises it", {
  d <- small_data()
  for (m in c("clustering", "hierarchical", "dp", "exnex", "no_pooling", "complete_pooling")) {
    f <- nof1_fit(d, model = m, iter = 300, seed = 1)
    expect_s3_class(f, "nof1_fit")
    pe <- patient_effects(f)
    expect_equal(nrow(pe), 6)
    expect_true(all(pe$lower <= pe$mean & pe$mean <= pe$upper))
    expect_equal(pe$Pr_positive + pe$Pr_negative, rep(1, 6))
  }
  fm <- nof1_fit(d, model = "mem")
  expect_equal(nrow(patient_effects(fm)), 6)
  expect_error(patient_effects(fm, level = 0.9))
  fc <- nof1_fit(d, model = "clustering", clust_prob = 0.3, iter = 300, seed = 1)
  set.seed(1); g <- clustering_sampler(300, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.3, ar1 = TRUE)
  expect_identical(fc$raw, g$raw)
  fk <- nof1_fit(d, model = "dp", kappa = "calibrated", iter = 300, seed = 1)
  expect_equal(fk$model$kappa, calibrate_dp_kappa(6, 0.3))
  expect_output(print(fc), "model = clustering")
  d2 <- d; names(d2)[names(d2) == "Y"] <- "score"
  expect_silent(nof1_fit(d2, model = "hierarchical", iter = 200, seed = 1,
                         columns = c(ID = "ID", Y = "score", A = "A", t = "t", B = "B", P = "P")))
  expect_error(nof1_fit(d[c(2, 1, 3:nrow(d)), ][order(d$B), ], model = "hierarchical", iter = 100))
  expect_error(nof1_fit(d, model = "dp", kappa = "x", iter = 100))
})
