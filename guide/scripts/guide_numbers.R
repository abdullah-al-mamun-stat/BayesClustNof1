# =====================================================================
# guide_numbers.R
# Computes every number quoted in the guide "Borrowing Strength Across a
# Series of N-of-1 Trials" and writes the tables that guide_figures.py draws.
#
# Usage, from the package root (BayesClustNof1 0.4.0 installed):
#   Rscript guide/scripts/guide_numbers.R [output folder]
# The output folder defaults to guide/scripts/results. About 2 minutes.
# =====================================================================
suppressMessages(library(BayesClustNof1))
stopifnot(packageVersion("BayesClustNof1") >= "0.4.0")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path("guide", "scripts", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
q3 <- function(x, d = 2) sprintf("%.*f (%.*f, %.*f)", d, mean(x), d, quantile(x, .025), d, quantile(x, .975))
md3 <- function(x, d = 2) sprintf("%.*f (%.*f, %.*f)", d, median(x), d, quantile(x, .025), d, quantile(x, .975))

## ---------- 1. Priors on the number of clusters (Section 4.4, Figure 2a) ----------
N <- 10; pcs <- c(0.1, 0.3, 0.5, 0.9)
kap10 <- calibrate_dp_kappa(10, 0.3)
priorK <- do.call(rbind, c(
  lapply(pcs, function(pc) data.frame(prior = "home-host", setting = pc, K = 1:N,
                                       prob = prior_n_clusters(N, clust_prob = pc)$prob)),
  list(data.frame(prior = "DP", setting = kap10, K = 1:N, prob = prior_n_clusters(N, kappa = kap10)$prob))))
write.csv(priorK, file.path(out, "prior_K_N10.csv"), row.names = FALSE)
cat("prior mean K, N = 10, p_c = 0.1, 0.3, 0.5, 0.9:", round(sapply(pcs, function(pc) prior_n_clusters(N, clust_prob = pc)$mean), 2), "\n")
cat("P(K = 1), N = 10:", signif(sapply(pcs, function(pc) prior_n_clusters(N, clust_prob = pc)$prob[1]), 3), "\n")
cat("prior mean K at p_c = 0.3, N = 20, 38:", round(sapply(c(20, 38), function(n) prior_n_clusters(n, clust_prob = 0.3)$mean), 2), "\n")
cat("calibrated kappa, N = 10, 20, 38:", round(sapply(c(10, 20, 38), calibrate_dp_kappa), 2), "\n")

## ---------- 2. Size of the largest cluster, exact (Section 4.4, Figure 2b) ----------
int_parts <- function(n, maxp = n) { if (n == 0) return(list(integer(0)))
  res <- list(); for (k in min(n, maxp):1) for (p in int_parts(n - k, k)) res[[length(res) + 1]] <- c(k, p); res }
parts <- int_parts(N)                                      # the 42 integer partitions of 10
n_setparts <- function(s) exp(lfactorial(sum(s)) - sum(lfactorial(s)) - sum(lfactorial(table(s))))
r <- 0.3 / 0.7
w_hh <- sapply(parts, function(s) n_setparts(s) * r^(N - length(s)) * prod(s))
w_dp <- sapply(parts, function(s) n_setparts(s) * kap10^length(s) * prod(factorial(s - 1)))
w_hh <- w_hh / sum(w_hh); w_dp <- w_dp / sum(w_dp)
pK_hh <- tapply(w_hh, sapply(parts, length), sum); pK_dp <- tapply(w_dp, sapply(parts, length), sum)
stopifnot(max(abs(pK_hh - prior_n_clusters(N, clust_prob = 0.3)$prob)) < 1e-12,
          max(abs(pK_dp - prior_n_clusters(N, kappa = kap10)$prob)) < 1e-12)
big <- sapply(parts, max); nsing <- sapply(parts, function(s) sum(s == 1))
largest <- rbind(data.frame(prior = "home-host", setting = 0.3, size = 1:N, prob = sapply(1:N, function(m) sum(w_hh[big == m]))),
                 data.frame(prior = "DP", setting = kap10, size = 1:N, prob = sapply(1:N, function(m) sum(w_dp[big == m]))))
write.csv(largest, file.path(out, "prior_largest_cluster_N10.csv"), row.names = FALSE)
cat("number of set partitions of 10:", round(sum(sapply(parts, n_setparts))), "\n")
cat("P(largest >= 6): home-host", round(sum(w_hh[big >= 6]), 3), "; DP", round(sum(w_dp[big >= 6]), 3), "\n")
cat("E(number of single-patient clusters): home-host", round(sum(w_hh * nsing), 2), "; DP", round(sum(w_dp * nsing), 2), "\n")
cat("weight (4,3,3) / (8,1,1): home-host", prod(c(4, 3, 3)) / prod(c(8, 1, 1)),
    "; DP", prod(factorial(c(4, 3, 3) - 1)) / prod(factorial(c(8, 1, 1) - 1)), "\n")

## ---------- 3. The simulated example (Sections 3, 5, 7 and 8; Figure 3; Table 3) ----------
d <- nof1_example
truth <- tapply(d$beta_true, d$ID, unique)
ex <- list(
  no_pooling   = nof1_fit(d, model = "no_pooling", seed = 1),
  hierarchical = nof1_fit(d, model = "hierarchical", seed = 1),
  clustering   = nof1_fit(d, model = "clustering", seed = 1),
  clustering03 = nof1_fit(d, model = "clustering", clust_prob = 0.3, seed = 1),
  dp_cal       = nof1_fit(d, model = "dp", kappa = "calibrated", seed = 1),
  dp_gamma     = nof1_fit(d, model = "dp", seed = 1),
  exnex        = nof1_fit(d, model = "exnex", seed = 1),
  mem          = nof1_fit(d, model = "mem"))
eff <- do.call(rbind, lapply(names(ex), function(m) cbind(model = m, patient_effects(ex[[m]]), truth = as.numeric(truth))))
write.csv(eff, file.path(out, "example_effects.csv"), row.names = FALSE)
tab3 <- do.call(rbind, lapply(names(ex), function(m) {
  f <- ex[[m]]; pe <- patient_effects(f)
  data.frame(model = m, RMSE = round(sqrt(mean((pe$mean - truth)^2)), 3), width = round(mean(pe$upper - pe$lower), 2),
             covered = sum(pe$lower <= truth & truth <= pe$upper), responders = paste(pe$ID[pe$Pr_positive > 0.95], collapse = ","),
             K_beta = if (is.null(f$n_clusters_summary)) NA else round(f$n_clusters_summary$mean[2], 1)) }))
print(tab3, row.names = FALSE)                                        # Table 3
for (m in c("no_pooling", "hierarchical", "clustering")) { pe <- patient_effects(ex[[m]])
  cat(m, ": beta_3", sprintf("%.2f (%.2f, %.2f)", pe$mean[3], pe$lower[3], pe$upper[3]),
      "; beta_7", sprintf("%.2f (%.2f, %.2f)", pe$mean[7], pe$lower[7], pe$upper[7]),
      "; null patients", sprintf("%.2f to %.2f", min(pe$mean[-c(3, 7)]), max(pe$mean[-c(3, 7)])), "\n") }
cat("rho, all Bayesian models:", sapply(ex[names(ex) != "mem"], function(f) round(mean(f$posterior_samples$rho), 2)), "\n")
ps <- ex$hierarchical$posterior_samples; sb <- sqrt(ps$sigma_sq_beta)
cat("hierarchical: beta_tilde", round(mean(ps$beta_tilde), 2), "; sigma_beta", md3(sb), "\n")
cat("SD of the true effects (divisor N):", round(sqrt(mean((truth - mean(truth))^2)), 2), "\n")
s3 <- sd(ex$no_pooling$posterior_samples$beta[, 3]); w <- median(sb)^2 / (median(sb)^2 + s3^2)
cat("equation (2) for patient 3: s_3", round(s3, 2), "; weight", round(w, 2), "; estimate",
    round(w * mean(ex$no_pooling$posterior_samples$beta[, 3]) + (1 - w) * mean(ps$beta_tilde), 2), "\n")
pc <- ex$clustering$posterior_samples
cat("clustering, p_c estimated: p_c(beta)", q3(pc$pc_beta), "; p_c(mu)", q3(pc$pc_mu), "\n")
S <- ex$clustering$coclustering_beta
write.csv(data.frame(i = rep(1:10, 10), j = rep(1:10, each = 10), prob = as.vector(S)), file.path(out, "example_similarity.csv"), row.names = FALSE)
cat("similarity: P(3, 7)", round(S[3, 7], 2), "; 3 or 7 with another patient at most", round(max(S[c(3, 7), -c(3, 7)]), 3),
    "; among the other eight", round(range(S[-c(3, 7), -c(3, 7)][upper.tri(S[-c(3, 7), -c(3, 7)])]), 2), "\n")
Kd <- apply(pc$zeta_beta, 1, function(z) length(unique(z)))
cat("posterior of K (beta): mean", round(mean(Kd), 1), "; P(K = 3)", round(mean(Kd == 3), 2), "; P(K = 4)", round(mean(Kd == 4), 2), "\n")
grp <- function(p) paste(sapply(p$groups, function(g) paste0("{", paste(g, collapse = ","), "}")), collapse = " ")
cat("VI partition, p_c estimated:", grp(estimate_partition(pc$zeta_beta)), "\n")
cat("VI partition, p_c = 0.3:", grp(estimate_partition(ex$clustering03$posterior_samples$zeta_beta)), "\n")
cat("accepted moves of the effects per iteration (of 10):", round(mean(ex$clustering$raw$accept_beta[ex$clustering$keep]), 1), "\n")

## ---------- 4. Convergence (Section 6.3) ----------
t1 <- system.time(chains <- lapply(1:4, function(s) nof1_fit(d, model = "clustering", seed = s)))[["elapsed"]]
rhat <- function(x) { n <- nrow(x); B <- n * var(colMeans(x)); W <- mean(apply(x, 2, var)); sqrt(((n - 1) / n * W + B / n) / W) }
cat("4 chains: beta_3", round(range(sapply(chains, function(f) mean(f$posterior_samples$beta[, 3]))), 2),
    "; p_c", round(range(sapply(chains, function(f) mean(f$posterior_samples$pc_beta))), 2),
    "; R-hat beta_i", round(range(sapply(1:10, function(i) rhat(sapply(chains, function(f) f$posterior_samples$beta[, i])))), 3),
    "; R-hat p_c", round(rhat(sapply(chains, function(f) f$posterior_samples$pc_beta)), 3),
    "; seconds per fit", round(t1 / 4, 1), "\n")

## ---------- 5. The Raynaud data (Section 9, Figure 4) ----------
r <- raynaud
t2 <- system.time(fit_c_r <- nof1_fit(r, model = "clustering", seed = 123))[["elapsed"]]
ray <- list(
  no_pooling   = nof1_fit(r, model = "no_pooling", seed = 123),
  hierarchical = nof1_fit(r, model = "hierarchical", seed = 123),
  clustering   = fit_c_r,
  clustering03 = nof1_fit(r, model = "clustering", clust_prob = 0.3, seed = 123),
  dp_cal       = nof1_fit(r, model = "dp", kappa = "calibrated", seed = 123),
  dp_gamma     = nof1_fit(r, model = "dp", seed = 123),
  exnex        = nof1_fit(r, model = "exnex", seed = 123),
  mem          = nof1_fit(r, model = "mem"))
cat("seconds for one fit of the clustering model to the Raynaud data:", round(t2, 1), "\n")
effr <- do.call(rbind, lapply(names(ray), function(m) cbind(model = m, patient_effects(ray[[m]]))))
write.csv(effr, file.path(out, "raynaud_effects.csv"), row.names = FALSE)
sumr <- do.call(rbind, lapply(names(ray), function(m) {
  f <- ray[[m]]; pe <- patient_effects(f); ps <- f$posterior_samples
  data.frame(model = m, beta_bar = if (!is.null(f$beta_bar)) q3(f$beta_bar) else sprintf("%.2f", mean(pe$mean)),
             P_beta_bar_neg = if (!is.null(f$beta_bar)) round(mean(f$beta_bar < 0), 2) else NA,
             width = round(mean(pe$upper - pe$lower), 2), n95 = sum(pe$lower > 0 | pe$upper < 0),
             benefit = paste(pe$ID[pe$upper < 0], collapse = ","), harm = paste(pe$ID[pe$lower > 0], collapse = ","),
             max_P_benefit = round(max(pe$Pr_negative), 2),
             K_beta = if (is.null(f$n_clusters_summary)) NA else round(f$n_clusters_summary$mean[2], 1),
             sd_beta = if (!is.null(ps$sigma_sq_beta)) md3(sqrt(ps$sigma_sq_beta)) else if (!is.null(ps$tau_beta)) md3(ps$tau_beta) else NA,
             pc_beta = if (!is.null(ps$pc_beta)) q3(ps$pc_beta) else NA,
             kappa_beta = if (!is.null(ps$kappa_beta)) q3(ps$kappa_beta) else NA,
             rho = if (!is.null(ps$rho)) q3(ps$rho) else sprintf("%.2f", f$rho),
             P_ex = if (!is.null(f$exchangeability_summary)) round(mean(f$exchangeability_summary$Pr_EX_beta), 2) else NA) }))
print(sumr, row.names = FALSE)
pe <- patient_effects(ray$hierarchical); cat("hierarchical: pooled means", sprintf("%.2f to %.2f", min(pe$mean), max(pe$mean)), "\n")
Kr <- apply(ray$clustering03$posterior_samples$zeta_beta, 1, function(z) length(unique(z)))
Sr <- ray$clustering03$coclustering_beta
cat("p_c = 0.3: K median", median(Kr), "(", quantile(Kr, c(.025, .975)), "); prior mean", round(prior_n_clusters(38, clust_prob = 0.3)$mean, 1),
    "; similarity", round(range(Sr[upper.tri(Sr)]), 2), "\n")
wid <- function(f) { pe <- patient_effects(f); mean(pe$upper - pe$lower) }
cat("width ratio, no pooling / hierarchical:", round(wid(ray$no_pooling) / wid(ray$hierarchical), 1), "\n")
for (m in c("no_pooling", "hierarchical")) { z <- patient_effects(ray[[m]]); z <- z[z$ID == 31, ]
  cat(m, "patient 31:", sprintf("%.2f (%.2f, %.2f), P(benefit) %.2f", z$mean, z$lower, z$upper, z$Pr_negative), "\n") }
pn <- patient_effects(ray$no_pooling); cat("no pooling, P(harm) > 0.95:", pn$ID[pn$Pr_positive > 0.95], "\n")
fs <- ray$mem$first_stage
cat("first stage (AR(1)): SD of the estimates", round(sd(fs$estimate), 2), "; root mean square of the SEs", round(sqrt(mean(fs$se^2)), 2), "\n")
src <- ray$mem$sources[["31"]]$source
cat("MEM, patient 31: estimate", round(fs$estimate[fs$ID == 31], 2), "(rank", rank(fs$estimate)[fs$ID == 31], "); sources", src,
    "with ranks", sort(rank(fs$estimate)[match(src, fs$ID)]), "and estimates", round(range(fs$estimate[match(src, fs$ID)]), 2), "\n")
sessionInfo()
