# 03_simulation.R - controlled simulation with contamination mechanisms (parallel; per-replicate seeds)
# Intercept calibration: alpha_s solves E_z[logistic(alpha_s + beta_s z)] = target rate over the standard-normal
# distribution of z (200,001-point quadrature), so scenarios with different beta share the same marginal rate.
suppressPackageStartupMessages(library(parallel))
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, "..")); lib <- file.path(sd_, "lib_models.R"); source(lib)
Q <- nzchar(Sys.getenv("QUICK")); N <- if (Q) 10 else 400; t0 <- Sys.time()
zg <- qnorm((seq_len(200001) - .5) / 200001); alpha <- function(b, pr) uniroot(function(a0) mean(plogis(a0 + b * zg)) - pr, c(-25, 25), tol = 1e-9)$root
gaps <- list(None = c(.2, .2), Moderate = c(.1, .4), Severe = c(.03, .6))
S <- rbind(expand.grid(mech = c("Clean", "Offset"), gap = names(gaps), beta = c(0, 1.5), stringsAsFactors = FALSE),
  expand.grid(mech = c("Placeholders", "Field swap", "Correlated", "Clustered", "Label noise", "Heterogeneous", "Three sources"), gap = "Severe", beta = c(0, 1.5), stringsAsFactors = FALSE))
S$n <- 100
S <- rbind(S, data.frame(mech = c("Threshold", "Threshold + offset", "Interaction", "Interaction + offset"), gap = "Severe", beta = 4, n = 100),
  expand.grid(mech = "Offset", gap = "Severe", beta = c(0, 1.5), n = c(200, 400, 800), stringsAsFactors = FALSE), expand.grid(mech = c("Threshold + offset", "Interaction + offset"), gap = "Severe", beta = 4, n = c(200, 400, 800), stringsAsFactors = FALSE))
S$sc <- seq_len(nrow(S))
# Nonlinear signals. Threshold: the log-odds rise by beta when z1 > 0.5, as when a face becomes steeper than a limiting angle. Interaction: they rise only when z1 > 0 and z2 > 0,
# as when sliding needs both a steep face and an adverse joint dip (daylighting).
kind <- function(m) if (startsWith(m, "Threshold")) "threshold" else if (startsWith(m, "Interaction")) "interaction" else "linear"
SHARE <- c(threshold = pnorm(-.5), interaction = .25); alpha_step <- function(k, b, pr) uniroot(function(a0) SHARE[[k]] * plogis(a0 + b) + (1 - SHARE[[k]]) * plogis(a0) - pr, c(-25, 25), tol = 1e-9)$root
one <- function(k, r) { w <- S[k, ]; set.seed(SEED + 1e4 * k + r); three <- w$mech == "Three sources"; kd <- kind(w$mech); ns <- (if (three) c(40, 30, 30) else c(70, 30)) * w$n / 100; s <- rep(seq_along(ns) - 1, ns); n <- length(s)
  pr <- if (three) c(.03, .3, .6) else gaps[[w$gap]]; b <- rep(w$beta, length(ns)); if (w$mech == "Heterogeneous") b <- c(w$beta, -w$beta)
  Z <- matrix(rnorm(n * 6), n); if (w$mech == "Correlated") Z <- sqrt(.4) * Z + sqrt(.6) * rnorm(n)
  cl <- seq_len(n); if (w$mech == "Clustered") { cl <- ave(seq_len(n), s, FUN = function(i) ceiling(seq_along(i) / 5)) + 100 * s; u <- match(cl, unique(cl)); Z <- sqrt(.3) * Z + sqrt(.7) * matrix(rnorm(length(unique(cl)) * 6), ncol = 6)[u, ] }
  al <- if (kd == "linear") mapply(function(bb, p) ALPHA[[paste(bb, p)]], b, pr) else sapply(pr, function(p) alpha_step(kd, w$beta, p)); sg <- switch(kd, linear = Z[, 1], threshold = as.numeric(Z[, 1] > .5), interaction = as.numeric(Z[, 1] > 0 & Z[, 2] > 0)); eta <- al[s + 1] + b[s + 1] * sg; y0 <- rbinom(n, 1, plogis(eta)); y <- y0
  if (w$mech == "Label noise") { fl <- runif(n) < .1; y[fl] <- 1 - y[fl] }
  X <- if (w$mech %in% c("Clean", "Threshold", "Interaction")) Z else Z + 2 * s
  if (w$mech == "Placeholders") X[s == 1, 2:6] <- 2                              # constants instead of missing values
  if (w$mech == "Field swap") { X[s == 1, 2:6] <- 2; X[s == 1, 1] <- 2 + rnorm(sum(s == 1)) }   # unrelated field stored under the name of x1
  att <- data.frame(w, rep = r, ok = all(tapply(y, s, function(v) length(unique(v))) == 2), rate0 = mean(y[s == 0]), rate1 = mean(y[s == max(s)]))
  M <- c("pooled", "source_only", "within", "loso", "pooled_foldmean", "within_foldmean", "oracle_pooled", "oracle_within", "p_within", "p_excess"); O <- setNames(rep(NA_real_, length(M)), M)
  if (!att$ok) return(cbind(att, t(O)))
  sc <- eta; rf <- function(t, e) { yf <- factor(y[t], 0:1); q <- min(table(yf)); predict(randomForest(X[t, ], yf, ntree = 300, strata = yf, sampsize = c(q, q)), X[e, , drop = FALSE], type = "prob")[, "1"] }
  uc <- unique(data.frame(cl, s)); if (w$mech == "Clustered") fo <- unname(partition(cl, s, list(y), 5, SEED + k * 1e4 + r, 200)[as.character(cl)]) else { fo <- integer(n); for (q in 0:1) { j <- which(y == q); fo[j] <- rep_len(sample(5), length(j))[sample.int(length(j))] } }
  p <- pb <- numeric(n); for (f in 1:5) { t <- fo != f; p[!t] <- rf(t, !t); rt <- tapply(y[t], s[t], function(v) (sum(v) + .5) / (length(v) + 1)); pb[!t] <- rt[as.character(s[!t])] }
  wi <- function(v, foldwise = FALSE) { g <- if (foldwise) interaction(s, fo) else factor(s); a <- sapply(split(seq_len(n), g), function(i) auc_rank(y[i], v[i])); h <- sapply(split(y, g), function(q) sum(q) * sum(1 - q)); sum(a * h, na.rm = TRUE) / sum(h) }
  lo <- sapply(unique(s), function(q) auc_rank(y[s == q], rf(s != q, s == q)))
  # audit rule 1: stratified rank-sum test of within-source ranking (normal approximation); rule 2: paired fold-level excess over the source-only baseline (corrected t)
  U <- sapply(unique(s), function(q) { i <- s == q; rk <- rank(p[i]); n1 <- sum(y[i]); n0 <- sum(i) - n1; c(sum(rk[y[i] == 1]) - n1 * (n1 + 1) / 2 - n1 * n0 / 2, n1 * n0 / (n1 + n0) / (n1 + n0 - 1) * (sum(rk^2) - (n1 + n0) * (n1 + n0 + 1)^2 / 4)) })
  d <- sapply(1:5, function(f) auc_rank(y[fo == f], p[fo == f]) - auc_rank(y[fo == f], pb[fo == f])); d <- d[is.finite(d)]
  O[] <- c(auc_rank(y, p), auc_rank(y, pb), wi(p), mean(lo), mean(sapply(1:5, function(f) auc_rank(y[fo == f], p[fo == f])), na.rm = TRUE), wi(p, TRUE), auc_rank(y, sc), wi(sg * b[s + 1]), pnorm(-sum(U[1, ]) / sqrt(sum(U[2, ]))), pt(-mean(d) / sqrt((1 / length(d) + .25) * var(d)), length(d) - 1))
  if (w$beta == 0) O["oracle_within"] <- .5; cbind(att, t(O)) }
al <- unique(expand.grid(b = c(0, 1.5, -1.5), p = c(.2, .1, .4, .03, .6, .3))); ALPHA <- setNames(mapply(alpha, al$b, al$p), paste(al$b, al$p))
cl <- makeCluster(nworkers()); clusterExport(cl, c("lib", "S", "gaps", "ALPHA", "one", "kind", "SHARE", "alpha_step")); invisible(clusterEvalQ(cl, source(lib)))
g <- expand.grid(r = seq_len(N), k = S$sc); o <- do.call(rbind, ck_apply(cl, split(g, rep(1:120, length.out = nrow(g))), function(z) do.call(rbind, Map(one, z$k, z$r)), "03_sim")); stopCluster(cl)
o <- o[order(o$sc, o$rep), ]; Tb <- file.path(ana, "tables"); write.csv(o, file.path(Tb, "S5_simulation_replicates.csv"), row.names = FALSE, na = "")
wil <- function(k, n) { z <- qnorm(.975); p <- k / n; m <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); c(m - h, m + h) }   # Wilson interval
sm <- do.call(rbind, lapply(split(o, o$sc), function(z) { k <- z[z$ok, ]; ms <- function(v) c(mean(v, na.rm = TRUE), sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))); r <- data.frame(z[1, c("mech", "gap", "beta", "n")], attempted = nrow(z), retained = nrow(k), rate0_all = mean(z$rate0), rate1_all = mean(z$rate1), rate0 = mean(k$rate0), rate1 = mean(k$rate1))
  for (v in c("pooled", "source_only", "within", "loso", "pooled_foldmean", "within_foldmean", "oracle_pooled", "oracle_within")) { q <- ms(k[[v]]); r[[v]] <- q[1]; r[[paste0(v, "_se")]] <- q[2] }
  d <- k$pooled - k$source_only; r$excess <- mean(d); r$excess_q05 <- quantile(d, .05); r$excess_q95 <- quantile(d, .95); r$within_q05 <- quantile(k$within, .05); r$within_q95 <- quantile(k$within, .95)
  r$flag_within <- mean(k$p_within < .05, na.rm = TRUE); r$flag_excess <- mean(k$p_excess < .05, na.rm = TRUE); r$excluded <- mean(!z$ok); for (v in c("within", "excess")) { q <- k[[paste0("p_", v)]]; q <- q[!is.na(q)]; e <- wil(sum(q < .05), length(q)); r[[paste0("n_", v)]] <- length(q); r[[paste0("flag_", v, "_lo")]] <- e[1]; r[[paste0("flag_", v, "_hi")]] <- e[2]; r[[paste0("flag_", v, "_all_attempts")]] <- sum(q < .05) / nrow(z) }; r }))
write.csv(sm, file.path(Tb, "T9_simulation_summary.csv"), row.names = FALSE); print(sm[c("mech", "gap", "beta", "n", "retained", "rate0_all", "rate1_all", "pooled", "source_only", "within", "loso", "within_foldmean", "oracle_within", "flag_within", "flag_excess")], digits = 2, row.names = FALSE); cat("minutes", difftime(Sys.time(), t0, units = "mins"), "\n")
