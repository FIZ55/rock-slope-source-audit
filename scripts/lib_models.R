# lib_models.R - shared functions (sourced by the main session and by every worker)
suppressPackageStartupMessages({ library(randomForest); library(xgboost); library(e1071); library(class); library(nnet) })
SEED <- 2026
MODELS <- c("KNN", "LR", "SVM", "RF", "XGB", "MLP")
nworkers <- function(k = 12) { v <- suppressWarnings(as.integer(Sys.getenv("NW"))); if (is.na(v)) max(2, min(k, parallel::detectCores() - 2)) else v }   # set NW to limit memory use
FB <- new.env(); FB$fits <- 0; FB$fail <- 0                               # counter of SVM fits and of failed probability fits
wfold <- function(y, p, s, fo) { a <- 0; n <- 0; k <- 0; for (g in split(seq_along(y), list(s, fo), drop = TRUE)) { m <- sum(y[g]) * sum(1 - y[g]); if (m > 0) { a <- a + m * auc_rank(y[g], p[g]); n <- n + m; k <- k + 1 } }
  c(conc = if (n > 0) a / n else NA_real_, pairs = n, cells = k) }        # concordance of stable-unstable pairs inside one fold and one source

# parLapplyLB with checkpoints: if CKPT names a folder, finished batches are stored there and reused after an interruption (every job sets its own seed, so batching does not change results)
ck_apply <- function(clu, L, fun, name, nb = 60) { d <- Sys.getenv("CKPT"); if (!nzchar(d)) return(parallel::parLapplyLB(clu, L, fun, chunk.size = 1))
  d <- file.path(d, name); dir.create(d, FALSE, TRUE); nb <- min(nb, ceiling(length(L) / length(clu))); g <- split(seq_along(L), ceiling(seq_along(L) * nb / length(L))); t0 <- Sys.time(); done <- 0; out <- vector("list", length(L))
  for (b in seq_along(g)) { f <- file.path(d, sprintf("n%05d_of%03d_b%03d.rds", length(L), length(g), b)); r <- if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) else NULL
    if (length(r) != length(g[[b]])) { r <- parallel::parLapplyLB(clu, L[g[[b]]], fun, chunk.size = 1); saveRDS(r, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); done <- done + 1; e <- as.numeric(difftime(Sys.time(), t0, units = "mins")); cat(sprintf("  %s: %d of %d batches, %.1f min, about %.0f min left\n", name, b, length(g), e, e / done * (length(g) - b))); flush.console() }
    out[g[[b]]] <- r }; out }

auc_rank <- function(y, p) { if (length(unique(y)) < 2) return(NA_real_)
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
avg_prec <- function(y, p) { if (sum(y) == 0) return(NA_real_)          # step-wise AP, tied scores enter as one block
  o <- order(-p); y <- y[o]; p <- p[o]; ap <- 0; pr <- 0
  for (t in unique(p)) { z <- p >= t; tp <- sum(y[z]); rc <- tp / sum(y); ap <- ap + (rc - pr) * tp / sum(z); pr <- rc }; ap }
metrics <- function(y, p, thr = 0.5) { h <- as.integer(p >= thr)
  tp <- sum(h & y); tn <- sum(!h & !y); fp <- sum(h & !y); fn <- sum(!h & y)
  rec <- if (tp + fn > 0) tp / (tp + fn) else NA; spec <- if (tn + fp > 0) tn / (tn + fp) else NA
  den <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  c(BA = mean(c(rec, spec)), Precision = if (tp + fp > 0) tp / (tp + fp) else 0, Recall = rec, Specificity = spec,
    F1 = if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else 0, MCC = if (den > 0) (tp * tn - fp * fn) / den else 0,
    AUC = auc_rank(y, p), AP = avg_prec(y, p), Brier = mean((p - y)^2), TP = tp, FN = fn, FP = fp, TN = tn,
    undef_prec = as.integer(tp + fp == 0), undef_mcc = as.integer(den == 0)) }

# clusters -> folds, stratified by source; redrawn until every fold holds both classes for every label vector supplied
partition <- function(cl, s, ys, k, seed, tries = 5000) { set.seed(seed); u <- unique(data.frame(cl, s))
  for (i in seq_len(tries)) { f <- integer(nrow(u))
    for (a in unique(u$s)) { j <- which(u$s == a); f[j] <- rep_len(sample(k), length(j))[sample.int(length(j))] }
    fo <- f[match(cl, u$cl)]
    if (all(sapply(ys, function(y) all(tapply(y, factor(fo, 1:k), function(v) length(unique(v)) == 2))), na.rm = TRUE) && length(unique(fo)) == k) return(setNames(f, u$cl)) }
  setNames(f, u$cl) }                                                    # fallback (inner folds only): last draw

bal_w <- function(y) ifelse(y == 1, length(y) / (2 * sum(y == 1)), length(y) / (2 * sum(y == 0)))
scale_fit <- function(X) { m <- colMeans(X); s <- apply(X, 2, sd); s[!is.finite(s) | s == 0] <- 1; list(m = m, s = s) }
scale_apply <- function(X, sc) sweep(sweep(as.matrix(X), 2, sc$m), 2, sc$s, "/")

grids <- list(KNN = lapply(c(3, 5, 7, 9), function(k) list(k = k)), LR = lapply(c(.01, .1, 1), function(d) list(decay = d)),
  SVM = lapply(c(.5, 1, 4, 16), function(C) list(C = C)), RF = lapply(c(2, 3, 4, 6), function(m) list(mtry = m)),
  XGB = list(list(depth = 2, rounds = 150), list(depth = 3, rounds = 150), list(depth = 2, rounds = 400), list(depth = 3, rounds = 400)),
  MLP = list(list(size = 3, decay = .1), list(size = 3, decay = 1), list(size = 6, decay = .1), list(size = 6, decay = 1)))
default_cfg <- c(KNN = 2, LR = 2, SVM = 2, RF = 2, XGB = 1, MLP = 2)
grid_of <- function(m, p) { g <- grids[[m]]; if (m == "RF") g <- lapply(sort(unique(pmin(c(if (p < 4) 1, 2, 3, 4, 6), p))), function(k) list(mtry = k)); g }

fit_model <- function(name, X, y, cfg, seed = SEED, wt = TRUE) { set.seed(seed); X <- as.matrix(X); w <- if (wt) bal_w(y) else rep(1, length(y))
  switch(name,
    KNN = { sc <- scale_fit(X); list(name = name, sc = sc, Xs = scale_apply(X, sc), y = y, cfg = cfg) },
    LR = { sc <- scale_fit(X); list(name = name, sc = sc, m = nnet(scale_apply(X, sc), y, weights = w, size = 0, skip = TRUE, entropy = TRUE, decay = cfg$decay, maxit = 1000, trace = FALSE)) },
    SVM = { sc <- scale_fit(X); yf <- factor(y, 0:1); cw <- c(`0` = 1, `1` = if (wt) sum(y == 0) / max(1, sum(y == 1)) else 1)
      a <- list(x = scale_apply(X, sc), y = yf, kernel = "radial", cost = cfg$C, class.weights = cw, scale = FALSE)
      m <- tryCatch(do.call(svm, c(a, probability = TRUE)), error = function(e) NULL); FB$fits <- FB$fits + 1; fb <- is.null(m); if (fb) { FB$fail <- FB$fail + 1; m <- do.call(svm, a) }; list(fallback = fb, name = name, sc = sc, m = m) },
    RF = { yf <- factor(y, 0:1); ss <- min(table(yf)); mt <- min(cfg$mtry, ncol(X))
      list(name = name, m = if (wt) randomForest(X, yf, ntree = 500, mtry = mt, nodesize = 1, strata = yf, sampsize = c(ss, ss)) else randomForest(X, yf, ntree = 500, mtry = mt, nodesize = 1)) },
    XGB = list(name = name, m = xgb.train(params = list(objective = "binary:logistic", eta = .05, max_depth = cfg$depth, subsample = .8, colsample_bytree = .8, min_child_weight = 1,
      nthread = 1, seed = seed, scale_pos_weight = if (wt) sum(y == 0) / max(1, sum(y == 1)) else 1), data = xgb.DMatrix(X, label = y, nthread = 1), nrounds = cfg$rounds, verbose = 0)),
    MLP = { sc <- scale_fit(X); list(name = name, sc = sc, m = nnet(scale_apply(X, sc), y, weights = w, size = cfg$size, decay = cfg$decay, entropy = TRUE, maxit = 2000, trace = FALSE)) }) }
predict_model <- function(f, X) { X <- as.matrix(X)
  switch(f$name,
    KNN = { pr <- knn(f$Xs, scale_apply(X, f$sc), factor(f$y, 0:1), k = min(f$cfg$k, nrow(f$Xs)), prob = TRUE); pw <- attr(pr, "prob"); ifelse(pr == "1", pw, 1 - pw) },
    LR = , MLP = as.numeric(predict(f$m, scale_apply(X, f$sc))),
    SVM = { pr <- predict(f$m, scale_apply(X, f$sc), probability = TRUE); pp <- attr(pr, "probabilities"); if (!is.null(pp)) pp[, "1"] else as.numeric(as.character(pr)) },
    RF = as.numeric(predict(f$m, X, type = "prob")[, "1"]), XGB = as.numeric(predict(f$m, xgb.DMatrix(X, nthread = 1)))) }
best_thr <- function(y, p) { u <- sort(unique(p)); if (length(u) < 2) return(.5); cand <- (u[-1] + u[-length(u)]) / 2
  b <- sapply(cand, function(t) mean(c(mean(p[y == 1] >= t), mean(p[y == 0] < t)))); i <- which(b >= max(b) - 1e-9); cand[i][which.min(abs(cand[i] - .5))] }
tune_model <- function(name, X, y, cl, s, seed, wt = TRUE) { G <- grid_of(name, ncol(X)); d <- min(default_cfg[[name]], length(G))
  if (sum(y) < 6 || sum(1 - y) < 6) return(list(cfg = G[[d]], idx = d, thr = NA, default = TRUE))
  pt <- partition(cl, s, list(y), 3, seed + 7, 300); inn <- pt[cl]
  P <- sapply(G, function(cfg) { p <- numeric(length(y)); for (f in 1:3) { t <- inn != f; p[!t] <- if (length(unique(y[t])) < 2) mean(y[t]) else predict_model(fit_model(name, X[t, , drop = FALSE], y[t], cfg, seed, wt), X[!t, , drop = FALSE]) }; p })
  i <- which.min(colMeans((P - y)^2)); list(cfg = G[[i]], idx = i, thr = best_thr(y, P[, i]), default = FALSE) }
src_std <- function(Xtr, Xte, a, b) { Xtr <- as.matrix(Xtr); Xte <- as.matrix(Xte); O <- Xtr; Q <- Xte
  for (k in unique(a)) { sc <- scale_fit(Xtr[a == k, , drop = FALSE]); O[a == k, ] <- scale_apply(Xtr[a == k, , drop = FALSE], sc); if (any(b == k)) Q[b == k, ] <- scale_apply(Xte[b == k, , drop = FALSE], sc) }; list(O, Q) }

# one repeat of nested CV; returns fold metrics and out-of-fold probabilities
cv_repeat <- function(X, y, s, cl, fold, model, r, wt = TRUE, std = FALSE) { p <- thr <- numeric(length(y)); R <- list()
  for (f in sort(unique(fold))) { t <- fold != f; A <- X[t, , drop = FALSE]; B <- X[!t, , drop = FALSE]; ff <- NA; n0 <- FB$fits; b0 <- FB$fail; if (std) { z <- src_std(A, B, s[t], s[!t]); A <- z[[1]]; B <- z[[2]] }
    if (model == "Source only") { rt <- tapply(y[t], s[t], function(v) (sum(v) + .5) / (length(v) + 1)); q <- as.numeric(rt[as.character(s[!t])]); tu <- list(idx = NA, thr = .5) }
    else if (model == "Prevalence") { q <- rep(mean(y[t]), sum(!t)); tu <- list(idx = NA, thr = .5) }
    else { tu <- tune_model(model, A, y[t], cl[t], s[t], SEED + r * 10 + f, wt); ft <- fit_model(model, A, y[t], tu$cfg, SEED + r * 10 + f, wt); if (model == "SVM") ff <- as.integer(ft$fallback); q <- predict_model(ft, B) }
    p[!t] <- q; th <- if (is.na(tu$thr)) .5 else tu$thr; thr[!t] <- th
    m2 <- metrics(y[!t], q, th)
    R[[f]] <- data.frame(repeat_id = r, fold = f, n_te = sum(!t), n_tr = sum(t), pos_te = sum(y[!t]), cl_te = length(unique(cl[!t])), cfg = tu$idx, thr = th, t(metrics(y[!t], q)), BA_t = m2[["BA"]], MCC_t = m2[["MCC"]],
      AUC_s0 = auc_rank(y[!t & s == 0], p[!t & s == 0]), AUC_s1 = auc_rank(y[!t & s == 1], p[!t & s == 1]), svm_fallback = ff, svm_fits = FB$fits - n0, svm_failed = FB$fail - b0) }
  list(folds = do.call(rbind, R), oof = p, thr = thr) }
cv_fixed <- function(X, y, fold, model, seed) { p <- numeric(length(y)); G <- grid_of(model, ncol(X)); cfg <- G[[min(default_cfg[[model]], length(G))]]
  for (f in unique(fold)) { t <- fold != f; p[!t] <- predict_model(fit_model(model, X[t, , drop = FALSE], y[t], cfg, seed), X[!t, , drop = FALSE]) }; p }
