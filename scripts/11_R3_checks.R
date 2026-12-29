# 11_R3_checks.R - additional checks of revision R3. Run after 02_analysis.R (uses its saved arms, partitions, and predictions).
#  1 permutation schemes: admissible share, distinct and repeated arrangements, single-class training folds
#  2 permutation tests in which the folds are drawn again for every permuted label vector by the rule used for the observed data
#  3 separate effects on the 98 units that have an inherited label (common support), all six classifiers
#  4 cluster-bootstrap intervals (bounded by 0 and 1) for within-fold concordance
suppressPackageStartupMessages(library(parallel))
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, "..")); lib <- file.path(sd_, "lib_models.R"); source(lib)
Q <- nzchar(Sys.getenv("QUICK")); Tb <- file.path(ana, "tables"); Z <- readRDS(file.path(ana, "results", "analysis.rds")); AR <- Z$AR; PA <- Z$part_all; ARMS <- c("A", "B", "C"); B <- if (Q) 9 else 499; t0 <- Sys.time()
wr <- function(x, f) write.csv(x, file.path(Tb, f), row.names = FALSE, na = ""); say <- function(...) cat(sprintf("[%.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n")

# ---- 1. what the 499 permutations of 02_analysis.R consist of (same seeds, so the same label vectors) ----
fos <- function(z) lapply(1:3, function(k) unname(PA[[min(k, length(PA))]][z$cl]))
nsing <- function(y, fo, train = FALSE) sum(sapply(fo, function(f) sum(sapply(1:5, function(k) length(unique(y[if (train) f != k else f == k])) < 2))))
draw <- function(z, null) { y <- z$y; if (null == "block") { u <- split(seq_along(y), z$cl); sz <- lengths(u); so <- z$s[sapply(u, `[`, 1)]; for (g in split(seq_along(u), paste(so, sz))) { h <- g[sample.int(length(g))]; for (i in seq_along(g)) y[u[[g[i]]]] <- z$y[u[[h[i]]]] } }
  else if (null == "shift") { blk <- substr(z$id, 1, 2); for (k in unique(blk)) { i <- which(blk == k); h <- sample.int(length(i), 1) - 1; y[i] <- y[i][(seq_along(i) - 1 + h) %% length(i) + 1] } }
  else for (s in 0:1) { i <- which(z$s == s); y[i] <- y[i][sample.int(length(i))] }; y }
used <- function(z, null) { fo <- fos(z); g <- expand.grid(b = 1:50, chunk = 1:10)[1:499, ]; sapply(seq_len(499), function(i) { set.seed(SEED + 1e5 * g$chunk[i] + g$b[i] + if (null %in% c("free_c", "block")) 5e6 + 1e6 * (null == "block") else 0)
  repeat { y <- draw(z, null); if (!null %in% c("free_c", "block") || nsing(y, fo) == 0) return(paste(y, collapse = "")) } }) }
mult <- function(v) exp(lfactorial(length(v)) - sum(lfactorial(table(v))))
arrangements <- function(z, null) if (null %in% c("free", "free_c")) prod(sapply(0:1, function(s) choose(sum(z$s == s), sum(z$y[z$s == s])))) else if (null == "shift") { blk <- substr(z$id, 1, 2); prod(sapply(unique(blk), function(k) { v <- z$y[blk == k]; length(unique(sapply(seq_along(v), function(h) paste(v[(seq_along(v) - 1 + h) %% length(v) + 1], collapse = "")))) })) } else {
  u <- split(z$y, z$cl); so <- z$s[match(names(u), z$cl)]; v <- sapply(u, paste, collapse = ""); prod(sapply(split(v, paste(so, lengths(u))), mult)) }
PD <- do.call(rbind, lapply(ARMS, function(k) { z <- AR[[k]]; fo <- fos(z); do.call(rbind, lapply(c("free", "shift", "free_c", "block"), function(n) { w <- used(z, n); Y <- lapply(strsplit(w, ""), as.integer); set.seed(SEED + 77); m <- if (Q) 500 else 20000; ok <- mean(replicate(m, nsing(draw(z, n), fo) == 0)); N <- arrangements(z, n)
  data.frame(arm = k, null = n, condition_on_folds = n %in% c("free_c", "block"), distinct_arrangements = N, share_with_both_classes_in_every_test_fold = ok, distinct_admissible_estimate = if (n %in% c("free_c", "block")) N * ok else N, used = length(w), distinct_among_used = length(unique(w)), repeats_among_used = length(w) - length(unique(w)), equal_to_observed = sum(w == paste(z$y, collapse = "")),
    vectors_with_single_class_training_fold = sum(sapply(Y, nsing, fo = fo, train = TRUE) > 0), smallest_number_unstable_in_training = min(sapply(Y, function(y) min(sapply(fo, function(f) min(sapply(1:5, function(j) sum(y[f != j])))))))) })) }))
wr(PD, "S37_R3_permutation_design.csv"); print(PD, row.names = FALSE); say("permutation design done")

# ---- 2. folds drawn again for every permuted label vector ----
stat <- function(z, y, m, P) rowMeans(sapply(1:3, function(k) { fo <- unname(P[[k]][z$cl]); p <- cv_fixed(z$X, y, fo, m, SEED + k); w <- sapply(0:1, function(s) sum(y[z$s == s]) * sum(1 - y[z$s == s])); aw <- sapply(0:1, function(s) auc_rank(y[z$s == s], p[z$s == s]))
  c(AUC = auc_rank(y, p), BA = metrics(y, p)[["BA"]], within = sum(w * aw) / sum(w), wfold = wfold(y, p, z$s, fo)[["conc"]]) }), na.rm = TRUE)
pj <- expand.grid(arm = ARMS, model = c("XGB", "RF", "KNN", "LR"), null = c("redrawn_free", "redrawn_block"), chunk = 1:(if (Q) 1 else 10), stringsAsFactors = FALSE); per <- ceiling(B / max(pj$chunk))
redo <- function(j) { z <- AR[[j$arm]]; do.call(rbind, lapply(seq_len(per), function(b) { sd <- SEED + 1e5 * j$chunk + b + 2e7 + 1e6 * (j$null == "redrawn_block"); set.seed(sd); y <- draw(z, sub("redrawn_", "", j$null)); P <- lapply(1:3, function(k) partition(z$cl, z$s, list(y), 5, sd + 1e4 * k + 5e7))
  data.frame(j, b = b, invalid_partitions = nsing(y, lapply(P, function(f) unname(f[z$cl]))), t(stat(z, y, j$model, P))) })) }
clu <- makeCluster(nworkers()); clusterExport(clu, c("lib", "AR", "PA", "stat", "per", "draw", "nsing", "redo")); invisible(clusterEvalQ(clu, source(lib)))
nul <- do.call(rbind, ck_apply(clu, split(pj, seq_len(nrow(pj))), redo, "11_perm")); nul <- nul[ave(seq_len(nrow(nul)), nul$arm, nul$model, nul$null, FUN = seq_along) <= B, ]
ob <- unique(pj[c("arm", "model")]); ob <- cbind(ob, t(sapply(seq_len(nrow(ob)), function(i) { z <- AR[[ob$arm[i]]]; stat(z, z$y, ob$model[i], PA[pmin(1:3, length(PA))]) })))
PT <- do.call(rbind, lapply(split(nul, list(nul$arm, nul$model, nul$null)), function(z) do.call(rbind, lapply(c("AUC", "BA", "within", "wfold"), function(k) { o <- ob[ob$arm == z$arm[1] & ob$model == z$model[1], k]
  data.frame(arm = z$arm[1], model = z$model[1], null = z$null[1], stat = k, B = nrow(z), invalid_partitions = sum(z$invalid_partitions > 0), observed = o, null_mean = mean(z[[k]]), null_95 = quantile(z[[k]], .95), p = (1 + sum(z[[k]] >= o - 1e-12)) / (nrow(z) + 1)) }))))
PT$p_holm <- ave(PT$p, PT$arm, PT$null, FUN = function(v) p.adjust(v, "holm")); wr(PT, "S38_R3_permutation_redrawn_folds.csv"); print(PT[PT$stat == "wfold", ], digits = 2, row.names = FALSE); cat("smallest p", min(PT$p), "smallest Holm p", min(PT$p_holm), "\n"); say("redrawn folds done")

# ---- 3. common support: the 98 units with an inherited label ----
A <- AR$A; CC <- AR$C; keep <- function(z, i) { z$X <- z$X[i, , drop = FALSE]; for (k in c("y", "s", "cl", "id")) z[[k]] <- z[[k]][i]; z }
yi <- A$y[match(CC$id, A$id)]; yi[CC$id == "EC-27/28"] <- A$y[A$id == "EC-27"]; i <- which(!is.na(yi)); stopifnot(length(i) == 98, CC$id[-i] == "BM-18")
V <- list(A98 = keep(AR$B, i), B98 = keep(AR$B, i), C98 = keep(CC, i)); V$A98$y <- yi[i]; cat("labels that differ between A98 and B98:", sum(V$A98$y != V$B98$y), "\n")
J <- expand.grid(arm = names(V), model = c("MLP", "XGB", "RF", "SVM", "LR", "KNN", "Source only"), r = seq_along(PA), stringsAsFactors = FALSE); clusterExport(clu, c("V", "PA"))
F <- do.call(rbind, ck_apply(clu, split(J, seq_len(nrow(J))), function(j) { z <- V[[j$arm]]; data.frame(arm = j$arm, model = j$model, cv_repeat(z$X, z$y, z$s, z$cl, unname(PA[[j$r]][z$cl]), j$model, j$r)$folds) }, "11_cv")); stopCluster(clu)
nb <- function(d, ratio) { d <- d[is.finite(d)]; J <- length(d); se <- sqrt((1 / J + ratio) * var(d)); t <- mean(d) / se; q <- qt(.975, J - 1); c(diff = mean(d), lo = mean(d) - q * se, hi = mean(d) + q * se, p = 2 * pt(-abs(t), J - 1), folds = J) }
pr <- function(n, x, y, m, k) { y <- y[match(paste(x$repeat_id, x$fold), paste(y$repeat_id, y$fold)), ]; data.frame(contrast = n, model = m, metric = k, t(nb(x[[k]] - y[[k]], mean(x$n_te / x$n_tr)))) }
g <- function(a, m) F[F$arm == a & F$model == m, ]; CT <- do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(c("BA", "AUC"), function(k) rbind(pr("Labels (B98 - A98)", g("B98", m), g("A98", m), m, k), pr("Predictors (C98 - B98)", g("C98", m), g("B98", m), m, k), do.call(rbind, lapply(names(V), function(a) pr(paste(a, "- source-only baseline"), g(a, m), g(a, "Source only"), m, k))))))))
CT$p_holm <- ave(CT$p, CT$contrast, CT$metric, FUN = function(v) p.adjust(v, "holm")); wr(CT, "S39_R3_common_support_98.csv"); print(CT[order(CT$contrast, CT$metric), ], digits = 2, row.names = FALSE); print(aggregate(BA ~ model + arm, F, mean), digits = 3); say("98 units done")

# ---- 4. bounded intervals for within-fold concordance: whole clusters resampled within a source, all repeats kept together ----
bt <- function(z, cl, P, src) { ids <- unique(z$id); y <- z$y[match(ids, z$id)]; so <- z$source[match(ids, z$id)]; co <- unname(cl[ids]); n <- length(ids); K <- D <- matrix(0, sum(y == 1), sum(y == 0)); same <- outer(so[y == 1], so[y == 0], "==")
  for (r in unique(z$r)) { q <- z[z$r == r, ]; p <- q$p[match(ids, q$id)]; fo <- unname(P[[r]][co]); e <- same & outer(fo[y == 1], fo[y == 0], "=="); d <- outer(p[y == 1], p[y == 0], "-"); D <- D + e; K <- K + e * ((d > 1e-12) + .5 * (abs(d) <= 1e-12)) }
  set.seed(SEED); u <- split(unique(co), so[match(unique(co), co)]); v <- replicate(2000, { w <- unlist(lapply(u, function(k) table(factor(sample(k, replace = TRUE), k)))); names(w) <- unlist(u); w <- w[co]; a <- w[y == 1]; b <- w[y == 0]; den <- sum(a * (D %*% b)); if (den > 0) sum(a * (K %*% b)) / den else NA })
  c(concordance = sum(K) / sum(D), lo = unname(quantile(v, .025, na.rm = TRUE)), hi = unname(quantile(v, .975, na.rm = TRUE)), defined = mean(!is.na(v))) }
O <- Z$oof; S0 <- read.csv(file.path(Tb, "S0_fold_assignments.csv")); PE <- lapply(split(S0[S0$scope == "ecuador", ], S0$repeat_id[S0$scope == "ecuador"]), function(h) setNames(h$fold, h$cluster))
ec <- setdiff(unique(O$arm[O$tag == "ecuador"]), NA); CI <- rbind(do.call(rbind, lapply(ec, function(k) do.call(rbind, lapply(MODELS, function(m) data.frame(scope = "Ecuador only", arm = k, model = m, t(bt(O[O$tag == "ecuador" & O$arm == k & O$model == m, ], setNames(AR[[k]]$cl, AR[[k]]$id), PE))))))),
  do.call(rbind, lapply(ARMS, function(k) do.call(rbind, lapply(MODELS, function(m) data.frame(scope = "Pooled model, both sources", arm = k, model = m, t(bt(O[O$tag == "main" & O$arm == k & O$model == m, ], setNames(AR[[k]]$cl, AR[[k]]$id), PA))))))))
wr(CI, "S40_R3_concordance_intervals.csv"); print(CI, digits = 2, row.names = FALSE); say("finished")