# quick_audit.R - source-confounding checks (steps 4-8 of the checklist) for any pooled table
#
# Usage:   Rscript examples/quick_audit.R <file.csv> [label=y] [source=source] [cluster=<column>] [drop=<col1,col2>] [repeats=10] [perm=99] [seed=2026] [out=<file>]
# Example: Rscript examples/quick_audit.R examples/example_inherited.csv cluster=cluster
#
# Input:   one row per case; a binary label (1 = event, 0 = no event); a column naming the source of each case; numerical predictors.
#          Every numerical column is used as a predictor, except the label, source, cluster, a column named id, and those listed in drop=. Rows with missing values are removed.
# Output:  a report on the screen and <file>_audit.csv with one row per step (step, check, value, flag).
# Seeds:   the folds are random, so borderline p-values change with seed=. Try several seeds before reading a result near 0.05.
# Needs:   R and the package randomForest.
# Limits:  the flags are prompts for a closer look, not calibrated thresholds. Steps 1-3 (row, label, and field identity) need the original source documents.
suppressPackageStartupMessages(library(randomForest))
NTREE <- 300
a <- commandArgs(TRUE); if (!length(a)) stop("give a csv file; see the header of this script")
opt <- list(label = "y", source = "source", cluster = "", drop = "", repeats = "10", perm = "99", seed = "2026", out = "")
for (z in strsplit(a[-1], "=")) { if (length(z) != 2 || !z[1] %in% names(opt)) stop("unknown option: ", paste(z, collapse = "=")); opt[[z[1]]] <- z[2] }
d <- read.csv(a[1], check.names = FALSE); need <- c(opt$label, opt$source, if (nzchar(opt$cluster)) opt$cluster)
if (!all(need %in% names(d))) stop("column not found: ", paste(setdiff(need, names(d)), collapse = ", "))
pred <- setdiff(names(d)[sapply(d, is.numeric)], c(need, grep("^id$", names(d), ignore.case = TRUE, value = TRUE), strsplit(opt$drop, ",")[[1]])); if (!length(pred)) stop("no numerical predictors")
ok <- complete.cases(d[, c(need, pred)]); if (any(!ok)) cat(sum(!ok), "rows with missing values removed\n"); d <- d[ok, ]
y <- d[[opt$label]]; if (!all(y %in% 0:1) || length(unique(y)) < 2) stop("the label must be 0/1 and hold both classes")
s <- factor(d[[opt$source]]); if (nlevels(s) < 2) stop("at least two sources are needed"); X <- as.matrix(d[, pred, drop = FALSE]); colnames(X) <- make.names(pred, unique = TRUE)
cl <- if (nzchar(opt$cluster)) paste(s, d[[opt$cluster]]) else paste(s, seq_along(y)); n <- length(y); REP <- as.integer(opt$repeats); PERM <- as.integer(opt$perm); K <- 5

auc <- function(y, p) { n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA_real_); (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ba <- function(y, h) mean(c(mean(h[y == 1] == 1), mean(h[y == 0] == 0)))
folds <- function(y) { u <- unique(data.frame(cl, s))                    # whole clusters, stratified by source; redrawn until every fold holds both classes
  for (i in 1:5000) { f <- integer(nrow(u)); for (k in levels(s)) { j <- which(u$s == k); f[j] <- rep_len(sample(K), length(j))[sample.int(length(j))] }
    fo <- f[match(cl, u$cl)]; if (length(unique(fo)) == K && all(tapply(y, fo, function(v) length(unique(v)) == 2))) return(fo) }
  stop("no partition with both classes in every fold; there are too few events or clusters") }
rf <- function(X, y, Xn) { f <- factor(y, 0:1); m <- min(table(f)); if (m == 0) return(rep(mean(y), nrow(Xn)))
  predict(randomForest(X, f, ntree = NTREE, strata = f, sampsize = c(m, m)), Xn, type = "prob")[, 2] }
cvp <- function(y, fo) { p <- numeric(n); for (f in 1:K) { t <- fo != f; p[!t] <- rf(X[t, , drop = FALSE], y[t], X[!t, , drop = FALSE]) }; p }
conc <- function(y, p, fo) { w <- 0; m <- 0; for (g in split(seq_len(n), list(s, fo), drop = TRUE)) { k <- sum(y[g]) * sum(1 - y[g]); if (k) { w <- w + k * auc(y[g], p[g]); m <- m + k } }; c(if (m) w / m else NA, m) }
R <- list(); add <- function(step, check, value, flag) { R[[length(R) + 1]] <<- data.frame(step, check, value, flag); cat(sprintf("  %-62s %-16s %s\n", check, value, flag)) }; g <- function(v, k = 2) formatC(v, format = "f", digits = k)

cat(sprintf("\n%d cases, %d events, %d sources, %d predictors, %d clusters\n", n, sum(y), nlevels(s), length(pred), length(unique(cl))))
cat("\nStep 4  Missingness\n"); cst <- sapply(seq_along(pred), function(j) any(tapply(X[, j], s, function(v) length(unique(v)) == 1)) && length(unique(X[, j])) > 1)
add(4, "predictors that are constant within a source but not overall", sum(cst), if (any(cst)) "WARNING: possible placeholders" else "ok"); if (any(cst)) cat("     ", paste(pred[cst], collapse = ", "), "\n")
cat("\nStep 5  Dependence and duplicates\n"); key <- apply(X, 1, paste, collapse = "|"); con <- tapply(y, key, function(v) length(unique(v)) == 2)
add(5, "distinct predictor vectors", length(con), if (length(con) < n) "WARNING: repeated vectors" else "ok"); add(5, "vectors that occur with both labels", sum(con), if (any(con)) "WARNING" else "ok")

set.seed(as.integer(opt$seed)); FO <- lapply(1:REP, function(i) folds(y))
cat("\nStep 6  Source predictability (random forest, out of fold)\n"); lev <- if (nlevels(s) == 2) levels(s)[2] else levels(s)
sa <- max(sapply(lev, function(k) auc(as.integer(s == k), cvp(as.integer(s == k), FO[[1]]))))
add(6, if (nlevels(s) == 2) "ROC-AUC for the source" else "ROC-AUC for the source, largest one-against-rest value", g(sa), if (sa > .9) "WARNING: predictors identify the source" else "see note")

cat("\nStep 7  Source-only baseline\n"); rate <- tapply(y, s, mean); n1 <- tapply(y, s, sum); n0 <- tapply(1 - y, s, sum)
eq <- max(sapply(rate, function(t) (sum(n1[rate >= t]) / sum(n1) + sum(n0[rate < t]) / sum(n0)) / 2))
add(7, "BA of the source label alone, from label counts (Eq. 1)", g(eq, 3), if (eq > .6) "WARNING: the source predicts the label" else "ok")
D <- do.call(rbind, lapply(FO, function(fo) { p <- cvp(y, fo); t(sapply(1:K, function(f) { t <- fo != f; q <- tapply(y[t], s[t], function(v) (sum(v) + .5) / (length(v) + 1))[as.character(s[!t])]; q[is.na(q)] <- mean(y[t])
  c(ba(y[!t], as.integer(p[!t] >= .5)), ba(y[!t], as.integer(q >= .5)), sum(!t) / sum(t)) })) }))
e <- D[, 1] - D[, 2]; J <- length(e); tt <- if (sd(e) > 0) mean(e) / sqrt((1 / J + mean(D[, 3])) * var(e)) else 0; p7 <- 2 * pt(-abs(tt), J - 1)
add(7, "BA of the random forest, mean over folds", g(mean(D[, 1]), 3), ""); add(7, "BA of the source-only baseline, mean over folds", g(mean(D[, 2]), 3), "")
add(7, "difference, and p of the corrected resampled t-test", paste0(g(mean(e), 3), ", p = ", g(p7, 3)), if (mean(e) > 0 && p7 < .05) "model adds to the source" else "WARNING: no significant improvement over the source")

cat("\nStep 8  Within-source value\n"); m <- min(3, REP); st <- function(y, FO) rowMeans(sapply(FO, function(fo) conc(y, cvp(y, fo), fo)), na.rm = TRUE); obs <- st(y, FO[1:m])
prm <- function() { z <- y; for (k in levels(s)) { i <- which(s == k); z[i] <- y[i][sample.int(length(i))] }; z }
nul <- replicate(PERM, { z <- prm(); st(z, lapply(1:m, function(i) folds(z)))[1] }); p8 <- (1 + sum(nul >= obs[1] - 1e-12, na.rm = TRUE)) / (PERM + 1)
add(8, "within-fold, within-source concordance (0.5 = no ranking)", g(obs[1]), ""); add(8, "eligible pairs per repeat", g(obs[2], 0), if (obs[2] < 100) "few pairs: low power" else "")
add(8, sprintf("p of the within-source permutation test (%d permutations)", PERM), g(p8), if (p8 < .05) "ranking within sources" else "WARNING: no significant ranking within sources")
cat("\nNote: a warning asks for an explanation; it does not prove an error. A non-significant result does not prove that a signal is absent.\n")
o <- if (nzchar(opt$out)) opt$out else sub("\\.csv$", "_audit.csv", a[1]); write.csv(do.call(rbind, R), o, row.names = FALSE); cat("Written:", o, "\n")
