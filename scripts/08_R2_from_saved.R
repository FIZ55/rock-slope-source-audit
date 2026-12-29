# 08_R2_from_saved.R - R2 diagnostics computed from the saved results (base R only; no model is refitted)
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, ".."))
Tb <- file.path(ana, "tables"); O <- file.path(ana, "matlab_input"); dir.create(O, FALSE); R <- readRDS(file.path(ana, "results", "analysis.rds")); wr <- function(x, f) write.csv(x, file.path(Tb, f), row.names = FALSE)
ARM <- c("A", "B", "C"); M <- c("KNN", "LR", "SVM", "RF", "XGB", "MLP")

# 1. Fold differences from the source-only baseline (Fig. 8a), checked against the published paired tests
F <- R$folds; T7 <- read.csv(file.path(Tb, "T7_paired_tests.csv")); T7 <- T7[T7$metric == "BA", ]; S <- F[F$tag == "main" & F$model == "Source only", ]
cat("baseline rows:\n"); print(table(S$arm, S$model))
FD <- do.call(rbind, lapply(ARM, function(k) do.call(rbind, lapply(M, function(m) { x <- F[F$tag == "main" & F$arm == k & F$model == m, ]; b <- S[S$arm == k, ]; x <- x[order(x$repeat_id, x$fold), ]; b <- b[order(b$repeat_id, b$fold), ]
  stopifnot(nrow(x) == 50, nrow(b) == 50, x$repeat_id == b$repeat_id, x$fold == b$fold); data.frame(arm = k, model = m, repeat_id = x$repeat_id, fold = x$fold, diff = x$BA - b$BA) }))))
ck <- merge(aggregate(diff ~ arm + model, FD, mean), T7, by = c("arm", "model")); cat("largest gap to the published mean difference:", max(abs(ck$diff.x - ck$diff.y)), "\n"); stopifnot(max(abs(ck$diff.x - ck$diff.y)) < 1e-9)
write.csv(FD, file.path(O, "fold_differences.csv"), row.names = FALSE); print(T7[order(T7$arm), ], digits = 3)

# 2. Concordance of stable-unstable pairs inside one test fold and one source (primary ranking diagnostic)
P <- R$oof; P <- P[P$tag == "main" & P$arm %in% ARM & P$model %in% M, ]; cl <- lapply(R$AR[ARM], function(z) setNames(z$cl, z$id)); print(names(R$AR$A)); saveRDS(NULL, tempfile())
au <- function(y, p) { d <- outer(p[y == 1], p[y == 0], "-"); mean((d > 0) + .5 * (d == 0)) }
one <- function(z, k, by) { z$cluster <- cl[[k]][z$id]; z$fold <- unlist(lapply(seq_len(nrow(z)), function(i) R$part_all[[z$r[i]]][[z$cluster[i]]])); g <- split(z, list(z$r, z$fold), drop = TRUE)
  do.call(rbind, lapply(g, function(q) if (length(unique(q$y)) == 2) data.frame(r = q$r[1], n = sum(q$y) * sum(1 - q$y), a = au(q$y, q$p)))) }
C8 <- do.call(rbind, lapply(ARM, function(k) do.call(rbind, lapply(M, function(m) { z <- P[P$arm == k & P$model == m, ]; if (anyNA(z$id)) stop("id")
  do.call(rbind, lapply(c("Malaysia", "Ecuador", "Both"), function(s) { q <- if (s == "Both") rbind(one(z[z$source == 0, ], k), one(z[z$source == 1, ], k)) else one(z[z$source == (s == "Ecuador"), ], k)
    pr <- sapply(split(q, q$r), function(h) sum(h$n * h$a) / sum(h$n)); data.frame(arm = k, model = m, source = s, concordance = mean(pr), sd_repeats = sd(pr), pairs_per_repeat = mean(sapply(split(q$n, q$r), sum)), eligible_folds_of_50 = nrow(unique(q["n"] * 0 + seq_len(nrow(q)))), repeats = length(pr),
      pooled_AUC = if (s == "Both") mean(sapply(split(z, z$r), function(h) au(h$y, h$p))) else NA) })) }))))
wr(C8, "S21_within_fold_concordance.csv"); print(C8, digits = 2, row.names = FALSE)

# 3. Expected predictions, additivity, spread over background draws, and unstable-minus-stable contrasts within a source
X <- R$shp; pr <- unique(X[c("arm", "model", "bg", "id", "source", "y", "pred", "base", "add_err")]); pr$kind <- sub("[0-9]+$", "", pr$bg)
sm <- aggregate(X$shap, X[c("arm", "model", "bg", "id")], sum); names(sm)[5] <- "tot"; q <- merge(pr, sm); cat("largest additivity error:", max(abs(q$base + q$tot - q$pred)), "\n")
b <- unique(pr[c("arm", "model", "kind", "bg", "base")]); E <- do.call(rbind, lapply(split(b, b[c("arm", "model", "kind")], drop = TRUE), function(h) data.frame(h[1, 1:3], draws = nrow(h), expected = mean(h$base), sd_draws = sd(h$base), lo = min(h$base), hi = max(h$base))))
wr(E, "S22_shap_expected_predictions.csv"); print(E, digits = 3, row.names = FALSE)
X$kind <- sub("[0-9]+$", "", X$bg); X <- X[X$kind == "pooled" | (X$kind == "Malaysia" & X$source == 0) | (X$kind == "Ecuador" & X$source == 1), ]
G <- aggregate(shap ~ y + arm + model + kind + bg + source + feature, X, mean); w <- merge(G[G$y == 1, -1], G[G$y == 0, -1], by = c("arm", "model", "kind", "bg", "source", "feature")); w$contrast <- w$shap.x - w$shap.y
K <- do.call(rbind, lapply(split(w, w[c("arm", "model", "kind", "source", "feature")], drop = TRUE), function(h) data.frame(h[1, c("arm", "model", "kind", "source", "feature")], draws = nrow(h), unstable = mean(h$shap.x), stable = mean(h$shap.y), contrast = mean(h$contrast), sd_draws = sd(h$contrast))))
wr(K, "S23_shap_unstable_minus_stable.csv"); z <- K[K$arm == "A" & K$model == "RF", ]; print(z[order(z$kind, z$source, -abs(z$contrast)), ], digits = 2, row.names = FALSE)
