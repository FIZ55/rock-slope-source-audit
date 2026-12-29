# 09_R2_models.R - additional R2 analyses that need new model fits. Run after 02_analysis.R (uses its saved arms and partitions).
#  C1  matched 99-unit comparison and dimension-matched predictor controls      C2  alternative joint-set codings
#  C4  slopes 27 and 28 merged, retained in one group, or excluded              C6  panel block sizes 3, 5, 7, 10 and Malaysian site hold-out
#  C10 repeated own-source SHAP backgrounds                                     C19 unweighted models against the baseline
#  C20 SVM probability fallback and Platt scaling that respects the groups
suppressPackageStartupMessages({ library(parallel); library(kernelshap) })
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, "..")); lib <- file.path(sd_, "lib_models.R"); source(lib)
Tb <- file.path(ana, "tables"); Z <- readRDS(file.path(ana, "results", "analysis.rds")); AR <- Z$AR; PA <- Z$part_all; NRP <- length(PA); BB <- Z$BB; EN <- Z$EN; IS <- Z$IS; Q <- nzchar(Sys.getenv("QUICK")); t0 <- Sys.time()
wr <- function(x, f) write.csv(x, file.path(Tb, f), row.names = FALSE, na = ""); say <- function(...) cat(sprintf("[%.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n")
U <- read.csv(file.path(ana, "data", "analysis_units_reconstructed.csv")); A <- AR$A; B <- AR$B; C <- AR$C; stopifnot(identical(U$id, C$id), identical(B$id, C$id))
nb <- function(d, ratio) { d <- d[is.finite(d)]; J <- length(d); se <- sqrt((1 / J + ratio) * var(d)); t <- mean(d) / se; q <- qt(.975, J - 1); c(diff = mean(d), lo = mean(d) - q * se, hi = mean(d) + q * se, p = 2 * pt(-abs(t), J - 1), folds = J) }
keep <- function(z, i) { z$X <- z$X[i, , drop = FALSE]; for (k in c("y", "s", "cl", "id")) z[[k]] <- z[[k]][i]; z }

# ---- arms ----------------------------------------------------------------------
yi <- A$y[match(C$id, A$id)]; m27 <- C$id == "EC-27/28"; stopifnot(sum(m27) == 1, length(unique(A$y[A$id %in% c("EC-27", "EC-28")])) == 1); yi[m27] <- A$y[A$id == "EC-27"]
miss <- which(is.na(yi)); stopifnot(identical(C$id[miss], "BM-18")); yi[miss] <- C$y[miss]        # BM-18 had no inherited row; its source label is used (A99) or the unit is left out (A98)
V <- list(A100 = A, A99 = within(B, y <- yi), B99 = B, C99 = C); V$A98 <- keep(V$A99, -miss); V$B98 <- keep(B, -miss); V$C98 <- keep(C, -miss)
set <- function(X) { q <- C; q$X <- X; q }; X <- B$X; CX <- C$X
V$D_UCS_RQD <- set(X[, c("ucs", "rqd")])                                                          # corrected labels, two inherited fields: same dimension as arm C
V$D_RQD_sets <- set(X[, c("rqd", "sets")])                                                        # corrected labels, the inherited fields that carry the names used in arm C
V$D_RQDrating_sets <- set(data.frame(rqd = CX$rqd_rating, sets = X$sets)); V$D_RQD_jointsets <- set(data.frame(rqd = X$rqd, sets = CX$joint_sets))   # one of the two fields replaced
q <- X; q$rqd <- CX$rqd_rating; q$sets <- CX$joint_sets; V$D_all12_two_fixed <- set(q)            # all twelve fields, the two correctable ones corrected
EC <- which(C$s == 1); jn <- EN$jn; stopifnot(identical(EN$id, C$id[EC]), all(jn %in% c(9, 12, 15)))
js <- function(map) { x <- C$X$joint_sets; x[EC] <- unname(map[as.character(jn)]); x }; ref <- js(c(`9` = 3, `12` = 3, `15` = 4)); stopifnot(all(ref == C$X$joint_sets))
two <- function(j) set(data.frame(rqd_rating = CX$rqd_rating, joint_sets = j)); od <- function(x) pmin(pmax(x, 2), 4)
V$J_ordinal <- two(od(ref)); V$J_binary <- two(as.numeric(ref >= 4)); V$J_onehot <- set(data.frame(rqd_rating = CX$rqd_rating, le2 = as.numeric(ref <= 2), eq3 = as.numeric(ref == 3), ge4 = as.numeric(ref >= 4)))
V$J_Jn12_as_4 <- two(js(c(`9` = 3, `12` = 4, `15` = 4))); V$J_Jn12_as_3.5 <- two(js(c(`9` = 3, `12` = 3.5, `15` = 4))); V$J_ordinal_Jn12_as_4 <- two(od(js(c(`9` = 3, `12` = 4, `15` = 4)))); V$J_none <- set(CX[, "rqd_rating", drop = FALSE])
b2 <- BB[BB$slope %in% 27:28, ]; i <- which(m27); R2 <- keep(C, c(seq_along(C$y), i)); R2$id[c(i, 100)] <- c("EC-27", "EC-28"); for (k in 1:2) { j <- c(i, 100)[k]; R2$X$rqd_rating[j] <- b2$rqd_rating[k]; R2$X$joint_sets[j] <- b2$joint_sets[k]; R2$y[j] <- b2$fail[k] }
rownames(R2$X) <- NULL; V$S_merged <- C; V$S_retained <- R2; V$S_excluded <- keep(C, -i)
stopifnot(all(sapply(V, function(z) !anyNA(z$X) && !anyNA(z$y) && nrow(z$X) == length(z$y) && all(z$cl %in% names(PA[[1]])))))
desc <- data.frame(arm = names(V), units = sapply(V, function(z) length(z$y)), unstable = sapply(V, function(z) sum(z$y)), predictors = sapply(V, function(z) ncol(z$X)), unstable_MY = sapply(V, function(z) sum(z$y[z$s == 0])), unstable_EC = sapply(V, function(z) sum(z$y[z$s == 1])))
print(desc, row.names = FALSE)

# ---- C6: other block sizes (blocks of consecutive panels inside each Malaysian site; Ecuadorian locations unchanged) ----
BS <- c(3, 5, 7, 10); PB <- list(); for (k in BS) for (n in c("B", "C")) { z <- AR[[n]]; my <- z$s == 0; site <- substr(z$id, 1, 2); num <- as.integer(sub("^..-", "", z$id[my])); z$cl[my] <- sprintf("%s-b%02d-%02d", site[my], k, ceiling(num / k)); nm <- sprintf("K%02d_%s", k, n); V[[nm]] <- z
  PB[[nm]] <- lapply(1:NRP, function(r) partition(z$cl, z$s, list(z$y), 5, SEED + 100 * r + k)) }

cat("estimated jobs: ", length(V), "arms\n"); cv <- c(names(V)[!grepl("^K", names(V))]); full <- c("A100", "A99", "B99", "C99", "D_UCS_RQD", "D_RQD_sets", "D_RQDrating_sets", "D_RQD_jointsets", "D_all12_two_fixed")
J <- rbind(expand.grid(arm = full, model = c(MODELS, "Source only"), r = 1:NRP, target = "y", stringsAsFactors = FALSE), expand.grid(arm = setdiff(cv, full), model = c("LR", "RF", "XGB", "Source only"), r = 1:NRP, target = "y", stringsAsFactors = FALSE),
  expand.grid(arm = grep("^K", names(V), value = TRUE), model = c("LR", "RF", "XGB", "Source only"), r = 1:NRP, target = "y", stringsAsFactors = FALSE), expand.grid(arm = setdiff(cv, c("A98", "B98", "C98", "S_merged")), model = c("LR", "RF"), r = 1:NRP, target = "s", stringsAsFactors = FALSE))
fold_of <- function(j) { z <- V[[j$arm]]; P <- if (startsWith(j$arm, "K")) PB[[j$arm]] else PA; unname(P[[j$r]][z$cl]) }
run <- function(j) { z <- V[[j$arm]]; y <- if (j$target == "s") z$s else z$y; fo <- fold_of(j); o <- cv_repeat(z$X, y, z$s, z$cl, fo, j$model, j$r); w <- wfold(y, o$oof, z$s, fo)
  list(f = data.frame(arm = j$arm, model = j$model, target = j$target, o$folds), o = data.frame(arm = j$arm, model = j$model, target = j$target, r = j$r, AUC_pooled = auc_rank(y, o$oof), conc_within_fold = w[["conc"]], pairs = w[["pairs"]], cells = w[["cells"]])) }
clu <- makeCluster(nworkers()); clusterExport(clu, c("lib", "V", "PA", "PB", "fold_of", "run", "AR")); invisible(clusterEvalQ(clu, { source(lib); library(kernelshap) }))
res <- ck_apply(clu, split(J, seq_len(nrow(J))), run, "09_cv"); F <- do.call(rbind, lapply(res, `[[`, "f")); O <- do.call(rbind, lapply(res, `[[`, "o")); rownames(F) <- rownames(O) <- NULL; wr(F, "S24_R2_fold_metrics.csv"); say("cross-validation done")
mn <- function(v) mean(v, na.rm = TRUE); sdv <- function(v) sd(v, na.rm = TRUE)
S <- do.call(rbind, lapply(split(F, ~ arm + model + target, drop = TRUE), function(z) { o <- O[O$arm == z$arm[1] & O$model == z$model[1] & O$target == z$target[1], ]; data.frame(z[1, c("arm", "model", "target")], BA = mn(z$BA), BA_sd = sdv(z$BA), AUC = mn(z$AUC), AUC_sd = sdv(z$AUC), MCC = mn(z$MCC), Brier = mn(z$Brier), single_class_folds = sum(is.na(z$AUC)), folds = nrow(z), AUC_pooled = mn(o$AUC_pooled), conc_within_fold = mn(o$conc_within_fold), conc_sd = sdv(o$conc_within_fold), pairs = mn(o$pairs), cells = mn(o$cells)) }))
desc <- rbind(desc, do.call(rbind, lapply(setdiff(unique(S$arm), desc$arm), function(k) transform(desc[desc$arm == if (grepl("_B$", k)) "B99" else "C99", ], arm = k)))); S <- merge(desc, S, by = "arm", all.y = TRUE); S <- S[order(S$target, match(S$arm, names(V)), S$model), ]; wr(S, "S25_R2_cv_summary.csv"); print(S[S$target == "y", c("arm", "units", "unstable", "model", "BA", "AUC", "conc_within_fold")], digits = 2, row.names = FALSE)

# paired contrasts, fold by fold (corrected resampled t). Reported: total A100 -> C99 split into case reconciliation, label correction, and predictor replacement
ctr <- list(`Case reconciliation (A99 - A100)` = c("A99", "A100"), `Label correction (B99 - A99)` = c("B99", "A99"), `Predictor replacement (C99 - B99)` = c("C99", "B99"), `Fewer fields only (UCS+RQD - all 12)` = c("D_UCS_RQD", "B99"), `Matched dimension (C99 - UCS+RQD)` = c("C99", "D_UCS_RQD"),
  `Matched names (C99 - inherited RQD+sets)` = c("C99", "D_RQD_sets"), `RQD corrected only (vs inherited RQD+sets)` = c("D_RQDrating_sets", "D_RQD_sets"), `Joint sets corrected only (vs inherited RQD+sets)` = c("D_RQD_jointsets", "D_RQD_sets"), `Two fields corrected among 12 (vs B99)` = c("D_all12_two_fixed", "B99"))
pairt <- function(n, a, b, m, k, tg = "y") { x <- F[F$arm == a & F$model == m & F$target == tg, ]; y <- F[F$arm == b & F$model == m & F$target == tg, ]; y <- y[match(paste(x$repeat_id, x$fold), paste(y$repeat_id, y$fold)), ]; data.frame(contrast = n, arm = a, reference = b, model = m, metric = k, t(nb(x[[k]] - y[[k]], mean(x$n_te / x$n_tr)))) }
CT <- do.call(rbind, lapply(names(ctr), function(n) do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(c("BA", "AUC"), function(k) pairt(n, ctr[[n]][1], ctr[[n]][2], m, k)))))))
CT$p_holm <- ave(CT$p, CT$contrast, CT$metric, FUN = function(v) p.adjust(v, "holm")); wr(CT, "S26_R2_contrasts.csv"); print(CT[CT$metric == "BA", ], digits = 2, row.names = FALSE)
base <- function(arms, ms, nm) { q <- do.call(rbind, lapply(arms, function(a) do.call(rbind, lapply(ms, function(m) do.call(rbind, lapply(c("BA", "AUC"), function(k) { x <- F[F$arm == a & F$model == m & F$target == "y", ]; b <- F[F$arm == a & F$model == "Source only", ]; b <- b[match(paste(x$repeat_id, x$fold), paste(b$repeat_id, b$fold)), ]; data.frame(arm = a, model = m, metric = k, t(nb(x[[k]] - b[[k]], mean(x$n_te / x$n_tr)))) })))))); q$p_holm <- ave(q$p, q$arm, q$metric, FUN = function(v) p.adjust(v, "holm")); wr(q, nm); q }
b1 <- base(full, MODELS, "S27_R2_vs_baseline_matched.csv"); b3 <- base(setdiff(unique(F$arm), full), c("LR", "RF", "XGB"), "S28_R2_vs_baseline_sensitivity.csv")

# ---- C19: unweighted models against the source-only baseline (from the fits of 02_analysis.R) ----
f0 <- Z$folds; UW <- do.call(rbind, lapply(c("A", "B", "C"), function(a) do.call(rbind, lapply(c("main", "unweighted"), function(tg) do.call(rbind, lapply(setdiff(MODELS, "KNN"), function(m) do.call(rbind, lapply(c("Brier", "BA", "AUC"), function(k) { x <- f0[f0$tag == tg & f0$arm == a & f0$model == m, ]; b <- f0[f0$tag == "main" & f0$arm == a & f0$model == "Source only", ]; b <- b[match(paste(x$repeat_id, x$fold), paste(b$repeat_id, b$fold)), ]; data.frame(arm = a, weighting = c(main = "balanced", unweighted = "none")[[tg]], model = m, metric = k, value = mean(x[[k]]), baseline = mean(b[[k]]), t(nb(x[[k]] - b[[k]], mean(x$n_te / x$n_tr)))) }))))))))
UW$p_holm <- ave(UW$p, UW$arm, UW$weighting, UW$metric, FUN = function(v) p.adjust(v, "holm")); wr(UW, "S29_R2_unweighted_vs_baseline.csv"); print(UW[UW$metric == "Brier", ], digits = 2, row.names = FALSE)

# ---- C20: SVM probabilities: fallback counts, and Platt scaling fitted on group-held-out decision values ----
sv <- f0[f0$model == "SVM", ]; FBK <- do.call(rbind, lapply(split(sv, ~ tag + arm, drop = TRUE), function(z) { o <- z$svm_fallback == 0; data.frame(z[1, c("tag", "arm")], outer_fits = nrow(z), outer_fallback = sum(z$svm_fallback), all_fits = sum(z$svm_fits), all_failed = sum(z$svm_failed), BA_all = mean(z$BA), BA_without_fallback = if (any(o)) mean(z$BA[o]) else NA, AUC_all = mean(z$AUC), AUC_without_fallback = if (any(o)) mean(z$AUC[o]) else NA, Brier_all = mean(z$Brier), Brier_without_fallback = if (any(o)) mean(z$Brier[o]) else NA) })); wr(FBK, "S30_R2_svm_fallback.csv"); print(FBK, digits = 3, row.names = FALSE)
dec <- function(X, y, Xn, C) { sc <- scale_fit(X); cw <- c(`0` = 1, `1` = sum(y == 0) / max(1, sum(y == 1))); m <- svm(scale_apply(X, sc), factor(y, 0:1), kernel = "radial", cost = C, class.weights = cw, scale = FALSE); d <- attr(predict(m, scale_apply(Xn, sc), decision.values = TRUE), "decision.values"); as.numeric(d) * (if (colnames(d)[1] == "1/0") 1 else -1) }
platt <- function(d, y) { n1 <- sum(y); n0 <- sum(1 - y); t <- ifelse(y == 1, (n1 + 1) / (n1 + 2), 1 / (n0 + 2)); f <- function(b) { e <- plogis(b[1] + b[2] * d); -sum(t * log(pmax(e, 1e-12)) + (1 - t) * log(pmax(1 - e, 1e-12))) }; optim(c(0, 1), f, method = "BFGS")$par }
gp <- function(j) { z <- V[[j$arm]]; fo <- unname(PA[[j$r]][z$cl]); do.call(rbind, lapply(1:5, function(f) { t <- fo != f; X <- as.matrix(z$X); y <- z$y; sd <- SEED + j$r * 10 + f; tu <- tune_model("SVM", X[t, , drop = FALSE], y[t], z$cl[t], z$s[t], sd); set.seed(sd)
  inn <- partition(z$cl[t], z$s[t], list(y[t]), 3, sd + 7, 300)[z$cl[t]]; Xt <- X[t, , drop = FALSE]; yt <- y[t]; d <- numeric(sum(t)); for (k in 1:3) { a <- inn != k; d[!a] <- if (length(unique(yt[a])) < 2) 0 else dec(Xt[a, , drop = FALSE], yt[a], Xt[!a, , drop = FALSE], tu$cfg$C) }
  b <- platt(d, yt); p <- plogis(b[1] + b[2] * dec(Xt, yt, X[!t, , drop = FALSE], tu$cfg$C)); data.frame(arm = j$arm, repeat_id = j$r, fold = f, slope = b[2], t(metrics(y[!t], p))) })) }
clusterExport(clu, c("dec", "platt", "gp")); jg <- expand.grid(arm = c("A100", "B99", "C99"), r = 1:NRP, stringsAsFactors = FALSE); G <- do.call(rbind, ck_apply(clu, split(jg, seq_len(nrow(jg))), gp, "09_platt"))
GP <- do.call(rbind, lapply(split(G, G$arm), function(z) { a <- substr(z$arm[1], 1, 1); w <- f0[f0$tag == "main" & f0$arm == a & f0$model == "SVM", ]; data.frame(arm = a, method = c("internal Platt scaling (ungrouped)", "Platt scaling on group-held-out values"), BA = c(mean(w$BA), mean(z$BA)), AUC = c(mean(w$AUC), mean(z$AUC)), Brier = c(mean(w$Brier), mean(z$Brier)), negative_slopes = c(NA, sum(z$slope < 0)), folds = nrow(z)) })); wr(GP, "S31_R2_svm_grouped_platt.csv"); print(GP, digits = 3, row.names = FALSE); say("SVM checks done")

# ---- C6: Malaysian site hold-out (one unstable panel per site: descriptive only) ----
sj <- expand.grid(arm = c("B99", "C99"), test = c("BM", "TP"), train = c("other Malaysian site", "other Malaysian site + Ecuador"), model = c("KNN", "LR", "RF", "XGB"), stringsAsFactors = FALSE)
SH <- do.call(rbind, lapply(seq_len(nrow(sj)), function(i) { j <- sj[i, ]; z <- V[[j$arm]]; st <- substr(z$id, 1, 2); te <- st == j$test; tr <- if (grepl("Ecuador", j$train)) !te else !te & z$s == 0
  p <- tryCatch({ tu <- tune_model(j$model, z$X[tr, , drop = FALSE], z$y[tr], z$cl[tr], z$s[tr], SEED); predict_model(fit_model(j$model, z$X[tr, , drop = FALSE], z$y[tr], tu$cfg), z$X[te, , drop = FALSE]) }, error = function(e) rep(NA_real_, sum(te)))
  y <- z$y[te]; data.frame(j, n_train = sum(tr), unstable_train = sum(z$y[tr]), n_test = sum(te), unstable_test = sum(y), AUC = if (anyNA(p)) NA else auc_rank(y, p), rank_of_unstable = if (anyNA(p) || sum(y) != 1) NA else rank(-p)[y == 1], p_unstable = if (anyNA(p) || sum(y) != 1) NA else p[y == 1], flagged_unstable = sum(p >= .5)) })); wr(SH, "S32_R2_malaysian_site_holdout.csv"); print(SH, digits = 2, row.names = FALSE)

# ---- C10: own-source background for Malaysia, ten draws of 40 panels (all 29 Ecuadorian units already form the other background) ----
final <- list(); for (n in c("A", "C")) for (m in c("RF", "XGB")) { w <- AR[[n]]; tu <- tune_model(m, w$X, w$y, w$cl, w$s, SEED); final[[paste(n, m)]] <- fit_model(m, w$X, w$y, tu$cfg) }
kj <- expand.grid(arm = c("A", "C"), model = c("RF", "XGB"), draw = 1:(if (Q) 1 else 10), stringsAsFactors = FALSE); clusterExport(clu, "final")
KS <- do.call(rbind, ck_apply(clu, split(kj, seq_len(nrow(kj))), function(j) { z <- AR[[j$arm]]; ex <- which(z$s == 0); set.seed(SEED + 9000 + j$draw); bg <- sample(ex, 40); f <- final[[paste(j$arm, j$model)]]
  ks <- kernelshap(f, X = z$X[ex, ], bg_X = z$X[bg, ], pred_fun = function(o, n) predict_model(o, n), verbose = FALSE); pr <- predict_model(f, z$X[ex, ]); data.frame(j, id = z$id[ex], y = z$y[ex], pred = pr, base = as.numeric(ks$baseline), add_err = pr - as.numeric(ks$baseline) - rowSums(ks$S), feature = rep(colnames(ks$S), each = length(ex)), shap = as.vector(ks$S), row.names = NULL) }, "09_shap"))
wr(KS, "S33_R2_shap_malaysia_draws.csv"); say("SHAP draws done; largest additivity error", max(abs(KS$add_err))); stopCluster(clu)
