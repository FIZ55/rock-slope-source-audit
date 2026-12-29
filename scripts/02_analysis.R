# 02_analysis.R - comparison arms, nested grouped CV, source diagnostics, tests, SHAP. Parallel; seeds fixed.
# Arms: A = compiled matrix as inherited (labels + predictors contaminated, 100 rows)
#       B = source-supported labels, inherited predictors (99 units)
#       C = source-supported labels, harmonized predictors (RQD rating, joint sets; 99 units)
# QUICK=1 runs a smoke test.
suppressPackageStartupMessages({ library(parallel); library(kernelshap) })
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, ".."))
lib <- file.path(sd_, "lib_models.R"); source(lib); D <- file.path(ana, "data"); Tb <- file.path(ana, "tables"); RS <- file.path(ana, "results"); dir.create(RS, FALSE)
Q <- nzchar(Sys.getenv("QUICK")); R <- if (Q) 1 else 10; B <- if (Q) 9 else 499; NPART <- 3; t0 <- Sys.time()
say <- function(...) cat(sprintf("[%.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n")
wr <- function(x, f) write.csv(x, file.path(Tb, f), row.names = FALSE, na = "", fileEncoding = "UTF-8")

A0 <- read.csv(file.path(D, "contaminated_matrix_negative_control.csv")); U <- read.csv(file.path(D, "analysis_units_reconstructed.csv"))
IS <- read.csv(file.path(D, "ismail_transcribed_78_panels.csv")); EN <- read.csv(file.path(D, "ecuador_source_native.csv")); BB <- read.csv(file.path(D, "borja_transcribed_30_slopes.csv"))
cf <- grep("^c_", names(A0), value = TRUE); nice <- function(X) { X <- as.data.frame(lapply(X, as.numeric)); names(X) <- sub("^c_", "", names(X)); X }
i <- which(U$id == "BM-18"); q <- IS[IS$id == "BM-18", ]; for (k in cf) U[i, k] <- q[[sub("^c_", "", k)]]   # Malaysian predictors were compiled verbatim; the skipped panel is added verbatim
clA <- c(setNames(IS$cluster, IS$id), setNames(BB$cluster, sprintf("EC-%02d", BB$slope)))[A0$id]
arms <- list(
  A = list(X = nice(A0[, cf]), y = A0$y, s = as.integer(A0$source == "Ecuador"), cl = unname(clA), id = A0$id),
  B = list(X = nice(U[, cf]), y = U$y, s = as.integer(U$source == "Ecuador"), cl = U$cluster, id = U$id),
  C = list(X = U[, c("rqd_rating", "joint_sets")], y = U$y, s = as.integer(U$source == "Ecuador"), cl = U$cluster, id = U$id))
stopifnot(!anyNA(arms$A$X), !anyNA(arms$B$X), !anyNA(arms$C$X), setequal(arms$A$cl, arms$C$cl))
sub_arm <- function(z, X) { z$X <- X; z }
AR <- c(arms, list(
  A_noUCS = sub_arm(arms$A, arms$A$X[, names(arms$A$X) != "ucs"]), A_UCSonly = sub_arm(arms$A, arms$A$X[, "ucs", drop = FALSE]),
  A_noConst = sub_arm(arms$A, arms$A$X[, c("ucs", "rqd")]), A_constOnly = sub_arm(arms$A, arms$A$X[, !names(arms$A$X) %in% c("ucs", "rqd")]),
  C_RQD = sub_arm(arms$C, arms$C$X[, "rqd_rating", drop = FALSE]), C_sets = sub_arm(arms$C, arms$C$X[, "joint_sets", drop = FALSE]),
  C_plusS = sub_arm(arms$C, cbind(arms$C$X, source = arms$C$s))))
e <- arms$C$s == 1; stopifnot(identical(EN$id, arms$C$id[e]))
EA <- arms$A; ea <- EA$s == 1
EC <- list(E_compiled = list(X = EA$X[ea, c("ucs", "rqd")], y = EA$y[ea], s = EA$s[ea], cl = EA$cl[ea], id = EA$id[ea]),
  E_harmonized = list(X = arms$C$X[e, ], y = arms$C$y[e], s = arms$C$s[e], cl = arms$C$cl[e], id = arms$C$id[e]),
  E_native = list(X = EN[, c("height", "angle", "rqd", "jn", "jrja", "jwice", "srf")], y = EN$fail, s = arms$C$s[e], cl = EN$cluster, id = EN$id),
  E_qslope = list(X = data.frame(margin = EN$angle - (20 * log10(EN$qslope) + 65)), y = EN$fail, s = arms$C$s[e], cl = EN$cluster, id = EN$id))
AR <- c(AR, EC)
# partitions: the same cluster-to-fold map serves every pooled arm; a second set serves the Ecuador-only analyses
yby <- function(z) { z$y }
part_all <- lapply(1:R, function(r) { map <- NULL; u <- arms$A; v <- arms$C
  cl <- c(u$cl, v$cl); s <- c(u$s, v$s); ya <- c(u$y, rep(NA, length(v$y))); yc <- c(rep(NA, length(u$y)), v$y)
  set.seed(SEED + 100 * r); k <- unique(data.frame(cl, s)); repeat { f <- integer(nrow(k)); for (g in 0:1) { j <- which(k$s == g); f[j] <- rep_len(sample(5), length(j))[sample.int(length(j))] }
    F1 <- f[match(u$cl, k$cl)]; F2 <- f[match(v$cl, k$cl)]; if (all(tapply(u$y, F1, function(z) length(unique(z))) == 2) && all(tapply(v$y, F2, function(z) length(unique(z))) == 2)) break }; setNames(f, k$cl) })
part_ec <- lapply(1:R, function(r) { set.seed(SEED + 100 * r + 1); k <- unique(EC$E_native$cl); repeat { f <- rep_len(sample(5), length(k))[sample.int(length(k))]
    ok <- all(sapply(EC, function(z) all(tapply(z$y, f[match(z$cl, k)], function(v) length(unique(v))) == 2))); if (ok) break }; setNames(f, k) })
wr(do.call(rbind, lapply(1:R, function(r) data.frame(repeat_id = r, scope = rep(c("pooled", "ecuador"), c(length(part_all[[r]]), length(part_ec[[r]]))), cluster = c(names(part_all[[r]]), names(part_ec[[r]])), fold = c(part_all[[r]], part_ec[[r]])))), "S0_fold_assignments.csv")

nc <- nworkers(); clu <- makeCluster(nc); on.exit(stopCluster(clu)); clusterExport(clu, c("lib", "AR", "part_all", "part_ec")); invisible(clusterEvalQ(clu, { source(lib); library(kernelshap) }))
say("workers", nc)
job <- function(arm, model, r, wt = TRUE, std = FALSE, target = "y", tag = arm) data.frame(arm, model, r, wt, std, target, tag)
J <- rbind(
  do.call(rbind, lapply(c("A", "B", "C"), function(z) rbind(expand.grid(arm = z, model = c(MODELS, "Source only", "Prevalence"), r = 1:R, wt = TRUE, std = FALSE, target = "y", tag = "main"),
    expand.grid(arm = z, model = setdiff(MODELS, "KNN"), r = 1:R, wt = FALSE, std = FALSE, target = "y", tag = "unweighted"),
    expand.grid(arm = z, model = c("LR", "RF", "XGB"), r = 1:R, wt = TRUE, std = TRUE, target = "y", tag = "std"),
    expand.grid(arm = z, model = c("LR", "RF"), r = 1:R, wt = TRUE, std = FALSE, target = "s", tag = "source"),
    expand.grid(arm = z, model = c("LR", "RF"), r = 1:R, wt = TRUE, std = TRUE, target = "s", tag = "source_std")))),
  expand.grid(arm = c("A_noUCS", "A_UCSonly", "A_noConst", "A_constOnly", "C_RQD", "C_sets", "C_plusS"), model = c("LR", "RF"), r = 1:R, wt = TRUE, std = FALSE, target = "y", tag = "ablation"),
  expand.grid(arm = c("A_UCSonly", "A_constOnly", "C_RQD", "C_sets"), model = "RF", r = 1:R, wt = TRUE, std = FALSE, target = "s", tag = "source_ablation"),
  expand.grid(arm = names(EC), model = c(MODELS, "Prevalence"), r = 1:R, wt = TRUE, std = FALSE, target = "y", tag = "ecuador"))
J[c("arm", "model", "target", "tag")] <- lapply(J[c("arm", "model", "target", "tag")], as.character)
JJ <- J[order(match(J$model, c("MLP", "XGB", "RF", "SVM", "LR", "KNN"))), ]
run1 <- function(j) { z <- AR[[j$arm]]; y <- if (j$target == "s") z$s else z$y; P <- if (startsWith(j$arm, "E_")) part_ec else part_all
  o <- cv_repeat(z$X, y, z$s, z$cl, unname(P[[j$r]][z$cl]), j$model, j$r, j$wt, j$std); list(folds = cbind(j[c("tag", "arm", "model")], o$folds), oof = data.frame(j[c("tag", "arm", "model", "r")], id = z$id, source = z$s, y = y, p = o$oof, thr = o$thr, row.names = NULL)) }
clusterExport(clu, "run1"); res <- ck_apply(clu, split(JJ, seq_len(nrow(JJ))), run1, "02_cv")
folds <- do.call(rbind, lapply(res, `[[`, "folds")); oof <- do.call(rbind, lapply(res, `[[`, "oof")); rownames(folds) <- NULL
wr(folds, "S1_fold_metrics.csv"); wr(oof, "S3_out_of_fold_predictions.csv"); say("CV done", nrow(folds), "fold rows")

# ---- leave-one-source-out ------------------------------------------------------
LO <- expand.grid(arm = c("A", "B", "C"), model = MODELS, train = 0:1, stringsAsFactors = FALSE)
loso <- do.call(rbind, parLapplyLB(clu, split(LO, seq_len(nrow(LO))), function(j) { z <- AR[[j$arm]]; t <- z$s == j$train; tu <- tune_model(j$model, z$X[t, , drop = FALSE], z$y[t], z$cl[t], z$s[t], SEED)
  p <- predict_model(fit_model(j$model, z$X[t, , drop = FALSE], z$y[t], tu$cfg), z$X[!t, , drop = FALSE]); y <- z$y[!t]; cl <- z$cl[!t]; set.seed(SEED); u <- unique(cl)
  b <- replicate(1000, { k <- unlist(lapply(sample(u, replace = TRUE), function(q) which(cl == q))); auc_rank(y[k], p[k]) })
  data.frame(j, default_cfg = tu$default, svm_fallback = if (j$model == "SVM") fit_model("SVM", z$X[t, , drop = FALSE], z$y[t], tu$cfg)$fallback else NA, n_test = sum(!t), fail_test = sum(y), t(metrics(y, p)), auc_lo = quantile(b, .025, na.rm = TRUE), auc_hi = quantile(b, .975, na.rm = TRUE), boot_ok = sum(!is.na(b))) }))
wr(loso, "T6_loso.csv"); say("LOSO done")

# ---- permutation tests: free within-source null and circular-shift null ----------
PM <- c("KNN", "LR", "RF", "XGB"); pj <- expand.grid(arm = c("A", "B", "C"), model = PM, null = c("free", "shift", "free_c", "block"), chunk = 1:(if (Q) 1 else 10), stringsAsFactors = FALSE)
pj <- pj[order(match(pj$model, c("XGB", "RF", "KNN", "LR"))), ]; per <- ceiling(B / max(pj$chunk))
# nulls: free = labels exchanged among all units of a source; shift = circular rotation along the numbering; free_c = free, but only label vectors that leave both classes
# in every test fold of the three partitions (the condition the observed labels met by design); block = label vectors of whole clusters exchanged among clusters of equal size, same condition
fos <- function(z) lapply(1:3, function(k) unname(part_all[[min(k, length(part_all))]][z$cl])); nsing <- function(z, y) sum(sapply(fos(z), function(f) sum(tapply(y, f, function(v) length(unique(v))) < 2)))
draw <- function(z, null) { y <- z$y; if (null == "block") { u <- split(seq_along(y), z$cl); sz <- lengths(u); so <- z$s[sapply(u, `[`, 1)]; for (g in split(seq_along(u), paste(so, sz))) { h <- g[sample.int(length(g))]; for (i in seq_along(g)) y[u[[g[i]]]] <- z$y[u[[h[i]]]] } } else for (s in 0:1) { i <- which(z$s == s); y[i] <- y[i][sample.int(length(i))] }; y }
drawc <- function(z, null) { for (i in 1:20000) { y <- draw(z, null); if (nsing(z, y) == 0) return(y) }; stop("no admissible permutation") }
stat <- function(z, y, m) rowMeans(sapply(1:3, function(k) { fo <- unname(part_all[[min(k, length(part_all))]][z$cl]); p <- cv_fixed(z$X, y, fo, m, SEED + k)
  w <- c(sum(z$s == 0 & y == 1) * sum(z$s == 0 & y == 0), sum(z$s == 1 & y == 1) * sum(z$s == 1 & y == 0)); aw <- c(auc_rank(y[z$s == 0], p[z$s == 0]), auc_rank(y[z$s == 1], p[z$s == 1]))
  c(AUC = auc_rank(y, p), BA = metrics(y, p)[["BA"]], within = sum(w * aw) / sum(w), wfold = wfold(y, p, z$s, fo)[["conc"]]) }), na.rm = TRUE)
clusterExport(clu, c("stat", "per", "fos", "nsing", "draw", "drawc"))
obs <- do.call(rbind, parLapplyLB(clu, split(unique(pj[c("arm", "model")]), seq_len(12)), function(j) data.frame(j, t(stat(AR[[j$arm]], AR[[j$arm]]$y, j$model)))))
nul <- do.call(rbind, ck_apply(clu, split(pj, seq_len(nrow(pj))), function(j) { z <- AR[[j$arm]]; blk <- paste0(substr(z$id, 1, 2)); do.call(rbind, lapply(seq_len(per), function(b) { set.seed(SEED + 1e5 * j$chunk + b); y <- z$y
  if (j$null == "free") for (s in 0:1) { i <- which(z$s == s); y[i] <- y[i][sample.int(length(i))] } else if (j$null != "shift") { set.seed(SEED + 1e5 * j$chunk + b + 5e6 + 1e6 * (j$null == "block")); y <- drawc(z, j$null) } else for (k in unique(blk)) { i <- which(blk == k); h <- sample.int(length(i), 1) - 1; y[i] <- y[i][(seq_along(i) - 1 + h) %% length(i) + 1] }
  data.frame(j, b = b, single_class_folds = nsing(z, y), t(stat(z, y, j$model))) })) }, "02_perm", 240))
nul <- nul[ave(seq_len(nrow(nul)), nul$arm, nul$model, nul$null, FUN = seq_along) <= B, ]; wr(nul, "S4_permutation_null.csv")
perm <- do.call(rbind, lapply(split(nul, list(nul$arm, nul$model, nul$null)), function(z) do.call(rbind, lapply(c("AUC", "BA", "within", "wfold"), function(k) { o <- obs[obs$arm == z$arm[1] & obs$model == z$model[1], k]
  data.frame(arm = z$arm[1], model = z$model[1], null = z$null[1], stat = k, B = nrow(z), with_single_class_fold = mean(z$single_class_folds > 0), observed = o, null_mean = mean(z[[k]]), null_95 = quantile(z[[k]], .95), p = (1 + sum(z[[k]] >= o - 1e-12)) / (nrow(z) + 1)) }))))
perm$p_holm <- ave(perm$p, perm$arm, perm$null, FUN = function(v) p.adjust(v, "holm")); rownames(perm) <- NULL; wr(perm, "T8_permutation.csv"); say("permutation done")

# ---- SHAP: background construction, repeated draws, cross-fitting ------------------
final <- list(); for (z in c("A", "C")) for (m in c("RF", "XGB")) { w <- AR[[z]]; tu <- tune_model(m, w$X, w$y, w$cl, w$s, SEED); final[[paste(z, m)]] <- list(cfg = tu$cfg, fit = fit_model(m, w$X, w$y, tu$cfg)) }
allcfg <- do.call(rbind, lapply(c("A", "B", "C"), function(z) do.call(rbind, lapply(MODELS, function(m) { w <- AR[[z]]; tu <- tune_model(m, w$X, w$y, w$cl, w$s, SEED); data.frame(arm = z, model = m, final = paste(names(tu$cfg), unlist(tu$cfg), sep = "=", collapse = ", ")) }))))
sel <- do.call(rbind, lapply(split(folds[folds$tag == "main" & folds$model %in% MODELS, ], ~ arm + model, drop = TRUE), function(z) { G <- grid_of(z$model[1], ncol(AR[[z$arm[1]]]$X)); n <- tabulate(z$cfg, length(G))
  data.frame(arm = z$arm[1], model = z$model[1], grid_and_counts = paste(sapply(seq_along(G), function(i) sprintf("%s (%d)", paste(names(G[[i]]), unlist(G[[i]]), sep = "=", collapse = ", "), n[i])), collapse = "; ")) }))
wr(merge(sel, allcfg), "TA1_tuning.csv")
sj <- expand.grid(arm = c("A", "C"), model = c("RF", "XGB"), bg = c(paste0("pooled", 1:(if (Q) 1 else 10)), "Malaysia", "Ecuador", paste0("crossfit", 1:5)), stringsAsFactors = FALSE)
clusterExport(clu, "final")
shp <- ck_apply(clu, split(sj, seq_len(nrow(sj))), function(j) { z <- AR[[j$arm]]; f <- final[[paste(j$arm, j$model)]]; fit <- f$fit; ex <- seq_along(z$y); set.seed(SEED + sum(utf8ToInt(j$bg)))
  if (startsWith(j$bg, "pooled")) bg <- c(sample(which(z$y == 0), 24), sample(which(z$y == 1), 6)) else if (j$bg == "Malaysia") bg <- which(z$s == 0) else if (j$bg == "Ecuador") bg <- which(z$s == 1) else {
    k <- as.integer(sub("crossfit", "", j$bg)); fo <- unname(part_all[[1]][z$cl]); tr <- which(fo != k); ex <- which(fo == k); fit <- fit_model(j$model, z$X[tr, ], z$y[tr], f$cfg); bg <- c(sample(tr[z$y[tr] == 0], 24), sample(tr[z$y[tr] == 1], 6)) }
  if (length(bg) > 40) bg <- sample(bg, 40)
  ks <- kernelshap(fit, X = z$X[ex, ], bg_X = z$X[bg, ], pred_fun = function(o, n) predict_model(o, n), verbose = FALSE); pr <- predict_model(fit, z$X[ex, ])
  data.frame(j, id = z$id[ex], source = z$s[ex], y = z$y[ex], pred = pr, base = as.numeric(ks$baseline), add_err = pr - as.numeric(ks$baseline) - rowSums(ks$S), feature = rep(colnames(ks$S), each = length(ex)), value = unlist(z$X[ex, ], use.names = FALSE), shap = as.vector(ks$S)) }, "02_shap")
shp <- do.call(rbind, shp); wr(shp, "S6_shap_values.csv"); say("SHAP done; max additivity error", max(abs(shp$add_err)))
saveRDS(list(folds = folds, oof = oof, loso = loso, perm = perm, nul = nul, obs = obs, shp = shp, AR = AR, part_all = part_all, part_ec = part_ec, EN = EN, IS = IS, BB = BB), file.path(RS, "analysis.rds"))
writeLines(capture.output(sessionInfo()), file.path(RS, "sessionInfo.txt")); say("saved")
