# 02b_sensitivity.R - sensitivity of arm C (and Ecuador-only) to disputed coding decisions; same partitions as 02_analysis.R
suppressPackageStartupMessages(library(parallel)); a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, "..")); lib <- file.path(sd_, "lib_models.R"); source(lib)
Z <- readRDS(file.path(ana, "results", "analysis.rds")); C <- Z$AR$C; BB <- Z$BB; EN <- Z$EN; ec <- which(C$s == 1)
v <- list(`Reference (arm C)` = C); q <- C; q$y[q$id == "EC-30"] <- 1L; v$`Slope 30 counted as unstable` <- q
q <- C; alt <- setNames(BB$rqd_rating_alt, sprintf("EC-%02d", BB$slope)); names(alt)[27] <- "EC-27/28"; q$X$rqd_rating[ec] <- alt[q$id[ec]]; v$`Alternative RQD class boundaries` <- q
q <- C; js <- c(`9` = 3, `12` = 3.5, `15` = 4)[as.character(EN$jn)]; q$X$joint_sets[ec] <- unname(js); v$`Jn = 12 coded as 3.5 sets` <- q
drop <- C$id %in% c("TP-25"); q <- C; q$X <- q$X[!drop, ]; for (k in c("y", "s", "cl", "id")) q[[k]] <- q[[k]][!drop]; v$`Panel with zero mapped joints removed` <- q
q <- list(X = EN[, c("height", "angle", "rqd", "jn", "jrja", "jwice", "srf")], y = as.integer(EN$observed == "Unstable"), s = rep(1L, 29), cl = EN$cluster, id = EN$id); v$`Ecuador only, field-observed instability` <- q
stopifnot(!anyNA(unlist(lapply(v, function(z) z$X))))
J <- expand.grid(k = names(v), m = c("LR", "RF", "XGB", "Source only"), r = seq_along(Z$part_all), stringsAsFactors = FALSE); PA <- Z$part_all; PE <- Z$part_ec
cl <- makeCluster(nworkers()); clusterExport(cl, c("lib", "v", "PA", "PE")); invisible(clusterEvalQ(cl, source(lib)))
o <- do.call(rbind, ck_apply(cl, split(J, seq_len(nrow(J))), function(j) { z <- v[[j$k]]; P <- if (startsWith(j$k, "Ecuador")) PE else PA; f <- cv_repeat(z$X, z$y, z$s, z$cl, unname(P[[j$r]][z$cl]), j$m, j$r)$folds; data.frame(variant = j$k, model = j$m, n = length(z$y), unstable = sum(z$y), f) }, "02b")); stopCluster(cl)
s <- do.call(rbind, lapply(split(o, ~ variant + model, drop = TRUE), function(z) data.frame(z[1, c("variant", "model", "n", "unstable")], BA = mean(z$BA, na.rm = TRUE), BA_sd = sd(z$BA, na.rm = TRUE), MCC = mean(z$MCC), AUC = mean(z$AUC, na.rm = TRUE), AUC_sd = sd(z$AUC, na.rm = TRUE), auc_undefined = sum(is.na(z$AUC)))))
s <- s[order(match(s$variant, names(v)), s$model), ]; write.csv(s, file.path(ana, "tables", "S13_sensitivity.csv"), row.names = FALSE); print(s, digits = 3, row.names = FALSE)
