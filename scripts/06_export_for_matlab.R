# 06_export_for_matlab.R - fitted probability surfaces and Taylor statistics for the MATLAB figure set (no new modeling choices)
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)]))); ana <- normalizePath(file.path(sd_, "..")); source(file.path(sd_, "lib_models.R"))
D <- file.path(ana, "data"); Tb <- file.path(ana, "tables"); O <- file.path(ana, "matlab_input"); dir.create(O, FALSE)
A0 <- read.csv(file.path(D, "contaminated_matrix_negative_control.csv")); U <- read.csv(file.path(D, "analysis_units_reconstructed.csv")); cf <- grep("^c_", names(A0), value = TRUE)
XA <- as.data.frame(lapply(A0[, cf], as.numeric)); names(XA) <- sub("^c_", "", cf); XC <- U[, c("rqd_rating", "joint_sets")]
# final full-data settings, Table A1
cfg <- list(A = list(KNN = list(k = 3), LR = list(decay = 1), SVM = list(C = .5), RF = list(mtry = 6), XGB = list(depth = 2, rounds = 150), MLP = list(size = 6, decay = 1)),
            C = list(KNN = list(k = 9), LR = list(decay = .1), SVM = list(C = 1), RF = list(mtry = 1), XGB = list(depth = 2, rounds = 400), MLP = list(size = 3, decay = .1)))
ta <- read.csv(file.path(Tb, "TA1_tuning.csv")); for (i in which(ta$arm %in% names(cfg))) { q <- strsplit(strsplit(ta$final[i], ", ")[[1]], "="); cfg[[ta$arm[i]]][[ta$model[i]]] <- setNames(lapply(q, function(v) as.numeric(v[2])), sapply(q, `[`, 1)) }   # the settings of this run
 print(ta[ta$arm != "B", c("arm", "model", "final")])
gA <- expand.grid(ucs = seq(2, 15, length.out = 53), rqd = seq(3, 20, length.out = 52)); pl <- XA[A0$source == "Ecuador", ][1, ]; NA_ <- pl[rep(1, nrow(gA)), ]; NA_$ucs <- gA$ucs; NA_$rqd <- gA$rqd
gC <- expand.grid(rqd_rating = seq(3, 20, length.out = 52), joint_sets = seq(0, 4, length.out = 49))
S <- rbind(do.call(rbind, lapply(MODELS, function(m) data.frame(arm = "A", model = m, x = gA$ucs, y = gA$rqd, p = predict_model(fit_model(m, XA, A0$y, cfg$A[[m]]), NA_)))),
           do.call(rbind, lapply(MODELS, function(m) data.frame(arm = "C", model = m, x = gC$rqd_rating, y = gC$joint_sets, p = predict_model(fit_model(m, XC, U$y, cfg$C[[m]]), gC)))))
write.csv(S, file.path(O, "surfaces.csv"), row.names = FALSE)
P <- read.csv(file.path(Tb, "S3_out_of_fold_predictions.csv")); P <- P[P$tag == "main" & P$arm %in% c("A", "B", "C") & P$model != "Prevalence", ]
T <- do.call(rbind, lapply(split(P, list(P$arm, P$model, P$r), drop = TRUE), function(z) { s <- function(v) sqrt(mean((v - mean(v))^2)); data.frame(arm = z$arm[1], model = z$model[1], r = z$r[1], cor = if (s(z$p) > 0) cor(z$p, z$y) else 0, sd_ratio = s(z$p) / s(z$y), crmse = sqrt(mean(((z$p - mean(z$p)) - (z$y - mean(z$y)))^2)) / s(z$y)) }))
stopifnot(max(abs(T$crmse^2 - (1 + T$sd_ratio^2 - 2 * T$sd_ratio * T$cor))) < 1e-10); write.csv(T, file.path(O, "taylor.csv"), row.names = FALSE); print(aggregate(cbind(cor, sd_ratio, crmse) ~ model + arm, T, mean), digits = 3); print(range(T$cor)); print(aggregate(p ~ model + arm, S, range), digits = 2)
