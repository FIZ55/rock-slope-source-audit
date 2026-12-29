# =============================================================================
# 01_rebuild_data.R  -  source-data reconstruction (revision R1)
# Re-transcribes the published tables of the two labeled sources, reconciles them
# row by row with the previously compiled matrix, and writes the ledger, the
# reconstructed dataset, and the contaminated matrix kept as a negative control.
#   Ismail et al. (2025), Tables 2-5, doi 10.31035/cg2023102
#   Borja Bernal et al. (2023), Tables 1-2, doi 10.3390/app13137399
# =============================================================================
a <- commandArgs(FALSE); sd_ <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)])))
ana <- normalizePath(file.path(sd_, "..")); D <- file.path(ana, "data"); Tb <- file.path(ana, "tables")
dir.create(D, FALSE, TRUE); dir.create(Tb, FALSE, TRUE)
v <- function(s) as.numeric(strsplit(trimws(s), "\\s+")[[1]])
wr <- function(x, f) write.csv(x, f, row.names = FALSE, fileEncoding = "UTF-8", na = "")

# ---- Ismail Table 2 (Bukit Merah, 30 panels) and Table 3 (FoS) --------------
BM <- data.frame(panel = 1:30,
 ucs = v("4 4 4 4 2 2 2 4 4 4 4 4 4 4 4   4 4 4 4 4 2 7 4 4 4 4 4 4 4 4"),
 rqd = v("17 17 17 20 20 20 17 13 20 3 8 13 3 17 20   20 8 8 13 8 3 20 20 8 20 20 20 20 20 20"),
 spacing = v("15 15 15 15 10 5 10 10 10 8 8 10 8 10 15   10 8 8 5 10 10 10 10 10 10 15 15 10 15 15"),
 persistence = v("2 4 4 2 2 4 4 4 2 2 4 4 2 2 2   4 4 4 4 4 4 4 4 4 4 4 4 4 4 4"),
 aperture = v("4 5 5 4 4 5 5 5 4 4 5 5 4 4 4   5 1 1 0 4 1 1 1 1 1 1 1 4 1 1"),
 jrc = v("3 5 5 3 3 5 5 5 3 3 5 5 3 3 3   5 3 3 3 3 3 3 3 3 3 3 3 3 3 3"),
 weathering = v("3 5 5 5 2 3 3 5 3 3 5 5 1 3 3   5 3 1 3 5 5 5 3 5 3 3 3 3 1 3"),
 joints = v("9 9 45 12 6 6 7 7 6 8 9 33 25 17 13   11 7 8 9 6 23 4 8 7 28 8 10 12 10 6"),
 sets = v("3 2 3 3 1 3 2 3 3 3 3 3 3 3 1   3 3 3 3 4 3 3 1 3 2 3 3 4 2 3"),
 wedge = v("1 2 14 0 9 6 3 6 20 4 0 0 13 11 1   2 12 6 0 0 3 5 10 4 4 10 3 0 1 1"),
 topple = v("0 0 1 0 0 9 0 3 0 1 1 2 20 2 4   1 0 0 3 15 0 0 0 0 6 0 0 2 0 1"),
 planar = v("0 0 0 1 0 0 0 0 0 0 0 0 3 3 0   0 0 0 0 0 1 0 0 0 3 0 0 0 0 0"),
 fos_text = c("7.39","4.62","1.89","1.27","1.08","6.86","1.59","5.91","2.24","6.99","","","1.39","0.84","6.78",
              "5.09","1.49","1.17","","","1.44","1.28","5.51","1.38","1.12","4.97","3.91","","1.73","1.98"))
# ---- Ismail Table 4 (Twin Peak, 48 tabulated panels) and Table 5 (FoS) ------
TP <- data.frame(panel = 1:48,
 ucs = v("4 4 4 4 4 4 4 2 2 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4   4 4 4 2 2 4 4 4 4 4 4 4 2 2 4 4 4 4 2 2 2 4 4 2"),
 rqd = v("13 20 20 17 20 17 20 17 13 13 8 20 20 20 17 20 20 20 20 15 17 20 20 13   20 20 20 17 13 20 8 20 20 20 17 20 13 17 13 20 20 20 13 17 13 20 17 20"),
 spacing = v("10 15 15 10 15 10 15 10 10 10 8 10 15 10 15 10 10 15 15 15 10 10 15 10   15 10 10 10 10 10 8 10 10 15 8 10 10 8 10 10 15 15 10 10 10 15 10 10"),
 persistence = v("10 14.5 10 2 10 15 10 10 2 5 2 2 20 15 15 5 9.5 5 2 15 10 15 10 2   10 15 10 12 2 4.5 3 10 2 9.5 15 10 9 3 4 1 11.5 16.5 9 8.5 2 10 13.5 10"),
 aperture = v("0 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 0   0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"),
 jrc = v("7 8 9 8 9 7 9 10 7 8 6 7 7 5 6 6 5 5 6 6 8 6 5 7   7 7 6 5 6 5 5 7 9 4 7 5 5 4 4 3 5 8 3 4 6 6 5 5"),
 weathering = v("5 5 5 5 5 5 3 3 3 3 5 5 5 5 5 5 5 5 5 5 5 3 3 2   1 3 3 3 3 3 3 2 2 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3"),
 joints = v("10 11 10 10 9 12 11 9 8 8 14 13 13 13 16 16 16 16 16 18 14 10 12 41   0 28 29 62 22 41 37 39 34 21 34 37 38 27 19 44 27 26 38 25 27 33 20 37"),
 sets = v("4 3 3 2 2 3 3 2 2 1 2 1 1 2 3 3 3 3 2 3 3 2 3 2   0 3 3 4 2 4 3 4 3 2 3 2 4 4 2 4 4 3 4 3 3 2 3 3"),
 wedge = v("18 12 2 2 4 6 0 4 14 12 6 3 0 5 21 33 32 43 4 17 2 15 2 374   0 30 180 1233 139 0 379 387 265 0 199 284 230 117 89 593 132 5 390 110 215 137 137 182"),
 topple = NA_real_,                                   # no toppling row in Table 4
 planar = v("2 1 1 0 1 0 0 1 3 2 0 0 0 0 3 5 3 3 0 1 1 2 1 13   0 0 0 27 8 5 12 14 10 0 5 0 5 6 0 23 6 0 12 10 10 0 0 0"),
 fos_text = c("1.26","1.71","1.25","1.67","1.67","1.51","","1.47","1.21","3.06","2.93","3.34","","1.58","1.46","1.45","0.68","1.38","1.55","1.54","1.52","1.02","1.55","3.12",
              "1.54","4.78","1.61","1.58","1.26","1.53","1.68","2.84","5.33","None","1.54","1.25","1.15","1.52","2.71","1.86","1.74","1.55","1.42","1.28","1.51","5.47","1.24","1.83"))
BM$site <- "Bukit Merah"; TP$site <- "Twin Peak"
IS <- rbind(BM, TP); IS$id <- sprintf("%s-%02d", ifelse(IS$site == "Bukit Merah", "BM", "TP"), IS$panel)

# ---- Borja Bernal Table 1 (Q-slope inputs) and Table 2 (FoS) ----------------
BB <- data.frame(slope = 1:30,
 location = c(rep("CC NN Guayaquil",3),"Las Aguas","Bellavista","Santa Rosa","Santa Rosa","Coaque-S. Teresa",rep("Cahuaji-Cotalo",4),"Cascada","Papallacta","El Cajas",
              rep("La Mesa",3),"Pache-Pinas","Pacha-Ayapamba","Pacha-Ayapamba","Ambato-Guaranda","Ambato-Guaranda",rep("San Juan",3),rep("Cashisagua",3),"Gallo Rumi"),
 height = v("10 4 4 15 18 2 3 12 60 55 60 70 60 18 13 50 60 25 17 15 25 10 18 15 10 12 17 20 30 12"),
 angle  = v("85 30 30 75 50 10 20 70 80 75 65 75 75 90 77 82 80 74 70 78 85 75 77 70 75 75 77 72 80 72"),
 rqd    = v("70 75 65 90 60 98 99 80 90 90 95 95 95 90 100 75 30 55 100 85 80 95 65 60 80 90 80 85 95 50"),
 jn     = v("9 12 12 12 15 12 12 15 15 12 12 12 12 15 9 15 12 15 12 15 15 9 15 12 12 12 12 12 12 15"),
 jrja   = v("0.759 0.750 0.375 0.563 0.375 0.375 0.375 0.044 0.075 0.083 0.063 0.038 0.563 0.380 0.380 0.150 0.056 0.100 0.380 6.075 6.075 0.750 0.083 0.169 0.125 0.225 0.025 0.019 0.375 0.050"),
 jwice  = v("0.05 0.3 0.3 0.075 0.7 0.5 0.5 0.7 0.5 0.5 0.5 0.5 0.7 0.6 0.6 0.05 0.05 0.05 0.3 0.3 0.3 0.9 0.7 0.3 0.2 0.3 0.3 0.3 0.3 0.2"),
 srf    = v("10 10 10 10 8 15 10 8 10 10 10 10 5 5 5 10 10 15 5 10 10 10 10 10 10 10 10 10 10 10"),
 qslope = v("0.030 0.141 0.061 0.032 0.131 0.102 0.155 0.020 0.023 0.031 0.025 0.015 0.623 0.270 0.500 0.004 0.001 0.001 0.190 1.033 0.972 0.713 0.025 0.025 0.017 0.051 0.005 0.004 0.089 0.003"),
 observed = c("Unstable","Stable","Stable","Unstable","Q-stable","Stable","Stable",rep("Unstable",5),"Q-stable","Unstable","Q-stable",rep("Unstable",3),rep("Q-stable",4),rep("Unstable",8)),
 mode = c("Wedge","Planar","Toppling","Toppling","Planar","Toppling","Toppling","Wedge","Wedge","Planar","Wedge","Wedge","Planar","Toppling","Planar","Toppling","Wedge","Toppling",
          "Wedge","Wedge","Wedge","Planar","Planar","Wedge","Toppling","Wedge","Wedge","Wedge","Planar","Wedge"),
 fos_text = c("0.27",">1",">2",">3","0.6",">1",">2","0.73","0.25",">1","0.61","0.51","0.5","0.23",">1","0.33","0.77","0.58",">1","0.4","0.31",">1","0.14","0.62","0.59","0.83","0.33 (27-28)","0.33 (27-28)","0.13","1.16"))
BB$fail <- as.integer(!grepl("^>", BB$fos_text) & suppressWarnings(as.numeric(sub(" .*", "", BB$fos_text))) < 1)
BB$fail[is.na(BB$fail)] <- 0L
BB$censored <- grepl("^>", BB$fos_text)
# internal check: recompute Q-slope from RQD/Jn x (Jr/Ja)o x Jwice/SRF
BB$q_check <- with(BB, rqd / jn * jrja * jwice / srf)
cat("Q-slope identity |computed - reported| max abs:", max(abs(BB$q_check - BB$qslope)), "\n")
bad <- which(abs(BB$q_check - BB$qslope) > pmax(0.0011, 0.05 * BB$qslope)); print(BB[bad, c("slope","rqd","jn","jrja","jwice","srf","qslope","q_check")])

# ---- compare with the compiled matrix ----------------------------------------
old <- read.csv(file.path(ana, "inputs", "rock_slope_dataset_v2_labeled.csv"))
oi <- old[old$source == "Malaysia", ]; oe <- old[old$source == "Ecuador", ]
num <- c(ucs="ucs_value", rqd="rqd_value", spacing="discontinuity_spacing_value", persistence="persistence_value", aperture="aperture_value", jrc="jrc_or_roughness_value",
         weathering="weathering_grade", joints="number_of_joints_identified", sets="number_of_joint_sets", wedge="critical_wedge_metric", topple="critical_topple_metric", planar="critical_planar_metric")
key_new <- apply(cbind(IS[, names(num)[-11]]), 1, function(r) paste(as.numeric(r), collapse = "|"))
key_old <- apply(cbind(oi[, num[-11]]), 1, function(r) paste(as.numeric(r), collapse = "|"))
site_old <- ifelse(grepl("Bukit", oi$source_case_id), "Bukit Merah", "Twin Peak")
m <- sapply(seq_along(key_old), function(i) { h <- which(key_new == key_old[i] & IS$site == site_old[i]); if (length(h)) h[1] else NA })
cat("compiled Malaysian rows whose 11 predictors match a source panel exactly:", sum(!is.na(m)), "of", nrow(oi), "\n")
if (anyNA(m)) print(oi[is.na(m), ])
rec <- data.frame(compiled_id = oi$source_case_id, source_panel = IS$id[m], compiled_fos = oi$fos, source_fos_text = IS$fos_text[m])
rec$fos_agrees <- suppressWarnings(as.numeric(rec$source_fos_text)) == rec$compiled_fos; rec$fos_agrees[is.na(rec$fos_agrees)] <- FALSE
cat("Malaysian rows with FoS not belonging to the panel whose predictors they carry:", sum(!rec$fos_agrees), "\n"); print(rec[!rec$fos_agrees, ])
cat("Ecuador: compiled UCS == Jn:", sum(oe$ucs_value == BB$jn), "/30 | compiled RQD == SRFslope:", sum(oe$rqd_value == BB$srf), "/30 | compiled RQD == RQD%:", sum(oe$rqd_value == BB$rqd), "\n")
cat("Ecuador label disagreements at slopes:", which(oe$target_binary != BB$fail), " | failures compiled", sum(oe$target_binary), "source", sum(BB$fail), "\n")
cat("Ecuador compiled FoS = 1.51 at slopes:", which(oe$fos == 1.51), "\n")
print(table(FoS_unstable = BB$fail, observed = BB$observed))

# ---- harmonized predictors ----------------------------------------------------
rate <- function(p, upper = TRUE) { b <- c(25, 50, 75, 90); s <- c(3, 8, 13, 17, 20); s[findInterval(p, b, left.open = !upper) + 1] }
IS$rqd_rating <- IS$rqd; IS$joint_sets <- IS$sets
BB$rqd_rating <- rate(BB$rqd); BB$rqd_rating_alt <- rate(BB$rqd, FALSE)
BB$joint_sets <- c(`9` = 3, `12` = 3, `15` = 4)[as.character(BB$jn)]
# spatial clusters used for grouping
IS$cluster <- sprintf("%s-block%02d", substr(IS$id, 1, 2), ceiling(IS$panel / 5)); BB$cluster <- paste0("EC-", BB$location)
IS$label <- ifelse(IS$fos_text %in% c("", "None"), NA, as.integer(suppressWarnings(as.numeric(IS$fos_text)) < 1))

# ---- analysis table: 99 assessment units (slopes 27-28 share one FoS) ---------
L <- IS[!is.na(IS$label), ]
comp_i <- oi[match(L$id, rec$source_panel), ]                 # compiled row that carries these predictors (contaminated arm)
E <- BB; E$id <- sprintf("EC-%02d", E$slope)
mrg <- E[27, ]; for (k in c("height","angle","rqd","jrja","qslope")) mrg[[k]] <- mean(E[[k]][27:28]); mrg$id <- "EC-27/28"
E <- rbind(E[1:26, ], mrg, E[29:30, ]); eo <- oe[c(1:27, 29:30), ]
fo <- unname(num); short <- names(num)
contam <- rbind(setNames(comp_i[, fo], paste0("c_", short)), setNames(eo[, fo], paste0("c_", short)))
# panels whose predictors never entered the compiled matrix (none labeled should be missing except shifted ones)
miss <- which(is.na(contam$c_ucs)); cat("labeled source panels without a compiled row:", L$id[miss[miss <= nrow(L)]], "\n")
dat <- data.frame(id = c(L$id, E$id), source = rep(c("Malaysia","Ecuador"), c(nrow(L), nrow(E))), site = c(L$site, E$location), cluster = c(L$cluster, E$cluster),
  fos_text = c(L$fos_text, E$fos_text), y = c(L$label, E$fail), rqd_rating = c(L$rqd_rating, E$rqd_rating), joint_sets = c(L$joint_sets, E$joint_sets),
  y_compiled = c(comp_i$target_binary, eo$target_binary), contam)
# The compiled matrix used panel 12 but not panel 18; both arms must hold the same units, so arm A keeps the compiled rows themselves
arm_old <- data.frame(id = c(rec$source_panel, sprintf("EC-%02d", 1:30)), compiled_id = old$source_case_id, source = old$source, old[, fo], fos = old$fos, y = old$target_binary)
names(arm_old)[4:15] <- paste0("c_", short)
wr(arm_old, file.path(D, "contaminated_matrix_negative_control.csv")); wr(dat, file.path(D, "analysis_units_reconstructed.csv"))
en <- E[, c("id","location","cluster","height","angle","rqd","jn","jrja","jwice","srf","qslope","observed","mode","fos_text","censored","fail")]
wr(en, file.path(D, "ecuador_source_native.csv")); wr(IS, file.path(D, "ismail_transcribed_78_panels.csv")); wr(BB, file.path(D, "borja_transcribed_30_slopes.csv")); wr(rec, file.path(Tb, "R0_malaysia_reconciliation.csv"))
wr(data.frame(slope = BB$slope, compiled_UCS = oe$ucs_value, source_Jn = BB$jn, compiled_RQD = oe$rqd_value, source_SRF = BB$srf, source_RQD_percent = BB$rqd, source_FoS = BB$fos_text,
   compiled_FoS = oe$fos, source_label = BB$fail, compiled_label = oe$target_binary, observed = BB$observed), file.path(Tb, "R0_ecuador_reconciliation.csv"))
cat("\nunits:", nrow(dat), " failures:", sum(dat$y), "\n"); print(with(dat, table(source, y))); print(with(dat, tapply(cluster, source, function(z) length(unique(z)))))
print(table(dat$source, dat$rqd_rating)); print(table(dat$source, dat$joint_sets))
cat("RQD ratings changed by the alternative class boundary:", sum(BB$rqd_rating != BB$rqd_rating_alt), "\n")
cat("missing in dat:", sapply(dat, function(z) sum(is.na(z))), "\n")
