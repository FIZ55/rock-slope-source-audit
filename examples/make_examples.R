# make_examples.R - writes the example tables for quick_audit.R:  Rscript examples/make_examples.R
r <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))); f <- function(...) file.path(r, ...)
i <- read.csv(f("data", "contaminated_matrix_negative_control.csv")); u <- read.csv(f("data", "analysis_units_reconstructed.csv")); p <- grep("^c_", names(i), value = TRUE)
i$cluster <- u$cluster[match(i$id, u$id)]; k <- which(is.na(i$cluster) & i$source == "Malaysia"); n <- as.integer(sub(".*-", "", i$id[k])); i$cluster[k] <- sprintf("%s-block%02d", sub("-.*", "", i$id[k]), ceiling(n / 5))
i$cluster[i$id %in% c("EC-27", "EC-28")] <- u$cluster[u$id == "EC-27/28"]; stopifnot(!anyNA(i$cluster))
write.csv(i[, c("id", "source", "cluster", "y", p)], f("examples", "example_inherited.csv"), row.names = FALSE)                       # arm A: known to be wrong
write.csv(u[, c("id", "source", "cluster", "y", "rqd_rating", "joint_sets")], f("examples", "example_corrected.csv"), row.names = FALSE) # arm C
set.seed(2026); s <- rep(c("P", "Q"), each = 150); x <- matrix(rnorm(300 * 4), 300, dimnames = list(NULL, paste0("x", 1:4)))
write.csv(data.frame(id = sprintf("case%03d", 1:300), source = s, y = rbinom(300, 1, plogis(-0.5 + 2 * x[, 1])), round(x, 3)), f("examples", "example_simulated_clean.csv"), row.names = FALSE) # simulated: real signal, equal rates, no offset