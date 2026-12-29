# One-command entry point:  Rscript run_all.R
# Runs every step in order, then writes file checksums. Package versions: package_versions.csv; installation: install_packages.R.
a <- commandArgs(FALSE); root <- dirname(normalizePath(sub("--file=", "", a[grep("--file=", a)])))
rs <- file.path(R.home("bin"), "Rscript"); steps <- c("01_rebuild_data.R", "01b_ledgers.R", "02_analysis.R", "02b_sensitivity.R", "02c_inner_folds.R", "03_simulation.R", "04_summaries.R", "05_figures.R", "06_export_for_matlab.R", "07_external.R", "08_R2_from_saved.R", "09_R2_models.R", "11_R3_checks.R", "12_sim_permutation.R")
for (s in steps) { cat("==", s, "\n"); if (system2(rs, shQuote(file.path(root, "scripts", s))) != 0) stop("step failed: ", s) }
f <- list.files(root, recursive = TRUE); f <- f[f != "CHECKSUMS_md5.csv"]; write.csv(data.frame(file = f, md5 = unname(tools::md5sum(file.path(root, f)))), file.path(root, "CHECKSUMS_md5.csv"), row.names = FALSE)
cat("done\n")