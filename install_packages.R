# install_packages.R - installs the package versions of the reported run (see package_versions.csv). Needs an internet connection and, on Linux, compilers.
v <- read.csv(file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))), "package_versions.csv"))
v <- v[v$role == "direct", ]; if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = "https://cloud.r-project.org")
for (i in seq_len(nrow(v))) if (!requireNamespace(v$package[i], quietly = TRUE) || as.character(packageVersion(v$package[i])) != numeric_version(v$version[i]))
  remotes::install_version(v$package[i], version = v$version[i], repos = "https://cloud.r-project.org", upgrade = "never")