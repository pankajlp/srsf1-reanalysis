# limma and edgeR into ./Rlib. Nothing else is needed: ridge regression and
# forward selection are implemented directly in the scripts.
dir.create("Rlib", showWarnings = FALSE)
.libPaths(c("Rlib", .libPaths()))
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", lib = "Rlib", repos = "https://cloud.r-project.org")
BiocManager::install(c("limma", "edgeR"), lib = "Rlib", ask = FALSE, update = FALSE)
