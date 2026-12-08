# Installs the R packages this reanalysis needs into ./Rlib
options(timeout = 3000)
lib <- file.path(getwd(), "Rlib"); dir.create(lib, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib, repos = "https://cloud.r-project.org")
BiocManager::install(c("limma", "edgeR", "sva", "readxl", "org.Hs.eg.db"), lib = lib, update = FALSE, ask = FALSE)
