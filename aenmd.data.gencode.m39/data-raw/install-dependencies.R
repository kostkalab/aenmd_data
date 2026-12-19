stopifnot(getRversion() == "4.6.2")
BiocManager::install(version = "3.24", ask = FALSE, update = FALSE)
packages <- c(
  "txdbmaker", "GenomicFeatures", "rtracklayer", "Rsamtools", "R.utils",
  "Biostrings", "GenomeInfoDb", "GenomicRanges", "IRanges", "S4Vectors",
  "triebeard"
)
BiocManager::install(
  packages,
  version = "3.24", ask = FALSE, update = FALSE, Ncpus = 2L
)
stopifnot(
  BiocManager::version() == "3.24",
  all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))
)
print(sessionInfo())
