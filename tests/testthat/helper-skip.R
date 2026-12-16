# forked processes can segfault on CRAN's macOS machines if R is linked to
# Apple's Accelerate/vecLib BLAS, which is not fork-safe
skip_on_cran_mac <- function() {
  if (Sys.info()[["sysname"]] == "Darwin") skip_on_cran()
}
