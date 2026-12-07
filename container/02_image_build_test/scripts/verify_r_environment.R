args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: verify_r_environment.R <target-library> <renv.lock>")

target_lib <- args[[1L]]
lockfile <- args[[2L]]
if (!requireNamespace("renv", quietly = TRUE)) {
  stop("renv is not available; set R_LIBS_USER to the bootstrap library")
}

lock <- renv::lockfile_read(lockfile)
locked <- vapply(lock$Packages, function(package) package$Version, character(1))
libraries <- unique(c(target_lib, .Library.site, .Library))
installed <- utils::installed.packages(lib.loc = libraries)
missing <- setdiff(names(locked), rownames(installed))
common <- intersect(names(locked), rownames(installed))
mismatch <- common[locked[common] != installed[common, "Version"]]

cat("R version:", R.version.string, "\n")
cat("Libraries checked:", paste(libraries, collapse = ";"), "\n")
cat("Lockfile package count:", length(locked), "\n")
cat("Matched package versions:", length(common) - length(mismatch), "\n")
cat("Missing packages:", length(missing), "\n")
cat("Version mismatches:", length(mismatch), "\n")
if (length(missing)) cat("Missing:", paste(missing, collapse = ", "), "\n")
if (length(mismatch)) {
  for (package in mismatch) {
    cat("Mismatch:", package, "locked=", locked[[package]],
        "installed=", installed[package, "Version"], "\n")
  }
}
if (length(missing) || length(mismatch)) {
  stop("The installed R libraries do not match all package versions in renv.lock")
}

# Check implementations, not just LAPACK's version: OpenBLAS can report the
# same LAPACK version as the reference libraries while producing different fits.
multiarch <- system2("dpkg-architecture", "-qDEB_HOST_MULTIARCH", stdout=TRUE)
if (length(multiarch) != 1L || !is.null(attr(multiarch, "status"))) {
  stop("Could not determine the image's Debian multiarch library directory")
}
library_root <- file.path("/usr/lib", multiarch)
expected <- c(
  BLAS=normalizePath(file.path(library_root, "blas/libblas.so.3"), mustWork=TRUE),
  LAPACK=normalizePath(file.path(library_root, "lapack/liblapack.so.3"), mustWork=TRUE)
)
actual <- c(
  BLAS=normalizePath(extSoftVersion()[["BLAS"]], mustWork=TRUE),
  LAPACK=normalizePath(La_library(), mustWork=TRUE)
)
cat("\nNumerical libraries (resolved paths):\n")
for (name in names(actual)) cat(name, ": ", actual[[name]], "\n", sep="")
cat("LAPACK version:", La_version(), "\n")
if (!identical(actual, expected)) {
  stop("R must use the configured reference BLAS and LAPACK implementations")
}
cat(system2("dpkg-query", c("-W", "libblas3", "liblapack3"), stdout=TRUE), sep="\n")
cat("\nNumerical library SHA256 checksums:\n")
cat(system2("sha256sum", shQuote(unname(actual)), stdout=TRUE), sep="\n")

if (!requireNamespace("BRISC", quietly=TRUE)) stop("BRISC could not be loaded")
brisc_library <- getLoadedDLLs()[["BRISC"]][["path"]]
linkage <- system2("ldd", shQuote(brisc_library), stdout=TRUE, stderr=TRUE)
cat("\nBRISC library:", brisc_library, "\nBRISC linkage:\n")
cat(linkage, sep="\n")
if (!is.null(attr(linkage, "status")) || any(grepl("not found", linkage, fixed=TRUE))) {
  stop("Could not resolve all BRISC shared-library dependencies")
}
for (name in names(expected)) {
  soname <- if (name == "BLAS") "libblas.so.3" else "liblapack.so.3"
  pattern <- paste0("^[[:space:]]*", gsub(".", "[.]", soname, fixed=TRUE), "[[:space:]]+=>[[:space:]]+")
  line <- grep(pattern, linkage, value=TRUE)
  if (length(line) != 1L) stop("Missing or ambiguous BRISC linkage for ", soname)
  target <- strsplit(trimws(line), "[[:space:]]+")[[1L]][[3L]]
  if (normalizePath(target, mustWork=TRUE) != expected[[name]]) {
    stop("BRISC must resolve ", soname, " to the configured reference implementation")
  }
}
if (any(grepl("openblas|libmkl|libblis|libatlas", linkage, ignore.case=TRUE))) {
  stop("BRISC unexpectedly loads an optimized numerical backend")
}
cat("\nReference BLAS/LAPACK verification passed for R and BRISC.\n")

# Package versions alone do not capture UMAP's compiled numerical behavior.
manifest_dir <- Sys.getenv("MBV_UMAP_MANIFEST_DIR",unset="/opt/mbv/numerics")
mode_path <- file.path(manifest_dir,"umap-mode")
expected_umap_mode <- Sys.getenv("MBV_REPRODUCIBLE_UMAP",unset="0")
if (!expected_umap_mode %in% c("0","1")) stop("Invalid MBV_REPRODUCIBLE_UMAP")
if (expected_umap_mode == "1") {
  required <- file.path(manifest_dir,c("umap-mode","umap.Makevars","umap-sources.sha256",
                                       "umap-compiler.txt","umap-binaries.sha256"))
  if (!all(file.exists(required))) stop("Missing validated UMAP build provenance")
  if (!identical(readLines(mode_path,warn=FALSE),"reference-avx")) stop("Incorrect UMAP build mode")
  flags <- readLines(file.path(manifest_dir,"umap.Makevars"),warn=FALSE)
  if (length(grep("^CXX(11|14|17|20)?FLAGS = .* -mavx ",flags)) != 5L) {
    stop("UMAP Makevars does not record the validated AVX flags")
  }
  old_directory <- getwd()
  setwd(target_lib)
  checksum_path <- file.path(manifest_dir,"umap-binaries.sha256")
  binary_check <- system2("sha256sum",c("--check",shQuote(checksum_path)),
                          stdout=TRUE,stderr=TRUE)
  setwd(old_directory)
  cat(binary_check,sep="\n")
  if (!is.null(attr(binary_check,"status"))) stop("UMAP binary provenance verification failed")
  for (package in c("RcppAnnoy","uwot","RSpectra")) {
    if (!requireNamespace(package,quietly=TRUE)) stop("Could not load UMAP dependency: ",package)
    cat("\nUMAP DLL:",getLoadedDLLs()[[package]][["path"]],"\n")
  }
  cat("\nValidated AVX UMAP build provenance verified.\n")
} else {
  cat("\nPortable UMAP build: exact historical UMAP coordinates are not guaranteed.\n")
}
