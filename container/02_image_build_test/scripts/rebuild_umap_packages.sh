#!/usr/bin/env bash
set -euo pipefail

# Validated on the complete 169,536-cell PCA input: source builds with GCC 13.3
# and these native numerical flags reproduce the original UMAP coordinates.
# Scope flags to these three packages; do not alter BRISC or other renv packages.
package_library=${MBV_R_LIBRARY:-/opt/mbv/renv-library}
manifest_dir=${MBV_UMAP_MANIFEST_DIR:-/opt/mbv/numerics}
mode=${MBV_REPRODUCIBLE_UMAP:-1}
mkdir -p "$manifest_dir"
case "$mode" in
  0)
    printf 'portable\n' > "$manifest_dir/umap-mode"
    echo 'Portable UMAP mode: retain locked packages with baseline compiler flags.'
    exit 0
    ;;
  1) ;;
  *) echo 'MBV_REPRODUCIBLE_UMAP must be 0 or 1' >&2; exit 1 ;;
esac
build_jobs=${MBV_UMAP_BUILD_JOBS:-2}
[[ $build_jobs =~ ^[1-9][0-9]*$ ]] || { echo 'MBV_UMAP_BUILD_JOBS must be positive' >&2; exit 1; }
[[ $(uname -m) == x86_64 ]] || { echo 'Validated UMAP build requires x86_64' >&2; exit 1; }
compiler_version=$(g++ -dumpfullversion)
[[ $compiler_version == 13.3.0 ]] || {
    echo "Untested UMAP compiler: $compiler_version (expected GCC 13.3.0)" >&2
    exit 1
}
# AVX is deliberately enabled to match the historical package builds.
# Fail clearly before installation tests execute AVX instructions.
if ! grep -Eq '^flags[[:space:]]*:.*[[:space:]]avx([[:space:]]|$)' /proc/cpuinfo; then
    echo 'Validated UMAP build requires an x86_64 runtime exposing AVX' >&2
    exit 1
fi
mkdir -p "$package_library" "$manifest_dir"
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
flags='-m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -fvisibility-inlines-hidden -fmessage-length=0 -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe'
for standard in CXX CXX11 CXX14 CXX17 CXX20; do
    printf '%s = g++\n%sFLAGS = %s\n' "$standard" "$standard" "$flags" >> "$build_dir/Makevars"
done
export R_MAKEVARS_USER="$build_dir/Makevars"
export R_LIBS_USER="$package_library"
export MAKEFLAGS="-j$build_jobs"

names=(RcppAnnoy uwot RSpectra)
versions=(0.0.22 0.2.3 0.16-2)
urls=(
  'https://cran.r-project.org/src/contrib/Archive/RcppAnnoy/RcppAnnoy_0.0.22.tar.gz'
  'https://cran.r-project.org/src/contrib/Archive/uwot/uwot_0.2.3.tar.gz'
  'https://cran.r-project.org/src/contrib/RSpectra_0.16-2.tar.gz'
)
checksums=(
  9f2121d787c4d3e7beccdd65f5d1de81f31c99d57d5d61ca3cc5af7169dd8f65
  eeb9e49e1765db61d462577b0c8426de4c52761180e8104ae70d3631b3672ecc
  a2f149d79519fee79dabe1b174dfb847a916045315d5927a93cc6b005522aa7e
)
: > "$build_dir/sources.sha256"
for i in "${!names[@]}"; do
    archive="${names[$i]}_${versions[$i]}.tar.gz"
    # An exact archived URL is the fallback if a current CRAN source moves.
    archive_url="https://cran.r-project.org/src/contrib/Archive/${names[$i]}/$archive"
    if ! curl --fail --location --silent --show-error --retry 2 --max-time 300 \
        "${urls[$i]}" --output "$build_dir/$archive"; then
        curl --fail --location --silent --show-error --retry 2 --max-time 300 \
            "$archive_url" --output "$build_dir/$archive"
    fi
    printf '%s  %s\n' "${checksums[$i]}" "$build_dir/$archive" | sha256sum --check --status
    printf '%s  %s\n' "${checksums[$i]}" "$archive" >> "$build_dir/sources.sha256"
    R CMD INSTALL --no-multiarch --library="$package_library" "$build_dir/$archive"
done
cp "$build_dir/Makevars" "$manifest_dir/umap.Makevars"
cp "$build_dir/sources.sha256" "$manifest_dir/umap-sources.sha256"
g++ --version > "$manifest_dir/umap-compiler.txt"
MBV_UMAP_MANIFEST_DIR="$manifest_dir" Rscript --vanilla - <<'RS'
lib <- Sys.getenv('R_LIBS_USER')
names <- c('RcppAnnoy','uwot','RSpectra')
versions <- c('0.0.22','0.2.3','0.16.2')
for (i in seq_along(names)) {
    stopifnot(packageVersion(names[[i]],lib.loc=lib) == package_version(versions[[i]]))
}
paths <- vapply(names,function(p) file.path(find.package(p,lib.loc=lib),'libs',paste0(p,'.so')),character(1))
checksums <- system2('sha256sum',shQuote(unname(paths)),stdout=TRUE)
checksums <- sub(paste0(normalizePath(lib),'/'),'',checksums,fixed=TRUE)
writeLines(checksums,file.path(Sys.getenv('MBV_UMAP_MANIFEST_DIR'),'umap-binaries.sha256'))
cat('UMAP packages rebuilt from pinned sources with validated numerical flags.\n')
RS

printf 'reference-avx\n' > "$manifest_dir/umap-mode"
