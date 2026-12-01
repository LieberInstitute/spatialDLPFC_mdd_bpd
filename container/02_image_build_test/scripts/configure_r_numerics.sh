#!/usr/bin/env bash
set -euo pipefail

# Rocker defaults to OpenBLAS. Select Ubuntu's reference implementations for
# both runtime loading and linking packages restored from renv.lock.
multiarch=$(dpkg-architecture -qDEB_HOST_MULTIARCH)
library_root="/usr/lib/$multiarch"
for library in blas lapack; do
  for suffix in so.3 so; do
    reference="$library_root/$library/lib$library.$suffix"
    if [[ ! -f "$reference" ]]; then
      echo "Missing reference numerical library: $reference" >&2
      exit 1
    fi
    update-alternatives --set "lib$library.$suffix-$multiarch" "$reference"
  done
  printf 'Reference %s: %s\n' "$library" \
    "$(readlink -f "$library_root/lib$library.so.3")"
done
