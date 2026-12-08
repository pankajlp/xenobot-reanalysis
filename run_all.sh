#!/usr/bin/env bash
# Rerun the whole reanalysis from the files in data/. Writes every table and log to out/.
# Needs R >= 4.4 with limma, edgeR, sva, readxl, org.Hs.eg.db (see install_packages.R).
set -euo pipefail
cd "$(dirname "$0")"
export R_LIBS_USER="${R_LIBS_USER:-$PWD/Rlib}"
(cd data && shasum -a 256 -c SHA256SUMS --quiet) && echo "input checksums OK"
mkdir -p out
clean() { grep -v -E 'recommended|^New names|\.\.\.1|^Number of significant' || true; }
{ echo "run started: $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "host: $(uname -sm)"; } > out/RUN_INFO.txt
for s in reproduce variability organoid sound thanato_ages; do
  echo "== $s.R"; Rscript "$s.R" 2>&1 | clean > "out/$s.log"; echo "   -> out/$s.log"
done
Rscript -e 'suppressMessages({library(limma);library(edgeR);library(sva);library(readxl);library(org.Hs.eg.db)}); sessionInfo()' > out/sessionInfo.txt 2>&1
echo "run finished: $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> out/RUN_INFO.txt
(cd out && shasum -a 256 *.csv > OUTPUT_SHA256SUMS)
echo "all done"
