#!/bin/bash
# Build the package vignettes to confirm they knit cleanly.
cd "$(dirname "$0")/../../.."
export PATH="/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64:$PATH"
nohup /usr/local/bin/Rscript -e '
options(crayon.enabled = FALSE)
devtools::build_vignettes("DisModR", quiet = FALSE)
' > /tmp/DisModR_vignettes.log 2>&1 &
echo "started pid $!"
