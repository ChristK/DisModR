#!/bin/bash
# Adds pandoc-from-RStudio to PATH and runs R CMD check (no manual, since
# texlive-pdflatex isn't required for our purposes). The work continues
# even if the controlling shell exits (osascript can time out at ~30s
# while R CMD check takes 60-100s).
cd "$(dirname "$0")/../../.."
export PATH="/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64:$PATH"
nohup /usr/local/bin/Rscript -e 'options(crayon.enabled=FALSE); res <- devtools::check("DisModR", quiet=FALSE, error_on="never", args=c("--no-manual")); cat("\n--- SUMMARY ---\n"); print(res)' > /tmp/DisModR_check.log 2>&1 &
echo "started pid $!"
