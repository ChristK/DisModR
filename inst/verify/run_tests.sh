#!/bin/bash
# Run tinytest's tests against the source tree (devtools::load_all() then
# run_test_dir on inst/tinytest). Uses nohup so the work survives the
# osascript ~30s timeout.
cd "$(dirname "$0")/../../.."
nohup /usr/local/bin/Rscript -e '
options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)
res <- tinytest::run_test_dir("DisModR/inst/tinytest", verbose = 1)
print(res)
' > /tmp/DisModR_tests.log 2>&1 &
echo "started pid $!"
