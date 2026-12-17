set -eu
export TESTTHAT_EDITION=3
sh check.sh >check.log 2>&1
python3 run.py
