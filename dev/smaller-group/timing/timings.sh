#!/bin/sh
set -eu
python3 run.py large.csv 100000 other,mixed 901
python3 run.py repeat.csv 10000 other,mixed,complete,pairs 901 902 903
echo "finished both sizes"
