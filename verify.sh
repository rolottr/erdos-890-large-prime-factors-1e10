#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 verify.py
python3 verify.py --self-test
echo "RESULT: PASS"
