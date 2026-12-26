#!/bin/sh
set -eu
cd "$(dirname "$0")"
for name in witness orders finite independent
do
    python3 -B "$name.py"
done
