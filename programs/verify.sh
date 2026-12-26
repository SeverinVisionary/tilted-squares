#!/bin/bash
# First program: checks every certificate, in whole numbers.  Needs bash, g++ and python3 (standard library only).  About a minute.
set -e; cd "$(dirname "$0")"; B=$(mktemp -d); trap 'rm -r "$B"' EXIT; export EXACT=$B/exact.so PYTHONDONTWRITEBYTECODE=1; X=first/exact
g++ -O3 -shared -fPIC -o "$B/exact.so" first/src/exact.cpp; g++ -O3 -w -o "$B/leafcheck" $X/leafcheck.cpp
for n in seven eight; do C=certs/$n
  echo "== $n tiles: patterns"; python3 $X/check_patterns.py --chain $C/chain.json $C/local.json.gz $C/patterns/*.json
  echo "== $n tiles: points forced one after another"; python3 $X/check_chain.py $C/chain.json "$B/leafcheck"
  echo "== $n tiles: search and core"; python3 $X/check_local.py $C/chain.json $C/local.json.gz; done
echo "== test on a known case, three tiles"; C=certs/three; for f in s3_pattern2 s3_chain; do python3 $X/check_chain.py $C/$f.json "$B/leafcheck"; done; python3 $X/check_local.py $C/s3_chain.json $C/s3_local.json.gz
echo "ALL ACCEPTED"
