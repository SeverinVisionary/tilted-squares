#!/bin/bash
# Certificates altered on purpose must be rejected by the first program.  Needs bash, g++ and python3.  One to two minutes.
set -e; cd "$(dirname "$0")"; B=$(mktemp -d); trap 'rm -r "$B"' EXIT; export EXACT=$B/exact.so PYTHONDONTWRITEBYTECODE=1
g++ -O3 -shared -fPIC -o "$B/exact.so" first/src/exact.cpp; g++ -O3 -w -o "$B/leafcheck" first/exact/leafcheck.cpp
python3 first/altered.py "$B" seven & P=$!; python3 first/altered.py "$B" eight; wait $P
