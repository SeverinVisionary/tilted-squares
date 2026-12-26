#!/bin/sh
# compares every file with SHA256SUMS; stops with an error if one differs or is missing
cd "$(dirname "$0")" || exit 1
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS >/dev/null; else shasum -a 256 -c SHA256SUMS >/dev/null; fi || { echo "FILES DIFFER"; exit 1; }
echo "ALL FILES OK"
