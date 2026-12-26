#!/bin/bash
# Second program.  Needs python3 with numpy, scipy and python-flint.  second.sh points: about a minute.  second.sh search7: about 9 core-minutes.  second.sh search8: about 70 core-minutes.
set -e; cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1; W=${WORKERS:-4}
case $1 in
points) for n in seven eight; do echo "== $n tiles"; python3 second/points.py pattern certs/$n/chain.json certs/$n/patterns/*.json; python3 second/points.py chain certs/$n/chain.json; done;;
search7) python3 second/search7.py certs/seven/chain.json --workers $W;;
search8) python3 second/search8.py certs/eight/chain.json --workers $W;;
*) echo "usage: second.sh points|search7|search8"; exit 1;;
esac
