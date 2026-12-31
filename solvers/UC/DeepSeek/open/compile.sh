#!/bin/bash
set -euo pipefail
mkdir -p /build
cp /src/solve.py /build/solve.py
cp /src/solve.sh /build/solve.sh
chmod 0755 /build/solve.py /build/solve.sh
/usr/local/optdev/python/bin/python3 -B -c "compile(open('/build/solve.py').read(), '/build/solve.py', 'exec')"
