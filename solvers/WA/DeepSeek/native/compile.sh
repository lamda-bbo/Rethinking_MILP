#!/bin/bash
set -euo pipefail
mkdir -p /build
cp /src/solve.sh /src/solver.py /build/
chmod 755 /build/solve.sh /build/solver.py
python3 -c "import py_compile; py_compile.compile('/build/solver.py', cfile='/tmp/submitted_solver.pyc', doraise=True)"
