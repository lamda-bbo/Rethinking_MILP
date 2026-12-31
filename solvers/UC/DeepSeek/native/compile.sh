#!/bin/bash
set -euo pipefail
SOURCE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 -c 'import ast, sys; ast.parse(open(sys.argv[1], encoding="utf-8").read())' "$SOURCE_DIR/solver.py"
mkdir -p /build
cp "$SOURCE_DIR/solver.py" "$SOURCE_DIR/solve.sh" /build/
chmod 0755 /build/solver.py /build/solve.sh
