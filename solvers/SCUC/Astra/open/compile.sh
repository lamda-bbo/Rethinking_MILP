#!/bin/bash
set -e
cd /src
D=/usr/local/optdev/native
g++ -O3 -std=c++20 -DNDEBUG -DQUIET -march=native -I"$D/include/highs" unit.cpp -L"$D/lib" -Wl,-rpath,"$D/lib" -lhighs -o /build/unit
cp solve.sh /build/
