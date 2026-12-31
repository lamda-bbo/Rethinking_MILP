#!/bin/bash
set -eu
cd /src
g++ -pthread -std=c++20 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=fast -o /build/scuc main.cpp
cp solve.sh /build/
