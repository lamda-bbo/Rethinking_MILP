#!/bin/bash
set -eu
cd /src
g++ -std=c++20 -O3 -march=native -DNDEBUG -pthread main.cpp -o /build/commit
cp solve.sh /build/
