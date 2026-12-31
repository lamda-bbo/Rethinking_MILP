#!/bin/bash
set -eu
g++ -std=c++17 -O3 -ffast-math -fPIC -shared search.cpp -o /build/search.so
cp solve.sh solver.py /build/
