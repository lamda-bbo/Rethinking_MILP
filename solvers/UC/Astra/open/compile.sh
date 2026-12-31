#!/bin/bash
set -eu
cd /src
g++ -std=c++17 -O3 -fPIC -shared read.cpp -o /build/read.so
g++ -std=c++17 -O3 -march=x86-64-v3 -fno-math-errno -fno-signed-zeros -fno-trapping-math -fassociative-math -fPIC -shared branch.cpp -o /build/branch.so
cp solve.sh *.py /build/
