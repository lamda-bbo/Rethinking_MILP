#!/bin/bash
set -eu
cp solve.sh run.py /build/
g++ -std=c++20 -O3 -march=x86-64-v3 -pthread search.cpp -o /build/search
