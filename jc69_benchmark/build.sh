#!/bin/sh
set -eu
g++ -O3 -std=c++17 -ffp-contract=off -fopenmp-simd -march=native -fPIC -shared jc69.cpp -o jc69.so
