#!/bin/sh
set -eu
g++ -std=c++17 -O3 -ffast-math -march=native -mprefer-vector-width=512 -fopenmp-simd -fPIC -shared single.cpp -o propagator.so
