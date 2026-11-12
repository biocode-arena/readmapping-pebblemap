#!/bin/sh
# Compiles the mapper into bin/ inside this directory (no network, no external libraries).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$HERE/bin"
g++ -O3 -march=x86-64-v2 -std=c++17 -pthread -Wall -Wextra -o "$HERE/bin/nbmap" "$HERE/src/nbmap.cpp"
