#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -pthread -static-libstdc++ -static-libgcc mapper.cpp -o mapper
