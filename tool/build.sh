#!/bin/sh
# Builds KestrelCall.  Only the C++17 standard library is used.
set -e
cd "$(dirname "$0")"
g++ -O2 -std=c++17 -pthread -o kestrelcall src/main.cpp
