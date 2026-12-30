#!/bin/bash
# builds the float solver; OPENBLAS = path of an OpenBLAS shared library with the 64-bit (scipy_openblas64) interface, as shipped with numpy
set -e; cd "$(dirname "$0")"
LIB=${OPENBLAS:-$(python3 -c 'import glob,os,numpy;print(glob.glob(os.path.join(os.path.dirname(os.path.dirname(numpy.__file__)),"numpy.libs","libscipy_openblas64_*.so"))[0])')}
g++ -O3 -march=native -std=c++17 -o sf sf.cpp -lpthread
g++ -O3 -march=native -std=c++17 -o elim elim.cpp
g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 -shared -fPIC -o libipm.so.new ipm.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")"; mv libipm.so.new libipm.so; echo built
