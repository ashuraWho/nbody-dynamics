CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -Wpedantic
OPENMP ?= -fopenmp

.PHONY: all test-parallel
all: build/nbody

build/nbody: src/nbody.cpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

build/nbody-omp: src/nbody.cpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $(OPENMP) $< -o $@

test-parallel: build/nbody build/nbody-omp
	OMP_NUM_THREADS=1 ./build/nbody-omp examples/triple.dat 0.001 1000 0.02 10 > build/serial.csv
	OMP_NUM_THREADS=4 ./build/nbody-omp examples/triple.dat 0.001 1000 0.02 10 > build/parallel.csv
	cmp build/serial.csv build/parallel.csv
