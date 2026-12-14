CXX = g++
FLAGS = -std=c++17 -O3 -fno-fast-math -ffp-contract=off -frounding-math -fopenmp -Wall -Wextra

prover: prover.cpp
	$(CXX) $(FLAGS) $< -o $@

run: prover
	OMP_NUM_THREADS=8 ./prover > results_99_cpp.csv

diagnostics: prover
	./prover --boxes < tight.txt > boxes.txt
	./prover --primitives < trials.bin > primitives.bin
	gzip -nc primitives.bin > primitives.gz
	./prover --samples > samples.txt
	gzip -nc samples.txt > samples.gz

.PHONY: run diagnostics
