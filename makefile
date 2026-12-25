# Shortcut for Linux. The build is described in CMakeLists.txt
all:
	cmake -S . -B build
	cmake --build build --parallel

test: 
	cmake -S . -B build
	cmake --build build --target tests tests_mathfield tests_vectors tests_magnetic tests_simulation tests_antenna tests_mesh tests_fem tests_waves tests_line tests_quantum tests_examples
	./build/tests
	./build/tests_mathfield
	./build/tests_vectors
	./build/tests_magnetic
	./build/tests_simulation
	./build/tests_antenna
	./build/tests_mesh
	./build/tests_fem
	./build/tests_waves
	./build/tests_line
	./build/tests_quantum
	./build/tests_examples

clean:
	rm -rf build

.PHONY: all test clean
