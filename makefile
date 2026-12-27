# Shortcut for Linux. The build is described in CMakeLists.txt
all:
	cmake -S . -B build
	cmake --build build --parallel

TESTS = tests tests_mathfield tests_vectors tests_magnetic tests_simulation tests_antenna tests_mesh tests_fem tests_waves tests_line tests_quantum tests_build tests_solid tests_design tests_flow tests_gas tests_smoke tests_air tests_yee tests_examples

test:
	cmake -S . -B build
	cmake --build build --target checks
	for t in $(TESTS); do ./build/$$t || exit 1; done
	python3 docs/make.py --check

clean:
	rm -rf build

.PHONY: all test clean
