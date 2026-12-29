# Shortcut for Linux. The build is described in CMakeLists.txt, and the tests in tests/CMakeLists.txt
# How many files are compiled at the same time. With little memory, use for example "make JOBS=2"
JOBS ?= $(shell nproc)

all:
	cmake -S . -B build
	cmake --build build --parallel $(JOBS)

# All of them take from 10 to 30 minutes. "make quick" is for the ones that take some seconds
test: checks
	ctest --test-dir build -j 4 --output-on-failure
	python3 docs/make.py --check

quick: checks
	ctest --test-dir build -j 4 -L quick --output-on-failure

checks:
	cmake -S . -B build
	cmake --build build --parallel $(JOBS) --target checks

clean:
	rm -rf build

.PHONY: all test quick checks clean
