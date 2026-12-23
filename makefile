# Shortcut for Linux. The build is described in CMakeLists.txt
all:
	cmake -S . -B build
	cmake --build build --parallel

test: 
	cmake -S . -B build
	cmake --build build --target tests tests_mathfield
	./build/tests
	./build/tests_mathfield

clean:
	rm -rf build

.PHONY: all test clean
