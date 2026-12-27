CXX ?= g++
CXXFLAGS ?= -O3 -ffast-math -std=c++17 -fPIC -fopenmp
LDLIBS ?= -l:libembree4.so.4
build/events.so: src/events.cpp src/*.hpp Makefile
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared -o $@ $< $(LDLIBS)

build/analyse: src/analyse.cpp
	mkdir -p build
	$(CXX) -O3 -std=c++17 $< -o $@

checks: build/analyse build/events.so
	python3 -m unittest -v
