CXX ?= g++
CXXFLAGS ?= -O3 -ffast-math -std=c++17 -fPIC -fopenmp
LDLIBS ?= -l:libembree4.so.4
all: build/shoal.so build/analyse
build/shoal.so: src/scene.cpp src/*.hpp Makefile
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared -o $@.tmp $< $(LDLIBS) && mv $@.tmp $@
build/analyse: src/analyse.cpp
	mkdir -p build
	$(CXX) -O3 -std=c++17 $< -o $@
test: all
	python3 -m unittest -v
.PHONY: all test
build/measure: src/measure.cpp src/*.hpp
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@
measure: build/measure
	mkdir -p checks
	build/measure > checks/contact.csv
.PHONY: measure
