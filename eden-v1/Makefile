CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp
EMBREE ?= -l:libembree4.so.4
FIELD = earth.hpp core.hpp canopy.hpp margin.hpp
all: work/export work/view
work/export: export.cpp $(FIELD)
	mkdir -p work
	$(CXX) $(CXXFLAGS) $< -o $@
work/view: draw.cpp sun.hpp $(FIELD)
	mkdir -p work
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@ $(EMBREE)
models: work/export
	work/export
	python build.py
.PHONY: all models
