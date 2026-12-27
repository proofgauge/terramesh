CXXFLAGS ?= -O3 -std=c++17 -fPIC -fopenmp -Wall -Wextra
EMBREE ?= -lembree4
libvista.so: vista.cpp math3.hpp land.hpp plants.hpp light.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared $< -o $@ $(EMBREE)
