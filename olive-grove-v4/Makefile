CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -pthread
all: work/grove
work/grove: draw.cpp light.hpp tree.hpp mesh.hpp grove.hpp
	mkdir -p work
	$(CXX) $(CXXFLAGS) draw.cpp -o $@
model: work/grove
	python build.py
stills: work/grove
	python shots.py
motion: work/grove
	python shots.py tips moon
	python shots.py lane day
	python motion.py
.PHONY: all model stills motion
wind: work/grove
	$(CXX) $(CXXFLAGS) breeze.cpp -o work/wind
	work/wind > wind.csv
.PHONY: wind
