CXXFLAGS = -std=c++17 -O3 -fPIC -Wall -Wextra -fopenmp -fno-math-errno
all: daylight.so
daylight.so: daylight.cpp air.hpp noise.hpp clouds.hpp hills.hpp room.hpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@.tmp && mv $@.tmp $@
