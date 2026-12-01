# SPDX-License-Identifier: MIT
CXX ?= g++
CXXFLAGS ?= -O2 -std=c++11
LDLIBS += -lgmsh
SOURCES := 2D_UT_convection_diffusion_problem_Cpp_UT.cpp Convection_Diffusion_problem_2D.cpp
HEADERS := $(wildcard *.h)
.PHONY: all clean
all: UT_release
UT_release: $(SOURCES) $(HEADERS)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SOURCES) $(LDFLAGS) $(LDLIBS) -o $@
clean:
	rm -f UT_release
