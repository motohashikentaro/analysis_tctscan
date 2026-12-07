CXX ?= g++
ROOT_CONFIG ?= root-config
CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
ROOT_CFLAGS := $(shell $(ROOT_CONFIG) --cflags)
ROOT_LIBS := $(shell $(ROOT_CONFIG) --libs)

.PHONY: all clean
all: trc_to_root

trc_to_root: trc_to_root.cpp
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $< -o $@ $(ROOT_LIBS)

clean:
	rm -f trc_to_root
