ROOT_CONFIG ?= root-config
ifeq ($(origin CXX),default)
CXX := $(shell $(ROOT_CONFIG) --cxx)
endif
CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
ROOT_CFLAGS := $(shell $(ROOT_CONFIG) --cflags)
ROOT_LIBS := $(shell $(ROOT_CONFIG) --libs)

.PHONY: all test
all: average_waveforms scan_amplitude peak_timing

average_waveforms: average_waveforms.cpp average_math.h waveform_io.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@ $(ROOT_LIBS)

scan_amplitude: scan_amplitude.cpp scan_amplitude_math.h average_math.h waveform_io.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@ $(ROOT_LIBS)

tests/test_average_math: tests/test_average_math.cpp average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@

tests/test_scan_amplitude: tests/test_scan_amplitude.cpp scan_amplitude_math.h average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@

test: tests/test_average_math tests/test_scan_amplitude
	./tests/test_average_math
	./tests/test_scan_amplitude

peak_timing: peak_timing.cpp peak_timing_math.h waveform_io.h average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@ $(ROOT_LIBS) -lMinuit2

tests/test_peak_timing: tests/test_peak_timing.cpp peak_timing_math.h average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@ $(ROOT_LIBS) -lMinuit2

test: test-peak-timing
.PHONY: test-peak-timing
test-peak-timing: tests/test_peak_timing
	./tests/test_peak_timing

scan_xy_maps: scan_xy_maps.cpp scan_xy_math.h waveform_io.h scan_amplitude_math.h average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@ $(ROOT_LIBS) -lHistPainter

all: scan_xy_maps

tests/test_scan_xy: tests/test_scan_xy.cpp scan_xy_math.h scan_amplitude_math.h average_math.h
	$(CXX) $(ROOT_CFLAGS) $(CXXFLAGS) $< -o $@

.PHONY: test-scan-xy
test: test-scan-xy
test-scan-xy: tests/test_scan_xy
	./tests/test_scan_xy
