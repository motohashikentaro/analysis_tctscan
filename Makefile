ROOT_CONFIG ?= root-config
ifeq ($(origin CXX),default)
CXX := $(shell $(ROOT_CONFIG) --cxx)
endif

CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
CPPFLAGS += -Iinclude -Ibuild -include build/project_root.h
ROOT_CFLAGS := $(shell $(ROOT_CONFIG) --cflags)
ROOT_LIBS := $(shell $(ROOT_CONFIG) --libs)
LDLIBS += $(ROOT_LIBS) -lMinuit2 -lHistPainter

SOURCES := $(wildcard src/*.cpp)
OBJECTS := $(patsubst src/%.cpp,build/%.o,$(SOURCES))
APPS := trc_to_root average_waveforms scan_amplitude scan_xy_maps peak_timing propagation_xy_maps propagation_scan extract_features
TARGETS := $(addprefix bin/,$(APPS))
TEST_SOURCES := $(wildcard tests/test_*.cpp)
TESTS := $(patsubst tests/%.cpp,build/%,$(TEST_SOURCES))

.PHONY: all test test-features test-propagation test-template test-xy test-plot-descriptions check-template-fit check-position-resolution regression clean FORCE
all: $(TARGETS)

build/source_revision.h: FORCE
	python3 tools/source_revision.py $@

build/project_root.h: FORCE
	python3 tools/project_root.py $@

build/quality_defaults.h: config/analysis_quality.json tools/analysis_quality.py
	python3 tools/analysis_quality.py $@

$(OBJECTS): build/project_root.h build/quality_defaults.h

build/result_writer.o: build/source_revision.h

build/feature_build_info.h: FORCE
	python3 tools/feature_build_info.py $@

build/feature_root_writer.o: build/source_revision.h build/feature_build_info.h

build/%.o: src/%.cpp
	@mkdir -p build
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

bin/%: app/%.cpp $(OBJECTS)
	@mkdir -p bin
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/app_$*.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

build/test_%: tests/test_%.cpp $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/test_$*.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

test: $(TESTS)
	@set -e; for test in $(TESTS); do ./$$test; done

test-features: bin/extract_features build/test_event_features
	./build/test_event_features
	python3 tests/test_feature_root.py

.PHONY: test-feature-analysis
test-feature-analysis: bin/extract_features bin/scan_amplitude bin/propagation_scan build/verify_feature_migration
	python3 tests/test_feature_analysis.py

build/verify_feature_migration: tests/verify_feature_migration.cpp $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) $< $(OBJECTS) -o $@ $(LDLIBS)

regression: all
	python3 tests/regression.py

test-template: all
	python3 tests/regression_template.py

# Optional inspection utility, deliberately not part of APPS/all.
check-template-fit: build/check_initial_fit

build/check_initial_fit: checks/template_fit/check_initial_fit.cpp $(OBJECTS) build/source_revision.h
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/check_initial_fit.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

test-propagation: all
	python3 tests/regression_propagation.py

# Non-template XY entry point and validation. No template timing is executed.
test-plot-descriptions: bin/propagation_xy_maps
	python3 tests/test_plot_descriptions.py

test-xy: bin/propagation_xy_maps bin/scan_xy_maps bin/propagation_scan check-position-resolution build/test_propagation
	./build/test_propagation
	./build/test_position_charge
	python3 tests/test_xy_analysis.py
	python3 tests/test_plot_descriptions.py
	python3 checks/position_resolution/test_check.py
	python3 tests/regression_propagation.py

# Pixel position study, separate from production applications.
check-position-resolution: build/extract_position_features build/test_position_charge

build/extract_position_features: checks/position_resolution/extract_features.cpp checks/position_resolution/pulse_charge.h $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/extract_position_features.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

build/test_position_charge: checks/position_resolution/test_charge.cpp checks/position_resolution/pulse_charge.h $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/test_position_charge.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

build/charge_threshold_histograms: checks/position_resolution/charge_threshold_histograms.cpp checks/position_resolution/pulse_charge.h $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(ROOT_CFLAGS) $(CXXFLAGS) -MMD -MP -MF build/charge_threshold_histograms.d -MT $@ $< $(OBJECTS) -o $@ $(LDLIBS)

clean:
	rm -f build/*.o build/*.d build/test_* $(TARGETS)

-include $(wildcard build/*.d)
