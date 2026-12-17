# Makefile is a part of the PYTHIA event generator.
# Copyright (C) 2018 Torbjorn Sjostrand.
# PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
# Please respect the MCnet Guidelines, see GUIDELINES for details.
# Author: Philip Ilten, September 2014.
#
# This is is the Makefile used to build PYTHIA examples on POSIX systems.
# Example usage is:
#     make main01
# For help using the make command please consult the local system documentation,
# i.e. "man make" or "make --help".

################################################################################
# VARIABLES: Definition of the relevant variables from the configuration script.
################################################################################

# Set the shell.
SHELL=/usr/bin/env bash

# Include the configuration.
-include Makefile.inc

# Handle GZIP support.
GZIP_INC=
GZIP_FLAGS=
ifeq ($(GZIP_USE),true)
  GZIP_INC+= -DGZIPSUPPORT -I$(GZIP_INCLUDE)
  GZIP_FLAGS+= -L$(GZIP_LIB) -Wl,-rpath,$(GZIP_LIB) -lz
endif

# Check distribution (use local version first, then installed version).
override CXX_COMMON:=-I$(PREFIX_INCLUDE) $(CXX_COMMON)
override CXX_COMMON+= -L$(PREFIX_LIB) -Wl,-rpath,$(PREFIX_LIB) -lpythia8 -ldl 

################################################################################
# RULES: Definition of the rules used to build the PYTHIA examples.
################################################################################

# Rules without physical targets (secondary expansion for specific rules).
.SECONDEXPANSION:
.PHONY: all clean FORCE_VERSION_CHECK

# All targets (no default behavior).
all:
	@echo "Usage: make DDbar  |  make LcD0ratio  |  make mainXX"

# The Makefile configuration.
Makefile.inc:
	$(error Error: PYTHIA must be configured, please run "./configure"\
                in the top PYTHIA directory)

# PYTHIA libraries (provided by the conda env, see Makefile.inc).
$(PREFIX_LIB)/libpythia8.a :
	$(error Error: $@ not found. Activate the conda env with PYTHIA 8.3, EvtGen and ROOT (e.g. "conda activate brian2") or run "make PY_HOME=/path/to/env")

# Examples without external dependencies.
main% : main%.cc $(PREFIX_LIB)/libpythia8.a
	$(CXX) $< -o $@ $(CXX_COMMON) $(GZIP_INC) $(GZIP_FLAGS)

# Short git hash of HEAD, plus "-dirty" if the given source differs from HEAD.
# Embedded in the binary (DDbar writes it to the jobinfo tree as codeVersion).
# Stored in .<target>.version (updated only when the string changes) so `make DDbar`
# automatically rebuilds after `git commit` or branch switches without `make clean`.
git_version = $(shell if v=$$(git rev-parse --short=10 HEAD 2>/dev/null); then \
                git diff --quiet HEAD -- $(1) 2>/dev/null || v="$$v-dirty"; \
              else v=unknown; fi; echo "$$v")

.LcD0ratio.version: FORCE_VERSION_CHECK
	@v='$(call git_version,LcD0ratio.C)'; \
	if [ ! -f $@ ] || [ "$$(cat $@)" != "$$v" ]; then printf '%s\n' "$$v" > $@; fi

.DDbar.version: FORCE_VERSION_CHECK
	@v='$(call git_version,DDbar.C)'; \
	if [ ! -f $@ ] || [ "$$(cat $@)" != "$$v" ]; then printf '%s\n' "$$v" > $@; fi

# Recipe shared by the PYTHIA + EvtGen + ROOT programs. BUILD_ENV_PREFIX is the env the
# binary is linked against; DDbar.C uses it as the last-resort EvtGen data location.
define BUILD_PYTHIA_ROOT
	@test -n "$(ROOT_CONFIG)" || { echo "Error: root-config not found in $(PY_HOME)/bin or on PATH." >&2; exit 1; }
	$(CXX) $< -o $@ -I$(PREFIX_INCLUDE) -I$(ROOT_INCLUDE) $(CXX_COMMON) $(EVTGEN_INCLUDE) \
		`$(ROOT_CONFIG) --cflags` \
		-Wl,-rpath,$(ROOT_LIB) `$(ROOT_CONFIG) --glibs` \
		-DEVTGEN_PYTHIA -DEVTGEN_EXTERNAL $(EVTGEN_LIB) \
		-DBUILD_ENV_PREFIX='"$(PY_HOME)"' -DGIT_VERSION='"$(call git_version,$<)"'
endef

LcD0ratio: LcD0ratio.C Makefile Makefile.inc $(PREFIX_LIB)/libpythia8.a .LcD0ratio.version
	$(BUILD_PYTHIA_ROOT)

DDbar: DDbar.C Makefile Makefile.inc $(PREFIX_LIB)/libpythia8.a .DDbar.version
	$(BUILD_PYTHIA_ROOT)

# Internally used tests, without external dependencies.
test% : test%.cc $(PREFIX_LIB)/libpythia8.a
	$(CXX) $< -o $@ $(CXX_COMMON) $(GZIP_INC) $(GZIP_FLAGS)

# Clean.
clean:
	rm -f LcD0ratio DDbar .LcD0ratio.version .DDbar.version; rm -f *.dat;\
	rm -f *~; rm -f \#*; rm -f core*; rm -f *Dct.*; rm -f *.so;\
	rm -f *_C.d *_C_ACLiC_dict_rdict.pcm;
