# Build configuration for DDbar and LcD0ratio.
# PYTHIA 8.3, EvtGen, HepMC3 and ROOT all come from one conda environment: the active
# one ($CONDA_PREFIX), else the Purdue-cluster env below if it exists on this machine.
# Override with: make DDbar PY_HOME=/path/to/env

# Install directory prefixes.
PY_HOME ?= $(or $(CONDA_PREFIX),$(wildcard /home/wxie/.conda/envs/brian2))
PREFIX_BIN=$(PY_HOME)/bin
PREFIX_INCLUDE=$(PY_HOME)/include
PREFIX_LIB=$(PY_HOME)/lib
PREFIX_SHARE=$(PY_HOME)/share/Pythia8

# Compilation flags (warnings stay enabled; DDbar.C builds warning-free).
ENABLE_SHARED=false
CXX=g++
CXX_COMMON=-O2 -pedantic -W -Wall -Wshadow -fPIC
CXX_SHARED=-shared
CXX_SONAME=-Wl,-soname,
LIB_SUFFIX=.so

# EVTGEN configuration.
EVTGEN_USE=true
EVTGEN_CONFIG=
EVTGEN_BIN=$(PY_HOME)/bin
EVTGEN_INCLUDE=-I$(PY_HOME)/include/EvtGen
EVTGEN_LIB= -L$(PY_HOME)/lib -lEvtGenExternal -lEvtGen -lHepMC3

# ROOT configuration: the root-config of the same env, else the first one on PATH.
ROOT_USE=true
ROOT_CONFIG ?= $(firstword $(wildcard $(PY_HOME)/bin/root-config) $(shell command -v root-config 2>/dev/null))
ROOT_LIB = $(if $(ROOT_CONFIG),$(shell $(ROOT_CONFIG) --libdir))
ROOT_INCLUDE = $(if $(ROOT_CONFIG),$(shell $(ROOT_CONFIG) --incdir))
