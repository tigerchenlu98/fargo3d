# Builds the standalone N-body test driver against FARGO3D's own N-body
# sources: src/integrator_ias15.c (which calls REBOUND's IAS15 through
# librebound) and src/runge_kutta.c.
#
# The FARGO3D headers param.h and global_ex.h are generated here with
# FARGO3D's own scripts, so this does not depend on a previous build of
# FARGO3D in bin/.

REPO     := ..
SRC      := $(REPO)/src
BUILD    := build
PYTHON   ?= python3
CC       ?= gcc
# Same optimisation as the default (LINUX) FARGO3D build.
CFLAGS   ?= -O3
# Options of the 'fargo' setup. They only change declarations in the
# FARGO3D headers; the N-body code is the same for all setups.
# -DREBOUND enables IAS15 (see src/integrator_ias15.c).
DEFS     := -DX -DY -DISOTHERMAL -DCYLINDRICAL -DPOTENTIAL -DNFLUIDS=1 -DREBOUND
SETUPPAR := $(REPO)/setups/fargo/fargo.par

# REBOUND source tree in which librebound.so has been built ('make' in its
# src/ directory). Default: a 'rebound' directory next to the FARGO3D one.
REBOUND_DIR ?= $(abspath $(REPO)/../rebound)
REBLIB      := $(REBOUND_DIR)/src/librebound.so

NBODYSRC := $(SRC)/integrator_ias15.c $(SRC)/runge_kutta.c

all: $(BUILD)/nbody_test

$(BUILD)/param.h: $(REPO)/std/stdpar.par $(SETUPPAR)
	@mkdir -p $(BUILD)
	@cd $(BUILD) && $(PYTHON) ../$(REPO)/scripts/par.py ../$(SETUPPAR) ../$(REPO)/std/stdpar.par > /dev/null \
	             && $(PYTHON) ../$(REPO)/scripts/param.py

# scripts/global.py reads ../src/global.h relative to the current
# directory, which is why it is run from here (one level below the repo).
$(BUILD)/global_ex.h: $(SRC)/global.h
	@mkdir -p $(BUILD)
	@$(PYTHON) $(REPO)/scripts/global.py && mv global_ex.h $(BUILD)/

$(REBLIB):
	@echo "$(REBLIB) not found."
	@echo "Set REBOUND_DIR to a REBOUND source tree and build the library there: make -C <rebound>/src"
	@exit 1

$(BUILD)/nbody_test: nbody_test.c $(NBODYSRC) $(BUILD)/param.h $(BUILD)/global_ex.h $(REBLIB)
	$(CC) $(CFLAGS) $(DEFS) -I$(SRC) -I$(BUILD) -I$(REBOUND_DIR)/src nbody_test.c $(NBODYSRC) \
	      -L$(REBOUND_DIR)/src -lrebound -Wl,-rpath,$(REBOUND_DIR)/src -lm -o $@
ifeq ($(shell uname -s),Darwin)
# On macOS librebound.so has the install name 'librebound.so', which is only
# found from the current directory: point the executable to its full path.
	install_name_tool -change librebound.so $(REBLIB) $@
endif

clean:
	rm -rf $(BUILD)

.PHONY: all clean
