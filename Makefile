# TPHONON build. `make` builds build/TPHONON; `make install` copies it to $(PREFIX)/bin;
# `make test` runs the full test suite; `make docs` builds the documentation site;
# `make clean` removes build/.

ifeq ($(origin FC),default)
  FC := gfortran
endif
FFLAGS ?= -O2
LIBS   ?= -llapack -lblas
PREFIX ?= $(HOME)
PYTHON ?= python3

SRC   := src
BUILD := build
EXE   := $(BUILD)/TPHONON

# Homebrew gfortran on macOS finds libSystem and LAPACK only through the SDK.
ifeq ($(shell uname -s),Darwin)
  SDKROOT ?= $(shell xcrun --show-sdk-path 2>/dev/null)
  export SDKROOT
endif

MODULES := const utilities chemical vector solver algebra pal green fc kpt \
           poscar bz setup dynmat surf band berry density chirality
OBJS    := $(MODULES:%=$(BUILD)/%.o) $(BUILD)/main.o

.PHONY: all install test docs clean

all: $(EXE)

$(EXE): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^ $(LIBS)

$(BUILD)/%.o: $(SRC)/%.f90 | $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) -c $< -o $@

$(BUILD):
	mkdir -p $@

install: $(EXE)
	install -d $(PREFIX)/bin
	install -m 755 $(EXE) $(PREFIX)/bin/TPHONON

test: $(EXE)
	$(PYTHON) tests/run_tests.py --exe $(EXE)

# Documentation site: run the graphene examples, draw their figures, build the site into site/
# (needs mkdocs-material and matplotlib).
docs: $(EXE)
	examples/graphene/run.sh $(BUILD)/example-graphene $(abspath $(EXE))
	$(PYTHON) examples/graphene/plot.py $(BUILD)/example-graphene docs/assets/graphene
	mkdocs build --strict

clean:
	rm -rf $(BUILD)

# Module dependencies, from the `use` statements in src/.
$(BUILD)/utilities.o: $(BUILD)/const.o
$(BUILD)/green.o:     $(BUILD)/vector.o
$(BUILD)/fc.o:        $(BUILD)/utilities.o
$(BUILD)/kpt.o:       $(BUILD)/const.o $(BUILD)/utilities.o $(BUILD)/vector.o
$(BUILD)/poscar.o:    $(BUILD)/chemical.o $(BUILD)/const.o $(BUILD)/utilities.o $(BUILD)/vector.o
$(BUILD)/bz.o:        $(BUILD)/algebra.o $(BUILD)/const.o $(BUILD)/poscar.o $(BUILD)/vector.o
$(BUILD)/dynmat.o:    $(BUILD)/const.o $(BUILD)/poscar.o $(BUILD)/vector.o
$(BUILD)/surf.o:      $(BUILD)/poscar.o $(BUILD)/vector.o
$(BUILD)/band.o:      $(BUILD)/const.o $(BUILD)/dynmat.o $(BUILD)/kpt.o $(BUILD)/poscar.o
$(BUILD)/berry.o:     $(BUILD)/algebra.o $(BUILD)/const.o $(BUILD)/dynmat.o $(BUILD)/kpt.o \
                      $(BUILD)/poscar.o $(BUILD)/vector.o
$(BUILD)/density.o:   $(BUILD)/const.o $(BUILD)/dynmat.o $(BUILD)/green.o $(BUILD)/poscar.o \
                      $(BUILD)/utilities.o
$(BUILD)/chirality.o: $(BUILD)/algebra.o $(BUILD)/const.o $(BUILD)/dynmat.o $(BUILD)/kpt.o \
                      $(BUILD)/poscar.o $(BUILD)/vector.o
$(BUILD)/main.o:      $(BUILD)/band.o $(BUILD)/berry.o $(BUILD)/bz.o $(BUILD)/chirality.o \
                      $(BUILD)/const.o $(BUILD)/density.o $(BUILD)/fc.o $(BUILD)/kpt.o \
                      $(BUILD)/poscar.o $(BUILD)/surf.o $(BUILD)/utilities.o $(BUILD)/vector.o
