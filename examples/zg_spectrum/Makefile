# Makefile for z_g spectrum analysis with EVENT2 and FastJet

# Base name for the Fortran event generator
BASENAME = event2_03-stripped

# Compilers
CXX = g++
FC = gfortran

# FastJet configuration
FASTJET_CONFIG = fastjet-config
FASTJET_PREFIX = ../../../fastjet

# Project directories
SRC_DIR = ../../src
CPP_DIR = $(SRC_DIR)/cpp
FORTRAN_DIR = $(SRC_DIR)/fortran
LIB_DIR = ../../lib
BUILD_DIR = ../../build

# Check if fastjet-config is available
FASTJET_CXX = $(shell $(FASTJET_PREFIX)/bin/$(FASTJET_CONFIG) --cxxflags 2>/dev/null || echo "-I$(FASTJET_PREFIX)/include")
FASTJET_LIBS = -L$(FASTJET_PREFIX)/lib -Wl,-rpath,$(FASTJET_PREFIX)/lib -lfastjetcontribfragile $(shell $(FASTJET_PREFIX)/bin/$(FASTJET_CONFIG) --libs --plugins 2>/dev/null || echo "-L$(FASTJET_PREFIX)/lib -lfastjettools -lfastjet -lfastjetplugins -lsiscone_spherical -lsiscone -lm")

# Compiler flags
CXXFLAGS = -O2 -Wall -I$(CPP_DIR)
FFLAGS = -O3

# Linker flags
LDFLAGS = -L$(LIB_DIR) -levent2 -lgfortran -lm

# Main target
all: zg_spectrum

# Build the Fortran library
$(LIB_DIR)/libevent2.a: $(FORTRAN_DIR)/$(BASENAME).f
	@mkdir -p $(BUILD_DIR)
	@mkdir -p $(LIB_DIR)
	$(FC) $(FFLAGS) -c $(FORTRAN_DIR)/$(BASENAME).f -o $(BUILD_DIR)/$(BASENAME).o
	ar cru $(LIB_DIR)/libevent2.a $(BUILD_DIR)/$(BASENAME).o
	ranlib $(LIB_DIR)/libevent2.a

# Build z_g spectrum analysis
zg_spectrum: zg_spectrum.o $(LIB_DIR)/libevent2.a
	$(CXX) zg_spectrum.o $(LDFLAGS) $(FASTJET_LIBS) -o zg_spectrum

zg_spectrum.o: zg_spectrum.cc $(CPP_DIR)/SimpleHist.hh $(CPP_DIR)/AverageAndError.hh $(CPP_DIR)/event2.h
	$(CXX) $(CXXFLAGS) $(FASTJET_CXX) -c zg_spectrum.cc

# Clean targets
clean:
	rm -f *.o

distclean: clean
	rm -f zg_spectrum

# Clean everything including library
cleanall: distclean
	rm -f $(LIB_DIR)/libevent2.a
	rm -f $(BUILD_DIR)/*.o

# Help
help:
	@echo "Available targets:"
	@echo "  all          - Build zg_spectrum (default)"
	@echo "  zg_spectrum  - Build z_g spectrum analysis"
	@echo "  clean        - Remove object files"
	@echo "  distclean    - Remove executable"
	@echo "  cleanall     - Remove all generated files including library"
	@echo "  help         - Show this help message"
	@echo ""
	@echo "Usage examples:"
	@echo "  make"
	@echo "  make zg_spectrum"
	@echo "  ./zg_spectrum -nev 100000 -sqrts 91.19 -zcut 0.1 -out output/results.dat"

.PHONY: all clean distclean cleanall help
