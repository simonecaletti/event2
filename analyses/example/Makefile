# Makefile for 2jet production cross section analysis with EVENT2 and FastJet

# Base name for the Fortran event generator
BASENAME = event2_03-stripped

# Compilers
CXX = g++
FC = gfortran

# FastJet configuration
# First try system installation, then fall back to local installation
FASTJET_CONFIG = $(shell which fastjet-config 2>/dev/null || echo "../../../fastjet/bin/fastjet-config")

# Project directories
SRC_DIR = ../../src
CPP_DIR = $(SRC_DIR)/cpp
FORTRAN_DIR = $(SRC_DIR)/fortran
LIB_DIR = ../../lib
BUILD_DIR = ../../build

# Check if fastjet-config is available and get flags
FASTJET_CXX = $(shell $(FASTJET_CONFIG) --cxxflags 2>/dev/null || echo "")
FASTJET_LIBS = $(shell $(FASTJET_CONFIG) --libs --plugins 2>/dev/null || echo "")

# Compiler flags
CXXFLAGS = -O2 -Wall -I$(CPP_DIR)
FFLAGS = -O3 -std=legacy -w

# Linker flags
LDFLAGS = -L$(LIB_DIR) -levent2 -lgfortran -lm

# Main target
all: example test_thrust

# Build the Fortran library
$(LIB_DIR)/libevent2.a: $(FORTRAN_DIR)/$(BASENAME).f
	@mkdir -p $(BUILD_DIR)
	@mkdir -p $(LIB_DIR)
	$(FC) $(FFLAGS) -c $(FORTRAN_DIR)/$(BASENAME).f -o $(BUILD_DIR)/$(BASENAME).o
	ar cru $(LIB_DIR)/libevent2.a $(BUILD_DIR)/$(BASENAME).o
	ranlib $(LIB_DIR)/libevent2.a

# Build example analysis
example: example.o $(LIB_DIR)/libevent2.a
	$(CXX) example.o $(LDFLAGS) $(FASTJET_LIBS) -o example

example.o: example.cc thrust.hh $(CPP_DIR)/AverageAndError.hh $(CPP_DIR)/event2.h $(CPP_DIR)/IOUtils.hh $(CPP_DIR)/CLIUtils.hh
	$(CXX) $(CXXFLAGS) $(FASTJET_CXX) -c example.cc

# Build test_thrust
test_thrust: test_thrust.o
	$(CXX) test_thrust.o -o test_thrust

test_thrust.o: test_thrust.cc thrust.hh
	$(CXX) $(CXXFLAGS) -c test_thrust.cc

# Clean targets
clean:
	rm -f *.o

distclean: clean
	rm -f example test_thrust

# Clean everything including library
cleanall: distclean
	rm -f $(LIB_DIR)/libevent2.a
	rm -f $(BUILD_DIR)/*.o

# Help
help:
	@echo "Available targets:"
	@echo "  all          - Build example and test_thrust (default)"
	@echo "  example      - Build 2jet production cross section analysis"
	@echo "  test_thrust  - Build thrust computation test program"
	@echo "  clean        - Remove object files"
	@echo "  distclean    - Remove executable"
	@echo "  cleanall     - Remove all generated files including library"
	@echo "  help         - Show this help message"
	@echo ""
	@echo "Usage examples:"
	@echo "  make"
	@echo "  make example"
	@echo "  ./example -nev 100000 -sqrts 91.19 -ptmin 5.0 -out output"

.PHONY: all clean distclean cleanall help
