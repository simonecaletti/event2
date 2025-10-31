# Top-level Makefile for EVENT2 project

# Default target
all: lib examples

# Build the Fortran library
lib:
	@echo "Building EVENT2 Fortran library..."
	@$(MAKE) -C examples/zg_spectrum $(LIB_DIR)/libevent2.a

# Build all examples
examples:
	@echo "Building examples..."
	@$(MAKE) -C examples/zg_spectrum

# Build specific example
zg_spectrum:
	@$(MAKE) -C examples/zg_spectrum

# Clean targets
clean:
	@echo "Cleaning build artifacts..."
	@$(MAKE) -C examples/zg_spectrum clean
	@rm -rf build/*.o

distclean:
	@echo "Cleaning all generated files..."
	@$(MAKE) -C examples/zg_spectrum distclean
	@rm -rf build/*.o

cleanall:
	@echo "Cleaning everything including library..."
	@$(MAKE) -C examples/zg_spectrum cleanall
	@rm -rf build/*.o
	@rm -f lib/libevent2.a

# Help
help:
	@echo "EVENT2 Monte Carlo Event Generator"
	@echo "===================================="
	@echo ""
	@echo "Available targets:"
	@echo "  all          - Build library and all examples (default)"
	@echo "  lib          - Build the EVENT2 Fortran library"
	@echo "  examples     - Build all example analyses"
	@echo "  zg_spectrum  - Build z_g spectrum example"
	@echo "  clean        - Remove object files"
	@echo "  distclean    - Remove executables"
	@echo "  cleanall     - Remove all generated files including library"
	@echo "  help         - Show this help message"
	@echo ""
	@echo "Documentation:"
	@echo "  See doc/OVERVIEW.md for comprehensive guide"
	@echo "  See doc/examples/README_zg_spectrum.md for example usage"
	@echo ""
	@echo "Directory structure:"
	@echo "  src/         - Source code (C++ headers and Fortran)"
	@echo "  lib/         - Compiled libraries"
	@echo "  examples/    - Example analyses"
	@echo "  doc/         - Documentation"
	@echo "  build/       - Build artifacts"

.PHONY: all lib examples zg_spectrum clean distclean cleanall help
