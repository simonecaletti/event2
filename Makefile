# Top-level Makefile for EVENT2 project

# Default target - build everything
all: analyses

# Build all analyses (they will build the library as needed)
analyses:
	@echo "Building EVENT2 analyses..."
	@$(MAKE) -C analyses/zg_spectrum
	@$(MAKE) -C analyses/thetag_spectrum
	@$(MAKE) -C analyses/ptmmdt

# Build specific analysis
zg_spectrum:
	@$(MAKE) -C analyses/zg_spectrum

thetag_spectrum:
	@$(MAKE) -C analyses/thetag_spectrum

ptmmdt:
	@$(MAKE) -C analyses/ptmmdt

# Clean targets
clean:
	@echo "Cleaning build artifacts..."
	@$(MAKE) -C analyses/zg_spectrum clean
	@$(MAKE) -C analyses/thetag_spectrum clean
	@$(MAKE) -C analyses/ptmmdt clean
	@rm -rf build/*.o

distclean:
	@echo "Cleaning all generated files..."
	@$(MAKE) -C analyses/zg_spectrum distclean
	@$(MAKE) -C analyses/thetag_spectrum distclean
	@$(MAKE) -C analyses/ptmmdt distclean
	@rm -rf build/*.o

cleanall:
	@echo "Cleaning everything including library..."
	@$(MAKE) -C analyses/zg_spectrum cleanall
	@$(MAKE) -C analyses/thetag_spectrum cleanall
	@$(MAKE) -C analyses/ptmmdt cleanall
	@rm -rf build/*.o
	@rm -f lib/libevent2.a

# Help
help:
	@echo "EVENT2 Monte Carlo Event Generator"
	@echo "===================================="
	@echo ""
	@echo "Available targets:"
	@echo "  all             - Build all analyses (default)"
	@echo "  analyses        - Build all analyses"
	@echo "  zg_spectrum     - Build z_g spectrum analysis"
	@echo "  thetag_spectrum - Build theta_g spectrum analysis"
	@echo "  ptmmdt          - Build pt_mMDT analysis"
	@echo "  clean           - Remove object files"
	@echo "  distclean       - Remove executables"
	@echo "  cleanall        - Remove all generated files including library"
	@echo "  help            - Show this help message"
	@echo ""
	@echo "Quick start:"
	@echo "  make                        # Build everything"
	@echo "  cd analyses/zg_spectrum     # Go to analysis"
	@echo "  ./zg_spectrum --help        # Run analysis"
	@echo ""
	@echo "Documentation:"
	@echo "  See doc/OVERVIEW.md for comprehensive guide"
	@echo "  See doc/examples/README_zg_spectrum.md for analysis usage"
	@echo ""
	@echo "Directory structure:"
	@echo "  src/         - Source code (C++ headers and Fortran)"
	@echo "  lib/         - Compiled libraries (generated)"
	@echo "  analyses/    - Analysis programs"
	@echo "  doc/         - Documentation"
	@echo "  build/       - Build artifacts (generated)"

.PHONY: all analyses zg_spectrum thetag_spectrum ptmmdt clean distclean cleanall help
