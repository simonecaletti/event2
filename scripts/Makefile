# Makefile for EVENT2 merge utility
#
# This compiles the merge_parallel_results utility for combining
# results from parallel EVENT2 runs.

CXX = g++
CXXFLAGS = -O2 -Wall -std=c++11
INCLUDES = -I../src/cpp

# Target executable
TARGET = merge_parallel_results

# Source files
SOURCES = merge_parallel_results.cc

# Object files
OBJECTS = $(SOURCES:.cc=.o)

# Default target
all: $(TARGET)

# Link executable
$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJECTS)
	@echo ""
	@echo "Build successful!"
	@echo "Usage: ./$(TARGET) <output_dir> <result_prefix>"
	@echo ""

# Compile source files
%.o: %.cc
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# Clean build artifacts
clean:
	rm -f $(OBJECTS) $(TARGET)
	@echo "Clean complete"

# Install (copy to a standard location if desired)
install: $(TARGET)
	@echo "Merge utility built. Run from scripts/ directory or add to PATH."

# Help target
help:
	@echo "EVENT2 Merge Utility Makefile"
	@echo ""
	@echo "Targets:"
	@echo "  all      - Build merge_parallel_results (default)"
	@echo "  clean    - Remove build artifacts"
	@echo "  help     - Show this help message"
	@echo ""
	@echo "Usage after building:"
	@echo "  ./merge_parallel_results <output_dir> <result_prefix>"
	@echo ""
	@echo "Example:"
	@echo "  ./merge_parallel_results ../analyses/thetag_spectrum/output/parallel_run_001 thetag_LO"

.PHONY: all clean install help
