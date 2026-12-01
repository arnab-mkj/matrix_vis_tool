# Makefile for the LAPACK/BLAS matrix eigen-solver.
#
# Dependencies (Debian/Ubuntu):  sudo apt-get install liblapacke-dev
#              (Fedora/RHEL):     sudo dnf install lapack-devel
#              (macOS/Homebrew):  brew install lapack openblas
#
# On macOS you can instead link against the Accelerate framework:
#   make LDLIBS="-framework Accelerate"

CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
# lapacke pulls in lapack and blas; cblas symbols live in blas here.
LDLIBS   ?= -llapacke -llapack -lblas -lm

TARGET = matrix_eigen
SRC    = matrix_eigen.cpp

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDLIBS)

# Run the bundled examples (2x2, 3x3, 4x4, and a complex 2x2).
test: $(TARGET)
	@for f in examples/*.txt; do \
		echo "=== $$f ==="; \
		./$(TARGET) "$$f"; \
		echo; \
	done

clean:
	rm -f $(TARGET)
