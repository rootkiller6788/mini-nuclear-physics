# Makefile for mini-heavy-ion
# Heavy-Ion Nuclear Physics — C implementation
#
# Reference: MIT 22.101, Bass, Fröbrich
#
# Targets:
#   make         — build all tests
#   make test    — build and run all tests
#   make examples — build examples
#   make clean   — remove binaries
#   make all     — build tests + examples + run

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INC      = -Iinclude
LDFLAGS  = -lm

# Source files
SRC_CORE      = src/heavy_ion_core.c
SRC_POT       = src/heavy_ion_potential.c
SRC_XSEC      = src/heavy_ion_cross_section.c
SRC_REACT     = src/heavy_ion_reaction.c
SRC_STRUCT    = src/heavy_ion_structure.c
SRC_INTEG     = src/heavy_ion_integration.c

SRC_ALL       = $(SRC_CORE) $(SRC_POT) $(SRC_XSEC) $(SRC_REACT) \
                $(SRC_STRUCT) $(SRC_INTEG)

# Test targets
TEST_CORE     = tests/test_core
TEST_POT      = tests/test_potential
TEST_XSEC     = tests/test_cross_section
TEST_STRUCT   = tests/test_structure

TESTS         = $(TEST_CORE) $(TEST_POT) $(TEST_XSEC) $(TEST_STRUCT)

# Example targets
EX_FUSION     = examples/example_fusion_superheavy
EX_BARRIER    = examples/example_coulomb_barrier
EX_DI         = examples/example_deep_inelastic

EXAMPLES      = $(EX_FUSION) $(EX_BARRIER) $(EX_DI)

# Phony targets
.PHONY: all test examples clean check

all: test examples

test: $(TESTS)
	@echo "=== Running all tests ==="
	@for t in $(TESTS); do echo; ./$$t || exit 1; done
	@echo ""
	@echo "=== All tests passed ==="

examples: $(EXAMPLES)
	@echo "=== Running all examples ==="
	@for e in $(EXAMPLES); do echo; ./$$e || exit 1; done

check: $(SRC_ALL)
	@echo "Checking compilation of all source files..."
	@for s in $(SRC_ALL); do \
		$(CC) $(CFLAGS) $(INC) -c $$s -o /dev/null || exit 1; \
	done
	@echo "All source files compile successfully."

# Test builds
$(TEST_CORE): tests/test_core.c $(SRC_CORE)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_CORE) $(LDFLAGS)

$(TEST_POT): tests/test_potential.c $(SRC_CORE) $(SRC_POT)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_CORE) $(SRC_POT) $(LDFLAGS)

$(TEST_XSEC): tests/test_cross_section.c $(SRC_CORE) $(SRC_POT) $(SRC_XSEC) \
              $(SRC_REACT) $(SRC_STRUCT)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_CORE) $(SRC_POT) $(SRC_XSEC) \
		$(SRC_REACT) $(SRC_STRUCT) $(LDFLAGS)

$(TEST_STRUCT): tests/test_structure.c $(SRC_CORE) $(SRC_STRUCT)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_CORE) $(SRC_STRUCT) $(LDFLAGS)

# Example builds
$(EX_FUSION): examples/example_fusion_superheavy.c $(SRC_ALL)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_ALL) $(LDFLAGS)

$(EX_BARRIER): examples/example_coulomb_barrier.c $(SRC_ALL)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_ALL) $(LDFLAGS)

$(EX_DI): examples/example_deep_inelastic.c $(SRC_ALL)
	$(CC) $(CFLAGS) $(INC) -o $@ $< $(SRC_ALL) $(LDFLAGS)

clean:
	rm -f $(TESTS) $(EXAMPLES)
	rm -f tests/*.o src/*.o

# Quick compile check (doesn't link, just verifies syntax)
syntax:
	$(CC) $(CFLAGS) $(INC) -fsyntax-only $(SRC_ALL) \
		tests/test_core.c tests/test_potential.c tests/test_cross_section.c \
		tests/test_structure.c \
		examples/example_fusion_superheavy.c \
		examples/example_coulomb_barrier.c \
		examples/example_deep_inelastic.c
