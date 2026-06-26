# Makefile for mini-hadron-structure
# C implementation of hadron structure physics
#
# Targets:
#   make          — build library and all examples
#   make test     — build and run all tests
#   make clean    — remove build artifacts
#   make lean     — check Lean formalization (requires lake)

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

# Source files
SRC = src/hadron.c \
      src/quark_model.c \
      src/qcd_potentials.c \
      src/hadron_structure.c \
      src/bag_model.c \
      src/chiral_symmetry.c

OBJ = $(SRC:.c=.o)
LIB = libhadron.a

# Test files
TEST_SRC = tests/test_hadron.c
TEST_EXE = test_hadron

# Example files
EXAMPLE_SRC = examples/example_quarkonium.c \
              examples/example_bag_model.c \
              examples/example_chiral.c

EXAMPLE_EXE = $(EXAMPLE_SRC:.c=.exe)

.PHONY: all test clean lean examples

all: $(LIB) examples

$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Test
$(TEST_EXE): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lhadron $(LDFLAGS) -o $@

test: $(TEST_EXE)
	./$(TEST_EXE)

# Examples
examples: $(EXAMPLE_EXE)

examples/example_quarkonium.exe: examples/example_quarkonium.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lhadron $(LDFLAGS) -o $@

examples/example_bag_model.exe: examples/example_bag_model.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lhadron $(LDFLAGS) -o $@

examples/example_chiral.exe: examples/example_chiral.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lhadron $(LDFLAGS) -o $@

# Lean check
lean:
	@echo "Lean 4 formalization: src/hadron.lean"
	@echo "Run 'lake build' in the Lean project to verify."
	@test -f src/hadron.lean && echo "Lean file exists." || echo "Lean file MISSING."

# Clean
clean:
	rm -f $(OBJ) $(LIB) $(TEST_EXE) $(EXAMPLE_EXE)

# Line count
count:
	@echo "include/ lines:"
	@cat include/*.h | wc -l
	@echo "src/ lines (C only):"
	@cat src/*.c | wc -l
	@echo "Total include/ + src/:"
	@cat include/*.h src/*.c | wc -l
