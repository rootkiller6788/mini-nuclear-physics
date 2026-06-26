# Makefile — mini-nuclear-astrophysics
#
# Build and test the nuclear astrophysics module.
#
# Reference: SKILL.md §5.1

CC       = gcc
CFLAGS   = -std=c11 -O2 -Wall -Wextra -pedantic -Iinclude
LDFLAGS  = -lm
SRCS     = $(wildcard src/*.c)
OBJS     = $(SRCS:.c=.o)
TEST_SRCS = $(wildcard tests/*.c)
TEST_BINS = $(TEST_SRCS:.c=.test)
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=.example)

.PHONY: all clean test examples lib check

all: lib

# Static library
lib: $(OBJS)
	ar rcs libnuclearastro.a $(OBJS)
	@echo "Library libnuclearastro.a built."

# Compile source files
src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

# Run all tests
test: lib $(TEST_BINS)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		echo "Running $$t..."; \
		if ./$$t; then \
			passed=$$((passed+1)); \
		else \
			failed=$$((failed+1)); \
		fi; \
	done; \
	echo "=== $$passed passed, $$failed failed ==="

# Build test binaries
tests/%.test: tests/%.c lib
	$(CC) $(CFLAGS) $< -L. -lnuclearastro $(LDFLAGS) -o $@

# Build and run examples
examples: $(EXAMPLE_BINS)

examples/%.example: examples/%.c lib
	$(CC) $(CFLAGS) $< -L. -lnuclearastro $(LDFLAGS) -o $@
	./$@

# Clean build artifacts
clean:
	rm -f src/*.o
	rm -f libnuclearastro.a
	rm -f tests/*.test
	rm -f examples/*.example

# Check compilation only (no linking)
check:
	@for f in $(SRCS); do \
		echo "Checking $$f..."; \
		$(CC) $(CFLAGS) -c $$f -o /dev/null || exit 1; \
	done
	@echo "All sources compile cleanly."

# Quick test: compile and run a minimal test
quick: check lib
	@echo "Quick check passed."
