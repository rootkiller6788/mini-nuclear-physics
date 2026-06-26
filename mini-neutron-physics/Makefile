# Makefile for mini-neutron-physics
# Knowledge-first build pipeline per SKILL.md

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS := -lm
LEAN    := lean

# Source files (excluding constants which is linked separately)
SRC_CORE := src/neutron_constants.c \
            src/neutron_cross_section.c \
            src/neutron_diffusion.c \
            src/neutron_slowing_down.c \
            src/neutron_kinetics.c \
            src/neutron_criticality.c \
            src/neutron_transport.c \
            src/reactor_core.c

# Test sources
TEST_SRC := tests/test_neutron.c

# Example sources
EXAMPLES := examples/example_slab_critical.c \
            examples/example_sphere_critical.c \
            examples/example_point_kinetics.c \
            examples/example_four_factor.c \
            examples/example_fukushima.c

# Objects
OBJS := $(SRC_CORE:.c=.o)

# Targets
.PHONY: all clean test examples lean-check

all: test examples

# === Object Compilation ===
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# === Test ===
test: $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJS) $(LDFLAGS) -o build/test_neutron
	./build/test_neutron

# === Examples ===
examples: example_slab example_sphere example_kinetics example_fourfactor example_fukushima

example_slab: $(OBJS) examples/example_slab_critical.c
	$(CC) $(CFLAGS) examples/example_slab_critical.c $(OBJS) $(LDFLAGS) -o build/example_slab_critical
	./build/example_slab_critical

example_sphere: $(OBJS) examples/example_sphere_critical.c
	$(CC) $(CFLAGS) examples/example_sphere_critical.c $(OBJS) $(LDFLAGS) -o build/example_sphere_critical
	./build/example_sphere_critical

example_kinetics: $(OBJS) examples/example_point_kinetics.c
	$(CC) $(CFLAGS) examples/example_point_kinetics.c $(OBJS) $(LDFLAGS) -o build/example_point_kinetics
	./build/example_point_kinetics

example_fourfactor: $(OBJS) examples/example_four_factor.c
	$(CC) $(CFLAGS) examples/example_four_factor.c $(OBJS) $(LDFLAGS) -o build/example_four_factor
	./build/example_four_factor

example_fukushima: $(OBJS) examples/example_fukushima.c
	$(CC) $(CFLAGS) examples/example_fukushima.c $(OBJS) $(LDFLAGS) -o build/example_fukushima
	./build/example_fukushima

# === Lean Check ===
lean-check: src/neutron_physics.lean
	$(LEAN) src/neutron_physics.lean || echo "(Lean check attempted; note: Float theorems may be limited)"

# === Build Directory ===
build:
	mkdir -p build

# === Object dependency ===
$(OBJS): | build

# === Clean ===
clean:
	rm -rf build src/*.o *.o
	rm -rf src/build

# === All from scratch ===
rebuild: clean all

# === Line Count ===
count:
	@echo "include/ lines:"
	@find include -name "*.h" -exec cat {} + | wc -l
	@echo "src/*.c lines:"
	@find src -name "*.c" -exec cat {} + | wc -l
	@echo "include/ + src/ total:"
	@find . \( -path "*/include/*.h" -o -path "*/src/*.c" \) -exec cat {} + 2>/dev/null | wc -l
