# Makefile for mini-nuclear-energy
# Nuclear Energy Engineering module
# MIT 22.101 / Todreas & Kazimi

CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/fission.c \
      src/neutron_diffusion.c \
      src/reactor_kinetics.c \
      src/fuel_cycle.c \
      src/thermal_feedback.c \
      src/decay_heat.c \
      src/xenon_transient.c \
      src/reactor_core.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_all.c

.PHONY: all clean test examples check

all: libnuclear.a

libnuclear.a: $(OBJ)
	ar rcs $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: libnuclear.a tests/test_all.c
	$(CC) $(CFLAGS) tests/test_all.c -L. -lnuclear -lm -o tests/test_runner
	./tests/test_runner

examples: libnuclear.a
	$(CC) $(CFLAGS) examples/example_fission.c src/fission.c -lm -o examples/example_fission
	$(CC) $(CFLAGS) examples/example_diffusion.c src/neutron_diffusion.c src/fission.c -lm -o examples/example_diffusion
	$(CC) $(CFLAGS) examples/example_kinetics.c src/reactor_kinetics.c src/xenon_transient.c src/fission.c -lm -o examples/example_kinetics
	$(CC) $(CFLAGS) examples/example_fuel_cycle.c src/fuel_cycle.c src/thermal_feedback.c src/decay_heat.c src/reactor_core.c src/fission.c -lm -o examples/example_fuel_cycle

clean:
	rm -f src/*.o libnuclear.a tests/test_runner examples/example_*

check: test
	@echo "All tests passed."
