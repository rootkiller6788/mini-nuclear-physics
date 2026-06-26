# mini-nuclear-structure Makefile
# MIT 22.101 / Krane / Wong — Nuclear Structure

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/nuclear_structure.c \
      src/shell_model.c \
      src/collective_model.c \
      src/nuclear_shapes.c

OBJ = $(SRC:.c=.o)

TEST = tests/test_all.c
TEST_BIN = test_all

EXAMPLES = examples/example_shell_closure \
           examples/example_rotational_band \
           examples/example_density_profile

.PHONY: all clean test examples

all: libnuclear.a

libnuclear.a: $(OBJ)
	ar rcs $@ $(OBJ)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# --- Test ---
test: $(SRC) $(TEST)
	$(CC) $(CFLAGS) $(TEST) $(SRC) $(LDFLAGS) -o $(TEST_BIN)
	./$(TEST_BIN)

# --- Examples ---
examples: $(EXAMPLES)

examples/example_shell_closure: examples/example_shell_closure.c $(SRC)
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

examples/example_rotational_band: examples/example_rotational_band.c $(SRC)
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

examples/example_density_profile: examples/example_density_profile.c $(SRC)
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

clean:
	rm -f $(OBJ) libnuclear.a $(TEST_BIN) $(EXAMPLES)
