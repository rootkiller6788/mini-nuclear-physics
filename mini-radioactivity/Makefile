# Makefile — mini-radioactivity
# =============================
# Reference: MIT 22.101 / Krane Ch.6-8

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS := -lm

SRCDIR  := src
INCDIR  := include
TSTDIR  := tests
EXADIR  := examples
DEMDIR  := demos
BENDIR  := benches
BLDDIR  := build

SRCS    := $(wildcard $(SRCDIR)/*.c)
OBJS    := $(patsubst $(SRCDIR)/%.c,$(BLDDIR)/%.o,$(SRCS))
TESTS   := $(wildcard $(TSTDIR)/*.c)
TESTBIN := $(patsubst $(TSTDIR)/%.c,$(BLDDIR)/test_%,$(TESTS))
EXAMPLES:= $(wildcard $(EXADIR)/*.c)
EXABIN  := $(patsubst $(EXADIR)/%.c,$(BLDDIR)/example_%,$(EXAMPLES))

.PHONY: all clean test examples demos benches

all: $(OBJS)
	@echo "All object files built: $(words $(OBJS)) files in $(BLDDIR)/"

$(BLDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/*.h | $(BLDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BLDDIR)/test_%: $(TSTDIR)/%.c $(OBJS) | $(BLDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BLDDIR)/example_%: $(EXADIR)/%.c $(OBJS) | $(BLDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BLDDIR):
	mkdir -p $(BLDDIR)

test: $(TESTBIN)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TESTBIN); do \
		echo "--- $$(basename $$t) ---"; \
		if ./$$t; then passed=$$((passed+1)); \
		else failed=$$((failed+1)); fi; \
	done; \
	echo "=== Results: $$passed passed, $$failed failed ==="; \
	[ $$failed -eq 0 ] || exit 1

examples: $(EXABIN)
	@echo "=== Running Examples ==="
	@for e in $(EXABIN); do echo "--- $$(basename $$e) ---"; ./$$e; done

demos: examples
	@echo "Demos use the same executables as examples"

benches: all
	@echo "=== Benchmarks ==="
	@for f in $(BENDIR)/*.c; do \
		if [ -f "$$f" ]; then \
			bin=$(BLDDIR)/bench_$$(basename $$f .c); \
			$(CC) $(CFLAGS) -O3 "$$f" $(OBJS) -o $$bin $(LDFLAGS) && \
			./$$bin; \
		fi; \
	done

clean:
	rm -rf $(BLDDIR)

help:
	@echo "make all      - Build all object files"
	@echo "make test     - Build and run all tests"
	@echo "make examples - Build and run examples"
	@echo "make clean    - Remove build artifacts"
