# Makefile for mini-nuclear-reactions
CC      = gcc
CFLAGS  = -std=c99 -Wall -Wextra -Wno-unused-function -Wno-unused-parameter -O2 -g
LDFLAGS = -lm
INCDIR  = include
SRCDIR  = src

SRCS    = $(SRCDIR)/nuclear_reactions.c $(SRCDIR)/nr_kinematics.c $(SRCDIR)/nr_cross_section.c $(SRCDIR)/nr_models.c $(SRCDIR)/nr_resonance.c $(SRCDIR)/nr_astrophysics.c
OBJS    = $(SRCS:.c=.o)

.PHONY: all clean test

all: $(OBJS)

$(SRCDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

test: $(OBJS) tests/test_all.exe
	./tests/test_all.exe

tests/test_all.exe: tests/test_all.c $(OBJS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) $(LDFLAGS) -o $@

check: all test

clean:
	rm -f $(OBJS) tests/test_all.exe examples/*.exe
