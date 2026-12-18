# Build the dzmeth compiled core.  Requires a C99 compiler and zlib.
CC      ?= cc
CFLAGS  ?= -O2 -g
CFLAGS  += -std=c99 -Wall -Wextra -Wno-unused-parameter
LDLIBS  += -lz
OUTDIR  ?= ../build

all: $(OUTDIR)/dzmeth-bscall

$(OUTDIR)/dzmeth-bscall: dzmeth_bscall.c
	mkdir -p $(OUTDIR)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f $(OUTDIR)/dzmeth-bscall

.PHONY: all clean
