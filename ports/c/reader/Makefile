CC ?= cc
# -ffp-contract=off keeps floating point bit-identical to the JavaScript reader.
CFLAGS ?= -O2 -ffp-contract=off -std=gnu11 -Wall

SRC = prism_foundations.c prism_jsmath.c prism_detect.c prism_image.c prism_classify.c \
      prism_decode.c prism_mix.c prism_read.c prism_distfit.c prism_chain.c

all: cli

cli: $(SRC) cli.c
	$(CC) $(CFLAGS) -I. -o $@ cli.c $(SRC) -lm

clean:
	rm -f cli

.PHONY: all clean
