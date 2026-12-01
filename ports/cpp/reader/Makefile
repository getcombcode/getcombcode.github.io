CXX ?= c++
CC ?= cc
CXXFLAGS ?= -O2 -ffp-contract=off -std=c++17 -Wall -Wextra
CFLAGS ?= -O2 -ffp-contract=off -std=gnu11 -Wall -Wextra

# Prism reader: the proven C11 core (same sources as the C port, verified
# bit-exact against the live JS reader), compiled as C, wrapped by prism_reader.hpp.
CORE = prism_foundations.o prism_jsmath.o prism_detect.o prism_image.o prism_classify.o \
       prism_decode.o prism_mix.o prism_read.o prism_distfit.o prism_chain.o

all: libprism_reader.a cli

%.o: %.c
	$(CC) $(CFLAGS) -c $<

prism_reader_wrap.o: prism_reader_wrap.cpp prism_reader.hpp ../prism.hpp prism_reader.h prism_chain.h
	$(CXX) $(CXXFLAGS) -c prism_reader_wrap.cpp

libprism_reader.a: $(CORE) prism_reader_wrap.o
	ar rcs $@ $^

cli: cli.cpp libprism_reader.a
	$(CXX) $(CXXFLAGS) -o $@ cli.cpp libprism_reader.a

clean:
	rm -f *.o *.a cli

.PHONY: all clean
