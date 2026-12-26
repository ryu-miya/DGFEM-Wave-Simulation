CC = nvc
CFLAGS = -O2 -Wall
LDLIBS = -lm -lhdf5

TARGET = run
SRCS = wave.c

$(TARGET): $(SRCS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

clean:
	rm -f run

clean_all:
	rm -rf run data movie frames conv.csv

.PHONY: clean