# Makefile para biblioteca ltFP
# Autor: Luiz Tiago Wilcke

CC = gcc
CFLAGS = -Wall -Wextra -O3 -fPIC -std=c99
LDFLAGS = -shared -lm

TARGET = libltFP.so
OBJS = ltFP.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^

ltFP.o: ltFP.c ltFP.h
	$(CC) $(CFLAGS) -c ltFP.c

clean:
	rm -f $(OBJS) $(TARGET)

install:
	cp $(TARGET) /usr/local/lib/
	cp ltFP.h /usr/local/include/
	ldconfig

.PHONY: all clean install
