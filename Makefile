CC = gcc
CFLAGS = -Wall -Wextra -O2
TARGET = main
SRCS = main.c finite_field_arithmetic.c
HEADERS = finite_field_arithmetic.h

.PHONY: all run clean

all: $(TARGET)

$(TARGET): $(SRCS) $(HEADERS)
	$(CC) $(CFLAGS) $(SRCS) -o $(TARGET)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET)