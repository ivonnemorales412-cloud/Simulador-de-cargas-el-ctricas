CC      = gcc
CFLAGS  = -O2 -Wall -Wextra
all: simulador
simulador: simulador.c
	$(CC) $(CFLAGS) -o simulador simulador.c -lm
casos: simulador
	./simulador --caso 1 && ./simulador --caso 2 && ./simulador --caso 3
clean:
	rm -f simulador simulador.exe caso*.svg fuerzas_*.svg campo.svg
