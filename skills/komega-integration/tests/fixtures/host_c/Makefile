CC = cc
CFLAGS = -O2 -Wall

spinchain: main.o hamiltonian.o
	$(CC) $(CFLAGS) -o $@ main.o hamiltonian.o -lm

main.o: main.c hamiltonian.h
hamiltonian.o: hamiltonian.c hamiltonian.h

.c.o:
	$(CC) $(CFLAGS) -c $<

clean:
	rm -f spinchain *.o

.PHONY: clean
