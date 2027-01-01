FC = gfortran
FFLAGS = -O2 -Wall

ring: ring_ham.o main.o
	$(FC) $(FFLAGS) -o $@ ring_ham.o main.o

ring_ham.o: ring_ham.f90
	$(FC) $(FFLAGS) -c ring_ham.f90

main.o: main.f90 ring_ham.o
	$(FC) $(FFLAGS) -c main.f90

clean:
	rm -f ring *.o *.mod

.PHONY: clean
