FC ?= gfortran
FFLAGS ?= -O2 -Wall -Wextra -ffree-line-length-none -fopenmp
TARGET = planefk_all

all: $(TARGET)

$(TARGET): planefk_all.f90
	$(FC) $(FFLAGS) -o $@ $<

clean:
	rm -f $(TARGET) *.o *.mod
