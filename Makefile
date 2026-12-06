SUFFIX = .f90

FC     = gfortran
FFLAGS = -O2
DEBUG = -DDEBUG

BLAS   = -lblas
LAPACK = -llapack
LIBS   = $(LAPACK) $(BLAS)

SOURCE = const.o
SOURCE += utilities.o
SOURCE += chemical.o
SOURCE += vector.o
SOURCE += solver.o
SOURCE += algebra.o
SOURCE += pal.o

SOURCE += green.o
SOURCE += fc.o
SOURCE += kpt.o

SOURCE += poscar.o
SOURCE += bz.o

SOURCE += setup.o

SOURCE += dynmat.o
SOURCE += surf.o
SOURCE += band.o

SOURCE += berry.o
SOURCE += density.o
#SOURCE += chern.o
#SOURCE += wanniercenter.o

SOURCE += chirality.o

xphonon3.2: $(SOURCE) main.o
	@$(FC) $(FFLAGS) -o $@ $^ $(LIBS)
	@echo "Linking ..."
	@echo "Executable is $@"
	@cp $@ ~/bin/.


charge: $(SOURCE) charge.o
	@$(FC) $(FFLAGS) -o $@ $^ $(LIBS)
	@echo "Linking ..."
	@echo "Executable is $@"

debug: $(SOURCE) main.o
	@$(FC) $(FFLAGS) -o $@ $^ $(LIBS) $(DEBUG)
	@echo "Linking ..."
	@echo "Executable is $@"

%.o:%$(SUFFIX)
	@$(FC) $(FFLAGS) -c $<
	@echo "Compiling $^ ..."

clean:
	rm -f *.o *.mod; touch *$(SUFFIX)


