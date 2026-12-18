#=====================================================================#
# Build the Van der Pol oscillator whose damping is learned by a small
# network, with the mathematics and computation supplied by src/. The
# program states the teacher's law, the network's law, the misfit
# between their motions and the Lagrangian; calls to minimize use that
# construction to determine both motions, the adjoints, the reaction
# of the pinned weights (minus the gradient of the misfit), its
# expansion along the weights (minus the hessian) and the trained
# weights themselves.
#
# The build links the library already installed in lib/ and never
# compiles src/: run build.sh first. It is program.mk without the rule
# that updates the library, so that a build here never
# recompiles sources under change in the working tree.
#=====================================================================#

ROOT := ../..
include $(ROOT)/Makefile.in

LIB       = $(ROOT)/lib
F90FLAGS += -I$(LIB)/ -Wtarget-lifetime
LDFLAGS  += -L$(LIB)/ $(LIB)/libelgraph.a

# A program states its problem and the library solves it, so the
# program compiles at -Og while the library keeps -O3 (program.mk)
F90FLAGS := $(subst -O3,-Og,$(F90FLAGS))

MODULES  = state_families.o oscillator_models.o network_closure.o adjoint_enrichment.o
PROGRAMS = van_der_pol_neural learner_continuous_adjoint

.DEFAULT_GOAL := all
all: $(PROGRAMS)

$(PROGRAMS): %: %.o $(MODULES)
	$(F90) $< $(MODULES) -o $@ $(LDFLAGS)

$(PROGRAMS:=.o): $(MODULES)

%.o: %.f90 $(LIB)/libelgraph.a
	$(F90) $(F90FLAGS) -c $<

clean:
	@rm -f *.o *.mod *.smod $(PROGRAMS)

.SUFFIXES: .f90 .o
.PHONY: all clean
