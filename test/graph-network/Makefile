#=====================================================================#
# The laws of a network: its members, its forms and its training.
#=====================================================================#

MODULES  =
PROGRAMS = run

include ../../program.mk

run.o: test.f90 $(LIB)/libelgraph.a variant.stamp
	$(F90) $(F90FLAGS) -c test.f90 -o $@
