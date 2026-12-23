FC = gfortran
MPIC = mpifort
FFLAGS = -O3
LDLIBS = -llapack -lblas

MC_BUILD = monte-carlo/build
PROP_BUILD = propagators/build
OPERATORS_BUILD = operators/build
MPI_BUILD = mpi/build
MAIN_BUILD = build

PARAMETERS = $(MC_BUILD)/matrix-glueball-3d-parameters.o
ELEMENTARY = $(MC_BUILD)/elementary_functions.o
LINALG = $(MC_BUILD)/linalg.o
RANLUX = $(MC_BUILD)/ranlux.o
LATTICE = $(MC_BUILD)/lattice.o
MONTE_CARLO = $(MC_BUILD)/monte_carlo.o
STAGGERED = $(PROP_BUILD)/staggered_fermion.o
MPI_PROCEDURES = $(MPI_BUILD)/mpi_procedures.o
OPERATOR_MODULES = $(OPERATORS_BUILD)/D4_loops.o \
	$(OPERATORS_BUILD)/annulus_class.o \
	$(OPERATORS_BUILD)/D4_states.o
MODULE_OBJECTS = $(PARAMETERS) $(ELEMENTARY) $(LINALG) $(RANLUX) \
	$(LATTICE) $(MONTE_CARLO) $(STAGGERED) $(MPI_PROCEDURES) $(OPERATOR_MODULES)
SCALAR_MODULE_OBJECTS = $(PARAMETERS) $(ELEMENTARY) $(LINALG) $(RANLUX) \
	$(LATTICE) $(MONTE_CARLO) $(STAGGERED) $(OPERATORS_BUILD)/D4_loops.o

.PHONY: all modules loop_selection main analysis clean

all: loop_selection main analysis

modules: $(MODULE_OBJECTS)

loop_selection: $(OPERATORS_BUILD)/loop_selection.o $(SCALAR_MODULE_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $^ $(LDLIBS)

main: $(MAIN_BUILD)/main.o $(MODULE_OBJECTS)
	$(MPIC) $(FFLAGS) -o $@ $^ $(LDLIBS)

analysis: $(MAIN_BUILD)/analysis.o $(ELEMENTARY) $(LINALG)
	$(FC) $(FFLAGS) -o $@ $^ $(LDLIBS)

$(MC_BUILD) $(PROP_BUILD) $(OPERATORS_BUILD) $(MPI_BUILD) $(MAIN_BUILD):
	mkdir -p $@

$(PARAMETERS): monte-carlo/matrix-glueball-3d-parameters.f90 | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(ELEMENTARY): monte-carlo/elementary_functions.f90 $(PARAMETERS) | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(LINALG): monte-carlo/linalg.f90 | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(RANLUX): monte-carlo/ranlux.f90 | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(LATTICE): monte-carlo/lattice.f90 $(PARAMETERS) $(ELEMENTARY) | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(MONTE_CARLO): monte-carlo/monte_carlo.f90 $(PARAMETERS) $(LINALG) $(RANLUX) $(LATTICE) | $(MC_BUILD)
	$(MPIC) $(FFLAGS) -J$(MC_BUILD) -I$(MC_BUILD) -c $< -o $@

$(STAGGERED): propagators/staggered_fermion.f90 $(PARAMETERS) $(LINALG) $(LATTICE) | $(PROP_BUILD)
	$(MPIC) $(FFLAGS) -J$(PROP_BUILD) -I$(PROP_BUILD) -I$(MC_BUILD) -c $< -o $@

$(MPI_PROCEDURES): mpi/mpi_procedures.f90 $(PARAMETERS) | $(MPI_BUILD)
	$(MPIC) $(FFLAGS) -J$(MPI_BUILD) -I$(MPI_BUILD) -I$(MC_BUILD) -c $< -o $@

$(OPERATORS_BUILD)/D4_loops.o: operators/D4_loops.f90 $(PARAMETERS) $(ELEMENTARY) $(LINALG) $(RANLUX) $(LATTICE) | $(OPERATORS_BUILD)
	$(MPIC) $(FFLAGS) -J$(OPERATORS_BUILD) -I$(OPERATORS_BUILD) -I$(MC_BUILD) -c $< -o $@

$(OPERATORS_BUILD)/annulus_class.o: operators/annulus_class.f90 $(PARAMETERS) $(LINALG) $(LATTICE) | $(OPERATORS_BUILD)
	$(MPIC) $(FFLAGS) -J$(OPERATORS_BUILD) -I$(OPERATORS_BUILD) -I$(MC_BUILD) -c $< -o $@

$(OPERATORS_BUILD)/D4_states.o: operators/D4_states.f90 $(MPI_PROCEDURES) $(PARAMETERS) $(ELEMENTARY) $(OPERATORS_BUILD)/D4_loops.o | $(OPERATORS_BUILD)
	$(MPIC) $(FFLAGS) -J$(OPERATORS_BUILD) -I$(OPERATORS_BUILD) -I$(MPI_BUILD) -I$(MC_BUILD) -c $< -o $@

$(OPERATORS_BUILD)/loop_selection.o: operators/loop_selection.f90 $(MODULE_OBJECTS) | $(MAIN_BUILD)
	$(FC) $(FFLAGS) -J$(MAIN_BUILD) -I$(MAIN_BUILD) -I$(MC_BUILD) -I$(PROP_BUILD) -I$(OPERATORS_BUILD) -c $< -o $@

$(MAIN_BUILD)/main.o: main.f90 $(MODULE_OBJECTS) | $(MAIN_BUILD)
	$(MPIC) $(FFLAGS) -J$(MAIN_BUILD) -I$(MAIN_BUILD) -I$(MC_BUILD) -I$(PROP_BUILD) -I$(OPERATORS_BUILD) -I$(MPI_BUILD) -c $< -o $@

$(MAIN_BUILD)/analysis.o: analysis.f90 $(ELEMENTARY) $(LINALG) | $(MAIN_BUILD)
	$(FC) $(FFLAGS) -J$(MAIN_BUILD) -I$(MAIN_BUILD) -I$(MC_BUILD) -c $< -o $@

clean:
	rm -rf $(MC_BUILD) $(PROP_BUILD) $(OPERATORS_BUILD) $(MPI_BUILD) $(MAIN_BUILD) main analysis
