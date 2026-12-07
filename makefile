# Makefile


FC     = gfortran
FFLAGS = -std=f2018 -fimplicit-none -fcoarray=single -fdefault-real-8 -Wsurprising
ifeq ($(BUILD),release)
FFLAGS += -O3 -ffp-contract=off -fbacktrace
else
FFLAGS += -fbounds-check -fbacktrace -g3 -O0 -finit-real=nan
endif
FFLAGS += -Werror=line-truncation

OBJS = typy.o smartarray.o globals.o core_tools.o debug_tools.o readtools.o printtools.o tools.o \
     model_config.o material_config.o hydrofnc.o gmsh_mesh.o hydrotools.o routing_revised.o discharge_output.o solver_revised.o hydroprint.o \
     terrain_dem.o nour_revised.o

TARGET = nour_model
ifeq ($(OS),Windows_NT)
TARGET := $(TARGET).exe
endif

all: $(TARGET)

mesh_experiment: $(filter-out nour_revised.o,$(OBJS)) examples/mesh_optimization/mesh_experiment.f90
	$(FC) $(FFLAGS) -o $@ $^

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $(TARGET) $(OBJS)

typy.o: src/typy.f90
	$(FC) $(FFLAGS) -c src/typy.f90
	
smartarray.o: typy.o src/smartarray.f90
	$(FC) $(FFLAGS) -c src/smartarray.f90
	
globals.o: src/globals.f90 typy.o smartarray.o
	$(FC) $(FFLAGS) -c src/globals.f90

core_tools.o: src/core_tools.f90 typy.o globals.o
	$(FC) $(FFLAGS) -c src/core_tools.f90

debug_tools.o: src/debug_tools.f90 typy.o globals.o core_tools.o
	$(FC) $(FFLAGS) -c src/debug_tools.f90

readtools.o: src/readtools.f90 typy.o globals.o core_tools.o smartarray.o debug_tools.o
	$(FC) $(FFLAGS) -c src/readtools.f90

printtools.o: src/printtools.f90 typy.o globals.o core_tools.o debug_tools.o
	$(FC) $(FFLAGS) -c src/printtools.f90



tools.o: src/tools.f90 typy.o globals.o 
	$(FC) $(FFLAGS) -c src/tools.f90

gmsh_mesh.o: src/gmsh_mesh.f90 typy.o globals.o
	$(FC) $(FFLAGS) -c src/gmsh_mesh.f90

hydrotools.o: src/hydrotools.f90 typy.o globals.o tools.o readtools.o hydrofnc.o gmsh_mesh.o model_config.o
	$(FC) $(FFLAGS) -c src/hydrotools.f90

hydrofnc.o: src/hydrofnc.f90 typy.o globals.o 
	$(FC) $(FFLAGS) -c src/hydrofnc.f90

material_config.o: src/material_config.f90 typy.o globals.o readtools.o
	$(FC) $(FFLAGS) -c src/material_config.f90

model_config.o: src/model_config.f90 typy.o readtools.o
	$(FC) $(FFLAGS) -c src/model_config.f90

routing_revised.o: src/routing_revised.f90 typy.o globals.o hydrotools.o hydrofnc.o tools.o readtools.o
	$(FC) $(FFLAGS) -c src/routing_revised.f90

discharge_output.o: src/discharge_output.f90 typy.o globals.o model_config.o routing_revised.o
	$(FC) $(FFLAGS) -c src/discharge_output.f90

solver_revised.o: src/solver_revised.f90 typy.o globals.o tools.o hydrotools.o hydrofnc.o routing_revised.o printtools.o discharge_output.o
	$(FC) $(FFLAGS) -c src/solver_revised.f90

hydroprint.o: src/hydroprint.f90 typy.o globals.o tools.o hydrotools.o hydrofnc.o routing_revised.o solver_revised.o
	$(FC) $(FFLAGS) -c src/hydroprint.f90

terrain_dem.o: src/terrain_dem.f90 typy.o globals.o readtools.o
	$(FC) $(FFLAGS) -c src/terrain_dem.f90

nour_revised.o: src/nour_revised.f90 typy.o globals.o tools.o hydrofnc.o routing_revised.o hydrotools.o hydroprint.o solver_revised.o material_config.o model_config.o terrain_dem.o
	$(FC) $(FFLAGS) -c src/nour_revised.f90

clean:
ifeq ($(OS),Windows_NT)
	cmd /c del /Q *.o *.mod $(TARGET)
else
	rm -f *.o *.mod $(TARGET)
endif

.PHONY: all clean run

run: $(TARGET)
	@echo "Running $(TARGET)..."
	@./$(TARGET)
