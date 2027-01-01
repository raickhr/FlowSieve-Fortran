# mkmf template for FlowSieve Fortran on macOS with Homebrew GNU Fortran,
# Open MPI, NetCDF-Fortran, and PETSc.
#
# Override these variables when Homebrew is installed in a non-default
# location, for example:
#   make MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk \
#        PETSC_DIR=/custom/petsc NF_CONFIG=/custom/bin/nf-config

FC = mpifort
LD = mpifort

ifndef HOMEBREW_PREFIX
HOMEBREW_PREFIX := $(shell brew --prefix)
ifeq ($(strip $(HOMEBREW_PREFIX)),)
$(error Put brew on PATH or set HOMEBREW_PREFIX)
endif
endif
PETSC_DIR ?= $(HOMEBREW_PREFIX)/opt/petsc
NF_CONFIG ?= $(HOMEBREW_PREFIX)/bin/nf-config
NC_CONFIG ?= $(HOMEBREW_PREFIX)/bin/nc-config
HDF5_MPI_DIR ?= $(HOMEBREW_PREFIX)/opt/hdf5-mpi

CPPFLAGS = -cpp
FFLAGS = $(OPTFLAGS) $(shell $(NF_CONFIG) --fflags) -I$(PETSC_DIR)/include
LDFLAGS = -L$(PETSC_DIR)/lib -lpetsc $(shell $(NF_CONFIG) --flibs) \
          -L$(shell $(NC_CONFIG) --prefix)/lib
# PETSc's HDF5 Fortran libraries can refer to their helper dylibs via @rpath.
ifneq ($(wildcard $(HDF5_MPI_DIR)/lib),)
LDFLAGS += -L$(HDF5_MPI_DIR)/lib
endif
