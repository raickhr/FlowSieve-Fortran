FC = mpif90
LD = mpif90

FFLAGS = -O2 -ffree-line-length-none

PETSC_DIR ?= $(HOME)/software/petsc_amd_openmpi
NF_CONFIG ?= nf-config

CPPFLAGS = -cpp
FFLAGS += $(shell $(NF_CONFIG) --fflags) -I$(PETSC_DIR)/include
LDFLAGS = -L$(PETSC_DIR)/lib -lpetsc $(shell $(NF_CONFIG) --flibs)
