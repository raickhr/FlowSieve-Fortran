# Gaea C6: PrgEnv-intel (Intel Classic), Cray MPICH and cray-netcdf.
# See source/Building-this-code.md for the SHiELD module setup.
FC = ftn
LD = $(FC)

FPPFLAGS = -fpp
FFLAGS = -O3 -fp-model source -traceback

# Leave PETSC_DIR unset only if ftn supplies PETSc through a loaded module.
# In-tree PETSc builds split generated modules and source headers.
ifneq ($(strip $(PETSC_DIR)),)
PETSC_PREFIX := $(PETSC_DIR)$(if $(PETSC_ARCH),/$(PETSC_ARCH))
PETSC_FFLAGS ?= -I$(PETSC_PREFIX)/include $(if $(PETSC_ARCH),-I$(PETSC_DIR)/include)
PETSC_LIBS ?= -L$(PETSC_PREFIX)/lib -Wl,-rpath,$(PETSC_PREFIX)/lib -lpetsc
endif
FFLAGS += $(PETSC_FFLAGS)
LDFLAGS = $(PETSC_LIBS)

# ftn picks up cray-netcdf automatically. Allow an explicit NetCDF-Fortran
# installation without picking up an unrelated nf-config from PATH.
ifneq ($(strip $(NF_CONFIG)),)
FFLAGS += $(shell $(NF_CONFIG) --fflags)
LDFLAGS += $(shell $(NF_CONFIG) --flibs)
endif
