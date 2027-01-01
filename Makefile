MKMF_BUILD_DIR ?= build/FlowSieve_Fortran
TARGET ?= FlowSieve_Fortran
CPPDEFS ?=
MKMF_TEMPLATE ?= config/mkmf/flowsieve-$(if $(filter Darwin,$(shell uname -s)),macos,intel).mk
FILTER_REFERENCE = build/tests/reference/filter_reference
PRODUCTION_CASES = tests/Analytical/Production tests/ERA5_test tests/ROMS_test tests/MOM6_test tests/GLORYS_test
TEST_PYTHON = conda run --no-capture-output -n "$${CONDA_ENV:-mpiNetCDF}" "$${PYTHON:-python}"
FILTER_PYTHON = MPIEXEC_PATH="$${MPIEXEC_PATH:-$$(command -v mpirun)}" $(TEST_PYTHON)

export MKMF LIST_PATHS CPPDEFS MKMF_TEMPLATE

.PHONY: all configure clean test interpolation-test cgrid-test analytical-full-sphere-test filtering-test filtering-saved-test \
	filtering-methods-test filtering-methods-plots filtering-production-test production-test

all: configure
	$(MAKE) -C $(MKMF_BUILD_DIR) $(TARGET)

configure:
	./scripts/generate_makefile.sh

clean:
	rm -f $(MKMF_BUILD_DIR)/Makefile \
	      $(MKMF_BUILD_DIR)/path_names \
	      $(MKMF_BUILD_DIR)/.cppdefs \
	      $(MKMF_BUILD_DIR)/.*.cppdefs \
	      $(MKMF_BUILD_DIR)/*.o \
	      $(MKMF_BUILD_DIR)/*.mod \
	      $(MKMF_BUILD_DIR)/$(TARGET)

test: interpolation-test cgrid-test analytical-full-sphere-test filtering-test

# Use the production compiler wrapper for standalone numerical checks.
ifneq ($(filter test interpolation-test filtering-test filtering-saved-test filtering-methods-test $(FILTER_REFERENCE),$(MAKECMDGOALS)),)
include $(MKMF_TEMPLATE)
endif

interpolation-test:
	mkdir -p build/tests/interpolation
	cd build/tests/interpolation && $(FC) $(FFLAGS) ../../../src/kinds.F90 ../../../src/interpolation.F90 \
	    ../../../tests/unit_tests/helmholtz_interpolation.F90 -o test_interpolation && ./test_interpolation

cgrid-test:
	./tests/Analytical/Standalone/run_scripts/run_test.sh

analytical-full-sphere-test:
	./tests/Analytical/Production/run_scripts/run_helmholtz_decomp_test.sh $(if $(GRID_TYPE),,--all)

# As with analytical-full-sphere-test, build the MPI executable first.
$(FILTER_REFERENCE): src/kinds.F90 src/constants.F90 tests/unit_tests/filter_reference.F90
	mkdir -p $(@D)
	cd $(@D) && $(FC) $(FFLAGS) $(addprefix ../../../,$^) -o $(@F)

filtering-test: $(FILTER_REFERENCE)
	$(FILTER_PYTHON) tests/common/python_scripts/test_filtering.py

# The filtering-only target never regenerates the saved potentials.
production-test filtering-production-test:
	@set -e; for case_dir in $(PRODUCTION_CASES); do \
	    $(if $(filter production-test,$@),echo "==> $$case_dir: Helmholtz"; "$$case_dir/run_scripts/run_helmholtz_decomp_test.sh" --all;) \
	    echo "==> $$case_dir: Fortran filtering (potentials and scalar components)"; \
	    "$$case_dir/run_scripts/run_filtering_test.sh" --all; \
	done

filtering-saved-test: $(FILTER_REFERENCE)
	$(FILTER_PYTHON) tests/common/python_scripts/saved_commutation.py \
	    --cases $(or $(CASES),analytical era5) --length $(or $(LENGTH_KM),1600) \
	    --transition $(or $(TRANSITION),auto) --factor $(or $(TRANSITION_FACTOR),1) --km $(or $(TRANSITION_KM),10)

filtering-methods-test: $(FILTER_REFERENCE)
	$(FILTER_PYTHON) tests/common/python_scripts/compare_methods.py \
	    $(if $(filter 1,$(REUSE)),--reuse) $(if $(LENGTH_KM),--length $(LENGTH_KM))
	$(MAKE) filtering-methods-plots

filtering-methods-plots:
	$(TEST_PYTHON) tests/common/python_scripts/plot_methods.py $(if $(LENGTH_KM),--length $(LENGTH_KM))
