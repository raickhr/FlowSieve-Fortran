# FlowSieve-Fortran: Slurm production runs on Gaea C6 and Stellar AMD

From the repository root, prepare the [four NetCDF inputs](README.md)
and [test environment](https://newcoarsegraining.readthedocs.io/en/latest/Running.html#prepare-the-runtime) once.
Build for the target machine before submitting. Both runners use the
[same suite and report checks](common/run_scripts/run_hpc_suite.sh).
Run each script once, not under an outer `srun`.

Both batch scripts request **64 tasks** by default and leave the node
count to Slurm. Add `--nodes=1` to require a single node, or change
`--ntasks` to request a different rank count. The [rank setup](../config/slurm-ranks.sh)
sets `MPI_RANKS` and `MPI_NPROCS` from `SLURM_NTASKS` (64 if unset),
overriding any values inherited from your shell.

## Gaea C6

Follow the [C6 PETSc setup](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#build-petsc-on-gaea-c6).
On the login node, run the [one-time setup](../scripts/setup_gaea_conda.sh)
from the repository root. It loads `miniforge3`, creates `mpiNetCDF`
(or installs missing dependencies into an existing environment) using
conda-forge, and checks the Python imports and `ncdump`.

```bash
./scripts/setup_gaea_conda.sh
./build_in_gaea.sh
# Inside an existing allocation:
./tests/run_all_tests_gaea.sh
# OR submit from the repository root (adjust resources and account):
sbatch --cluster c6 -A YOUR_ACCOUNT --nodes=1 --ntasks=64 --time=04:00:00 tests/run_all_tests_gaea.sh
```

The [C6 runner](run_all_tests_gaea.sh) loads the [build modules](../config/gaea-c6-env.sh) and `miniforge3`
automatically. No `~/runConda.sh` or manual activation is needed.
The report records allocated nodes and requested MPI
ranks separately; it does not assume Stellar's rank layout.

## Stellar AMD

Use **stellar-amd** for the build and submission. Run the commands below
from the repository root on a shared scratch filesystem, not on an Intel
node. If using the transfer bundle, extract it there first:

```bash
tar -xzf FlowSieve-Stellar-384-div-curl.tar.gz
cd FlowSieve-Stellar-384-div-curl
```

For a Git checkout, initialize the build tools with
`git submodule update --init --recursive` and supply the [four raw NetCDF
files](README.md). The bundle already includes these. The scripts default
to the `mpiNetCDF` environment with [test dependencies](requirements.txt)
and `ncdump`, and GCC/Open MPI PETSc at `$HOME/software/petsc_amd_openmpi`.
Export `CONDA_ENV`, `CONDA_INIT_SCRIPT`, `PETSC_DIR` or `NF_CONFIG` before
building and submitting to use different installations.

The suite regenerates all decompositions before filtering. Zero-fill velocities before differentiation, preserving the interpolated
GLORYS C faces. Do not re-mask divergence or curl before scalar filtering. The solved potentials and all
filtered fields retain their land values. Do not reuse regional decompositions
from an older build that masked φ or ψ on land.

### Build on the login node

```bash
./build_in_stellar.sh
```

The [build script](../build_in_stellar.sh) refuses to compile inside a Slurm
allocation. Both phases source the [same module and library setup](../config/stellar-amd-env.sh).
The [AMD template](../config/mkmf/flowsieve-stellar-amd.mk) uses `mpif90`,
`-O2` and `nf-config`. No tests run on the login node.

### Choose one way to run the tests

**Batch:** replace `YOUR_ACCOUNT` with your project account (see `sshare`).
Omit `-A YOUR_ACCOUNT` if your allocation does not require it.

```bash
sbatch -A YOUR_ACCOUNT tests/run_all_tests_stellar.sh
squeue -u "$USER"
```

Follow `flowsieve-JOBID.log` in the submission directory.

**Interactive:** request the allocation, then run the script **once**, not
under a second `srun`. Skip the first command if already allocated.

```bash
salloc -A YOUR_ACCOUNT --ntasks=64 --cpus-per-task=1 --mem-per-cpu=4000M --time=24:00:00
./tests/run_all_tests_stellar.sh
```

The [runner](run_all_tests_stellar.sh) uses the login-built executable
with one MPI rank per Slurm task. To reproduce the archived four-node layout,
request `--nodes=4 --ntasks=384 --ntasks-per-node=96`. It invokes only the test dispatch
target, never the build. The requested memory is for [Stellar AMD](https://researchcomputing.princeton.edu/systems/stellar).
The launchers use the [shared Conda setup](../config/conda-runtime.sh). They deactivate
twice before MPI. The filtering driver retains the absolute path to the
environment's Python interpreter so its MPI children inherit the clean
Open MPI environment.

## Optional scratch staging on either cluster

Direct runs replace case results in this tree. For an isolated run,
[stage and submit](../scripts/submit_hpc.sh) **instead** of submitting
directly. The script copies the executable, source, scripts and raw inputs
to a new directory and passes the remaining options to `sbatch`.
For Gaea it adds `--cluster c6` automatically.

```bash
export FLOWSIEVE_SCRATCH=/path/to/shared/scratch
./scripts/submit_hpc.sh stellar -A YOUR_ACCOUNT
# OR, on Gaea C6:
./scripts/submit_hpc.sh gaea -A YOUR_ACCOUNT --nodes=1 --ntasks=64 --time=04:00:00
```

Set `FLOWSIEVE_INPUT_ROOT` to the directory containing the four input case
folders if they are outside `tests/`. Both platforms require an explicit
`FLOWSIEVE_SCRATCH`, including for staging without submission.
For a source-only copy, replace the scheduler options
with `--stage-only` and build inside the printed directory on the target machine.

## Outputs

Analytical, ERA5, ROMS, MOM6 and GLORYS run sequentially. Each dataset's
Helmholtz modes precede its AtoA and CtoC filters. Fortran filters the new
potentials and, separately, U, V, divergence and vertical curl as scalars at **1,500 km**.
Check `OUTPUT/run.out` and `OUTPUT/run_filt_only_test.out` per mode. The
suite verifies 16 decomposition launches and 40 filter launches and combines
12 divergence and 12 curl comparisons in `build/tests/fortran-filter-checks.csv`
and `build/tests/fortran-curl-checks.csv`. C-grid curl uses a separate corner
pass and dual-cell areas; A-grid curl shares the center pass with divergence.

## Review a compact report on either cluster or locally

Both execution modes print the absolute path to
`build/tests/stellar-JOBID.RANDOM.zip` or `build/tests/gaea-JOBID.RANDOM.zip`.
Wait for the final `Copy` line.
The ZIP contains the suite transcript, build log when available, per-mode
Fortran and diagnostic `.out` files, input namelists, error CSVs, 57 compact
Helmholtz JPEGs, 24 filtering PNGs and two summary PNGs. Full-size Helmholtz
PNGs and NetCDF files stay on the cluster. The packer masks email addresses
and common home and scratch paths in the archived logs and namelists.
Check for site-specific paths or other identifiers before sharing a ZIP.
Do not run two suites in the same working tree simultaneously.

From the Mac repository root, substitute the actual NetID and printed path.
For Gaea, transfer the ZIP using your site's transfer service and use
the same review command with the Gaea filename.

```bash
mkdir -p build/tests
scp NETID@stellar-amd.princeton.edu:/absolute/path/to/stellar-JOBID.RANDOM.zip build/tests/
conda run -n mpiNetCDF python tests/common/python_scripts/results.py review build/tests/stellar-JOBID.RANDOM.zip
```

The [review command](common/python_scripts/results.py) checks the archive without executing its
contents or requiring MPI. It verifies the suite exit status, completion
counts per mode, all 19 PETSc convergences and finite residuals, reconstruction
and derivative statistics, filter ranks, case/grid/diameter, RMS vs maximum,
relative error percentages and image decoding. It does not presume one
filtering method is always better. The original numerical checks, including
the analytical tolerance, run on the cluster against the full fields.

On success, open the printed `reports/<run>/README.md`. The local report
contains Markdown, `helmholtz.csv`, `filtering.csv` (divergence), `curl.csv`
and figures. Generated job directories, ZIPs and raw logs stay out of Git.
See the [published four-node results](../reports/stellar-3088163/README.md)
for an example of a compact report with selected figures.
No Git commands run automatically. Use `--output ANOTHER_DIRECTORY` to
review the same archive again without replacing a report.

### Transfer full outputs from any HPC

From the run's repository root, use the [ZIP script](../zip_outputs_hpc.sh)
before another job replaces the outputs. No scheduler or cluster name is
required. Choose one command:

```bash
./zip_outputs_hpc.sh  # all OUTPUT directories, including NetCDF files
# Or include the exact compact report printed by the job:
./zip_outputs_hpc.sh build/tests/gaea-JOBID.RANDOM.zip
./zip_outputs_hpc.sh build/tests/stellar-JOBID.RANDOM.zip
```

Each run creates a fresh `build/tests/hpc-outputs.RANDOM/flowsieve-outputs.zip`.
Download it using the site's transfer service, then run
`./restore_outputs_macos.sh /local/path/to/flowsieve-outputs.zip` from the
Mac repository root. The [restore script](../restore_outputs_macos.sh)
backs up replaced files and saves any embedded report separately.
Older Stellar archives are still supported.

If the archive is accessible over SSH, set `FLOWSIEVE_TRANSFER_HOST` to
your SSH alias or `user@transfer-host` before packing. The script then
prints a restore command that downloads the archive with `scp`. It does
not transfer anything itself.

### Troubleshooting and offline tests

On a normal suite failure the job exits nonzero and still packages current-run
evidence. Check `checks.out`, `suite.out` and the last mode's logs in the ZIP.
If Slurm kills the job before packaging, use the Slurm log and the run's
`suite.out` directly. To exercise the checker without any scientific runs:

```bash
conda run -n mpiNetCDF python tests/unit_tests/test_results.py
```
