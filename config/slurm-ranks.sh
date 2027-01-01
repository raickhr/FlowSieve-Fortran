# Use one MPI rank per Slurm task. The case scripts read MPI_NPROCS.
export MPI_RANKS="${SLURM_NTASKS:-64}"
if [[ ! $MPI_RANKS =~ ^[1-9][0-9]*$ ]]; then
    echo "SLURM_NTASKS must be a positive integer." >&2
    return 1
fi
export MPI_NPROCS="$MPI_RANKS"
