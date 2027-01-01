# Sourced in Bash before running diagnostics or leaving Conda for MPI.
if [[ -n ${CONDA_INIT_SCRIPT:-} ]]; then
    source "$CONDA_INIT_SCRIPT" || return 1
elif [[ -r "$HOME/runConda.sh" ]]; then
    source "$HOME/runConda.sh" || return 1
fi
if [[ $(type -t conda) != function ]]; then
    conda_hook=$("${CONDA_EXE:-conda}" shell.bash hook) || {
        echo "Put conda on PATH or set CONDA_INIT_SCRIPT to your Conda setup script." >&2
        return 1
    }
    eval "$conda_hook"
    unset conda_hook
fi

deactivate_for_mpi() {
    local i
    for ((i=0; i<${CONDA_DEACTIVATE_COUNT:-2}; i++)); do
        conda deactivate
    done
}
