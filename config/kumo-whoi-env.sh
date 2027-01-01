# Shared by Kumo builds and production runs. A preloaded Intel stack also works.
KUMO_NETCDF_DIR=${KUMO_NETCDF_DIR:-"$HOME/myLibraries/netcdf_intel"}
if [[ -n ${KUMO_INIT_SCRIPT:-} ]]; then
    source "$KUMO_INIT_SCRIPT" || return 1
elif [[ -r "$KUMO_NETCDF_DIR/setEnvVars.sh" ]]; then
    source "$KUMO_NETCDF_DIR/setEnvVars.sh" || return 1
fi

export PETSC_DIR="${PETSC_DIR:-$HOME/myLibraries/petsc}"
if [[ -z ${NF_CONFIG:-} && -x "$KUMO_NETCDF_DIR/bin/nf-config" ]]; then
    NF_CONFIG="$KUMO_NETCDF_DIR/bin/nf-config"
fi
export NF_CONFIG="${NF_CONFIG:-nf-config}"
