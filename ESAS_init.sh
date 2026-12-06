#!/usr/bin/env bash

# Source this script so the exported SAS variables remain in the current shell:
#   ESAS_init /path/to/observation
#   ESAS_init .
# SAS.sh defines ESAS_init as an alias sourcing this script by absolute path.
# Without the alias:
#   source /project/ckarwin/astro/software/ESAS-pipeline/ESAS_init.sh /path/to/observation
# Pipeline paths: $ESAS_ANALYSIS_DIR and $ESAS_DIAG_DIR.

_esas_init_fail() {
    printf 'ESAS_init.sh: %s\n' "$*" >&2
    if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
        return 1
    else
        exit 1
    fi
}

if [[ $# -ne 1 ]]; then
    _esas_init_fail "usage: source ${BASH_SOURCE[0]} PARENT_DIRECTORY" || return 1
fi

_esas_parent_arg=$1
if [[ ! -d "$_esas_parent_arg" ]]; then
    _esas_init_fail "parent directory does not exist: $_esas_parent_arg" || return 1
fi

_esas_parent_dir=$(cd -- "$_esas_parent_arg" && pwd -P) || {
    _esas_init_fail "could not resolve parent directory: $_esas_parent_arg" || return 1
}

if ! mkdir -p -- "$_esas_parent_dir/analysis" "$_esas_parent_dir/odf" "$_esas_parent_dir/analysis/diagnostics"; then
    _esas_init_fail "could not create analysis/diagnostics and odf directories under $_esas_parent_dir" || return 1
fi

export ESAS_ANALYSIS_DIR="$_esas_parent_dir/analysis"
export SAS_CCF="$ESAS_ANALYSIS_DIR/ccf.cif"
export SAS_ODF="$_esas_parent_dir/odf"
export ESAS_DIAG_DIR="$ESAS_ANALYSIS_DIR/diagnostics"

printf 'SAS_CCF=%s\n' "$SAS_CCF"
printf 'SAS_ODF=%s\n' "$SAS_ODF"
printf 'ESAS_ANALYSIS_DIR=%s\n' "$ESAS_ANALYSIS_DIR"
printf 'ESAS_DIAG_DIR=%s\n' "$ESAS_DIAG_DIR"

if [[ ${SAS_CCFPATH+x} ]]; then
    printf 'SAS_CCFPATH=%s\n' "$SAS_CCFPATH"
else
    printf 'Warning: SAS_CCFPATH is not set.\n' >&2
fi

unset _esas_parent_arg _esas_parent_dir
unset -f _esas_init_fail
printf '%s\n' 'Next: for a new observation run cif_odf; otherwise continue from the last completed pipeline step.'
