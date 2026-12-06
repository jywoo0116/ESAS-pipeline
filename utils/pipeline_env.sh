#!/usr/bin/env bash
# Shared check for pipeline-specific environment variables. Source this helper.
# SAS validates its own required variables; ESAS_init defines these paths.
: "${ESAS_ANALYSIS_DIR:?Run ESAS_init OBSERVATION_DIRECTORY first}"
: "${ESAS_DIAG_DIR:?Run ESAS_init OBSERVATION_DIRECTORY first}"
printf 'ESAS_ANALYSIS_DIR=%s\n' "$ESAS_ANALYSIS_DIR"
printf 'ESAS_DIAG_DIR=%s\n' "$ESAS_DIAG_DIR"
