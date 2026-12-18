#!/usr/bin/env bash
# Local OrthoFinder viewer (Bash 3.2+). Stop with Ctrl+C.
# Optional overrides: OF_RESOURCE_DIR, OF_LOG_DIR, OF_PORT, OF_CONDA_ENV.
set -eo pipefail

env_name=${OF_CONDA_ENV:-orthofinder_014}
data_root="$HOME/orthofinder_results_sequence_sidecars"
resource=${OF_RESOURCE_DIR:-"$data_root/results_feb26_motif_expression_v0_11_4"}
logs=${OF_LOG_DIR:-"$HOME/orthofinder_results_app_logs"}
port=${OF_PORT:-8522}
app=orthofinder-interrogation-app
log=interrogation.log
check=no

for option in "$@"; do
    case "$option" in
        --motif) app=orthofinder-motif-conservation-app; log=conservation.log ;;
        --check|--validate-only) check=yes ;;
        -h|--help)
            printf '%s\n' 'Usage: ./RUN_APP.sh [--motif] [--check]' \
                'Default: full viewer. --motif: C-terminal conservation only.' \
                '--check: validate the resource without opening the viewer.'
            exit 0 ;;
        *) printf 'Unknown option: %s. Try --help.\n' "$option" >&2; exit 2 ;;
    esac
done

if [[ ! -d "$resource" ]]; then
    printf 'Resource folder not found: %s\nSet OF_RESOURCE_DIR to its new location.\n' "$resource" >&2
    exit 1
fi

# A new Terminal window may have base active or no Conda shell integration.
if [[ ${CONDA_DEFAULT_ENV:-} != "$env_name" || -z ${CONDA_PREFIX:-} ]]; then
    conda_exe=${CONDA_EXE:-"$HOME/miniforge3/bin/conda"}
    if [[ ! -x "$conda_exe" ]]; then
        conda_exe=$(command -v conda) || {
            printf 'Cannot find Conda. Activate %s and try again.\n' "$env_name" >&2
            exit 1
        }
    fi
    conda_base=$("$conda_exe" info --base)
    source "$conda_base/etc/profile.d/conda.sh"
    conda activate "$env_name"
fi

set -u
launcher="$CONDA_PREFIX/bin/$app"
if [[ ! -x "$launcher" ]]; then
    printf 'Missing %s in %s. Check the OrthoFinder app installation.\n' "$app" "$env_name" >&2
    exit 1
fi
mkdir -p "$logs"
export STREAMLIT_SERVER_SHOW_EMAIL_PROMPT=false
args=(--resource-dir "$resource" --server-address 127.0.0.1
      --server-port "$port" --log-file "$logs/$log")
printf 'Resource: %s\nLog: %s\n' "$resource" "$logs/$log"
if [[ "$check" == yes ]]; then
    args+=(--validate-only)
else
    printf 'Open http://127.0.0.1:%s/ once ready. Stop with Ctrl+C.\n' "$port"
fi
exec "$launcher" "${args[@]}"
