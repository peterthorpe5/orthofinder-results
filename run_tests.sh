#!/usr/bin/env bash
set -euo pipefail

PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
cd "$PACKAGE_ROOT"

command -v rsync >/dev/null || { echo "Install rsync for scheduler tests." >&2; exit 2; }
python -m pip show protein-signature-analysis >/dev/null 2>&1 || {
    echo "The full suite needs: python -m pip install -e '.[app,dev,signatures]'" >&2
    exit 2
}
python -m coverage erase
python -m coverage run --branch -m pytest -q
python -m coverage json --fail-under=0 -o coverage.json
python scripts/coverage_badge.py --report coverage.json
python -m coverage report --show-missing --fail-under=95.01
python -m pycodestyle --ignore=E203,E501,W503 src tests scripts
python -m pydocstyle src scripts
python -m ruff check src tests scripts
python -m compileall -q src tests scripts
if command -v node >/dev/null; then
    node --test frontend/style-exports.test.mjs
elif [[ -n "${CI:-}" ]]; then
    echo 'Node.js is required to test the viewer assets in CI.' >&2
    exit 2
fi
bash -n run_orthofinder_results.sh
bash -n submit_orthofinder_results_slurm.sh
bash -n slurm/orthofinder_results.sbatch
bash -n slurm/selection_coverage_tree.sbatch
bash -n slurm/e3_precursor.sbatch
bash -n slurm/dispersion_benchmark.sbatch
bash -n scripts/launch_orthofinder_denbi.sh
