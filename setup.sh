#!/usr/bin/env bash
# One-step setup, on Koa or on your own machine:
#
#   ./setup.sh              # create .venv, install requirements, run an offline check
#   ./setup.sh --no-check   # skip the check
#   PYTHON=python3.12 ./setup.sh   # use a specific interpreter
#
# On Koa (or any cluster with Lmod), it first loads the Python module named by
# PYTHON_MODULE, the same one run_cpu.slurm loads for the batch job.

set -eo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

PYTHON_MODULE="${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}"
RUN_CHECK=1
[[ "${1:-}" == "--no-check" ]] && RUN_CHECK=0

# --- 1. On a cluster, load a recent Python module -----------------------------
# `module` is a shell function that Lmod defines in login shells; source it if missing.
if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
        [[ -f "$f" ]] && source "$f" && break
    done
fi
if type module >/dev/null 2>&1 && [[ -z "${PYTHON:-}" ]]; then
    echo ">> Loading module ${PYTHON_MODULE}"
    module purge >/dev/null 2>&1 || true
    if ! module load "${PYTHON_MODULE}"; then
        echo "!! Could not load ${PYTHON_MODULE}. List options with 'module avail lang/Python'"
        echo "   and rerun with PYTHON_MODULE=<name> ./setup.sh"
        exit 1
    fi
fi

# --- 2. Pick an interpreter (3.10 or newer) -----------------------------------
if [[ -z "${PYTHON:-}" ]]; then
    for candidate in python3 python3.13 python3.12 python3.11 python3.10 python; do
        if command -v "$candidate" >/dev/null 2>&1 &&
           "$candidate" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
            PYTHON="$candidate"
            break
        fi
    done
fi
if [[ -z "${PYTHON:-}" ]]; then
    echo "!! Python 3.10 or newer not found. Install it (python.org, Homebrew, conda...) or"
    echo "   point to one with PYTHON=/path/to/python3 ./setup.sh"
    exit 1
fi
echo ">> Using $("$PYTHON" --version 2>&1) at $(command -v "$PYTHON")"

# --- 3. Virtual environment + dependencies ------------------------------------
# Rebuild .venv if it is missing or broken (e.g. a .venv copied over from another machine)
if ! .venv/bin/python -c 'import sys; sys.exit(sys.version_info < (3, 10))' >/dev/null 2>&1; then
    echo ">> Creating .venv"
    "$PYTHON" -m venv --clear .venv
fi
# Always go through `python -m pip`: the .venv/bin/pip wrapper can lose its execute bit
# when the folder is copied (e.g. rsync from a laptop), giving "Permission denied".
VENV_PY=.venv/bin/python
echo ">> Installing requirements"
"$VENV_PY" -m pip install --quiet --upgrade pip
"$VENV_PY" -m pip install --quiet -r requirements.txt

mkdir -p logs results data

# --- 4. Offline smoke test ----------------------------------------------------
if [[ "$RUN_CHECK" == 1 ]]; then
    echo ">> Running offline check"
    MPLBACKEND=Agg "$VENV_PY" check_install.py
fi

cat <<EOF

Setup complete.
  Local run:   source .venv/bin/activate && python main.py --entries 100 --save-dir results/quickstart
  Koa job:     sbatch run_cpu.slurm --segment HA --entries 200 --k 11
EOF
