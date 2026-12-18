#!/usr/bin/env bash
# One-step setup, on Koa or on your own machine:
#
#   bash setup.sh           # create .venv, install requirements, run an offline check
#   bash setup.sh --no-check # skip the check
#   PYTHON=python3.12 bash setup.sh # use a specific interpreter
#
# On Koa (or any cluster with Lmod), it first loads the Python module named by
# PYTHON_MODULE, the same one run_cpu.slurm loads for the batch job.

set -eo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

PYTHON_MODULE="${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}"
RUN_CHECK=1
[[ "${1:-}" == "--no-check" ]] && RUN_CHECK=0

# --- 1. On a cluster, load a recent Python module -----------------------------
if [[ -z "${PYTHON:-}" ]]; then
    source ./load_python_module.sh
    if type module >/dev/null 2>&1 && [[ "$PYTHON_MODULE_LOADED" != 1 ]]; then
        exit 1
    fi
    # Last resort on a cluster: rerun as a login shell, which sets up `module` exactly
    # as your interactive session does.
    if ! type module >/dev/null 2>&1 && [[ -z "${_SETUP_RELOGIN:-}" ]] &&
       { [[ -n "${LMOD_CMD:-}${MODULESHOME:-}" ]] || [[ -d /usr/share/lmod ]] || [[ -d /opt/apps/lmod ]]; }; then
        echo ">> Retrying as a login shell (bash -l) to get the module command"
        exec env _SETUP_RELOGIN=1 bash -l "$0" "$@"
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
    echo "   point to one with PYTHON=/path/to/python3 bash setup.sh"
    echo "   On Koa: run 'module load ${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}' first."
    echo "   Tried: $(for c in python3 python3.13 python3.12 python3.11 python3.10 python; do
        p=$(command -v "$c" 2>/dev/null) && printf '%s=%s (%s); ' "$c" "$p" "$("$p" --version 2>&1 | head -1)"; done)"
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
