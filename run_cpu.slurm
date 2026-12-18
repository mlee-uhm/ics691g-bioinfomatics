#!/bin/bash
#SBATCH --job-name=phylo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# One-time setup on the login node (loads the Python module, builds .venv, makes logs/):
#   ./setup.sh
# Then submit from the project root (sbatch creates no directories, so logs/ must exist):
#   sbatch run_cpu.slurm --segment HA --entries 2000 --k 11 --no-plot
#   sbatch run_cpu.slurm --help          # see all main.py options
# To run benchmark.py instead, set SCRIPT:
#   SCRIPT=benchmark.py sbatch run_cpu.slurm scaling --sizes 100 250 500 1000 2000
#   SCRIPT=benchmark.py sbatch run_cpu.slurm segments --segments PB2 PB1 PA HA NP NA MP NS \
#       --entries 2000 --distance both --max-strains 1000
# Quick test job (a few minutes):
#   sbatch --time=00:15:00 --mem=4G --cpus-per-task=2 run_cpu.slurm --segment HA --entries 200
# --time is 8 h because `segments --distance both` on 1000 strains takes ~3.5 h.

set -euo pipefail

# Work from the directory the job was submitted from so `import phylo.*` resolves
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
mkdir -p logs results

# Load the same Python module that ./setup.sh built .venv with. The venv's python is a
# link to the module's interpreter, which needs the module's libraries on the path, so
# this must happen before activating .venv. Override with PYTHON_MODULE=... sbatch ...
PYTHON_MODULE="${PYTHON_MODULE:-lang/Python/3.13.5-GCCcore-14.3.0}"
if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh; do
        if [ -f "$f" ]; then set +u; source "$f"; set -u; break; fi
    done
fi
if type module >/dev/null 2>&1; then
    set +u   # Lmod's scripts reference unset variables
    module purge
    module load "${PYTHON_MODULE}"
    set -u
fi

# Activate the virtual environment created by ./setup.sh
if [ ! -f .venv/bin/activate ]; then
    echo "No .venv found in $(pwd). Run ./setup.sh on the login node first." >&2
    exit 1
fi
set +u
source .venv/bin/activate
set -u

# Non-interactive plotting backend: compute nodes have no display
export MPLBACKEND=Agg
# Keep BLAS threads in line with the CPUs Slurm actually allocated
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

# Load NCBI_API_KEY / NCBI_EMAIL from .env if present (.env is gitignored)
if [ -f .env ]; then
    set -a
    source .env
    set +a
fi

SCRIPT="${SCRIPT:-main.py}"
echo "Job ${SLURM_JOB_ID:-local} on $(hostname): python -u ${SCRIPT} $*"

# Pipeline is pure NumPy/SciPy on CPU, so no GPU is requested.
# Arguments go first: benchmark.py takes a subcommand (accuracy/scaling/segments),
# which argparse requires before any option. --save-dir is appended only when the
# caller did not supply one of their own.
if [[ " $* " == *" --save-dir "* ]]; then
    python -u "${SCRIPT}" "$@"
else
    python -u "${SCRIPT}" "$@" --save-dir "results/${SLURM_JOB_ID:-local}"
fi
