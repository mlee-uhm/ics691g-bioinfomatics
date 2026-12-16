#!/bin/bash
#SBATCH --job-name=phylo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Submit from the project root (sbatch creates no directories, so logs/ must exist):
#   mkdir -p logs results
#   sbatch run_cpu.slurm --segment HA --entries 2000 --k 11 --no-plot
#   sbatch run_cpu.slurm --help          # see all main.py options
# To run benchmark.py instead, set SCRIPT:
#   SCRIPT=benchmark.py sbatch run_cpu.slurm scaling --sizes 100 250 500 1000 2000
#   SCRIPT=benchmark.py sbatch run_cpu.slurm segments --segments PB2 PB1 PA HA NP NA MP NS \
#       --entries 2000 --distance both --max-strains 1000
# --time is 8 h because `segments --distance both` on 1000 strains takes ~3.5 h.

set -euo pipefail

# Work from the directory the job was submitted from so `import phylo.*` resolves
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
mkdir -p logs results

# Activate the virtual environment (python3 -m venv .venv && pip install -r requirements.txt)
if [ -f .venv/bin/activate ]; then
    source .venv/bin/activate
fi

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
