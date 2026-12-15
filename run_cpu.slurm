#!/bin/bash
#SBATCH --job-name=phylo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Submit from the project root (sbatch creates no directories, so logs/ must exist):
#   mkdir -p logs results
#   sbatch run_cpu.slurm --segment HA --entries 2000 --k 11 --no-plot
#   sbatch run_cpu.slurm --help          # see all main.py options
# To run benchmark.py instead, set SCRIPT:
#   SCRIPT=benchmark.py sbatch run_cpu.slurm scaling --sizes 100 250 500 1000 2000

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
# --save-dir can be overridden by passing your own --save-dir in "$@".
python -u "${SCRIPT}" \
    --save-dir "results/${SLURM_JOB_ID:-local}" \
    "$@"
