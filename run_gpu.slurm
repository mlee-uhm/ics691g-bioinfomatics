#!/bin/bash
#SBATCH --job-name=phylo_gpu
#SBATCH --partition=gpu
# Alternatives: NV-A30:1, NV-V100-SXM2:1, NV-RTX5000:1
#SBATCH --gres=gpu:NV-A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/home/mlee31/691g/project/logs/%x_%j.out
#SBATCH --error=/home/mlee31/691g/project/logs/%x_%j.err

set -euo pipefail

# Move to project root so `import phylo.*` resolves cleanly
cd /home/mlee31/691g/project
mkdir -p results

# Load required modules (reload your Python module here if .venv depends on it)
module load lang/CUDA 2>/dev/null || true

# Activate virtual environment and use non-interactive plotting backend
source /home/mlee31/691g/project/.venv/bin/activate
export MPLBACKEND=Agg

# Load .env variables if present (do not set a dummy NCBI_API_KEY)
if [ -f .env ]; then
    set -a
    source .env
    set +a
fi

# Log hardware info and forwarded CLI arguments
nvidia-smi || true
echo "Job ${SLURM_JOB_ID} running with arguments: $*"

# Run unbuffered (-u); passing --save-dir in "$@" will override the default below
python -u main.py \
    --save-dir "/home/mlee31/691g/project/results/${SLURM_JOB_ID}" \
    "$@"