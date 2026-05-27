#!/bin/bash
# Prometheus-8x7b eval on GPU. The judge needs ~90GB across 2 A100s
# (tensor-parallel); the model is loaded from the in-repo cache.
#
#   sbatch scripts/eval_prometheus.sbatch                      # pairwise, --limit 500
#   sbatch scripts/eval_prometheus.sbatch pairwise --all
#   sbatch scripts/eval_prometheus.sbatch faithfulness --limit 500
#
# Prereqs: scripts/setup_eval_env.sh has built affinage_eval and downloaded the
# weights. Submit from the repo root.
#SBATCH --job-name=mdiberna_affinage_prom_eval
#SBATCH --partition=nvidia-A100-20
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=results/prom_eval_%x_%j.out
#SBATCH --error=results/prom_eval_%x_%j.err

set -euo pipefail
MODE="${1:-pairwise}"
shift || true

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

eval "$(conda shell.bash hook)"
conda activate affinage_eval

case "$MODE" in
  pairwise)
    python scripts/run_pairwise_eval.py --tensor-parallel 2 "$@" ;;
  faithfulness)
    python scripts/run_faithfulness_eval.py --tensor-parallel 2 "$@" ;;
  *)
    echo "unknown mode: $MODE (use 'pairwise' or 'faithfulness')" >&2
    exit 2 ;;
esac
