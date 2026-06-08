#!/bin/bash
# Consolidated Prometheus-8x7b eval: loads the model once and runs all four
# comparisons in sequence inside a single GPU allocation.
#
#   sbatch scripts/eval_prometheus_all.sbatch
#   sbatch scripts/eval_prometheus_all.sbatch --only faithfulness_abstract
#   sbatch scripts/eval_prometheus_all.sbatch --limit 100
#
# Prereqs: scripts/setup_eval_env.sh has built affinage_eval and downloaded
# the weights.  Submit from the repo root.
#SBATCH --job-name=mdiberna_affinage_prom_all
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

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

eval "$(conda shell.bash hook)"
conda activate affinage_eval

python scripts/run_prometheus_all.py --tensor-parallel 2 "$@"
