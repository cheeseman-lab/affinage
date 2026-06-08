#!/bin/bash
# Consolidated Prometheus-8x7b eval on 2x A6000 (48GB each) via fp8 quantization.
# The bf16 judge is ~88GB (won't fit 2x A6000); fp8 dynamic quant halves it to
# ~44GB, which fits across 2 A6000s with tensor-parallel=2 (valid for Mixtral's
# 32 heads) and leaves room for KV cache. fp8 is near-lossless, far better for a
# judge than 4-bit. Use this when the A100 node (vger) is too contended.
#
#   sbatch scripts/eval_prometheus_all_a6000.sbatch
#   sbatch scripts/eval_prometheus_all_a6000.sbatch --only faithfulness_abstract
#
# Prereqs: scripts/setup_eval_env.sh has built affinage_eval and downloaded the
# weights. Submit from the repo root.
#SBATCH --job-name=mdiberna_affinage_prom_a6000
#SBATCH --partition=nvidia-A6000-20
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=1-00:00:00
#SBATCH --output=results/prom_eval_%x_%j.out
#SBATCH --error=results/prom_eval_%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

eval "$(conda shell.bash hook)"
conda activate affinage_eval

python scripts/run_prometheus_all.py \
  --tensor-parallel 2 \
  --quantization fp8 \
  --gpu-memory-utilization 0.95 \
  "$@"
