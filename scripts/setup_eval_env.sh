#!/usr/bin/env bash
# Reproducible setup for the Affinage eval stack (Prometheus pairwise judge +
# faithfulness scoring). This is the tracked source of truth for the otherwise
# ad-hoc env build + model download.
#
# Two deliberate choices:
#   1. SEPARATE conda env (affinage_eval). vllm is heavy and GPU/CUDA-specific;
#      do NOT install it into the pipeline `affinage` env.
#   2. Model weights live IN-REPO under .cache/huggingface (gitignored), NOT in
#      $HOME — the prometheus-8x7b weights are ~90GB and $HOME is quota-limited.
#
# Usage (from the repo root, on a GPU node so --torch-backend=auto can detect the
# driver — e.g. srun --partition=nvidia-A100-20 --gres=gpu:1 ... bash scripts/setup_eval_env.sh):
#   bash scripts/setup_eval_env.sh
#
# The judge itself runs on GPU — see scripts/eval_pairwise.sbatch (A100 x2,
# tensor-parallel) for the batch job that loads this env + model.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
export HF_HOME="$REPO/.cache/huggingface"   # in-repo, gitignored — keeps ~90GB off $HOME
mkdir -p "$HF_HOME"
echo "HF_HOME=$HF_HOME"

# uv's download cache is multi-GB (CUDA libs) and $HOME is per-user quota-limited —
# point it at the in-repo cache too, same rationale as HF_HOME.
export UV_CACHE_DIR="$REPO/.cache/uv"
mkdir -p "$UV_CACHE_DIR"
echo "UV_CACHE_DIR=$UV_CACHE_DIR"

eval "$(conda shell.bash hook)"

# 1. Eval env (Python 3.11 + uv), separate from the pipeline env.
conda create -n affinage_eval -c conda-forge python=3.11 uv pip -y
conda activate affinage_eval
# --torch-backend=auto picks a CUDA wheel matching the node's driver. Without it,
# pip grabs the bleeding-edge default torch (cu13/CUDA 13.0), which the cluster A100
# driver (560.35.03 / CUDA 12.6) is too old to run. With the vllm 0.10.2 pin (cu128
# wheel), auto resolves torch 2.8.0+cu128 — CUDA 12.x, covered by minor-version
# compatibility on a 12.6 driver. (See the [eval] block in pyproject.toml for why 0.10.2.)
uv pip install -e ".[eval]" --torch-backend=auto

# 2. Prometheus-8x7b judge weights -> the in-repo cache (NOT $HOME).
huggingface-cli download prometheus-eval/prometheus-8x7b-v2.0

echo "Done: affinage_eval ready; prometheus-8x7b cached under $HF_HOME"
echo "Next: sbatch scripts/eval_pairwise.sbatch  (runs the GPU judge over the cohort)"
