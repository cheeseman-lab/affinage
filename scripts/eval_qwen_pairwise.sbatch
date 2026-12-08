#!/bin/bash
#SBATCH --job-name=affinage_qwen_eval
#SBATCH --partition=nvidia-L40S-24
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=results/qwen_pairwise_%j.log
#
# Calibrated local Qwen3-14B pairwise + mechanistic evaluation (replaces legacy
# Prometheus-8x7b pairwise sbatch wrappers).
#
# Usage:
#   sbatch scripts/eval_qwen_pairwise.sbatch --all --chunk-size 500 --out results/qwen_pairwise
#   sbatch scripts/eval_qwen_pairwise.sbatch --all --chunk-size 500 --length-match --out results/qwen_lenmatch
#   sbatch scripts/eval_qwen_pairwise.sbatch --all --chunk-size 500 --mechanistic --out results/qwen_mech

set -euo pipefail
export VLLM_WORKER_MULTIPROC_METHOD=spawn
python scripts/run_pairwise_eval.py "$@"
