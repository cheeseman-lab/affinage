#!/bin/bash
#SBATCH --job-name=affinage_qwen_all
#SBATCH --partition=nvidia-L40S-24
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=results/qwen_all_%j.log
#
# Consolidated Qwen3-14B cohort evaluation matrix (faithfulness + pairwise)
# with a single vLLM load (replaces legacy eval_prometheus_all*.sbatch).
#
# Usage:
#   sbatch scripts/eval_qwen_all.sbatch
#   sbatch scripts/eval_qwen_all.sbatch --only faithfulness_abstract

set -euo pipefail
export VLLM_WORKER_MULTIPROC_METHOD=spawn
python scripts/run_prometheus_all.py "$@"
