#!/bin/bash
#SBATCH --job-name=affinage_qwen_faith
#SBATCH --partition=nvidia-L40S-24
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=results/qwen_faithfulness_%j.log
#
# Local Qwen3-14B claim-level faithfulness evaluation (replaces legacy
# Prometheus-8x7b faithfulness sbatch wrappers).
#
# Usage:
#   sbatch scripts/eval_qwen_faithfulness.sbatch --all --chunk-size 2000 \
#     --prep-dir results/.prep_archive --out results/qwen_faithfulness_genome

set -euo pipefail
export VLLM_WORKER_MULTIPROC_METHOD=spawn
python scripts/run_faithfulness_genome.py "$@"
