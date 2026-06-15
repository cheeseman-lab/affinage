#!/bin/bash
# Genome-wide Prometheus-8x7b eval: claim-level FAITHFULNESS across ALL genes in
# results/affinage.db. Same judge config as the genome pairwise job (A100x2,
# bf16, tensor-parallel=2, no quantization) so genome faithfulness is directly
# comparable to the genome pairwise and the 100-gene cohort faithfulness gate.
#
# Faithfulness = does each narrative claim match the cited abstract the model
# actually read (catches negation-flips, memorization/uncited specifics, and
# overreach). This is the absolute reliability axis; pairwise-vs-UniProt is the
# separate relative-quality axis (eval_prometheus_genome.sbatch).
#
# Chunked + resumable: --chunk-size 2000 checkpoints every chunk, so a
# preemption/requeue resumes from results/genome/faithfulness_genome
# (claims_full.json) instead of restarting from scratch.
#
#   sbatch scripts/eval_prometheus_genome_faith.sbatch                 # chunk=2000
#   sbatch scripts/eval_prometheus_genome_faith.sbatch 1000            # chunk=1000
#
# Prereqs: affinage_eval env + weights (scripts/setup_eval_env.sh). Submit from repo root.
#SBATCH --job-name=mdiberna_affinage_genome_faith
#SBATCH --partition=nvidia-A100-20
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --requeue
#SBATCH --output=results/prom_eval_%x_%j.out
#SBATCH --error=results/prom_eval_%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

CHUNK="${1:-2000}"
DB=results/affinage.db
OUT=results/genome/faithfulness_genome
mkdir -p "$OUT"

eval "$(conda shell.bash hook)"
conda activate affinage_eval

echo "=== genome faithfulness (ALL genes, chunk=$CHUNK) ==="
python scripts/run_faithfulness_genome.py \
  --db "$DB" \
  --prep-dir results/.prep \
  --out "$OUT" \
  --tensor-parallel 2 \
  --all \
  --chunk-size "$CHUNK"

echo "=== genome Prometheus faithfulness eval complete ==="
