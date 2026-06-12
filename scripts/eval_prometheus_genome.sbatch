#!/bin/bash
# Genome-wide Prometheus-8x7b eval: pairwise-vs-UniProt across ALL genes in
# results/affinage.db. Same judge config as the cohort (A100x2, bf16,
# tensor-parallel=2, no quantization) so genome numbers are directly comparable
# to the 100-gene cohort in the paper. Faithfulness is the cohort's job
# (manually adjudicated gold standard); the genome's value is scale pairwise.
#
# Chunked + resumable: --chunk-size 2000 checkpoints every chunk, so a
# preemption/requeue resumes from results/genome/pairwise_genome_vs_uniprot
# instead of restarting from scratch.
#
#   sbatch scripts/eval_prometheus_genome.sbatch                 # chunk=2000
#   sbatch scripts/eval_prometheus_genome.sbatch 1000            # chunk=1000
#
# Prereqs: affinage_eval env + weights (scripts/setup_eval_env.sh). Submit from repo root.
#SBATCH --job-name=mdiberna_affinage_prom_genome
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
OUT=results/genome
mkdir -p "$OUT"

eval "$(conda shell.bash hook)"
conda activate affinage_eval

echo "=== genome pairwise vs UniProt (ALL genes, chunk=$CHUNK) ==="
python scripts/run_pairwise_eval.py \
  --db "$DB" \
  --reference uniprot \
  --reference-db "$DB" \
  --out "$OUT/pairwise_genome_vs_uniprot" \
  --tensor-parallel 2 \
  --all \
  --chunk-size "$CHUNK"

echo "=== genome Prometheus pairwise eval complete ==="
