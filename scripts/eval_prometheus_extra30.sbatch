#!/bin/bash
# Prometheus-8x7b pairwise-vs-UniProt on the 30 genes that reached "comparable"
# status (substantive UniProt + usable narrative) only in the final released DB,
# after the Jun-12 genome pairwise run. Scoring just these closes the Panel A
# (judged) vs Panel B (cross-tab) gap so both = 14,590. Same judge config as the
# genome/recovered jobs (A100x2, bf16, tensor-parallel=2). DISTINCT output dir so
# the genome/recovered verdicts are not touched.
#
#   sbatch scripts/eval_prometheus_extra30.sbatch
#
# Prereqs: affinage_eval env + weights (scripts/setup_eval_env.sh). Submit from repo root.
#SBATCH --job-name=mdiberna_affinage_extra30_eval
#SBATCH --partition=nvidia-A100-20
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1:00:00
#SBATCH --output=results/prom_eval_%x_%j.out
#SBATCH --error=results/prom_eval_%x_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

GENES="${1:-results/pairwise_extra30_genes.txt}"
DB=results/affinage.db
mkdir -p results/pairwise_extra30

eval "$(conda shell.bash hook)"
conda activate affinage_eval

echo "=== pairwise vs UniProt on $(wc -l < "$GENES") drift genes ==="
python scripts/run_pairwise_eval.py \
  --db "$DB" \
  --out results/pairwise_extra30 \
  --tensor-parallel 2 --gene-file "$GENES"

echo "=== extra30 pairwise eval complete ==="
