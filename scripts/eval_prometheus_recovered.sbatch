#!/bin/bash
# Prometheus-8x7b eval on a RECOVERED-gene subset (--gene-file): faithfulness +
# pairwise-vs-UniProt. Scores only the genes listed in the gene-file so Phase-A
# recoveries get eval coverage without a full ~13 h genome re-run. Same judge
# config as the genome jobs (A100x2, bf16, tensor-parallel=2) so results stay
# directly comparable.
#
#   sbatch scripts/eval_prometheus_recovered.sbatch                         # default list
#   sbatch scripts/eval_prometheus_recovered.sbatch results/some_list.txt   # custom list
#
# Prereqs: affinage_eval env + weights (scripts/setup_eval_env.sh). Submit from repo root.
#SBATCH --job-name=mdiberna_affinage_recovered_eval
#SBATCH --partition=nvidia-A100-20
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=2:00:00
#SBATCH --output=results/prom_eval_%x_%j.out
#SBATCH --error=results/prom_eval_%x_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export HF_HOME="$(pwd)/.cache/huggingface"   # in-repo weights, off $HOME

GENES="${1:-results/miss_recovered.txt}"
DB=results/affinage.db
mkdir -p results/genome/faithfulness_recovered results/pairwise_recovered

eval "$(conda shell.bash hook)"
conda activate affinage_eval

echo "=== faithfulness on $(wc -l < "$GENES") recovered genes ==="
python scripts/run_faithfulness_genome.py \
  --db "$DB" --prep-dir results/.prep \
  --out results/genome/faithfulness_recovered \
  --tensor-parallel 2 --gene-file "$GENES"

echo "=== pairwise vs UniProt on recovered genes ==="
python scripts/run_pairwise_eval.py \
  --db "$DB" \
  --out results/pairwise_recovered \
  --tensor-parallel 2 --gene-file "$GENES"

echo "=== recovered-subset Prometheus eval complete ==="
