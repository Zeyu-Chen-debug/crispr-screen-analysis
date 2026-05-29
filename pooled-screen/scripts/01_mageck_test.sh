#!/usr/bin/env bash
# 01_mageck_test.sh
# ─────────────────────────────────────────────────────────────────────────────
# Run mageck test comparing T14 (treated/selected) vs T0 (baseline).
#
# Flags explained:
#   -k  count table (our sim_counts.txt)
#   -t  treatment sample column names (comma-separated, no spaces)
#   -c  control sample column names
#   -n  output prefix
#   --gene-lfc-method  median: use median guide LFC per gene (robust to outlier guides)
#   --remove-zero      remove guides with zero counts in either condition
#   --remove-zero-threshold  guides with < this many reads treated as zero
#   --norm-method      median: median-ratio normalisation (accounts for sequencing depth)
#   --gene-test-fdr-threshold  just for the summary printout; doesn't filter output
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

cd "$ROOT"

echo "=== mageck test: T14 vs T0 (dropout + enrichment screen) ==="

mageck test \
  -k data/sim_counts.txt \
  -t T14_rep1,T14_rep2 \
  -c T0_rep1,T0_rep2 \
  -n results/mageck_test \
  --gene-lfc-method median \
  --remove-zero both \
  --remove-zero-threshold 1 \
  --norm-method median \
  --gene-test-fdr-threshold 0.25 \
  2>&1 | tee results/mageck_test.log

echo ""
echo "=== Output files ==="
ls -lh results/mageck_test*

echo ""
echo "=== Top 10 dropout hits (negative selection = essential genes) ==="
echo "Columns: id | num | neg|score | neg|p-value | neg|fdr | neg|lfc | pos|..."
head -1 results/mageck_test.gene_summary.txt
sort -k7,7g results/mageck_test.gene_summary.txt | head -11

echo ""
echo "=== Top 10 enrichment hits (positive selection = resistance genes) ==="
head -1 results/mageck_test.gene_summary.txt
sort -k13,13g results/mageck_test.gene_summary.txt | head -11
