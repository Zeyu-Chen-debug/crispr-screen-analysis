#!/usr/bin/env bash
# 01b_mageck_test_real.sh
# ─────────────────────────────────────────────────────────────────────────────
# Run mageck test on real Fujihara et al. 2020 data (Zenodo 5750854).
#
# Dataset:  OACM5.1 human esophageal cancer cells
# Library:  Brunello genome-wide (~77k guides, ~19k genes)
# Biology:  APR-246 = mutant p53 reactivator (eprenetapopt / PRIMA-1MET)
#
# Two comparisons:
#   A) T8-Vehicle vs T0  → growth-essential genes (baseline dropout)
#   B) T8-APR-246 vs T0  → drug-sensitive/resistant genes
#
# Plus mageck mle for the full 3-condition model.
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
mkdir -p results

echo "====================================================="
echo " Fujihara 2020 — Brunello genome-wide CRISPR screen"
echo "====================================================="
echo ""

# ── A: Growth-essential genes (Vehicle vs T0) ─────────────────────────────
echo "--- A: Growth essentials: T8-Vehicle vs T0-Control ---"
mageck test \
  -k data/fujihara_counts.tsv \
  -t "T8-Vehicle" \
  -c "T0-Control" \
  -n results/real_vehicle_vs_T0 \
  --gene-lfc-method median \
  --remove-zero both \
  --remove-zero-threshold 1 \
  --norm-method median \
  2>&1 | grep -E "^INFO|^WARNING|^ERROR"

echo ""
echo "Top 10 growth-essential hits (neg|fdr, expect core essential genes):"
echo "id | neg|lfc | neg|fdr | neg|goodsgrna"
tail -n +3 results/real_vehicle_vs_T0.gene_summary.txt \
  | sort -t$'\t' -k5,5g \
  | head -10 \
  | awk -F'\t' '{printf "%-12s  LFC=%-7s  FDR=%-12s  good_guides=%s\n", $1, $8, $5, $7}'

# ── B: APR-246 sensitive genes (Drug vs T0) ───────────────────────────────
echo ""
echo "--- B: APR-246 response: T8-APR-246 vs T0-Control ---"
mageck test \
  -k data/fujihara_counts.tsv \
  -t "T8-APR-246" \
  -c "T0-Control" \
  -n results/real_drug_vs_T0 \
  --gene-lfc-method median \
  --remove-zero both \
  --remove-zero-threshold 1 \
  --norm-method median \
  2>&1 | grep -E "^INFO|^WARNING|^ERROR"

echo ""
echo "Top 10 APR-246 dropout hits (sensitisers — KO makes cells more vulnerable to drug):"
echo "id | neg|lfc | neg|fdr | neg|goodsgrna"
tail -n +3 results/real_drug_vs_T0.gene_summary.txt \
  | sort -t$'\t' -k5,5g \
  | head -10 \
  | awk -F'\t' '{printf "%-12s  LFC=%-7s  FDR=%-12s  good_guides=%s\n", $1, $8, $5, $7}'

echo ""
echo "Top 10 APR-246 resistance hits (KO makes cells resistant to drug):"
tail -n +3 results/real_drug_vs_T0.gene_summary.txt \
  | sort -t$'\t' -k11,11g \
  | head -10 \
  | awk -F'\t' '{printf "%-12s  LFC=%-7s  FDR=%-12s  good_guides=%s\n", $1, $14, $11, $13}'

# ── C: mageck mle — full 3-condition model ────────────────────────────────
echo ""
echo "--- C: mageck mle (3-condition: baseline + Vehicle + APR-246) ---"
mageck mle \
  -k data/fujihara_counts.tsv \
  -d data/mle_design_matrix.tsv \
  -n results/real_mle \
  --norm-method median \
  2>&1 | grep -E "^INFO|^WARNING|^ERROR"

echo ""
echo "Top 10 APR-246 specific hits from MLE (beta = effect size):"
echo "id | APR|beta | APR|fdr"
tail -n +2 results/real_mle.gene_summary.txt \
  | sort -t$'\t' -k$(head -1 results/real_mle.gene_summary.txt \
      | tr '\t' '\n' | grep -n "APR|fdr" | cut -d: -f1),$(head -1 results/real_mle.gene_summary.txt \
      | tr '\t' '\n' | grep -n "APR|fdr" | cut -d: -f1)g \
  | head -10 \
  | awk -F'\t' '{printf "%-12s  beta=%-8s  fdr=%s\n", $1, $5, $7}'

echo ""
echo "=== Output files ==="
ls -lh results/real_*.gene_summary.txt results/real_*.sgrna_summary.txt 2>/dev/null

echo ""
echo "Done. Next: run 02b_interpret_real.py to check known biology."
