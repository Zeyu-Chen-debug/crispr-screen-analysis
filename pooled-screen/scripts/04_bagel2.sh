#!/usr/bin/env bash
# 04_bagel2.sh
# ─────────────────────────────────────────────────────────────────────────────
# Run BAGEL2 on the Fujihara 2020 growth screen (Vehicle vs T0).
#
# WHY BAGEL2 OVER MAGeCK for essentiality?
#   MAGeCK RRA: ranks all guides, uses robust rank aggregation → outputs
#               p-values and FDR. General purpose (works for enrichment too).
#   BAGEL2:     uses curated reference sets of known essential (CEGv2, 684 genes)
#               and non-essential (NEGv1, 928 genes) genes as training data.
#               Outputs Bayes Factors (BF): how much more likely is this gene's
#               guide-depletion pattern under the "essential" model vs "non-essential"?
#               BF > 0 = some evidence; BF > 5 = strong; calibrated to recall rate.
#               Better calibrated for essentiality specifically.
#
# THREE STEPS:
#   fc  → per-guide log fold-changes from count table
#   bf  → Bayes Factors per gene using reference sets
#   pr  → Precision-Recall curve (requires gold-standard reference sets)
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT="$ROOT/scripts/BAGEL.py"
cd "$ROOT"
mkdir -p results/bagel2

MICROMAMBA="/usr/local/opt/micromamba/bin/micromamba"
RUN="$MICROMAMBA run -n crispr-screen python3 $SCRIPT"

echo "================================================"
echo " BAGEL2 — Growth Essentiality Screen"
echo " Fujihara 2020 | OACM5.1 | Brunello library"
echo "================================================"
echo ""

# ── Step 1: fc — fold changes ─────────────────────────────────────────────────
# BAGEL fc takes: count table, control column name(s)
# Output: per-sgRNA log2 fold-change file
echo "--- Step 1: BAGEL2 fc (calculate per-guide log fold-changes) ---"
echo "Control: T0-Control  |  Treatment: T8-Vehicle"
echo ""

$RUN fc \
  -i data/fujihara_counts.tsv \
  -o results/bagel2/vehicle_fc \
  -c "T0-Control" \
  2>&1

echo ""
echo "FC output preview:"
head -5 results/bagel2/vehicle_fc.foldchange
echo "..."
wc -l results/bagel2/vehicle_fc.foldchange

# ── Step 2: bf — Bayes Factors ───────────────────────────────────────────────
# BAGEL bf takes: FC file, essential gene list, non-essential gene list
# Output: per-gene Bayes Factor
# -c: which columns (samples) to include; "T8-Vehicle" is the treatment
echo ""
echo "--- Step 2: BAGEL2 bf (calculate Bayes Factors) ---"
echo "Reference: CEGv2 (684 essential), NEGv1 (928 non-essential)"
echo ""

$RUN bf \
  -i results/bagel2/vehicle_fc.foldchange \
  -o results/bagel2/vehicle_bf.txt \
  -e data/CEGv2.txt \
  -n data/NEGv1.txt \
  -c "T8-Vehicle" \
  2>&1

echo ""
echo "BF output preview (sorted by BF, descending):"
echo "gene  |  BF  |  STD"
head -1 results/bagel2/vehicle_bf.txt
sort -t$'\t' -k2,2gr results/bagel2/vehicle_bf.txt | grep -v "^GENE\|^gene" | head -15

# ── Step 3: pr — Precision-Recall ────────────────────────────────────────────
# Uses the known CEG/NEG sets to compute precision & recall at every BF threshold.
# RECALL    = fraction of known essential genes recovered
# PRECISION = fraction of called genes that are truly essential
# The PR curve tells you: at BF > X, what's the tradeoff?
echo ""
echo "--- Step 3: BAGEL2 pr (Precision-Recall) ---"
echo "Uses CEGv2 / NEGv1 as gold standard"
echo ""

$RUN pr \
  -i results/bagel2/vehicle_bf.txt \
  -o results/bagel2/vehicle_pr.txt \
  -e data/CEGv2.txt \
  -n data/NEGv1.txt \
  2>&1

echo ""
echo "PR output preview (BF | Recall | Precision):"
head -1 results/bagel2/vehicle_pr.txt
awk 'NR>1 {print}' results/bagel2/vehicle_pr.txt | head -10

echo ""
echo "=== Summary ==="
echo "Files written:"
ls -lh results/bagel2/

echo ""
echo "Next: run 05_interpret_bagel2.py to compare BAGEL2 vs MAGeCK"
