"""
05_interpret_bagel2.py
──────────────────────────────────────────────────────────────────────────────
Compare BAGEL2 Bayes Factors vs MAGeCK RRA scores on the same growth screen
(Vehicle vs T0, Fujihara 2020).

Key conceptual difference to understand:
  MAGeCK RRA: purely statistical — ranks guides by LFC, asks whether a gene's
              guides are systematically ranked low (Robust Rank Aggregation).
              No prior knowledge used. Output: p-value / FDR.
              General-purpose: works for dropout AND enrichment screens.

  BAGEL2:     Bayesian — uses known essential (CEGv2, 684 genes) and
              non-essential (NEGv1, 928 genes) as training data.
              For each gene: P(depletion pattern | essential model) vs
                             P(depletion pattern | non-essential model).
              Output: Bayes Factor (BF). Higher = more evidence of essentiality.
              Purpose-built for dropout/essentiality screens.
              Better calibrated recall rate; FDR from PR curve.

When to use which:
  - Dropout/essentiality: BAGEL2 preferred (calibrated, reference-set anchored)
  - Enrichment/resistance: MAGeCK only (BAGEL2 can't score positive selection)
  - Both together: cross-validate hits; agree = high confidence
──────────────────────────────────────────────────────────────────────────────
"""

import pandas as pd
import numpy as np

# ── Load data ─────────────────────────────────────────────────────────────────
bagel = pd.read_csv("results/bagel2/vehicle_bf.txt", sep="\t")
bagel.columns = ["gene","BF"]
bagel["BF"] = pd.to_numeric(bagel["BF"], errors="coerce")
bagel = bagel.dropna(subset=["BF"])

pr = pd.read_csv("results/bagel2/vehicle_pr.txt", sep="\t")
pr["BF"] = pd.to_numeric(pr["BF"], errors="coerce")
pr["Recall"] = pd.to_numeric(pr["Recall"], errors="coerce")
pr["Precision"] = pd.to_numeric(pr["Precision"], errors="coerce")

mageck = pd.read_csv("results/real_vehicle_vs_T0.gene_summary.txt", sep="\t")
mageck = mageck[mageck["id"] != "id"].copy()
mageck["neg|fdr"] = pd.to_numeric(mageck["neg|fdr"], errors="coerce")
mageck["neg|lfc"] = pd.to_numeric(mageck["neg|lfc"], errors="coerce")
mageck = mageck.rename(columns={"id": "gene"})

# Reference gene sets
ceg = pd.read_csv("data/CEGv2.txt", sep="\t")["GENE"].tolist()
neg = pd.read_csv("data/NEGv1.txt", sep="\t")["GENE"].tolist()

# ── Bayes Factor guide ────────────────────────────────────────────────────────
print("=" * 65)
print("BAYES FACTOR INTERPRETATION GUIDE")
print("=" * 65)
print("""
BF > 0  : positive evidence for essentiality (net support for CEG model)
BF > 5  : strong evidence  — standard threshold in Hart lab papers
BF > 10 : very strong evidence
BF < 0  : evidence against essentiality (gene looks non-essential)

The BF is log2(P(data | essential) / P(data | non-essential)).
At BF = 5: the data is 2^5 = 32× more likely under the essential model.

Unlike p-values: BF is calibrated to real biology (CEGv2/NEGv1 reference),
so BF=5 means roughly the same thing across different screens.
""")

# ── Threshold summary ─────────────────────────────────────────────────────────
print("=" * 65)
print("HIT COUNTS AT BF THRESHOLDS")
print("=" * 65)
for threshold in [0, 5, 10, 20]:
    n = (bagel["BF"] > threshold).sum()
    print(f"  BF > {threshold:2d} : {n:5d} genes called essential")
print()
# MAGeCK comparison
n_mag = (mageck["neg|fdr"] < 0.05).sum()
print(f"  MAGeCK neg|fdr < 0.05 : {n_mag:5d} genes called essential")
print()
print("  Note: BAGEL2 BF > 0 and MAGeCK FDR < 0.05 are NOT equivalent thresholds.")
print("  BF > 5 ~ MAGeCK FDR < 0.05 in a well-powered screen.")

# ── Reference gene recovery ───────────────────────────────────────────────────
print()
print("=" * 65)
print("REFERENCE GENE RECOVERY — how well does each tool find known essentials?")
print("=" * 65)

# CEGs in BF output
ceg_in_bagel = bagel[bagel["gene"].isin(ceg)].copy()
ceg_bagel_pos = (ceg_in_bagel["BF"] > 0).sum()
ceg_bagel_5   = (ceg_in_bagel["BF"] > 5).sum()
ceg_bagel_10  = (ceg_in_bagel["BF"] > 10).sum()

print(f"\nCEGv2 genes found in BAGEL2 output: {len(ceg_in_bagel)} / {len(ceg)}")
print(f"  BF > 0  : {ceg_bagel_pos} / {len(ceg_in_bagel)} CEGs recovered ({ceg_bagel_pos/len(ceg_in_bagel):.1%})")
print(f"  BF > 5  : {ceg_bagel_5} / {len(ceg_in_bagel)} CEGs recovered ({ceg_bagel_5/len(ceg_in_bagel):.1%})")
print(f"  BF > 10 : {ceg_bagel_10} / {len(ceg_in_bagel)} CEGs recovered ({ceg_bagel_10/len(ceg_in_bagel):.1%})")

# MAGeCK on CEGs
ceg_in_mag  = mageck[mageck["gene"].isin(ceg)].copy()
ceg_mag_sig = (ceg_in_mag["neg|fdr"] < 0.05).sum()
print(f"\nCEGv2 genes found in MAGeCK output: {len(ceg_in_mag)} / {len(ceg)}")
print(f"  neg|fdr < 0.05: {ceg_mag_sig} / {len(ceg_in_mag)} CEGs recovered ({ceg_mag_sig/len(ceg_in_mag):.1%})")

# NEGs — should NOT be called essential (false positives)
neg_in_bagel = bagel[bagel["gene"].isin(neg)]
neg_fp_5  = (neg_in_bagel["BF"] > 5).sum()
neg_fp_10 = (neg_in_bagel["BF"] > 10).sum()
neg_in_mag = mageck[mageck["gene"].isin(neg)]
neg_fp_mag = (neg_in_mag["neg|fdr"] < 0.05).sum()

print(f"\nNEGv1 false positives (should NOT be called essential):")
print(f"  BAGEL2 BF > 5  : {neg_fp_5} / {len(neg_in_bagel)} NEGs wrongly called essential")
print(f"  BAGEL2 BF > 10 : {neg_fp_10} / {len(neg_in_bagel)} NEGs wrongly called essential")
print(f"  MAGeCK FDR<0.05: {neg_fp_mag} / {len(neg_in_mag)} NEGs wrongly called essential")

# ── Top BAGEL2 hits ───────────────────────────────────────────────────────────
print()
print("=" * 65)
print("TOP 20 BAGEL2 HITS (by BF, descending)")
print("=" * 65)

# Annotate with MAGeCK FDR and CEG membership
top_bagel = bagel.sort_values("BF", ascending=False).head(20).copy()
top_bagel = top_bagel.merge(
    mageck[["gene","neg|fdr","neg|lfc"]].rename(columns={"neg|fdr":"mageck_fdr","neg|lfc":"mageck_lfc"}),
    on="gene", how="left"
)
top_bagel["in_CEG"] = top_bagel["gene"].isin(ceg)
top_bagel["mageck_fdr"] = top_bagel["mageck_fdr"].apply(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")

print(f"\n{'Gene':<12} {'BF':>8} {'MAGeCK_LFC':>12} {'MAGeCK_FDR':>12} {'In_CEGv2':>10}")
print("-" * 58)
for _, row in top_bagel.iterrows():
    ceg_mark = "YES" if row["in_CEG"] else ""
    lfc = f"{row['mageck_lfc']:.2f}" if pd.notna(row["mageck_lfc"]) else "NA"
    print(f"  {row['gene']:<10} {row['BF']:>8.2f} {lfc:>12} {row['mageck_fdr']:>12} {ceg_mark:>10}")

# ── Agreement between tools ───────────────────────────────────────────────────
print()
print("=" * 65)
print("CONCORDANCE: BAGEL2 vs MAGeCK — where do they agree?")
print("=" * 65)

merged = bagel.merge(mageck[["gene","neg|fdr","neg|lfc"]], on="gene", how="inner")

both_sig   = ((merged["BF"] > 5) & (merged["neg|fdr"] < 0.05)).sum()
bagel_only = ((merged["BF"] > 5) & (merged["neg|fdr"] >= 0.05)).sum()
mageck_only= ((merged["BF"] <= 5) & (merged["neg|fdr"] < 0.05)).sum()
neither    = ((merged["BF"] <= 5) & (merged["neg|fdr"] >= 0.05)).sum()

print(f"""
                     MAGeCK FDR<0.05   MAGeCK FDR≥0.05
  BAGEL2 BF > 5  :   {both_sig:>5} (AGREE)   {bagel_only:>5} (BAGEL2 only)
  BAGEL2 BF ≤ 5  :   {mageck_only:>5} (MAGeCK only) {neither:>5} (neither)

  High-confidence hits (both tools agree): {both_sig}
  → Use these for follow-up experiments — both a frequentist and Bayesian
    model agree, cross-validated by two independent algorithms.

  BAGEL2-only hits ({bagel_only}): genes where LFC pattern matches essential
    gene distribution but didn't pass MAGeCK's FDR cutoff.
    Likely include real essentials at lower effect size (low LFC but consistent).

  MAGeCK-only hits ({mageck_only}): genes with large LFC that pass statistical
    threshold but don't match the essential gene distribution well.
    More likely to include screen-specific artefacts.
""")

# Top 10 high-confidence (both tools)
both = merged[(merged["BF"] > 5) & (merged["neg|fdr"] < 0.05)].sort_values("BF", ascending=False)
print("Top 10 HIGH-CONFIDENCE hits (BAGEL2 BF>5 AND MAGeCK FDR<0.05):")
print(f"{'Gene':<12} {'BF':>8} {'MAGeCK_LFC':>12} {'MAGeCK_FDR':>12}")
print("-" * 48)
for _, row in both.head(10).iterrows():
    print(f"  {row['gene']:<10} {row['BF']:>8.2f} {row['neg|lfc']:>12.2f} {row['neg|fdr']:>12.4f}")

# ── PR curve summary ──────────────────────────────────────────────────────────
print()
print("=" * 65)
print("PRECISION-RECALL at key recall levels")
print("=" * 65)
print("""
The PR curve answers: "If I take the top N hits, what fraction are truly
essential (precision), and what fraction of all known essentials do I
capture (recall)?"

A perfect tool: precision stays at 1.0 as recall increases.
Reality: precision drops as you include lower-BF genes.
""")
for recall_target in [0.2, 0.4, 0.6, 0.8]:
    row = pr[pr["Recall"] >= recall_target].iloc[0] if len(pr[pr["Recall"] >= recall_target]) > 0 else None
    if row is not None:
        print(f"  Recall ≥ {recall_target:.0%}: BF = {row['BF']:.1f}  "
              f"Precision = {row['Precision']:.1%}  FDR = {row['FDR']:.1%}")
