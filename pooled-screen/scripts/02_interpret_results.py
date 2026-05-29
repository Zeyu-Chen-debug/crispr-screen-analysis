"""
02_interpret_results.py
-----------------------
Parse mageck test output and validate against ground truth.

This teaches you what each output column means and how to evaluate
screen quality — things you'd want to narrate fluently in an interview.
"""

import pandas as pd
import numpy as np

# ── Load results ──────────────────────────────────────────────────────────────
results = pd.read_csv("results/mageck_test.gene_summary.txt", sep="\t")
truth   = pd.read_csv("data/ground_truth_genes.csv")

# Filter out the header-repeat row MAGeCK sometimes emits
results = results[results["id"] != "id"].copy()

# Cast numeric columns
num_cols = ["neg|score","neg|p-value","neg|fdr","neg|lfc",
            "pos|score","pos|p-value","pos|fdr","pos|lfc"]
for col in num_cols:
    results[col] = pd.to_numeric(results[col])

results = results.merge(truth, left_on="id", right_on="gene", how="left")

# ── Column guide ──────────────────────────────────────────────────────────────
print("=" * 65)
print("COLUMN GUIDE — what each column means")
print("=" * 65)
print("""
neg|score  : RRA score for NEGATIVE selection (dropout).
             Lower = more significant dropout.
             Not directly interpretable as p-value.
neg|p-value: p-value that this gene is negatively selected.
neg|fdr    : FDR-adjusted neg|p-value. USE THIS for hit calling.
             Standard threshold: < 0.05 or < 0.25 (lax).
neg|lfc    : Log2 fold-change (T14 vs T0), calculated as median
             of per-guide LFCs. Negative = dropout; positive = enriched.
neg|goodsgrna: number of guides with consistent dropout direction.
             Higher = more reliable hit.

pos|score / pos|p-value / pos|fdr / pos|lfc:
             Same as above but for POSITIVE selection (enrichment).
             pos|fdr < 0.05 = gene whose KO confers growth advantage.
""")

# ── Key statistics ────────────────────────────────────────────────────────────
print("=" * 65)
print("SCREEN STATISTICS")
print("=" * 65)

n_essential  = (truth["true_role"] == "essential").sum()
n_resistance = (truth["true_role"] == "resistance").sum()
n_noness     = (truth["true_role"] == "nonessential").sum()

print(f"  Ground truth: {n_essential} essential | "
      f"{n_resistance} resistance | {n_noness} non-essential\n")

# Hits at FDR < 0.05
ess_hits = results[results["neg|fdr"] < 0.05]
res_hits = results[results["pos|fdr"] < 0.05]

print(f"  Dropout hits  (neg|fdr < 0.05) : {len(ess_hits)}")
print(f"  Enrichment hits (pos|fdr < 0.05): {len(res_hits)}\n")

# ── Precision / Recall ────────────────────────────────────────────────────────
print("=" * 65)
print("PRECISION / RECALL — are we finding the right genes?")
print("=" * 65)

# Dropout hits: do they match true essential genes?
ess_true_positives = ess_hits[ess_hits["true_role"] == "essential"]
ess_false_positives = ess_hits[ess_hits["true_role"] != "essential"]

precision_ess = len(ess_true_positives) / len(ess_hits) if len(ess_hits) > 0 else 0
recall_ess    = len(ess_true_positives) / n_essential

print(f"\nDropout (essential gene detection):")
print(f"  True positives  : {len(ess_true_positives)} / {n_essential} essential genes found")
print(f"  False positives : {len(ess_false_positives)} wrong genes called as essential")
print(f"  Precision       : {precision_ess:.1%}")
print(f"  Recall          : {recall_ess:.1%}")

# Enrichment hits
res_true_positives  = res_hits[res_hits["true_role"] == "resistance"]
res_false_positives = res_hits[res_hits["true_role"] != "resistance"]

precision_res = len(res_true_positives) / len(res_hits) if len(res_hits) > 0 else 0
recall_res    = len(res_true_positives) / n_resistance

print(f"\nEnrichment (resistance gene detection):")
print(f"  True positives  : {len(res_true_positives)} / {n_resistance} resistance genes found")
print(f"  False positives : {len(res_false_positives)} wrong genes called as resistance")
print(f"  Precision       : {precision_res:.1%}")
print(f"  Recall          : {recall_res:.1%}")

# ── Top 10 dropout hits (what you'd report in a paper) ───────────────────────
print()
print("=" * 65)
print("TOP 10 DROPOUT HITS (sorted by neg|fdr)")
print("=" * 65)
top_dropout = (results.sort_values("neg|fdr")
                       .head(10)[["id","neg|lfc","neg|fdr","neg|goodsgrna","true_role","true_fc_T14"]]
                       .rename(columns={"id":"gene","neg|lfc":"LFC",
                                        "neg|fdr":"FDR","neg|goodsgrna":"good_guides",
                                        "true_role":"true_role","true_fc_T14":"true_FC"}))
top_dropout["LFC"] = top_dropout["LFC"].round(2)
top_dropout["FDR"] = top_dropout["FDR"].apply(lambda x: f"{x:.2e}")
top_dropout["true_FC"] = top_dropout["true_FC"].round(2)
print(top_dropout.to_string(index=False))

# ── Top 10 enrichment hits ────────────────────────────────────────────────────
print()
print("=" * 65)
print("TOP 10 ENRICHMENT HITS (sorted by pos|fdr)")
print("=" * 65)
top_enrich = (results.sort_values("pos|fdr")
                     .head(10)[["id","pos|lfc","pos|fdr","pos|goodsgrna","true_role","true_fc_T14"]]
                     .rename(columns={"id":"gene","pos|lfc":"LFC",
                                      "pos|fdr":"FDR","pos|goodsgrna":"good_guides",
                                      "true_role":"true_role","true_fc_T14":"true_FC"}))
top_enrich["LFC"] = top_enrich["LFC"].round(2)
top_enrich["FDR"] = top_enrich["FDR"].apply(lambda x: f"{x:.2e}")
top_enrich["true_FC"] = top_enrich["true_FC"].round(2)
print(top_enrich.to_string(index=False))

# ── The rank plot (ASCII version) ─────────────────────────────────────────────
print()
print("=" * 65)
print("RANK PLOT (conceptual — see figures/ for the real plot)")
print("=" * 65)
print("""
In the MAGeCKFlute rank plot, genes are sorted by neg|lfc (most negative left).

Left tail  → ESSENTIAL (dropout): these are your screen hits
Middle     → NON-ESSENTIAL: most genes live here (flat LFC ~0)
Right tail → RESISTANCE (enriched): KO confers growth advantage

Each dot is a gene. Hits are coloured, controls are grey.
A clean screen: the tails are sharp and the middle is a tight band.
A messy screen: the middle is dispersed (high noise, low MOI issues).
""")

# Rough ASCII rank plot
results_sorted = results[results["id"] != "non-targeting"].sort_values("neg|lfc")
lfc_vals = results_sorted["neg|lfc"].values
roles     = results_sorted["true_role"].fillna("nonessential").values

# Sample 60 evenly-spaced genes for display
idx = np.linspace(0, len(lfc_vals)-1, 60, dtype=int)
print("neg|lfc:  most-negative ←————————————————————→ most-positive")
line = ""
for i in idx:
    role = roles[i]
    if role == "essential":
        line += "E"
    elif role == "resistance":
        line += "R"
    else:
        line += "·"
print(f"          {line}")
print("Legend:   E=essential (dropout)  R=resistance (enriched)  ·=non-essential")
print()
print("Notice: E's cluster on the left, R's on the right, ·'s in the middle.")
print("That's exactly the rank plot you'll see in every pooled screen paper.")
