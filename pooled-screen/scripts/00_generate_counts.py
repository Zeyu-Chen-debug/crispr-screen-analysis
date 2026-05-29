"""
00_generate_counts.py
---------------------
Generate a realistic simulated pooled CRISPR screen count matrix.

Design:
  - 1,000 genes × 6 guides = 6,000 sgRNAs total
  - 2 conditions: T0 (baseline) and T14 (after 14 days growth)
  - 2 replicates per condition
  - Essentiality structure:
      * 200 essential genes   → guides drop out (lethal KO)
      * 700 non-essential     → guides stay stable
      * 100 resistance genes  → guides enrich (KO confers growth advantage)
      * 50  non-targeting controls (no gene target)
  - Noise: negative binomial (realistic for NGS count data)

Output:
  - data/sim_counts.txt          (MAGeCK-format count table)
  - data/sim_library.csv         (sgRNA library annotation)
  - data/ground_truth_genes.csv  (which genes are essential/resistant/non-essential)
"""

import numpy as np
import pandas as pd

rng = np.random.default_rng(42)

# ── Parameters ──────────────────────────────────────────────────────────────
N_GENES        = 1000
GUIDES_PER_GENE = 6
N_CTRL_GUIDES  = 50    # non-targeting controls

N_ESSENTIAL    = 200   # guides drop by ~80-95%
N_RESISTANCE   = 100   # guides enrich by ~2-4×
N_NONESSENTIAL = N_GENES - N_ESSENTIAL - N_RESISTANCE  # 700

MEAN_READS_T0   = 500   # average reads per guide at T0 (good coverage)
DISPERSION      = 0.05  # NegBin dispersion (lower = less overdispersion)

# ── Build gene list ──────────────────────────────────────────────────────────
# Use real-sounding gene name formats so MAGeCKFlute gene-lookup works
gene_ids  = [f"GENE{i:04d}" for i in range(1, N_GENES + 1)]

# Assign roles
roles = (
    ["essential"]    * N_ESSENTIAL +
    ["nonessential"] * N_NONESSENTIAL +
    ["resistance"]   * N_RESISTANCE
)
rng.shuffle(roles)
gene_roles = dict(zip(gene_ids, roles))

# ── Build sgRNA library table ────────────────────────────────────────────────
def random_seq(length=20):
    return "".join(rng.choice(list("ACGT"), length))

rows = []
for gene in gene_ids:
    for g in range(1, GUIDES_PER_GENE + 1):
        rows.append({
            "sgRNA":    f"sg_{gene}_{g}",
            "sequence": random_seq(),
            "gene":     gene,
        })

# Non-targeting controls
for i in range(1, N_CTRL_GUIDES + 1):
    rows.append({
        "sgRNA":    f"ctrl_{i:03d}",
        "sequence": random_seq(),
        "gene":     "non-targeting",
    })

library = pd.DataFrame(rows)
library.to_csv("data/sim_library.csv", index=False)
print(f"Library: {len(library)} guides across {N_GENES} genes + {N_CTRL_GUIDES} controls")

# ── Simulate counts ──────────────────────────────────────────────────────────
def negbin_counts(mu, dispersion, size):
    """
    Negative binomial parameterised by mean (mu) and dispersion (alpha).
    Var = mu + alpha * mu^2
    """
    p = 1.0 / (1.0 + dispersion * mu)
    r = mu * p / (1.0 - p)
    return rng.negative_binomial(r, p, size=size).astype(int)

# Guide efficiency multiplier — some guides work better than others
# Uniform between 0.4 and 1.6 (mimics real guide efficiency spread)
guide_efficiency = {row["sgRNA"]: rng.uniform(0.4, 1.6)
                    for _, row in library.iterrows()}

# Fold-change at T14 per gene role
def gene_fc(role):
    if role == "essential":
        return rng.uniform(0.05, 0.20)   # 80–95% dropout
    elif role == "resistance":
        return rng.uniform(2.0, 4.0)     # 2–4× enrichment
    else:
        return rng.uniform(0.85, 1.15)   # stable (slight noise)

gene_fc_map = {g: gene_fc(r) for g, r in gene_roles.items()}
gene_fc_map["non-targeting"] = rng.uniform(0.90, 1.10)  # controls are stable

# Build count matrix: 2 T0 replicates + 2 T14 replicates
samples = ["T0_rep1", "T0_rep2", "T14_rep1", "T14_rep2"]
count_data = {"sgRNA": library["sgRNA"].tolist(), "gene": library["gene"].tolist()}

for sample in samples:
    counts = []
    for _, row in library.iterrows():
        gene = row["gene"]
        eff  = guide_efficiency[row["sgRNA"]]
        mu_t0 = MEAN_READS_T0 * eff

        if "T14" in sample:
            fc  = gene_fc_map[gene]
            mu  = mu_t0 * fc
        else:
            mu  = mu_t0

        mu = max(mu, 0.5)  # floor to avoid zero-mean NegBin issues
        counts.append(int(negbin_counts(mu, DISPERSION, size=1)[0]))
    count_data[sample] = counts

counts_df = pd.DataFrame(count_data)
counts_df.to_csv("data/sim_counts.txt", sep="\t", index=False)
print(f"Count table: {counts_df.shape[0]} guides × {len(samples)} samples")

# ── Ground truth table ────────────────────────────────────────────────────────
ground_truth = pd.DataFrame({
    "gene":       list(gene_roles.keys()),
    "true_role":  list(gene_roles.values()),
    "true_fc_T14": [gene_fc_map[g] for g in gene_roles],
})
ground_truth.to_csv("data/ground_truth_genes.csv", index=False)

# Quick summary
print("\nGround truth summary:")
print(ground_truth["true_role"].value_counts().to_string())
print("\nFold-change ranges by role:")
for role in ["essential", "nonessential", "resistance"]:
    fc_vals = ground_truth[ground_truth["true_role"] == role]["true_fc_T14"]
    print(f"  {role:>15s}: FC {fc_vals.min():.2f} – {fc_vals.max():.2f}")

print("\nFirst 5 rows of count table:")
print(counts_df.head().to_string())
print("\nDone. Files written to data/")
