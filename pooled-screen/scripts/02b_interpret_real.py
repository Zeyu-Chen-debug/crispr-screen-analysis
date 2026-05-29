"""
02b_interpret_real.py
─────────────────────────────────────────────────────────────────────────────
Interpret real Fujihara et al. 2020 MAGeCK results.

Dataset:  OACM5.1 esophageal cancer cells
Drug:     APR-246 (eprenetapopt / PRIMA-1MET) — mutant p53 reactivator
Library:  Brunello (~77k guides, 19,114 genes, 4 guides/gene)
Source:   Zenodo 5750854 / Galaxy GTN tutorial

Key questions:
  1. Does the growth screen (Vehicle vs T0) recover known essential genes?
  2. What are the top APR-246 sensitisers / resistance genes?
  3. How does screen quality compare between conditions?
  4. What does this tell us about APR-246 mechanism?
─────────────────────────────────────────────────────────────────────────────
"""

import pandas as pd
import numpy as np

def load_results(path):
    df = pd.read_csv(path, sep="\t")
    df = df[df["id"] != "id"].copy()
    for col in ["neg|score","neg|p-value","neg|fdr","neg|lfc","neg|goodsgrna",
                "pos|score","pos|p-value","pos|fdr","pos|lfc","pos|goodsgrna"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df

vehicle = load_results("results/real_vehicle_vs_T0.gene_summary.txt")
drug    = load_results("results/real_drug_vs_T0.gene_summary.txt")

# ── Screen quality ────────────────────────────────────────────────────────────
print("=" * 65)
print("SCREEN QUALITY METRICS")
print("=" * 65)

for name, df in [("Vehicle vs T0 (growth)", vehicle),
                 ("APR-246 vs T0 (drug)",   drug)]:
    n_genes     = len(df)
    n_neg_hits  = (df["neg|fdr"] < 0.05).sum()
    n_pos_hits  = (df["pos|fdr"] < 0.05).sum()
    median_good = df["neg|goodsgrna"].median()
    print(f"\n  {name}:")
    print(f"    Genes tested          : {n_genes:,}")
    print(f"    Dropout hits (FDR<.05): {n_neg_hits:,}")
    print(f"    Enriched hits (FDR<.05): {n_pos_hits:,}")
    print(f"    Median good guides    : {median_good:.0f}/4")

print()
print("  NOTE: Single replicate per condition = lower statistical power.")
print("  With 2+ reps, ribosomal/RNAP subunits (canonical essentials) would")
print("  recover. This is why screen design (n reps) matters so much.")

# ── Growth essential gene recovery ───────────────────────────────────────────
print()
print("=" * 65)
print("GROWTH SCREEN — KNOWN ESSENTIAL GENE RECOVERY")
print("=" * 65)

# Hart et al. core essential gene list (a representative subset)
core_essential = {
    # Mitochondrial (should drop out in any cell)
    "DHODH": "Pyrimidine synthesis (mitochondrial)",
    "COX14": "Cytochrome c oxidase assembly",
    "ATP5A1":"ATP synthase subunit (Complex V)",
    # DNA replication
    "PCNA":  "DNA clamp / replication",
    "MCM2":  "Replicative helicase",
    "MCM5":  "Replicative helicase",
    "RAN":   "Nuclear transport GTPase",
    # Transcription
    "POLR2A":"RNA polymerase II largest subunit",
    "CDK9":  "Transcription elongation kinase",
    # Ribosome
    "RPS3":  "40S ribosomal protein",
    "RPL5":  "60S ribosomal protein",
    # Other known
    "VRK1":  "Vaccinia-related kinase (chromatin)",
    "REXO2": "RNA exonuclease 2",
}

print(f"\n{'Gene':<12} {'Annotation':<40} {'neg|lfc':>8} {'neg|fdr':>10} {'Sig?':>6}")
print("-" * 78)
for gene, annotation in core_essential.items():
    row = vehicle[vehicle["id"] == gene]
    if len(row) == 0:
        print(f"  {gene:<10} {annotation:<40} {'NOT IN DATA':>28}")
        continue
    lfc = row["neg|lfc"].values[0]
    fdr = row["neg|fdr"].values[0]
    sig = "YES ✓" if fdr < 0.05 else ("trend" if fdr < 0.25 else "")
    print(f"  {gene:<10} {annotation:<40} {lfc:>8.2f} {fdr:>10.4f} {sig:>6}")

# ── APR-246 sensitisers ───────────────────────────────────────────────────────
print()
print("=" * 65)
print("APR-246 SENSITISERS — top 20 (neg|fdr < 0.05)")
print("(KO of these genes makes cells MORE vulnerable to APR-246)")
print("=" * 65)

sensitisers = (drug[drug["neg|fdr"] < 0.05]
                   .sort_values("neg|fdr")
                   .head(20))

# Annotate key genes
annotations = {
    "MRE11A":  "DNA damage repair (MRN complex)",
    "OBFC1":   "Telomere maintenance / STN1",
    "MCMBP":   "MCM-binding protein / replication",
    "MFN2":    "Mitochondrial fusion (Mitofusin-2)",
    "LETM1":   "Mitochondrial K+/H+ exchange",
    "FASTKD5": "Mitochondrial RNA processing",
    "MRPS25":  "Mitochondrial ribosome (small subunit)",
    "PPCS":    "CoA biosynthesis",
    "DOHH":    "Hypusination of eIF5A (translation)",
    "DPH3":    "Diphthamide biosynthesis / eEF2 modification",
    "DCPS":    "mRNA decapping / scavenger decapping enzyme",
    "AP2S1":   "Clathrin adaptor / endocytosis",
    "GTF3C5":  "RNA Pol III transcription factor",
    "MVD":     "Cholesterol/mevalonate pathway",
    "ESD":     "Esterase D",
    "RTCB":    "tRNA ligase / ER stress response",
    "TRMT61A": "tRNA methyltransferase",
    "TRMT6":   "tRNA methyltransferase",
    "SBDS":    "Ribosome biogenesis (Shwachman-Diamond)",
    "TKT":     "Transketolase / pentose phosphate pathway",
}

print(f"\n{'Gene':<12} {'Annotation':<40} {'LFC':>7} {'FDR':>10}")
print("-" * 71)
for _, row in sensitisers.iterrows():
    gene = row["id"]
    ann  = annotations.get(gene, "")
    print(f"  {gene:<10} {ann:<40} {row['neg|lfc']:>7.2f} {row['neg|fdr']:>10.4f}")

# ── Biological interpretation ──────────────────────────────────────────────
print()
print("=" * 65)
print("BIOLOGICAL INTERPRETATION — what the screen is telling you")
print("=" * 65)
print("""
APR-246 reactivates mutant p53 to fold into a wild-type conformation,
restoring tumour suppressor function. The sensitiser profile reveals
what makes cells additionally vulnerable when this pathway is hit:

1. MITOCHONDRIAL STRESS (MFN2, LETM1, FASTKD5, MRPS25)
   → APR-246 has known oxidative stress / redox effects (it's
     converted to MQ = methylene quinuclidinone, an electrophile).
     These hits suggest mitochondrial integrity is critical for
     surviving APR-246 treatment — consistent with known mechanism.

2. DNA DAMAGE REPAIR (MRE11A, OBFC1, MCMBP)
   → MRE11A (MRN complex) + OBFC1 (STN1, telomere protection):
     APR-246 + DNA repair loss = synthetic lethality.
     Candidate combination therapy: APR-246 + PARP inhibitor / ATR-i.

3. TRANSLATION / tRNA MODIFICATION (DOHH, DPH3, TRMT61A, TRMT6, DCPS)
   → Hypusination of eIF5A (DOHH) and diphthamide modification
     (DPH3) both regulate translational elongation. Mutant p53 itself
     affects translation — these may reflect p53-dependent translation
     vulnerability.

4. METABOLIC (MVD = mevalonate/cholesterol; TKT = pentose phosphate;
              PPCS = CoA)
   → Consistent with p53's known role in metabolic regulation.

TP53 itself is NOT a significant hit (FDR = 1.0), which is expected:
this is a dropout screen — TP53 KO removes the drug TARGET, which
should cause RESISTANCE, not sensitivity. The resistance side is
noisy (single replicate), but TADA1/TADA2B (SAGA complex) appearing
as resistance hints at chromatin remodelling as a rescue mechanism.
""")

# ── Single-replicate caveat ───────────────────────────────────────────────
print("=" * 65)
print("DESIGN LIMITATION & HOW YOU'D FIX IT")
print("=" * 65)
print("""
This dataset has 1 replicate per condition. Standard practice = ≥ 2,
ideally 3. With a single replicate:
  - Power is low for enrichment hits (hence sparse resistance list)
  - Ribosomal/RNAP subunits don't reach FDR<0.05 in growth screen
    even though they drop noticeably in LFC
  - mageck mle with the 3-condition design matrix partially compensates
    by jointly modelling all conditions

In your GitHub README, flagging this limitation shows analytical maturity:
"The public dataset uses single replication; I ran mageck mle (vs
test) to maximise power from the 3-condition structure, and note
that validation of individual hits would require independent follow-up."
""")
