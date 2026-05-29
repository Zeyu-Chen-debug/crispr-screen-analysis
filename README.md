# CRISPR Pooled Screen Analysis

End-to-end analysis of a genome-wide CRISPR dropout screen using two complementary statistical frameworks: **MAGeCK** (RRA + MLE) and **BAGEL2**. Applied to the Fujihara et al. 2020 APR-246 drug sensitivity screen in esophageal cancer cells, with a fully simulated dataset for method validation.

---

## Dataset

**Real data — Fujihara et al. 2020** ([Zenodo 5750854](https://zenodo.org/record/5750854))

| Property | Detail |
|---|---|
| Cell line | OACM5.1 (human esophageal adenocarcinoma, TP53 R248W) |
| Library | Brunello genome-wide (~77,400 guides, 19,114 genes, 4 guides/gene) |
| Drug | APR-246 (eprenetapopt / PRIMA-1MET) — mutant p53 reactivator |
| Conditions | T0 baseline → T8-Vehicle (growth screen) + T8-APR-246 (drug screen) |
| Source | Galaxy Training Network CRISPR tutorial |

**Simulated data** — independently generated (`00_generate_counts.py`) for ground-truth validation:
- 1,000 genes × 6 guides = 6,000 sgRNAs
- 200 essential genes (dropout), 100 resistance genes (enrichment), 700 non-essential
- Negative binomial noise (realistic NGS count model)

---

## Pipeline Overview

```
data/fujihara_counts.tsv          data/sim_counts.txt
        │                                 │
        ▼                                 ▼
01b_mageck_test_real.sh          01_mageck_test.sh
  Vehicle vs T0 (growth)          MAGeCK test on
  Drug vs T0 (APR-246)            simulated data
  MLE 3-condition model                 │
        │                               ▼
        ▼                        02_interpret_results.py
02b_interpret_real.py             (benchmarks against
  Top hits, QC, biology            ground truth)
        │
        ├──────────────────────────────────────────┐
        ▼                                          ▼
03b_figures_real.R               04_bagel2.sh
03c_figures_mle.R                  fc → bf → pr
  MAGeCK visualisations          05_interpret_bagel2.py
                                 06_figures_bagel2.R
                                   BAGEL2 visualisations
```

### Scripts

| Script | Description |
|---|---|
| `00_generate_counts.py` | Simulate count matrix with known ground truth |
| `01_mageck_test.sh` | MAGeCK test on simulated data |
| `01b_mageck_test_real.sh` | MAGeCK test + MLE on Fujihara data (2 comparisons) |
| `02_interpret_results.py` | Benchmark MAGeCK recall vs ground truth |
| `02b_interpret_real.py` | Interpret real MAGeCK hits; screen QC |
| `03_mageckflute.R` | MAGeCKFlute visualisations (simulated) |
| `03b_figures_real.R` | Growth/drug rank plots, volcano, sensitiser guides |
| `03c_figures_mle.R` | MLE beta-score rank and scatter plots |
| `04_bagel2.sh` | BAGEL2: fold-change → Bayes Factors → Precision-Recall |
| `05_interpret_bagel2.py` | MAGeCK vs BAGEL2 concordance analysis |
| `06_figures_bagel2.R` | PR curve, BF rank plot, BF-vs-LFC scatter |

---

## MAGeCK vs BAGEL2 — Why Both?

| | MAGeCK RRA | BAGEL2 |
|---|---|---|
| **Approach** | Robust Rank Aggregation | Bayesian classifier |
| **Reference sets** | None (purely statistical) | CEGv2 (684 essential) + NEGv1 (928 non-essential) |
| **Output** | p-value / FDR | Bayes Factor (BF) |
| **Best for** | General-purpose (dropout + enrichment) | Essentiality-specific; calibrated recall |
| **Limitation** | No prior biological knowledge | Requires good reference gene sets |

Running both on the same dataset lets you identify high-confidence essential genes (concordant hits) and cases where prior knowledge changes the call.

---

## Key Outputs

**Growth screen (Vehicle vs T0) — essential gene recovery:**

| Figure | Description |
|---|---|
| `real_01_growth_rank.png` | MAGeCK gene rank plot; known essentials highlighted |
| `real_05_mle_rank.png` | MLE beta-score rank across all 3 conditions |
| `real_08_bagel2_pr.png` | BAGEL2 Precision-Recall curve (CEGv2 reference) |
| `real_09_bagel2_rank.png` | BAGEL2 Bayes Factor ranked plot |
| `real_10_bagel2_vs_mageck.png` | BF vs MAGeCK LFC scatter — concordance and divergence |

**Drug screen (APR-246 vs T0):**

| Figure | Description |
|---|---|
| `real_02_drug_rank.png` | Rank plot; sensitisers (left) and resistance genes (right) |
| `real_03_drug_vs_growth.png` | Drug vs growth LFC — drug-specific vs core-essential hits |
| `real_04_sensitiser_guides.png` | Per-guide LFC for top APR-246 sensitisers |
| `real_07_pathway_bars.png` | Pathway enrichment of top hits |
| `real_06_mle_scatter.png` | MLE beta-scores: Drug vs Vehicle |

---

## Dependencies

```
MAGeCK >= 0.5.9          # mageck test, mageck mle
BAGEL2                   # bundled: scripts/BAGEL.py (Python 3)
Python >= 3.9            # numpy, pandas, matplotlib, scipy
R >= 4.2                 # ggplot2, dplyr, ggrepel
```

Install Python deps:
```bash
pip install numpy pandas matplotlib scipy
```

Install R deps:
```r
install.packages(c("ggplot2", "dplyr", "ggrepel"))
```

---

## Reproducing the Analysis

```bash
cd pooled-screen

# 1. (Optional) Generate simulated data
python scripts/00_generate_counts.py

# 2. MAGeCK on simulated data
bash scripts/01_mageck_test.sh

# 3. MAGeCK on real Fujihara data (requires MAGeCK in PATH)
bash scripts/01b_mageck_test_real.sh

# 4. Interpret MAGeCK results
python scripts/02b_interpret_real.py

# 5. Generate MAGeCK figures
Rscript scripts/03b_figures_real.R
Rscript scripts/03c_figures_mle.R

# 6. BAGEL2 essentiality analysis
bash scripts/04_bagel2.sh

# 7. Interpret BAGEL2 + comparison
python scripts/05_interpret_bagel2.py

# 8. Generate BAGEL2 figures
Rscript scripts/06_figures_bagel2.R
```

All scripts use paths relative to `pooled-screen/` and are self-contained.

---

## Repository Structure

```
crispr-screen-analysis/
└── pooled-screen/
    ├── data/
    │   ├── fujihara_counts.tsv       # Real screen count table (Brunello library)
    │   ├── brunello_library.tsv      # sgRNA–gene annotations
    │   ├── mle_design_matrix.tsv     # MAGeCK MLE condition matrix
    │   ├── CEGv2.txt                 # Core essential genes (BAGEL2 reference)
    │   ├── NEGv1.txt                 # Non-essential genes (BAGEL2 reference)
    │   ├── sim_counts.txt            # Simulated count table
    │   ├── sim_library.csv           # Simulated library
    │   └── ground_truth_genes.csv    # Ground truth for simulation benchmark
    ├── scripts/
    │   ├── 00_generate_counts.py
    │   ├── 01_mageck_test.sh
    │   ├── 01b_mageck_test_real.sh
    │   ├── 02_interpret_results.py
    │   ├── 02b_interpret_real.py
    │   ├── 03_mageckflute.R
    │   ├── 03b_figures_real.R
    │   ├── 03c_figures_mle.R
    │   ├── 04_bagel2.sh
    │   ├── 05_interpret_bagel2.py
    │   ├── 06_figures_bagel2.R
    │   └── BAGEL.py                  # BAGEL2 core (bundled)
    ├── results/
    │   ├── *.gene_summary.txt        # MAGeCK gene-level results
    │   ├── *.sgrna_summary.txt       # MAGeCK sgRNA-level results
    │   └── bagel2/                   # BAGEL2 outputs (BF, FC, PR)
    └── figures/                      # All output plots (PNG + PDF)
```

---

## References

- Fujihara et al. (2020) *Nat Commun* — APR-246 screen dataset
- Li et al. (2014) *Genome Biology* — MAGeCK
- Li et al. (2015) *Genome Biology* — MAGeCK MLE
- Hart & Bhatt (2020) — BAGEL2
- Doench et al. (2016) *Nat Biotechnol* — Brunello library
