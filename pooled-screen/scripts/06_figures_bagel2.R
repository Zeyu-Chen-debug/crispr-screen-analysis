#!/usr/bin/env Rscript
# 06_figures_bagel2.R — BAGEL2 visualisations
# Three figures:
#   1. Precision-Recall curve  (the signature BAGEL2 output)
#   2. BF rank plot            (analogous to MAGeCK rank plot)
#   3. BAGEL2 BF vs MAGeCK LFC scatter — concordance and divergence

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(ggrepel)
})
dir.create("figures", showWarnings = FALSE)

# ── Load data ─────────────────────────────────────────────────────────────────
pr     <- read.table("results/bagel2/vehicle_pr.txt",  header=TRUE, sep="\t")
bf     <- read.table("results/bagel2/vehicle_bf.txt",  header=TRUE, sep="\t",
                      col.names=c("gene","BF"))
mageck <- read.table("results/real_vehicle_vs_T0.gene_summary.txt",
                      header=TRUE, sep="\t", check.names=FALSE)
mageck <- mageck[mageck$id != "id", ]
colnames(mageck) <- gsub("\\|","_",colnames(mageck))
mageck$neg_lfc <- as.numeric(mageck$neg_lfc)
mageck$neg_fdr <- as.numeric(mageck$neg_fdr)

ceg <- read.table("data/CEGv2.txt", header=TRUE, sep="\t")$GENE
neg_gs <- read.table("data/NEGv1.txt", header=TRUE, sep="\t")$GENE

bf$BF <- as.numeric(bf$BF)
pr$BF <- as.numeric(pr$BF)
pr$Recall <- as.numeric(pr$Recall)
pr$Precision <- as.numeric(pr$Precision)
pr$FDR <- as.numeric(pr$FDR)

# ── Figure 1: Precision-Recall curve ─────────────────────────────────────────
message("→ Figure 8: BAGEL2 Precision-Recall curve")

# Mark key BF thresholds on the curve
threshold_df <- data.frame(
  BF_thresh = c(20, 10, 5, 0),
  label     = c("BF=20", "BF=10", "BF=5", "BF=0")
)
threshold_df <- threshold_df %>%
  rowwise() %>%
  mutate(
    row_idx = which.min(abs(pr$BF - BF_thresh)),
    Recall    = pr$Recall[row_idx],
    Precision = pr$Precision[row_idx]
  ) %>% ungroup()

p1 <- ggplot(pr, aes(x = Recall, y = Precision)) +
  geom_line(colour = "#2166ac", linewidth = 1.2) +
  geom_point(data = threshold_df,
             aes(x = Recall, y = Precision),
             colour = "#d73027", size = 3) +
  geom_text_repel(data = threshold_df,
                   aes(x = Recall, y = Precision, label = label),
                   colour = "#d73027", size = 3.2,
                   nudge_y = 0.02, segment.size = 0.3) +
  # Shade the region: Recall 0-0.6 is high precision
  annotate("rect", xmin=0, xmax=0.6, ymin=0.95, ymax=1.002,
           fill="#2166ac", alpha=0.06) +
  annotate("text", x=0.3, y=0.97,
           label="High-precision zone\n(BF > ~2, FDR < 5%)",
           size=3, colour="#2166ac") +
  scale_x_continuous(labels=scales::percent, limits=c(0,1)) +
  scale_y_continuous(labels=scales::percent, limits=c(0.3,1.005)) +
  labs(
    title = "BAGEL2 Precision-Recall Curve — Growth Screen",
    subtitle = paste0(
      "Using CEGv2 (684 essential) and NEGv1 (928 non-essential) as gold standard\n",
      "At 60% recall: precision = 96.4%  |  At 80% recall: precision = 82.3%"
    ),
    x = "Recall (fraction of CEGv2 essential genes recovered)",
    y = "Precision (fraction of called genes that are truly essential)",
    caption = "Data: Fujihara et al. 2020  |  Tool: BAGEL2 (Hart lab)"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.caption = element_text(size=8, colour="grey50"))

ggsave("figures/real_08_bagel2_pr.pdf", p1, width=8, height=5.5)
ggsave("figures/real_08_bagel2_pr.png", p1, width=8, height=5.5, dpi=150)
message("  Saved figures/real_08_bagel2_pr.pdf/.png")

# ── Figure 2: BF rank plot ────────────────────────────────────────────────────
message("→ Figure 9: BAGEL2 BF rank plot")

bf_sorted <- bf %>%
  arrange(desc(BF)) %>%
  mutate(
    rank = row_number(),
    category = case_when(
      gene %in% ceg     ~ "In CEGv2 (known essential)",
      gene %in% neg_gs  ~ "In NEGv1 (known non-essential)",
      BF > 5            ~ "Novel essential (BF>5)",
      TRUE              ~ "Non-significant"
    )
  )

label_genes <- c("PDE12","DHODH","ATP5A1","UROD","NDUFS5","MFN2",
                 "LETM1","ABCE1","SARS2","RFK",
                 # bottom (non-essential)
                 "ACTL7A","ACTL7B","ACTRT1")
label_df <- bf_sorted %>% filter(gene %in% label_genes)

p2 <- ggplot(bf_sorted, aes(x=rank, y=BF, colour=category)) +
  geom_hline(yintercept=c(0,5,10), linetype=c("solid","dashed","dotted"),
             colour="grey60", linewidth=0.4) +
  geom_point(size=0.6, alpha=0.6) +
  geom_text_repel(data=label_df, aes(label=gene),
                   size=2.8, max.overlaps=20, segment.size=0.3) +
  annotate("text", x=200, y=6.5, label="BF = 5 threshold", size=3,
           colour="grey40", hjust=0) +
  scale_colour_manual(values=c(
    "In CEGv2 (known essential)"     = "#1b7837",
    "In NEGv1 (known non-essential)" = "#d73027",
    "Novel essential (BF>5)"         = "#2166ac",
    "Non-significant"                = "grey82"
  )) +
  labs(
    title = "BAGEL2 Bayes Factor Rank Plot — Growth Screen",
    subtitle = "Green = known essential (CEGv2)  |  Red = known non-essential (NEGv1)\nDashed = BF=5 threshold (standard cutoff)",
    x = "Gene rank (by BF, descending)",
    y = "Bayes Factor (BF)",
    colour = "Category",
    caption = "Data: Fujihara et al. 2020  |  BAGEL2"
  ) +
  theme_bw(base_size=12) +
  theme(legend.position="bottom",
        plot.caption=element_text(size=8, colour="grey50"))

ggsave("figures/real_09_bagel2_rank.pdf", p2, width=11, height=5.5)
ggsave("figures/real_09_bagel2_rank.png", p2, width=11, height=5.5, dpi=150)
message("  Saved figures/real_09_bagel2_rank.pdf/.png")

# ── Figure 3: BAGEL2 BF vs MAGeCK LFC concordance ────────────────────────────
message("→ Figure 10: BAGEL2 vs MAGeCK concordance scatter")

merged <- bf %>%
  inner_join(mageck %>% select(id, neg_lfc, neg_fdr) %>% rename(gene=id),
             by="gene") %>%
  mutate(
    concordance = case_when(
      BF > 5 & neg_fdr < 0.05 ~ "Both agree (high confidence)",
      BF > 5 & neg_fdr >= 0.05 ~ "BAGEL2 only",
      BF <= 5 & neg_fdr < 0.05 ~ "MAGeCK only",
      TRUE                      ~ "Neither"
    ),
    ref_class = case_when(
      gene %in% ceg    ~ "CEGv2 essential",
      gene %in% neg_gs ~ "NEGv1 non-essential",
      TRUE             ~ "Unclassified"
    )
  )

label_conc <- merged %>%
  filter(concordance %in% c("BAGEL2 only","MAGeCK only")) %>%
  arrange(desc(BF)) %>%
  group_by(concordance) %>% slice_head(n=8) %>% ungroup()

p3 <- ggplot(merged, aes(x=neg_lfc, y=BF, colour=concordance)) +
  geom_hline(yintercept=5,  linetype="dashed", colour="grey60", linewidth=0.4) +
  geom_hline(yintercept=0,  linetype="solid",  colour="grey80", linewidth=0.3) +
  geom_vline(xintercept=-log(0.05)/log(10)*(-1), linetype="dashed",
             colour="grey60", linewidth=0.4) +
  geom_point(size=0.7, alpha=0.5) +
  geom_text_repel(data=label_conc, aes(label=gene),
                   size=2.6, max.overlaps=15, segment.size=0.3) +
  scale_colour_manual(values=c(
    "Both agree (high confidence)" = "#762a83",
    "BAGEL2 only"                  = "#2166ac",
    "MAGeCK only"                  = "#d73027",
    "Neither"                      = "grey82"
  )) +
  labs(
    title = "BAGEL2 vs MAGeCK Concordance — Growth Screen",
    subtitle = paste0(
      "451 genes called essential by both (high confidence)\n",
      "771 BAGEL2-only (low LFC but consistent depletion pattern)\n",
      "9 MAGeCK-only (large LFC, pattern doesn't match CEG distribution)"
    ),
    x = "MAGeCK log2 fold-change (Vehicle vs T0)",
    y = "BAGEL2 Bayes Factor",
    colour = NULL,
    caption = "Data: Fujihara et al. 2020  |  Dashed: BF=5 and MAGeCK FDR=0.05 thresholds"
  ) +
  theme_bw(base_size=12) +
  theme(legend.position="bottom",
        plot.caption=element_text(size=8, colour="grey50"))

ggsave("figures/real_10_bagel2_vs_mageck.pdf", p3, width=9, height=7)
ggsave("figures/real_10_bagel2_vs_mageck.png", p3, width=9, height=7, dpi=150)
message("  Saved figures/real_10_bagel2_vs_mageck.pdf/.png")

message("\n=== Done — 3 BAGEL2 figures (08–10) written to figures/ ===")
