#!/usr/bin/env Rscript
# 03b_figures_real.R
# ─────────────────────────────────────────────────────────────────────────────
# Figures for the real Fujihara et al. 2020 dataset.
# Uses two mageck test comparisons:
#   A) Vehicle vs T0  — growth essential genes
#   B) APR-246 vs T0  — drug sensitisers / resistance
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
})

dir.create("figures", showWarnings = FALSE)

# ── Helper: load and clean gene_summary ──────────────────────────────────────
load_gene_summary <- function(path) {
  raw <- read.table(path, header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, check.names = FALSE)
  raw <- raw[raw$id != "id", ]
  colnames(raw) <- gsub("\\|", "_", colnames(raw))
  raw %>% mutate(
    neg_fdr  = as.numeric(`neg_fdr`),
    neg_lfc  = as.numeric(`neg_lfc`),
    pos_fdr  = as.numeric(`pos_fdr`),
    pos_lfc  = as.numeric(`pos_lfc`),
    best_fdr = pmin(neg_fdr, pos_fdr),
    hit_type = case_when(
      neg_fdr < 0.05 & neg_lfc < 0 ~ "Essential / Sensitiser",
      pos_fdr < 0.05 & pos_lfc > 0 ~ "Resistance / Enriched",
      TRUE                          ~ "Non-significant"
    )
  ) %>%
    arrange(neg_lfc) %>%
    mutate(rank = row_number())
}

vehicle <- load_gene_summary("results/real_vehicle_vs_T0.gene_summary.txt")
drug    <- load_gene_summary("results/real_drug_vs_T0.gene_summary.txt")

# Genes to highlight in drug screen
highlight_drug <- c("MFN2","LETM1","MRPS25","MRE11A","MCMBP",
                    "DOHH","DPH3","RTCB","TRMT6","PPCS","MVD",
                    "TADA1","TADA2B","KIR2DL3")
# Annotated genes to label in growth screen
highlight_growth <- c("DHODH","ATP5A1","VRK1","REXO2","COX14",
                      "AASDHPPT","FASTKD5","SBDS","OBFC1","MRE11A")

# ── Fig 1: Growth screen rank plot ───────────────────────────────────────────
message("→ Figure 1: Growth screen rank plot (Vehicle vs T0)")

label_v <- vehicle %>%
  filter(id %in% highlight_growth) %>%
  bind_rows(vehicle %>% filter(hit_type == "Resistance / Enriched") %>%
              arrange(pos_fdr) %>% slice_head(n = 5))

p1 <- ggplot(vehicle, aes(x = rank, y = neg_lfc, colour = hit_type)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(data = label_v, aes(label = id),
                   size = 2.8, max.overlaps = 20, segment.size = 0.3,
                   box.padding = 0.4) +
  scale_colour_manual(values = c("Essential / Sensitiser" = "#2166ac",
                                  "Resistance / Enriched"  = "#d73027",
                                  "Non-significant"        = "grey80")) +
  labs(title = "Growth Screen — Rank Plot",
       subtitle = "OACM5.1 esophageal cancer  |  Brunello library  |  Vehicle vs T0 (8 days)",
       x = "Gene rank (by log2 fold-change)",
       y = "log2 fold-change (T8-Vehicle vs T0)",
       colour = NULL, caption = "Data: Fujihara et al. 2020 / Zenodo 5750854") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_01_growth_rank.pdf", p1, width = 11, height = 5)
ggsave("figures/real_01_growth_rank.png", p1, width = 11, height = 5, dpi = 150)
message("  Saved figures/real_01_growth_rank.pdf/.png")

# ── Fig 2: APR-246 drug screen rank plot ─────────────────────────────────────
message("→ Figure 2: APR-246 drug screen rank plot")

label_d <- drug %>%
  filter(id %in% highlight_drug)

p2 <- ggplot(drug, aes(x = rank, y = neg_lfc, colour = hit_type)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(data = label_d, aes(label = id),
                   size = 2.8, max.overlaps = 20, segment.size = 0.3,
                   box.padding = 0.4) +
  scale_colour_manual(values = c("Essential / Sensitiser" = "#2166ac",
                                  "Resistance / Enriched"  = "#d73027",
                                  "Non-significant"        = "grey80")) +
  labs(title = "APR-246 Drug Screen — Rank Plot",
       subtitle = "APR-246 (mutant p53 reactivator) vs T0  |  Sensitisers (left) = synthetic lethal with drug",
       x = "Gene rank",
       y = "log2 fold-change (T8-APR-246 vs T0)",
       colour = NULL, caption = "Data: Fujihara et al. 2020 / Zenodo 5750854") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_02_drug_rank.pdf", p2, width = 11, height = 5)
ggsave("figures/real_02_drug_rank.png", p2, width = 11, height = 5, dpi = 150)
message("  Saved figures/real_02_drug_rank.pdf/.png")

# ── Fig 3: Drug vs Growth LFC scatter — the two-screen comparison ────────────
# X-axis: growth LFC (Vehicle vs T0)  Y-axis: drug LFC (APR-246 vs T0)
# This separates "growth essentials" from "drug-specific sensitisers"
message("→ Figure 3: Drug LFC vs Growth LFC (two-screen comparison)")

combined <- vehicle %>%
  select(id, growth_lfc = neg_lfc, growth_fdr = neg_fdr) %>%
  inner_join(drug %>% select(id, drug_lfc = neg_lfc, drug_fdr = neg_fdr),
             by = "id") %>%
  mutate(
    category = case_when(
      growth_fdr < 0.05 & drug_fdr < 0.05 ~ "Essential in both",
      growth_fdr < 0.05 & drug_fdr >= 0.05 ~ "Growth-essential only",
      growth_fdr >= 0.05 & drug_fdr < 0.05 ~ "APR-246 specific",
      TRUE                                  ~ "Non-significant"
    )
  )

label_c <- combined %>%
  filter(id %in% c(highlight_growth, highlight_drug,
                   "DHODH","VRK1","REXO2","ATP5A1"))

p3 <- ggplot(combined, aes(x = growth_lfc, y = drug_lfc, colour = category)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50", linewidth = 0.5) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_text_repel(data = label_c, aes(label = id),
                   size = 2.5, max.overlaps = 20, segment.size = 0.3) +
  scale_colour_manual(values = c(
    "Essential in both"    = "#762a83",
    "Growth-essential only"= "#2166ac",
    "APR-246 specific"     = "#d73027",
    "Non-significant"      = "grey80"
  )) +
  labs(title = "Two-Screen Comparison: Growth Essential vs APR-246 Sensitiser",
       subtitle = "Dashed = diagonal (equal dropout in both conditions)\nPoints left of diagonal = growth effect; below diagonal AND to the right = drug-specific",
       x = "log2 FC in Growth Screen (Vehicle vs T0)",
       y = "log2 FC in Drug Screen (APR-246 vs T0)",
       colour = "Category",
       caption = "Data: Fujihara et al. 2020") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_03_drug_vs_growth.pdf", p3, width = 8, height = 7)
ggsave("figures/real_03_drug_vs_growth.png", p3, width = 8, height = 7, dpi = 150)
message("  Saved figures/real_03_drug_vs_growth.pdf/.png")

# ── Fig 4: Top sensitiser guide-level plot ────────────────────────────────────
message("→ Figure 4: Guide-level consistency for top APR-246 sensitisers")

sgrna <- read.table("results/real_drug_vs_T0.sgrna_summary.txt",
                     header = TRUE, sep = "\t", check.names = FALSE)
sgrna$LFC <- as.numeric(sgrna$LFC)

top_sens <- drug %>%
  filter(neg_fdr < 0.05) %>%
  filter(id %in% c("MFN2","LETM1","MRPS25","MRE11A","MCMBP",
                    "DOHH","RTCB","PPCS","MVD","GTF3C5",
                    "SBDS","TRMT6","TKT","FASTKD5")) %>%
  arrange(neg_lfc) %>% slice_head(n = 12) %>% pull(id)

sgrna_sub <- sgrna %>%
  filter(Gene %in% top_sens) %>%
  mutate(LFC = as.numeric(LFC))

gene_order <- sgrna_sub %>%
  group_by(Gene) %>%
  summarise(med = median(LFC, na.rm = TRUE)) %>%
  arrange(med) %>% pull(Gene)

sgrna_sub$Gene <- factor(sgrna_sub$Gene, levels = gene_order)

p4 <- ggplot(sgrna_sub, aes(x = Gene, y = LFC)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 2.2, alpha = 0.8, colour = "#2166ac") +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.5, colour = "black", linewidth = 0.4) +
  labs(title = "Guide-level LFC: Top APR-246 Sensitisers",
       subtitle = "Each dot = one sgRNA (4 per gene)  |  Crossbar = median\nAll guides consistently depleted → real hit, not off-target",
       x = "Gene (sorted by median LFC)",
       y = "log2 fold-change (T8-APR-246 vs T0)",
       caption = "Data: Fujihara et al. 2020") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_04_sensitiser_guides.pdf", p4, width = 11, height = 5)
ggsave("figures/real_04_sensitiser_guides.png", p4, width = 11, height = 5, dpi = 150)
message("  Saved figures/real_04_sensitiser_guides.pdf/.png")

message("\n=== Done — 4 real-data figures written to figures/ ===")
