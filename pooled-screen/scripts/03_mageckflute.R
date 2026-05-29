#!/usr/bin/env Rscript
# 03_mageckflute.R
# ────────────────────────────────────────────────────────────────────────────
# Visualise mageck test results using ggplot2 directly.
# MAGeCKFlute (Bioc) is not yet available for R 4.5 / Bioc 3.22, so we
# build the same canonical figures from scratch — which is more transparent
# and teaches you exactly what each figure encodes.
#
# Produces four figures that cover what every pooled screen paper shows:
#   1. Rank plot    — the signature figure: dropout tail / stable middle / enrich tail
#   2. Volcano plot — LFC vs significance; hits above threshold
#   3. sgRNA-level scatter  — guide consistency check (QC)
#   4. Guide-count boxplot  — sequencing depth QC
# ────────────────────────────────────────────────────────────────────────────

# ── Install CRAN packages if needed ─────────────────────────────────────────
cran_pkgs <- c("ggplot2", "dplyr", "tidyr", "ggrepel", "scales")
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing: ", pkg)
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(scales)
})

dir.create("figures", showWarnings = FALSE)
message("\n=== Screen visualisation (ggplot2) ===\n")

# ── Load results ──────────────────────────────────────────────────────────────
# Read the raw mageck test gene_summary output
raw <- read.table("results/mageck_test.gene_summary.txt",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                   check.names = FALSE)
# Drop the duplicate header row MAGeCK sometimes emits
raw <- raw[raw$id != "id", ]
# Rename dot-notation columns to R-friendly names
colnames(raw) <- gsub("\\|", "_", colnames(raw))

gene_data <- raw %>%
  mutate(
    neg_fdr  = as.numeric(`neg_fdr`),
    neg_lfc  = as.numeric(`neg_lfc`),
    pos_fdr  = as.numeric(`pos_fdr`),
    pos_lfc  = as.numeric(`pos_lfc`),
    neg_score = as.numeric(`neg_score`),
    # Signed LFC: negative for dropout, positive for enrichment
    lfc       = as.numeric(`neg_lfc`),
    # Use the minimum FDR direction for colour coding
    best_fdr  = pmin(neg_fdr, pos_fdr),
    hit_type  = case_when(
      neg_fdr < 0.05 & neg_lfc < 0 ~ "Essential (dropout)",
      pos_fdr < 0.05 & pos_lfc > 0 ~ "Resistance (enriched)",
      TRUE                          ~ "Non-significant"
    )
  ) %>%
  arrange(lfc) %>%
  mutate(rank = row_number())

message("Loaded ", nrow(gene_data), " genes")

# ── Figure 1: Rank Plot ───────────────────────────────────────────────────────
# THE canonical pooled screen figure:
#   X-axis: gene rank (sorted by LFC, most depleted = rank 1 on the left)
#   Y-axis: neg|lfc (log2 fold-change in dropout direction)
#   Colour: hit type (essential / resistance / non-significant)
#   Labels: top 10 each tail
message("\n→ Figure 1: Rank plot")

# Pick top 10 each direction to label
label_genes <- gene_data %>%
  filter(hit_type != "Non-significant") %>%
  group_by(hit_type) %>%
  arrange(if_else(hit_type == "Essential (dropout)", neg_fdr, pos_fdr)) %>%
  slice_head(n = 10) %>%
  ungroup()

p1 <- ggplot(gene_data, aes(x = rank, y = lfc, colour = hit_type)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.5) +
  geom_point(size = 0.9, alpha = 0.7) +
  geom_text_repel(data = label_genes,
                   aes(label = id),
                   size = 2.8, max.overlaps = 20,
                   segment.size = 0.3) +
  scale_colour_manual(values = c(
    "Essential (dropout)"   = "#2166ac",
    "Resistance (enriched)" = "#d73027",
    "Non-significant"       = "grey80"
  )) +
  labs(title = "Pooled CRISPR Screen — Rank Plot",
       subtitle = "Left tail: essential (dropout)  |  Right tail: resistance (enriched)",
       x = "Gene rank (by log2 fold-change)",
       y = "log2 fold-change (T14 vs T0)",
       colour = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("figures/01_rank_plot.pdf", p1, width = 11, height = 5)
ggsave("figures/01_rank_plot.png", p1, width = 11, height = 5, dpi = 150)
message("  Saved figures/01_rank_plot.pdf/.png")

# ── Figure 2: Volcano Plot ────────────────────────────────────────────────────
# X-axis: LFC  Y-axis: -log10(min FDR)  Colour: hit type
message("\n→ Figure 2: Volcano plot")

volcano_df <- gene_data %>%
  mutate(
    log10FDR = -log10(pmax(best_fdr, 1e-10))
  )

label_vol <- volcano_df %>%
  filter(hit_type != "Non-significant") %>%
  group_by(hit_type) %>%
  arrange(desc(log10FDR)) %>%
  slice_head(n = 8) %>%
  ungroup()

p2 <- ggplot(volcano_df, aes(x = lfc, y = log10FDR, colour = hit_type)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey70") +
  geom_text_repel(data = label_vol, aes(label = id),
                   size = 2.8, max.overlaps = 15, segment.size = 0.3) +
  scale_colour_manual(values = c(
    "Essential (dropout)"   = "#2166ac",
    "Resistance (enriched)" = "#d73027",
    "Non-significant"       = "grey75"
  )) +
  labs(title = "Volcano Plot — Pooled CRISPR Screen",
       subtitle = "Dashed line: FDR = 0.05",
       x = "Log2 fold-change (T14 vs T0)",
       y = "-log10(FDR)",
       colour = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("figures/02_volcano.pdf", p2, width = 8, height = 6)
ggsave("figures/02_volcano.png", p2, width = 8, height = 6, dpi = 150)
message("  Saved figures/02_volcano.pdf/.png")

# ── Figure 3: sgRNA-level scatter (guide consistency QC) ─────────────────────
message("\n→ Figure 3: Guide-level scatter for top hits")

sgrna_data <- read.table("results/mageck_test.sgrna_summary.txt",
                          header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                          check.names = FALSE)
sgrna_data$LFC <- as.numeric(sgrna_data$LFC)

top_ess <- gene_data %>%
  filter(neg_fdr < 0.05, neg_lfc < 0) %>%
  arrange(neg_fdr) %>% slice_head(n = 8) %>% pull(id)

top_res <- gene_data %>%
  filter(pos_fdr < 0.05, pos_lfc > 0) %>%
  arrange(pos_fdr) %>% slice_head(n = 8) %>% pull(id)

selected_genes <- c(top_ess, top_res)

sgrna_sub <- sgrna_data %>%
  filter(Gene %in% selected_genes) %>%
  mutate(hit_type = ifelse(Gene %in% top_ess, "Essential", "Resistance"))

# Compute per-gene median LFC for ordering the x-axis
gene_medians <- sgrna_sub %>% group_by(Gene) %>%
  summarise(med_lfc = median(LFC, na.rm = TRUE)) %>%
  arrange(med_lfc)

sgrna_sub$Gene <- factor(sgrna_sub$Gene, levels = gene_medians$Gene)

p3 <- ggplot(sgrna_sub, aes(x = Gene, y = LFC, colour = hit_type)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar",
               width = 0.5, colour = "black", linewidth = 0.4) +
  scale_colour_manual(values = c("Essential" = "#2166ac",
                                  "Resistance" = "#d73027")) +
  labs(title = "Guide-level LFC for Top Screen Hits",
       subtitle = "Each dot = one sgRNA  |  Crossbar = gene median\nAll 6 guides in the same direction = a reliable hit",
       x = "Gene (sorted by median LFC)",
       y = "Log2 fold-change (T14 vs T0)",
       colour = "Hit type") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

ggsave("figures/03_sgrna_scatter.pdf", p3, width = 10, height = 5)
ggsave("figures/03_sgrna_scatter.png", p3, width = 10, height = 5, dpi = 150)
message("  Saved figures/03_sgrna_scatter.pdf/.png")

# ── Figure 4: Read-count distribution (depth QC) ─────────────────────────────
# Box/violin of raw counts per sample — checks:
#   a) sequencing depth is even across samples
#   b) no catastrophic guide dropout at T0 (lost coverage)
message("\n→ Figure 4: Read-count distribution QC")

counts_raw <- read.table("data/sim_counts.txt",
                          header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Pivot to long form
counts_long <- pivot_longer(
  counts_raw,
  cols = starts_with("T"),
  names_to = "sample",
  values_to = "count"
)

p4 <- ggplot(counts_long, aes(x = sample, y = log10(count + 1), fill = sample)) +
  geom_violin(alpha = 0.7, colour = NA) +
  geom_boxplot(width = 0.08, outlier.size = 0.3, colour = "grey20") +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Guide Read-Count Distribution per Sample (log10)",
       subtitle = "Violin + boxplot; even depth across T0 reps confirms good library representation",
       x = "Sample",
       y = "log10(counts + 1)") +
  theme_bw(base_size = 13) +
  theme(legend.position = "none")

ggsave("figures/04_count_qc.pdf", p4, width = 7, height = 5)
ggsave("figures/04_count_qc.png", p4, width = 7, height = 5, dpi = 150)
message("  Saved figures/04_count_qc.pdf/.png")

# ── Summary ───────────────────────────────────────────────────────────────────
message("\n", strrep("=", 55))
message("DONE — figures written to figures/")
message(strrep("=", 55))
message("
What each figure tells an interviewer you understand:
  01_rank_plot      → you know what a ranked screen output looks like
  02_volcano        → you can show effect size AND significance together
  03_sgrna_scatter  → you check guide consistency (not just gene-level)
  04_count_qc       → you QC sequencing depth before calling hits

Together: this is the standard figure set in a pooled screen paper.
")
